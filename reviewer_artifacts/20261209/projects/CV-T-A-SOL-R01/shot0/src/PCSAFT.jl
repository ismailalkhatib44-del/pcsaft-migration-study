module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const A3_PER_M3 = 1.0e30
const MAX_ETA = 0.7404

# Gross and Sadowski (2001), Table 1. Rows are the 0, 1, and 2
# chain-length contributions; columns correspond to powers 0:6.
const ACOEF = [
     0.9105631445    0.6361281449    2.6861347891  -26.547362491    97.759208784  -159.59154087    91.297774084;
    -0.3084016918    0.1860531159   -2.5030047259   21.419793629   -65.255885330    83.318680481  -33.746922930;
    -0.0906148351    0.4527842806    0.5962700728   -1.7241829131   -4.1302112531   13.776631870   -8.6728470368
]

const BCOEF = [
     0.7240946941    2.2382791861   -4.0025849485  -21.003576815    26.855641363   206.55133841  -355.60235612;
    -0.5755498075    0.6995095521    3.8925673390  -17.215471648   192.67226447   -161.82646165  -165.20769346;
     0.0976883116   -0.2557574982   -9.1558561530   20.642075974   -38.804430052    93.626774077  -29.666905585
]

function _vector(v, name)
    a = Float64.(collect(v))
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite values"))
    return a
end

function _validate(T, x, m, sigma, epsilon, kij; P=nothing, mw=nothing)
    isfinite(T) && T > 0 || throw(ArgumentError("temperature must be positive and finite"))
    P === nothing || (isfinite(P) && P > 0) ||
        throw(ArgumentError("pressure must be positive and finite"))

    xv = _vector(x, "x")
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    n = length(xv)
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))
    all(>(0.0), mv) || throw(ArgumentError("all segment numbers must be positive"))
    all(>(0.0), sv) || throw(ArgumentError("all segment diameters must be positive"))
    all(>(0.0), ev) || throw(ArgumentError("all segment energies must be positive"))
    all(>=(0.0), xv) || throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0 || throw(ArgumentError("composition must have a positive sum"))
    abs(sx - 1.0) <= 1e-8 ||
        throw(ArgumentError("mole fractions must be sum-normalized"))
    xv ./= sx

    kv = Float64.(Matrix(kij))
    size(kv) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    all(isfinite, kv) || throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(kv .- transpose(kv))) <= 1e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag_values(kv))) <= 1e-10 ||
        throw(ArgumentError("kij must have a zero diagonal"))

    mwv = nothing
    if mw !== nothing
        mwv = _vector(mw, "molar_mass_g_mol")
        length(mwv) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must have one value per component"))
        all(>(0.0), mwv) ||
            throw(ArgumentError("all molar masses must be positive"))
    end
    return xv, mv, sv, ev, kv, mwv
end

diag_values(a) = [a[i, i] for i in axes(a, 1)]

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _eta_from_rho(T, rho_mol, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    number_density_A3 = rho_mol * NA / A3_PER_M3
    return (pi / 6.0) * number_density_A3 * sum(x .* m .* d.^3)
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    denominator = (pi / 6.0) * (NA / A3_PER_M3) * sum(x .* m .* d.^3)
    return eta / denominator
end

"""
Return the dimensionless residual Helmholtz energy and compressibility
factor at specified molar density.
"""
function _eos(T, rho_mol, x, m, sigma, epsilon, kij)
    isfinite(rho_mol) && rho_mol > 0 ||
        throw(ArgumentError("molar density must be positive and finite"))

    n = length(x)
    d = _diameters(T, sigma, epsilon)
    rho = rho_mol * NA / A3_PER_M3
    mbar = sum(x .* m)

    zeta = zeros(Float64, 4)
    for q in 0:3
        zeta[q + 1] = (pi / 6.0) * rho * sum(x .* m .* d.^q)
    end
    eta = zeta[4]
    eta < MAX_ETA || throw(DomainError(eta, "packing fraction exceeds the physical domain"))
    om = 1.0 - eta

    z0, z1, z2, z3 = zeta
    Zhs = z3 / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3.0 - z3) / (z0 * om^3)

    gii = Vector{Float64}(undef, n)
    rhodg = Vector{Float64}(undef, n)
    for i in 1:n
        q = d[i] / 2.0
        gii[i] = 1.0 / om + q * 3.0 * z2 / om^2 +
                 q^2 * 2.0 * z2^2 / om^3
        rhodg[i] = z3 / om^2 +
                   q * (3.0 * z2 / om^2 + 6.0 * z2 * z3 / om^3) +
                   q^2 * (4.0 * z2^2 / om^3 + 6.0 * z2^2 * z3 / om^4)
    end

    Zhc = mbar * Zhs
    for i in 1:n
        Zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    C1den = 1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om^2 * (2.0 - eta)^2)
    C1 = 1.0 / C1den
    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    ai = Vector{Float64}(undef, 7)
    bi = similar(ai)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    for j in 1:7
        ai[j] = ACOEF[1, j] + f1 * ACOEF[2, j] + f2 * ACOEF[3, j]
        bi[j] = BCOEF[1, j] + f1 * BCOEF[2, j] + f2 * BCOEF[3, j]
    end

    I1 = 0.0
    I2 = 0.0
    d_etaI1 = 0.0
    d_etaI2 = 0.0
    for j in 0:6
        e = eta^j
        I1 += ai[j + 1] * e
        I2 += bi[j + 1] * e
        d_etaI1 += ai[j + 1] * (j + 1.0) * e
        d_etaI2 += bi[j + 1] * (j + 1.0) * e
    end

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        prefactor = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        mix1 += prefactor * epsilonij / T
        mix2 += prefactor * (epsilonij / T)^2
    end

    Zdisp = -2.0 * pi * rho * d_etaI1 * mix1 -
            pi * rho * mbar * (C1 * d_etaI2 + C2 * eta * I2) * mix2
    Z = 1.0 + Zhc + Zdisp

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs
    for i in 1:n
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end
    adisp = -2.0 * pi * rho * I1 * mix1 -
            pi * rho * mbar * C1 * I2 * mix2
    ares = ahc + adisp

    return (ares=ares, Z=Z, eta=eta, P=Z * R * T * rho_mol)
end

function _thermo(T, rho, x, m, sigma, epsilon, kij)
    base = _eos(T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-4
    lo = _eos(T * (1.0 - h), rho, x, m, sigma, epsilon, kij).ares
    hi = _eos(T * (1.0 + h), rho, x, m, sigma, epsilon, kij).ares
    da_dT = (hi - lo) / (2.0 * h * T)
    Ares = R * T * base.ares
    Hres = R * T * (-T * da_dT + base.Z - 1.0)
    # Residual entropy uses the fixed-volume Helmholtz convention in the
    # supplied public reference: Sres/R = -a_res - T da_res/dT.
    Sres = R * (-base.ares - T * da_dT)
    return base, Ares, Hres, Sres
end

function _extensive_ares(T, nvec, volume, m, sigma, epsilon, kij)
    nt = sum(nvec)
    nt > 0 || throw(DomainError(nt, "total amount must remain positive"))
    all(>=(0.0), nvec) || throw(DomainError(nvec, "component amounts must remain nonnegative"))
    x = nvec ./ nt
    rho = nt / volume
    return nt * _eos(T, rho, x, m, sigma, epsilon, kij).ares
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    n = length(x)
    volume = 1.0 / rho
    nvec = copy(x)
    f0 = _extensive_ares(T, nvec, volume, m, sigma, epsilon, kij)
    mu = Vector{Float64}(undef, n)

    for k in 1:n
        if nvec[k] > 2.0e-6
            h = min(1.0e-5, 0.2 * nvec[k])
            np = copy(nvec)
            nm = copy(nvec)
            np[k] += h
            nm[k] -= h
            fp = _extensive_ares(T, np, volume, m, sigma, epsilon, kij)
            fm = _extensive_ares(T, nm, volume, m, sigma, epsilon, kij)
            mu[k] = (fp - fm) / (2.0 * h)
        else
            h = 1.0e-6
            n1 = copy(nvec)
            n2 = copy(nvec)
            n1[k] += h
            n2[k] += 2.0 * h
            f1 = _extensive_ares(T, n1, volume, m, sigma, epsilon, kij)
            f2 = _extensive_ares(T, n2, volume, m, sigma, epsilon, kij)
            mu[k] = (-3.0 * f0 + 4.0 * f1 - f2) / (2.0 * h)
        end
    end
    return mu .- log(Z)
end

function _bisect_density(T, P, x, m, sigma, epsilon, kij, ea, eb)
    fa = _eos(T, _rho_from_eta(T, ea, x, m, sigma, epsilon), x, m, sigma, epsilon, kij).P - P
    fb = _eos(T, _rho_from_eta(T, eb, x, m, sigma, epsilon), x, m, sigma, epsilon, kij).P - P
    for _ in 1:100
        ec = 0.5 * (ea + eb)
        rho = _rho_from_eta(T, ec, x, m, sigma, epsilon)
        fc = _eos(T, rho, x, m, sigma, epsilon, kij).P - P
        if abs(fc) <= max(1.0e-9 * P, 1.0e-4) || abs(eb - ea) <= 2.0e-13 * max(ec, 1.0e-8)
            return rho
        end
        if signbit(fc) == signbit(fa)
            ea, fa = ec, fc
        else
            eb, fb = ec, fc
        end
    end
    return _rho_from_eta(T, 0.5 * (ea + eb), x, m, sigma, epsilon)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    grid = vcat(
        exp.(range(log(1.0e-12), log(0.02), length=260)),
        collect(range(0.0205, MAX_ETA, length=721))
    )
    roots = Float64[]
    previous_eta = NaN
    previous_f = NaN

    for eta in grid
        f = try
            rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
            _eos(T, rho, x, m, sigma, epsilon, kij).P - P
        catch
            NaN
        end
        if isfinite(f)
            if isfinite(previous_f) && signbit(f) != signbit(previous_f)
                rho = _bisect_density(T, P, x, m, sigma, epsilon, kij,
                                      previous_eta, eta)
                if isempty(roots) || abs(rho - roots[end]) > 1e-7 * max(rho, 1.0)
                    push!(roots, rho)
                end
            elseif f == 0.0
                push!(roots, _rho_from_eta(T, eta, x, m, sigma, epsilon))
            end
            previous_eta = eta
            previous_f = f
        else
            previous_eta = NaN
            previous_f = NaN
        end
    end
    sort!(roots)
    return roots
end

function _choose_root(T, roots, x, m, sigma, epsilon, kij, phase)
    isempty(roots) && throw(ErrorException("no positive PC-SAFT density root was found"))
    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    elseif phase == "stable"
        best = first(roots)
        bestg = Inf
        for rho in roots
            q = _eos(T, rho, x, m, sigma, epsilon, kij)
            q.Z > 0 || continue
            gres = q.ares + q.Z - 1.0 - log(q.Z)
            if gres < bestg
                bestg = gres
                best = rho
            end
        end
        isfinite(bestg) || throw(ErrorException("all PC-SAFT roots were thermodynamically invalid"))
        return best
    end
    throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
end

function _state_validated(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    rho = _choose_root(T, roots, x, m, sigma, epsilon, kij, phase)
    base, Ares, Hres, Sres = _thermo(T, rho, x, m, sigma, epsilon, kij)
    base.Z > 0 || throw(ErrorException("selected state has nonpositive compressibility"))
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, base.Z)
    residual = abs(base.P - P) / P
    return (
        rho_mol_m3=rho,
        Z=base.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=exp.(lnphi),
        converged=isfinite(residual) && residual <= 1.0e-7,
        pressure_residual=residual
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed temperature and molar density.
External units are K, mol/m³, Pa, and J/mol; `sigma_A` is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    xv, mv, sv, ev, kv, _ = _validate(T_K, x, m, sigma_A, epsilon_K, kij)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0 ||
        throw(ArgumentError("molar density must be positive and finite"))
    q = _eos(Float64(T_K), Float64(rho_mol_m3), xv, mv, sv, ev, kv)
    return (
        P_Pa=q.P,
        Z=q.Z,
        Ares_J_mol=R * Float64(T_K) * q.ares,
        converged=isfinite(q.P) && isfinite(q.Z) && q.Z > 0
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous pure-fluid or mixture state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    xv, mv, sv, ev, kv, _ = _validate(
        T_K, x, m, sigma_A, epsilon_K, kij;
        P=P_Pa, mw=molar_mass_g_mol
    )
    ph = String(phase)
    return _state_validated(
        Float64(T_K), Float64(P_Pa), xv, mv, sv, ev, kv, ph
    )
end

_logit(y) = log(y / (1.0 - y))
_logistic(v) = v >= 0 ? 1.0 / (1.0 + exp(-v)) : exp(v) / (1.0 + exp(v))

function _bubble_residual(T, P, y1, x, m, sigma, epsilon, kij)
    0.0 < y1 < 1.0 || return nothing
    y = [y1, 1.0 - y1]
    try
        sl = _state_validated(T, P, x, m, sigma, epsilon, kij, "liquid")
        sv = _state_validated(T, P, y, m, sigma, epsilon, kij, "vapor")
        sl.rho_mol_m3 > sv.rho_mol_m3 * (1.0 + 1.0e-5) || return nothing
        r = [
            log(x[1]) + sl.lnphi[1] - log(y[1]) - sv.lnphi[1],
            log(x[2]) + sl.lnphi[2] - log(y[2]) - sv.lnphi[2]
        ]
        all(isfinite, r) || return nothing
        return r, sl, sv
    catch
        return nothing
    end
end

function _bubble_failure(y)
    yn = Float64.(y)
    yn ./= sum(yn)
    return (
        P_Pa=NaN,
        y_vapor=yn,
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by enforcing equality of
component fugacities in distinct liquid and vapor PC-SAFT roots.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    x, mv, sv, ev, kv, _ = _validate(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        mw=molar_mass_g_mol
    )
    length(x) == 2 || throw(ArgumentError("bubble_point requires exactly two components"))
    all(>(0.0), x) ||
        throw(ArgumentError("binary bubble-point mole fractions must both be positive"))

    T = Float64(T_K)
    cohesive = mv .* ev
    weights = exp.(clamp.(-8.0 .* cohesive ./ T, -40.0, 40.0))
    y = x .* weights
    y ./= sum(y)
    y[1] = clamp(y[1], 1.0e-5, 1.0 - 1.0e-5)
    y[2] = 1.0 - y[1]
    P = 1.0e6

    # Successive substitution supplies a good general-purpose starting point.
    got_state = false
    for _ in 1:35
        result = try
            sl = _state_validated(T, P, x, mv, sv, ev, kv, "liquid")
            vv = _state_validated(T, P, y, mv, sv, ev, kv, "vapor")
            sl.rho_mol_m3 > vv.rho_mol_m3 * (1.0 + 1.0e-5) ?
                (sl, vv) : nothing
        catch
            nothing
        end
        if result === nothing
            break
        end
        got_state = true
        sl, vv = result
        K = exp.(sl.lnphi .- vv.lnphi)
        S = sum(x .* K)
        ynew = x .* K ./ S
        P = clamp(P * S^0.70, 1.0e3, 2.0e8)
        y = 0.35 .* y .+ 0.65 .* ynew
        y ./= sum(y)
        if abs(log(S)) < 1.0e-7 && maximum(abs.(y .- ynew)) < 1.0e-7
            break
        end
    end

    # If the first pressure did not expose two roots, scan for a usable seed.
    if !got_state
        bestnorm = Inf
        for trialP in exp.(range(log(1.0e4), log(8.0e7), length=42))
            trial = _bubble_residual(T, trialP, y[1], x, mv, sv, ev, kv)
            if trial !== nothing
                r = trial[1]
                nr = maximum(abs.(r))
                if nr < bestnorm
                    bestnorm = nr
                    P = trialP
                    got_state = true
                end
            end
        end
    end
    got_state || return _bubble_failure(y)

    u = log(P)
    v = _logit(clamp(y[1], 1.0e-8, 1.0 - 1.0e-8))
    final = nothing

    for _ in 1:30
        Pnow = exp(u)
        y1 = _logistic(v)
        current = _bubble_residual(T, Pnow, y1, x, mv, sv, ev, kv)
        current === nothing && return _bubble_failure([y1, 1.0 - y1])
        r, sl, vv = current
        final = current
        maximum(abs.(r)) < 2.0e-8 && break

        hu = 2.0e-5
        hv = 2.0e-5
        ru = _bubble_residual(T, exp(u + hu), y1, x, mv, sv, ev, kv)
        rv = _bubble_residual(T, Pnow, _logistic(v + hv), x, mv, sv, ev, kv)
        (ru === nothing || rv === nothing) && break
        ju = (ru[1] .- r) ./ hu
        jv = (rv[1] .- r) ./ hv
        det = ju[1] * jv[2] - jv[1] * ju[2]
        abs(det) > 1.0e-12 || break
        du = (-r[1] * jv[2] + jv[1] * r[2]) / det
        dv = (-ju[1] * r[2] + r[1] * ju[2]) / det
        du = clamp(du, -1.5, 1.5)
        dv = clamp(dv, -3.0, 3.0)

        accepted = false
        oldnorm = maximum(abs.(r))
        alpha = 1.0
        for _ in 1:12
            trial = _bubble_residual(
                T, exp(u + alpha * du), _logistic(v + alpha * dv),
                x, mv, sv, ev, kv
            )
            if trial !== nothing && maximum(abs.(trial[1])) < oldnorm
                u += alpha * du
                v += alpha * dv
                final = trial
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || break
    end

    P = exp(u)
    y1 = _logistic(v)
    final = _bubble_residual(T, P, y1, x, mv, sv, ev, kv)
    final === nothing && return _bubble_failure([y1, 1.0 - y1])
    r, sl, vv = final
    converged = maximum(abs.(r)) <= 2.0e-6 &&
                sl.converged && vv.converged &&
                sl.rho_mol_m3 > vv.rho_mol_m3

    return (
        P_Pa=P,
        y_vapor=[y1, 1.0 - y1],
        rho_liquid_mol_m3=sl.rho_mol_m3,
        rho_vapor_mol_m3=vv.rho_mol_m3,
        converged=converged
    )
end

end