module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const MAX_ETA = 0.7404

# Rows are a0i, a1i, a2i; columns correspond to i = 0:6.
const A_COEFF = Float64[
     0.9105631445    0.6361281449    2.6861347891  -26.547362491    97.759208784  -159.59154087    91.297774084;
    -0.3084016918    0.1860531159   -2.5030047259   21.419793629   -65.255885330    83.318680481  -33.746922930;
    -0.0906148351    0.4527842806    0.5962700728   -1.7241829131   -4.1302112531    13.776631870   -8.6728470368
]

# Rows are b0i, b1i, b2i; columns correspond to i = 0:6.
const B_COEFF = Float64[
      0.7240946941    2.2382791861   -4.0025849485  -21.003576815    26.855641363   206.55133841  -355.60235612;
     -0.5755498075    0.6995095521    3.8925673390  -17.215471648   192.67226447   -161.82646165  -165.20769346;
      0.0976883116   -0.2557574982   -9.1558561530   20.642075974   -38.804430052    93.626774077  -29.666905585
]

_badcore() = (ok=false, P=NaN, Z=NaN, ares=NaN, eta=NaN)

function _validate_common(T_K, x, m, sigma_A, epsilon_K, kij;
                          molar_mass_g_mol=nothing)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))

    all(isfinite, xv) || throw(ArgumentError("composition must be finite"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers m must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError("all sigma_A values must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be finite and positive"))

    kv = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must be a numeric matrix"))
    end
    size(kv) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))

    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    mm = nothing
    if molar_mass_g_mol !== nothing
        mm = Float64.(collect(molar_mass_g_mol))
        length(mm) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must have length n"))
        all(v -> isfinite(v) && v > 0.0, mm) ||
            throw(ArgumentError("molar masses must be finite and positive"))
    end

    return T, xv, mv, sv, ev, mm, kv
end

"""
Evaluate the dimensionless residual Helmholtz energy and the analytic
compressibility factor at a specified molar density.
"""
function _core(T::Float64, rho_mol::Float64,
               x::Vector{Float64}, m::Vector{Float64},
               sigma::Vector{Float64}, epsilon::Vector{Float64},
               kij::Matrix{Float64})
    if !(isfinite(rho_mol) && rho_mol > 0.0)
        return _badcore()
    end

    n = length(x)
    number_density = rho_mol * AVOGADRO / ANGSTROM3_PER_M3

    d = Vector{Float64}(undef, n)
    for i in 1:n
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    mbar = 0.0
    s0 = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    for i in 1:n
        xm = x[i] * m[i]
        mbar += xm
        s0 += xm
        s1 += xm * d[i]
        s2 += xm * d[i]^2
        s3 += xm * d[i]^3
    end

    zfac = (pi / 6.0) * number_density
    z0 = zfac * s0
    z1 = zfac * s1
    z2 = zfac * s2
    z3 = zfac * s3
    eta = z3

    if !(isfinite(eta) && eta > 0.0 && eta < MAX_ETA)
        return _badcore()
    end

    om = 1.0 - eta
    logom = log1p(-eta)

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * logom
    ) / z0

    gii = Vector{Float64}(undef, n)
    rho_dgii = Vector{Float64}(undef, n)
    for i in 1:n
        q = d[i] / 2.0
        gii[i] = 1.0 / om +
                 q * 3.0 * z2 / om^2 +
                 q^2 * 2.0 * z2^2 / om^3

        rho_dgii[i] = eta / om^2 +
                      q * (3.0 * z2 / om^2 +
                           6.0 * z2 * eta / om^3) +
                      q^2 * (4.0 * z2^2 / om^3 +
                             6.0 * z2^2 * eta / om^4)
    end

    ahc = mbar * ahs
    for i in 1:n
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3.0 - eta) / (z0 * om^3)

    zhc = mbar * zhs
    for i in 1:n
        zhc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    etapow = 1.0
    for q in 0:6
        ai = A_COEFF[1, q + 1] +
             f1 * A_COEFF[2, q + 1] +
             f2 * A_COEFF[3, q + 1]
        bi = B_COEFF[1, q + 1] +
             f1 * B_COEFF[2, q + 1] +
             f2 * B_COEFF[3, q + 1]

        I1 += ai * etapow
        I2 += bi * etapow
        d_eta_I1 += ai * (q + 1.0) * etapow
        d_eta_I2 += bi * (q + 1.0) * etapow
        etapow *= eta
    end

    c1den = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
            (1.0 - mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            ((1.0 - eta) * (2.0 - eta))^2
    C1 = 1.0 / c1den

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:n
        for j in 1:n
            sigmaij = (sigma[i] + sigma[j]) / 2.0
            epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            pref = x[i] * x[j] * m[i] * m[j] * sigmaij^3
            reduced_epsilon = epsilonij / T
            mix1 += pref * reduced_epsilon
            mix2 += pref * reduced_epsilon^2
        end
    end

    adisp = -2.0 * pi * number_density * I1 * mix1 -
            pi * number_density * mbar * C1 * I2 * mix2
    ares = ahc + adisp

    zdisp = -2.0 * pi * number_density * d_eta_I1 * mix1 -
            pi * number_density * mbar *
            (C1 * d_eta_I2 + C2 * eta * I2) * mix2

    Z = 1.0 + zhc + zdisp
    P = Z * R_GAS * T * rho_mol

    ok = all(isfinite, (ares, Z, P, eta))
    return (ok=ok, P=P, Z=Z, ares=ares, eta=eta)
end

function _density_factor(T::Float64, x::Vector{Float64},
                         m::Vector{Float64}, sigma::Vector{Float64},
                         epsilon::Vector{Float64})
    s3 = 0.0
    for i in eachindex(x)
        di = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        s3 += x[i] * m[i] * di^3
    end
    return (pi / 6.0) * (AVOGADRO / ANGSTROM3_PER_M3) * s3
end

function _bisect_eta(f, a::Float64, b::Float64,
                     fa::Float64, fb::Float64, Ptarget::Float64)
    tolP = max(1.0e-5, 1.0e-10 * Ptarget)
    left = a
    right = b
    fleft = fa
    fright = fb

    for _ in 1:100
        mid = (left + right) / 2.0
        fmid = f(mid)
        isfinite(fmid) || return NaN

        if abs(fmid) <= tolP ||
           abs(right - left) <= 2.0e-13 * max(1.0, abs(mid))
            return mid
        end

        if signbit(fleft) == signbit(fmid)
            left = mid
            fleft = fmid
        else
            right = mid
            fright = fmid
        end
    end

    return (left + right) / 2.0
end

function _density_roots(T::Float64, Ptarget::Float64,
                        x::Vector{Float64}, m::Vector{Float64},
                        sigma::Vector{Float64}, epsilon::Vector{Float64},
                        kij::Matrix{Float64})
    density_factor = _density_factor(T, x, m, sigma, epsilon)
    if !(isfinite(density_factor) && density_factor > 0.0)
        return NamedTuple[]
    end

    loggrid = 10.0 .^ collect(range(log10(1.0e-12), log10(0.02), length=130))
    lineargrid = collect(range(0.02, MAX_ETA, length=321))
    grid = sort!(unique!(vcat(loggrid, lineargrid)))

    function residual(eta)
        rho = eta / density_factor
        c = _core(T, rho, x, m, sigma, epsilon, kij)
        return c.ok ? c.P - Ptarget : NaN
    end

    etaroots = Float64[]
    have_previous = false
    previous_eta = 0.0
    previous_f = 0.0
    best_eta = NaN
    best_rel = Inf

    for eta in grid
        fval = residual(eta)
        if !isfinite(fval)
            have_previous = false
            continue
        end

        rel = abs(fval) / max(Ptarget, 1.0)
        if rel < best_rel
            best_rel = rel
            best_eta = eta
        end

        if fval == 0.0
            push!(etaroots, eta)
        elseif have_previous && signbit(previous_f) != signbit(fval)
            root = _bisect_eta(residual, previous_eta, eta,
                               previous_f, fval, Ptarget)
            isfinite(root) && push!(etaroots, root)
        end

        previous_eta = eta
        previous_f = fval
        have_previous = true
    end

    if isempty(etaroots) && best_rel < 1.0e-7 && isfinite(best_eta)
        push!(etaroots, best_eta)
    end

    sort!(etaroots)
    unique_roots = Float64[]
    for eta in etaroots
        if isempty(unique_roots) ||
           abs(eta - unique_roots[end]) >
           1.0e-8 * max(1.0, abs(eta), abs(unique_roots[end]))
            push!(unique_roots, eta)
        end
    end

    roots = NamedTuple[]
    for eta in unique_roots
        rho = eta / density_factor
        c = _core(T, rho, x, m, sigma, epsilon, kij)
        if c.ok && c.Z > 0.0 &&
           abs(c.P - Ptarget) <= max(1.0e-3, 2.0e-8 * Ptarget)
            push!(roots, (rho=rho, eta=eta, core=c))
        end
    end

    sort!(roots, by=r -> r.rho)
    return roots
end

function _phase_point(T::Float64, P::Float64,
                      x::Vector{Float64}, m::Vector{Float64},
                      sigma::Vector{Float64}, epsilon::Vector{Float64},
                      kij::Matrix{Float64}, phase::String)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) &&
        return (ok=false, rho=NaN, eta=NaN, Z=NaN,
                ares=NaN, nroots=0)

    index = if phase == "vapor"
        1
    elseif phase == "liquid"
        length(roots)
    else
        gibbs = Float64[]
        for root in roots
            c = root.core
            push!(gibbs, c.ares + (c.Z - 1.0) - log(c.Z))
        end
        argmin(gibbs)
    end

    selected = roots[index]
    return (ok=true,
            rho=selected.rho,
            eta=selected.eta,
            Z=selected.core.Z,
            ares=selected.core.ares,
            nroots=length(roots))
end

function _temperature_derivative(T::Float64, rho::Float64,
                                 x::Vector{Float64}, m::Vector{Float64},
                                 sigma::Vector{Float64},
                                 epsilon::Vector{Float64},
                                 kij::Matrix{Float64})
    h = max(1.0e-4, 1.0e-4 * T)
    if T - 2.0 * h <= 0.0
        h = T / 4.0
    end

    cm2 = _core(T - 2.0 * h, rho, x, m, sigma, epsilon, kij)
    cm1 = _core(T - h, rho, x, m, sigma, epsilon, kij)
    cp1 = _core(T + h, rho, x, m, sigma, epsilon, kij)
    cp2 = _core(T + 2.0 * h, rho, x, m, sigma, epsilon, kij)

    all(c -> c.ok, (cm2, cm1, cp1, cp2)) || return NaN
    return (cm2.ares - 8.0 * cm1.ares +
            8.0 * cp1.ares - cp2.ares) / (12.0 * h)
end

function _lnphi(T::Float64, rho::Float64, Z::Float64,
                x::Vector{Float64}, m::Vector{Float64},
                sigma::Vector{Float64}, epsilon::Vector{Float64},
                kij::Matrix{Float64})
    n = length(x)
    mu_res = fill(NaN, n)
    h = 1.0e-5

    for k in 1:n
        function total_residual(delta)
            amounts = copy(x)
            amounts[k] += delta
            if amounts[k] < 0.0
                return NaN
            end
            ntotal = sum(amounts)
            if !(isfinite(ntotal) && ntotal > 0.0)
                return NaN
            end
            xn = amounts ./ ntotal
            rhon = rho * ntotal
            c = _core(T, rhon, xn, m, sigma, epsilon, kij)
            return c.ok ? ntotal * c.ares : NaN
        end

        if x[k] > 2.1 * h
            fm2 = total_residual(-2.0 * h)
            fm1 = total_residual(-h)
            fp1 = total_residual(h)
            fp2 = total_residual(2.0 * h)
            vals = (fm2, fm1, fp1, fp2)
            all(isfinite, vals) || return fill(NaN, n)
            mu_res[k] = (fm2 - 8.0 * fm1 +
                         8.0 * fp1 - fp2) / (12.0 * h)
        else
            hf = 1.0e-6
            f0 = total_residual(0.0)
            f1 = total_residual(hf)
            f2 = total_residual(2.0 * hf)
            f3 = total_residual(3.0 * hf)
            f4 = total_residual(4.0 * hf)
            vals = (f0, f1, f2, f3, f4)
            all(isfinite, vals) || return fill(NaN, n)
            mu_res[k] = (-25.0 * f0 + 48.0 * f1 -
                         36.0 * f2 + 16.0 * f3 -
                         3.0 * f4) / (12.0 * hf)
        end
    end

    return mu_res .- log(Z)
end

function _state_failure(n::Int, reason::String)
    values = fill(NaN, n)
    return (rho_mol_m3=NaN,
            rho_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=copy(values),
            phi=copy(values),
            converged=false,
            reason=reason)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed temperature and molar density.
Inputs use K, mol/m^3, and angstrom for `sigma_A`. The returned residual
Helmholtz energy is in J/mol.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, mv, sv, ev, _, kv =
        _validate_common(T_K, x, m, sigma_A, epsilon_K, kij)

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    c = _core(T, rho, xv, mv, sv, ev, kv)
    if !c.ok
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
                converged=false,
                reason="state lies outside the implemented physical packing range")
    end

    return (P_Pa=c.P,
            Z=c.Z,
            Ares_J_mol=R_GAS * T * c.ares,
            converged=true,
            reason="")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous one- or two-component PC-SAFT state. `phase` is
`"stable"`, `"vapor"`, or `"liquid"`. External units are K, Pa, mol/m^3,
kg/m^3, J/mol, and J/(mol K); `sigma_A` is in angstrom.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, mv, sv, ev, mm, kv =
        _validate_common(T_K, x, m, sigma_A, epsilon_K, kij;
                         molar_mass_g_mol=molar_mass_g_mol)

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    point = _phase_point(T, P, xv, mv, sv, ev, kv, phase_name)
    point.ok ||
        return _state_failure(length(xv), "no requested pressure root was found")

    da_dT = _temperature_derivative(T, point.rho, xv, mv, sv, ev, kv)
    lnphi = _lnphi(T, point.rho, point.Z, xv, mv, sv, ev, kv)

    if !isfinite(da_dT) || !all(isfinite, lnphi)
        return _state_failure(length(xv), "thermodynamic derivative evaluation failed")
    end

    # ures/(RT) = -T*(dares/dT)_rho,x.
    # The supplied reference convention for residual entropy is at
    # the same T and molar density as the real fluid.
    ures_reduced = -T * da_dT
    Ares = R_GAS * T * point.ares
    Hres = R_GAS * T * (ures_reduced + point.Z - 1.0)
    Sres = R_GAS * (ures_reduced - point.ares)
    mean_molar_mass_kg = sum(xv .* mm) / 1000.0
    rho_mass = point.rho * mean_molar_mass_kg
    phi = exp.(clamp.(lnphi, -700.0, 700.0))

    return (rho_mol_m3=point.rho,
            rho_kg_m3=rho_mass,
            Z=point.Z,
            Ares_J_mol=Ares,
            Hres_J_mol=Hres,
            Sres_J_mol_K=Sres,
            lnphi=lnphi,
            phi=phi,
            converged=true,
            reason="")
end

function _bubble_residual(T::Float64, P::Float64,
                          x::Vector{Float64}, m::Vector{Float64},
                          sigma::Vector{Float64},
                          epsilon::Vector{Float64},
                          kij::Matrix{Float64})
    liquid = _phase_point(T, P, x, m, sigma, epsilon, kij, "liquid")
    liquid.ok ||
        return (ok=false, g=NaN, y=fill(NaN, 2),
                rho_liquid=NaN, rho_vapor=NaN)

    lnphi_liquid = _lnphi(T, liquid.rho, liquid.Z,
                          x, m, sigma, epsilon, kij)
    all(isfinite, lnphi_liquid) ||
        return (ok=false, g=NaN, y=fill(NaN, 2),
                rho_liquid=NaN, rho_vapor=NaN)

    y = copy(x)
    vapor = nothing

    for _ in 1:100
        vapor = _phase_point(T, P, y, m, sigma, epsilon, kij, "vapor")
        vapor.ok ||
            return (ok=false, g=NaN, y=fill(NaN, 2),
                    rho_liquid=NaN, rho_vapor=NaN)

        lnphi_vapor = _lnphi(T, vapor.rho, vapor.Z,
                             y, m, sigma, epsilon, kij)
        all(isfinite, lnphi_vapor) ||
            return (ok=false, g=NaN, y=fill(NaN, 2),
                    rho_liquid=NaN, rho_vapor=NaN)

        K = exp.(clamp.(lnphi_liquid .- lnphi_vapor, -50.0, 50.0))
        weights = x .* K
        S = sum(weights)
        isfinite(S) && S > 0.0 ||
            return (ok=false, g=NaN, y=fill(NaN, 2),
                    rho_liquid=NaN, rho_vapor=NaN)

        target = weights ./ S
        err = maximum(abs.(target .- y))
        if err < 1.0e-10
            y = target
            break
        end

        y .= 0.5 .* y .+ 0.5 .* target
        y ./= sum(y)
    end

    vapor = _phase_point(T, P, y, m, sigma, epsilon, kij, "vapor")
    vapor.ok ||
        return (ok=false, g=NaN, y=fill(NaN, 2),
                rho_liquid=NaN, rho_vapor=NaN)

    lnphi_vapor = _lnphi(T, vapor.rho, vapor.Z,
                         y, m, sigma, epsilon, kij)
    all(isfinite, lnphi_vapor) ||
        return (ok=false, g=NaN, y=fill(NaN, 2),
                rho_liquid=NaN, rho_vapor=NaN)

    K = exp.(clamp.(lnphi_liquid .- lnphi_vapor, -50.0, 50.0))
    weights = x .* K
    S = sum(weights)
    target = weights ./ S
    fixed_point_error = maximum(abs.(target .- y))
    y = target

    if !(isfinite(S) && S > 0.0 && fixed_point_error < 1.0e-7)
        return (ok=false, g=NaN, y=fill(NaN, 2),
                rho_liquid=NaN, rho_vapor=NaN)
    end

    if !(liquid.rho > vapor.rho * (1.0 + 1.0e-7))
        return (ok=false, g=NaN, y=fill(NaN, 2),
                rho_liquid=NaN, rho_vapor=NaN)
    end

    return (ok=true,
            g=log(S),
            y=y ./ sum(y),
            rho_liquid=liquid.rho,
            rho_vapor=vapor.rho)
end

function _bubble_failure(reason::String)
    return (P_Pa=NaN,
            y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false,
            reason=reason)
end

function _bubble_success(P::Float64, result)
    return (P_Pa=P,
            y_vapor=result.y ./ sum(result.y),
            rho_liquid_mol_m3=result.rho_liquid,
            rho_vapor_mol_m3=result.rho_vapor,
            converged=true,
            reason="")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point. The liquid composition is
normalized and the result includes pressure, vapor composition, and both
molar densities.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mv, sv, ev, _, kv =
        _validate_common(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                         molar_mass_g_mol=molar_mass_g_mol)

    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    pressure_grid = 10.0 .^ collect(range(-2.0, 10.0, length=100))
    previous = nothing
    bracket = nothing
    best = nothing

    for P in pressure_grid
        result = _bubble_residual(T, P, x, mv, sv, ev, kv)
        if !result.ok
            previous = nothing
            continue
        end

        current = (P=P, result=result)
        if best === nothing || abs(result.g) < abs(best.result.g)
            best = current
        end

        if abs(result.g) < 1.0e-9
            return _bubble_success(P, result)
        end

        if previous !== nothing &&
           signbit(previous.result.g) != signbit(result.g)
            bracket = (previous, current)
            break
        end
        previous = current
    end

    if bracket === nothing
        if best !== nothing && abs(best.result.g) < 1.0e-6
            return _bubble_success(best.P, best.result)
        end
        return _bubble_failure("unable to bracket a two-phase bubble point")
    end

    low = bracket[1]
    high = bracket[2]

    for _ in 1:80
        Pmid = exp((log(low.P) + log(high.P)) / 2.0)
        middle_result = _bubble_residual(T, Pmid, x, mv, sv, ev, kv)
        if !middle_result.ok
            return _bubble_failure("two-phase branch was lost during pressure refinement")
        end

        middle = (P=Pmid, result=middle_result)
        if best === nothing || abs(middle_result.g) < abs(best.result.g)
            best = middle
        end

        if abs(middle_result.g) < 1.0e-9 ||
           abs(log(high.P / low.P)) < 1.0e-10
            return _bubble_success(Pmid, middle_result)
        end

        if signbit(low.result.g) == signbit(middle_result.g)
            low = middle
        else
            high = middle
        end
    end

    if best !== nothing && abs(best.result.g) < 1.0e-6
        return _bubble_success(best.P, best.result)
    end
    return _bubble_failure("bubble-point iteration did not converge")
end

end # module