module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_AV = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.74048

# Rows correspond to powers 0:6. Columns are the 0, 1, and 2
# chain-length coefficients in Gross and Sadowski (2001), Table 1.
const ACOEF = [
     0.9105631445    -0.3084016918    -0.0906148351;
     0.6361281449     0.1860531159     0.4527842806;
     2.6861347891    -2.5030047259     0.5962700728;
   -26.547362491     21.419793629     -1.7241829131;
    97.759208784    -65.255885330     -4.1302112531;
  -159.59154087      83.318680481     13.776631870;
    91.297774084    -33.746922930     -8.6728470368
]

const BCOEF = [
     0.7240946941    -0.5755498075     0.0976883116;
     2.2382791861     0.6995095521    -0.2557574982;
    -4.0025849485     3.8925673390    -9.1558561530;
   -21.003576815    -17.215471648     20.642075974;
    26.855641363    192.67226447     -38.804430052;
   206.55133841    -161.82646165      93.626774077;
  -355.60235612    -165.20769346     -29.666905585
]

function _prepare(T, x, m, sigma, epsilon, kij)
    Tf = Float64(T)
    isfinite(Tf) && Tf > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    n = length(xv)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a square matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))

    all(isfinite, xv) && all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("composition entries must be finite and nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx

    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers m must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError("all sigma_A values must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be finite and positive"))

    kv = Matrix{Float64}(kij)
    all(isfinite, kv) || throw(ArgumentError("kij entries must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij diagonal entries must be zero"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <=
                1.0e-10 * max(1.0, abs(kv[i, j]), abs(kv[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            q = 0.5 * (kv[i, j] + kv[j, i])
            kv[i, j] = q
            kv[j, i] = q
        end
    end

    return (T=Tf, x=xv, m=mv, sigma=sv, epsilon=ev, kij=kv)
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _moments(x, m, d)
    q0 = sum(x .* m)
    q1 = sum(x .* m .* d)
    q2 = sum(x .* m .* d .^ 2)
    q3 = sum(x .* m .* d .^ 3)
    return q0, q1, q2, q3
end

function _chain_coefficients(mbar, table)
    c = Vector{Float64}(undef, 7)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    for i in 1:7
        c[i] = table[i, 1] + f1 * table[i, 2] + f2 * table[i, 3]
    end
    return c
end

function _poly_eta(coeff, eta)
    value = coeff[7]
    for i in 6:-1:1
        value = muladd(value, eta, coeff[i])
    end
    return value
end

function _ares(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_mol >= 0.0 || throw(DomainError(rho_mol, "density cannot be negative"))
    rho_mol == 0.0 && return 0.0

    d = _diameters(T, sigma, epsilon)
    q0, q1, q2, q3 = _moments(x, m, d)
    rhoN = rho_mol * N_AV / ANGSTROM3_PER_M3
    c = (pi / 6.0) * rhoN
    z0 = c * q0
    z1 = c * q1
    z2 = c * q2
    z3 = c * q3
    eta = z3

    isfinite(eta) && 0.0 < eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the physical range"))

    om = 1.0 - eta
    logom = log1p(-eta)
    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * logom
    ) / z0

    mbar = q0
    ahc = mbar * ahs
    for i in eachindex(x)
        halfd = 0.5 * d[i]
        gii = 1.0 / om +
              halfd * 3.0 * z2 / om^2 +
              halfd^2 * 2.0 * z2^2 / om^3
        gii > 0.0 || throw(DomainError(gii, "invalid hard-sphere contact value"))
        ahc -= x[i] * (m[i] - 1.0) * log(gii)
    end

    avec = _chain_coefficients(mbar, ACOEF)
    bvec = _chain_coefficients(mbar, BCOEF)
    I1 = _poly_eta(avec, eta)
    I2 = _poly_eta(bvec, eta)

    t1 = mbar * (8.0 * eta - 2.0 * eta^2) / om^4
    t2 = (1.0 - mbar) *
         (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         ((1.0 - eta) * (2.0 - eta))^2
    C1 = 1.0 / (1.0 + t1 + t2)

    S1 = 0.0
    S2 = 0.0
    n = length(x)
    for i in 1:n
        for j in 1:n
            sigmaij = 0.5 * (sigma[i] + sigma[j])
            epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
            reduced_e = epsilonij / T
            S1 += weight * reduced_e
            S2 += weight * reduced_e^2
        end
    end

    adisp = -2.0 * pi * rhoN * I1 * S1 -
            pi * rhoN * mbar * C1 * I2 * S2
    result = ahc + adisp
    isfinite(result) || throw(DomainError(result, "nonfinite residual Helmholtz energy"))
    return result
end

function _pressure_core(T, rho, x, m, sigma, epsilon, kij)
    if rho == 0.0
        return (P=0.0, Z=1.0, a=0.0, ok=true)
    end

    d = _diameters(T, sigma, epsilon)
    _, _, _, q3 = _moments(x, m, d)
    eta = (pi / 6.0) * (rho * N_AV / ANGSTROM3_PER_M3) * q3
    if !(isfinite(eta) && 0.0 < eta < ETA_MAX)
        return (P=NaN, Z=NaN, a=NaN, ok=false)
    end

    a0 = _ares(T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-4
    am2 = _ares(T, rho * exp(-2.0h), x, m, sigma, epsilon, kij)
    am1 = _ares(T, rho * exp(-h), x, m, sigma, epsilon, kij)
    ap1 = _ares(T, rho * exp(h), x, m, sigma, epsilon, kij)
    ap2 = _ares(T, rho * exp(2.0h), x, m, sigma, epsilon, kij)
    daldnrho = (am2 - 8.0 * am1 + 8.0 * ap1 - ap2) / (12.0 * h)
    Z = 1.0 + daldnrho
    P = rho * R * T * Z
    ok = isfinite(P) && isfinite(Z) && Z > 0.0
    return (P=P, Z=Z, a=a0, ok=ok)
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-3, 1.0e-4 * T)
    h = min(h, 0.2 * T)
    fm2 = _ares(T - 2.0h, rho, x, m, sigma, epsilon, kij)
    fm1 = _ares(T - h, rho, x, m, sigma, epsilon, kij)
    fp1 = _ares(T + h, rho, x, m, sigma, epsilon, kij)
    fp2 = _ares(T + 2.0h, rho, x, m, sigma, epsilon, kij)
    return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
end

function _fres_for_moles(T, rho0, nvec, m, sigma, epsilon, kij)
    nt = sum(nvec)
    nt > 0.0 || throw(DomainError(nt, "total amount must be positive"))
    all(v -> v >= 0.0, nvec) ||
        throw(DomainError(minimum(nvec), "component amount cannot be negative"))
    xx = nvec ./ nt
    rho = rho0 * nt
    return nt * _ares(T, rho, xx, m, sigma, epsilon, kij)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    ncomp = length(x)
    result = Vector{Float64}(undef, ncomp)
    base = copy(x)

    for k in 1:ncomp
        nk = base[k]
        if nk > 1.0e-4
            h = min(1.0e-5, nk / 4.0)
            nm2 = copy(base); nm2[k] -= 2.0h
            nm1 = copy(base); nm1[k] -= h
            np1 = copy(base); np1[k] += h
            np2 = copy(base); np2[k] += 2.0h
            fm2 = _fres_for_moles(T, rho, nm2, m, sigma, epsilon, kij)
            fm1 = _fres_for_moles(T, rho, nm1, m, sigma, epsilon, kij)
            fp1 = _fres_for_moles(T, rho, np1, m, sigma, epsilon, kij)
            fp2 = _fres_for_moles(T, rho, np2, m, sigma, epsilon, kij)
            mu = (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
        else
            h = 1.0e-6
            n0 = copy(base)
            n1 = copy(base); n1[k] += h
            n2 = copy(base); n2[k] += 2.0h
            f0 = _fres_for_moles(T, rho, n0, m, sigma, epsilon, kij)
            f1 = _fres_for_moles(T, rho, n1, m, sigma, epsilon, kij)
            f2 = _fres_for_moles(T, rho, n2, m, sigma, epsilon, kij)
            mu = (-3.0 * f0 + 4.0 * f1 - f2) / (2.0 * h)
        end
        result[k] = mu - log(Z)
    end
    return result
end

function _eta_factor(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    _, _, _, q3 = _moments(x, m, d)
    return (pi / 6.0) * (N_AV / ANGSTROM3_PER_M3) * q3
end

function _find_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    factor = _eta_factor(T, x, m, sigma, epsilon)
    etas = Float64[]
    for q in range(log(1.0e-10), log(0.7400), length=180)
        push!(etas, exp(q))
    end
    for eta in range(5.0e-4, 0.7400, length=180)
        push!(etas, eta)
    end
    sort!(etas)
    unique!(etas)

    roots = Float64[]
    have_previous = false
    previous_eta = 0.0
    previous_f = 0.0

    for eta in etas
        rho = eta / factor
        state = _pressure_core(T, rho, x, m, sigma, epsilon, kij)
        if !state.ok || !isfinite(state.P)
            have_previous = false
            continue
        end
        f = state.P - Ptarget

        if abs(f) <= max(1.0e-7 * Ptarget, 1.0e-5)
            push!(roots, rho)
        elseif have_previous && signbit(f) != signbit(previous_f)
            lo = previous_eta
            hi = eta
            flo = previous_f
            for iteration in 1:80
                mid = 0.5 * (lo + hi)
                rm = mid / factor
                sm = _pressure_core(T, rm, x, m, sigma, epsilon, kij)
                if !sm.ok
                    hi = mid
                    continue
                end
                fm = sm.P - Ptarget
                if abs(fm) <= max(1.0e-10 * Ptarget, 1.0e-6)
                    lo = mid
                    hi = mid
                    break
                elseif signbit(fm) == signbit(flo)
                    lo = mid
                    flo = fm
                else
                    hi = mid
                end
            end
            push!(roots, (0.5 * (lo + hi)) / factor)
        end

        previous_eta = eta
        previous_f = f
        have_previous = true
    end

    sort!(roots)
    distinct = Float64[]
    for r in roots
        if isempty(distinct) || abs(r - distinct[end]) >
                                1.0e-6 * max(r, distinct[end], 1.0)
            push!(distinct, r)
        end
    end
    return distinct
end

function _failed_basic(n)
    return (
        rho=NaN, Z=NaN, a=NaN, lnphi=fill(NaN, n),
        converged=false, root_count=0
    )
end

function _phase_basic(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _find_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return _failed_basic(length(x))

    phase_name = lowercase(String(phase))
    rho = if phase_name == "vapor"
        first(roots)
    elseif phase_name == "liquid"
        last(roots)
    elseif phase_name == "stable"
        best = first(roots)
        bestg = Inf
        for r in roots
            s = _pressure_core(T, r, x, m, sigma, epsilon, kij)
            if s.ok
                gres = s.a + (s.Z - 1.0) - log(s.Z)
                if gres < bestg
                    bestg = gres
                    best = r
                end
            end
        end
        best
    else
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    end

    s = _pressure_core(T, rho, x, m, sigma, epsilon, kij)
    if !s.ok
        return _failed_basic(length(x))
    end
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, s.Z)
    residual = abs(s.P - P) / P
    ok = all(isfinite, lnphi) && residual < 1.0e-7

    return (
        rho=rho, Z=s.Z, a=s.a, lnphi=lnphi,
        converged=ok, root_count=length(roots)
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. External units are
K, mol/m^3, Pa, and J/mol; `sigma_A` is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    p = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))

    if rho == 0.0
        return (P_Pa=0.0, Z=1.0, Ares_J_mol=0.0, converged=true)
    end

    s = _pressure_core(p.T, rho, p.x, p.m, p.sigma, p.epsilon, p.kij)
    return (
        P_Pa=s.P,
        Z=s.Z,
        Ares_J_mol=s.ok ? R * p.T * s.a : NaN,
        converged=s.ok
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous pure-fluid or mixture state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`. Returned energies are residual molar properties.
`Sres_J_mol_K` uses the fixed-volume residual-entropy convention,
`Sres/R = -T*(∂a_res/∂T)_rho,x - a_res`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    p = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    masses = Float64.(collect(molar_mass_g_mol))
    length(masses) == length(p.x) ||
        throw(DimensionMismatch("molar_mass_g_mol must have one entry per component"))
    all(v -> isfinite(v) && v > 0.0, masses) ||
        throw(ArgumentError("all molar masses must be finite and positive"))

    s = _phase_basic(p.T, P, p.x, p.m, p.sigma, p.epsilon, p.kij, phase)
    if !s.converged
        return (
            rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            lnphi=s.lnphi, phi=fill(NaN, length(p.x)), converged=false
        )
    end

    dadt = _temperature_derivative(
        p.T, s.rho, p.x, p.m, p.sigma, p.epsilon, p.kij
    )
    Ares = R * p.T * s.a
    Hres = R * p.T * (-p.T * dadt + s.Z - 1.0)
    Sres = R * (-p.T * dadt - s.a)
    phi = exp.(s.lnphi)
    mean_mass_kg_mol = sum(p.x .* masses) / 1000.0

    ok = s.converged && isfinite(Ares) && isfinite(Hres) &&
         isfinite(Sres) && all(isfinite, phi)

    return (
        rho_mol_m3=s.rho,
        rho_mass_kg_m3=s.rho * mean_mass_kg_mol,
        Z=s.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=s.lnphi,
        phi=phi,
        converged=ok
    )
end

function _invalid_bubble(n)
    return (
        F=NaN, y=fill(NaN, n), rhoL=NaN, rhoV=NaN, valid=false
    )
end

function _bubble_at(T, P, x, m, sigma, epsilon, kij, yguess)
    n = length(x)
    liquid = _phase_basic(T, P, x, m, sigma, epsilon, kij, "liquid")
    liquid.converged || return _invalid_bubble(n)

    y = max.(Float64.(yguess), 1.0e-14)
    y ./= sum(y)

    for iteration in 1:80
        vapor = _phase_basic(T, P, y, m, sigma, epsilon, kij, "vapor")
        vapor.converged || return _invalid_bubble(n)

        lnK = clamp.(liquid.lnphi .- vapor.lnphi, -100.0, 100.0)
        raw = x .* exp.(lnK)
        S = sum(raw)
        isfinite(S) && S > 0.0 || return _invalid_bubble(n)
        ynew = raw ./ S
        err = maximum(abs.(ynew .- y))

        if err < 2.0e-9
            vapor2 = _phase_basic(T, P, ynew, m, sigma, epsilon, kij, "vapor")
            vapor2.converged || return _invalid_bubble(n)
            lnK2 = clamp.(liquid.lnphi .- vapor2.lnphi, -100.0, 100.0)
            raw2 = x .* exp.(lnK2)
            S2 = sum(raw2)
            isfinite(S2) && S2 > 0.0 || return _invalid_bubble(n)
            y2 = raw2 ./ S2
            separated = liquid.rho > 1.01 * vapor2.rho
            return (
                F=S2 - 1.0, y=y2, rhoL=liquid.rho, rhoV=vapor2.rho,
                valid=separated && isfinite(S2)
            )
        end

        y .= 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)
    end
    return _invalid_bubble(n)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point from equality of component
fugacities in the liquid and vapor roots.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    p = _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(p.x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    masses = Float64.(collect(molar_mass_g_mol))
    length(masses) == 2 ||
        throw(DimensionMismatch("molar_mass_g_mol must contain two entries"))
    all(v -> isfinite(v) && v > 0.0, masses) ||
        throw(ArgumentError("all molar masses must be finite and positive"))

    bracket = nothing
    previous = nothing
    best = nothing
    yseed = copy(p.x)

    for lp in range(log(1.0e2), log(1.0e9), length=55)
        P = exp(lp)
        trial = try
            _bubble_at(p.T, P, p.x, p.m, p.sigma, p.epsilon, p.kij, yseed)
        catch
            _invalid_bubble(2)
        end

        if trial.valid
            yseed = trial.y
            current = (P=P, F=trial.F, result=trial)
            if best === nothing || abs(trial.F) < abs(best.F)
                best = current
            end
            if abs(trial.F) < 1.0e-8
                return (
                    P_Pa=P,
                    y_vapor=trial.y,
                    rho_liquid_mol_m3=trial.rhoL,
                    rho_vapor_mol_m3=trial.rhoV,
                    converged=true
                )
            end
            if previous !== nothing &&
               signbit(previous.F) != signbit(current.F)
                bracket = (lo=previous, hi=current)
                break
            end
            previous = current
        end
    end

    if bracket === nothing
        if best !== nothing && abs(best.F) < 1.0e-5
            return (
                P_Pa=best.P,
                y_vapor=best.result.y,
                rho_liquid_mol_m3=best.result.rhoL,
                rho_vapor_mol_m3=best.result.rhoV,
                converged=true
            )
        end
        return (
            P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    lo = bracket.lo
    hi = bracket.hi
    final = nothing

    for iteration in 1:70
        Pmid = sqrt(lo.P * hi.P)
        yguess = 0.5 .* (lo.result.y .+ hi.result.y)
        midresult = try
            _bubble_at(
                p.T, Pmid, p.x, p.m, p.sigma, p.epsilon, p.kij, yguess
            )
        catch
            _invalid_bubble(2)
        end

        if !midresult.valid
            Pmid = exp(0.55 * log(lo.P) + 0.45 * log(hi.P))
            midresult = try
                _bubble_at(
                    p.T, Pmid, p.x, p.m, p.sigma, p.epsilon, p.kij, yguess
                )
            catch
                _invalid_bubble(2)
            end
            midresult.valid || break
        end

        mid = (P=Pmid, F=midresult.F, result=midresult)
        final = mid
        if abs(mid.F) < 1.0e-9 ||
           abs(log(hi.P / lo.P)) < 1.0e-9
            break
        elseif signbit(mid.F) == signbit(lo.F)
            lo = mid
        else
            hi = mid
        end
    end

    if final === nothing || !final.result.valid
        return (
            P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    return (
        P_Pa=final.P,
        y_vapor=final.result.y ./ sum(final.result.y),
        rho_liquid_mol_m3=final.result.rhoL,
        rho_vapor_mol_m3=final.result.rhoV,
        converged=abs(final.F) < 1.0e-6
    )
end

end