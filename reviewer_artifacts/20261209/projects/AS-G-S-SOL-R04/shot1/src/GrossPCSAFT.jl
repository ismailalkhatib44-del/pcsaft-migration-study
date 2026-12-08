module GrossPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.7404

const AP = [
     0.91056314451539   -0.30840169182720   -0.09061483509767
     0.63612814494991    0.18605311591713    0.45278428063920
     2.68613478913903   -2.50300472586548    0.59627007280101
   -26.5473624914884    21.4197936296668    -1.72418291311787
    97.7592087835073   -65.2558853303492    -4.13021125311661
  -159.591540865600     83.3186804808856    13.7766318697211
    91.2977740839123   -33.7469229297323    -8.67284703679646
]

const BP = [
     0.72409469413165   -0.57554980753450    0.09768831158356
     2.23827918609380    0.69950955214436   -0.25575749816100
    -4.00258494846342    3.89256733895307   -9.15585615297321
   -21.0035768148465   -17.2154716477721    20.6420759743972
    26.8556413626615   192.672264465250    -38.8044300520629
   206.551338406619   -161.826461648805     93.6267740769146
  -355.602356122080   -165.207693455561    -29.6669055851473
]

function _prepare(x, m, sigma_A, epsilon_K, kij; molar_mass=nothing)
    xv = vec(Float64.(collect(x)))
    mv = vec(Float64.(collect(m)))
    sv = vec(Float64.(collect(sigma_A)))
    ev = vec(Float64.(collect(epsilon_K)))
    n = length(xv)

    n in (1, 2) || throw(ArgumentError("PC-SAFT supports one or two components"))
    length(mv) == n || throw(DimensionMismatch("m must match x"))
    length(sv) == n || throw(DimensionMismatch("sigma_A must match x"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K must match x"))
    all(isfinite, xv) || throw(ArgumentError("composition must be finite"))
    all(v -> v >= 0.0, xv) || throw(ArgumentError("composition cannot be negative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    xv ./= sx

    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers m must be positive"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError("all sigma_A values must be positive"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be positive"))

    km = Float64.(collect(kij))
    ndims(km) == 2 || throw(DimensionMismatch("kij must be a matrix"))
    size(km) == (n, n) || throw(DimensionMismatch("kij must be n by n"))
    all(isfinite, km) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(km[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in 1:n
            abs(km[i, j] - km[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    mm = nothing
    if molar_mass !== nothing
        mm = vec(Float64.(collect(molar_mass)))
        length(mm) == n || throw(DimensionMismatch("molar masses must match x"))
        all(v -> isfinite(v) && v > 0.0, mm) ||
            throw(ArgumentError("molar masses must be positive"))
    end

    return xv, mv, sv, ev, km, mm
end

function _packing_coefficient(T, x, m, sigma, epsilon)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    return (pi / 6.0) * N_A * 1e-30 * sum(x .* m .* d.^3)
end

function _ares(T, rho, x, m, sigma, epsilon, kij)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    rho > 0.0 || throw(ArgumentError("molar density must be positive"))

    n = length(x)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    rhoN = rho * N_A * 1e-30

    zeta0 = (pi / 6.0) * rhoN * sum(x .* m)
    zeta1 = (pi / 6.0) * rhoN * sum(x .* m .* d)
    zeta2 = (pi / 6.0) * rhoN * sum(x .* m .* d.^2)
    eta = (pi / 6.0) * rhoN * sum(x .* m .* d.^3)

    0.0 < eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the physical range"))

    om = 1.0 - eta
    mbar = sum(x .* m)

    ahs = (
        3.0 * zeta1 * zeta2 / om +
        zeta2^3 / (eta * om^2) +
        (zeta2^3 / eta^2 - zeta0) * log(om)
    ) / zeta0

    ahc = mbar * ahs
    for i in 1:n
        dij = d[i] / 2.0
        gii = 1.0 / om +
              3.0 * dij * zeta2 / om^2 +
              2.0 * (dij * zeta2)^2 / om^3
        ahc -= x[i] * (m[i] - 1.0) * log(gii)
    end

    q1 = 1.0 - 1.0 / mbar
    q2 = q1 * (1.0 - 2.0 / mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    for k in 1:7
        a[k] = AP[k, 1] + q1 * AP[k, 2] + q2 * AP[k, 3]
        b[k] = BP[k, 1] + q1 * BP[k, 2] + q2 * BP[k, 3]
    end

    I1 = 0.0
    I2 = 0.0
    epow = 1.0
    for k in 1:7
        I1 += a[k] * epow
        I2 += b[k] * epow
        epow *= eta
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = (sigma[i] + sigma[j]) / 2.0
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        order1 += weight * epsilonij / T
        order2 += weight * (epsilonij / T)^2
    end

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
           (1.0 - mbar) *
           (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
           ((om * (2.0 - eta))^2)
    C1 = 1.0 / cden

    adisp = -2.0 * pi * rhoN * I1 * order1 -
            pi * rhoN * mbar * C1 * I2 * order2

    return ahc + adisp
end

function _zfactor(T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-5
    ap = _ares(T, rho * exp(h), x, m, sigma, epsilon, kij)
    am = _ares(T, rho * exp(-h), x, m, sigma, epsilon, kij)
    return 1.0 + (ap - am) / (2.0 * h)
end

function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    Z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
    return Z * rho * R * T, Z
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-3, 2.0e-5 * T)
    ap = _ares(T + h, rho, x, m, sigma, epsilon, kij)
    am = _ares(T - h, rho, x, m, sigma, epsilon, kij)
    return (ap - am) / (2.0 * h)
end

function _lnphi(T, rho, Z, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    result = Vector{Float64}(undef, ncomp)
    V = 1.0 / rho
    h = 1.0e-6

    function total_residual(nvec)
        nt = sum(nvec)
        xx = nvec ./ nt
        rr = nt / V
        return nt * _ares(T, rr, xx, m, sigma, epsilon, kij)
    end

    base = copy(x)
    f0 = total_residual(base)
    for k in 1:ncomp
        if base[k] > 2.0h
            np = copy(base)
            nm = copy(base)
            np[k] += h
            nm[k] -= h
            mu = (total_residual(np) - total_residual(nm)) / (2.0h)
        else
            np = copy(base)
            np[k] += h
            mu = (total_residual(np) - f0) / h
        end
        result[k] = mu - log(Z)
    end
    return result
end

function _thermo_at_density(T, rho, x, m, sigma, epsilon, kij;
                            imposed_pressure=nothing, with_phi=true)
    a = _ares(T, rho, x, m, sigma, epsilon, kij)
    Pcalc, Zcalc = _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    if imposed_pressure === nothing
        P = Pcalc
        Z = Zcalc
    else
        P = imposed_pressure
        Z = P / (rho * R * T)
    end

    dadt = _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    Ares = R * T * a
    Hres = R * T * (-T * dadt + Z - 1.0)

    # Residual entropy on the fixed-volume (fixed-density) convention:
    # s^res(v,T)/R = -T*(partial a^res/partial T)_rho,x - a^res.
    Sres = R * (-T * dadt - a)

    lphi = with_phi ? _lnphi(T, rho, Z, x, m, sigma, epsilon, kij) :
                       Float64[]

    return (
        rho_mol_m3=rho,
        Z=Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lphi,
        phi=with_phi ? exp.(lphi) : Float64[],
        P_Pa=P,
        converged=all(isfinite, (rho, Z, Ares, Hres, Sres)) && Z > 0.0
    )
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    q = _packing_coefficient(T, x, m, sigma, epsilon)
    q > 0.0 || return Float64[]

    loggrid = exp.(range(log(1.0e-12), log(ETA_MAX), length=420))
    lingrid = collect(range(1.0e-5, ETA_MAX, length=380))
    etas = sort!(unique!(vcat(loggrid, lingrid)))

    roots = Float64[]
    previous_eta = etas[1]
    previous_f = NaN

    for eta in etas
        rho = eta / q
        f = try
            first(_pressure_raw(T, rho, x, m, sigma, epsilon, kij)) - P
        catch
            NaN
        end

        if isfinite(f)
            if f == 0.0
                push!(roots, rho)
            elseif isfinite(previous_f) && signbit(f) != signbit(previous_f)
                lo = previous_eta
                hi = eta
                flo = previous_f
                for iteration in 1:100
                    mid = (lo + hi) / 2.0
                    fm = first(_pressure_raw(T, mid / q, x, m, sigma,
                                             epsilon, kij)) - P
                    if abs(fm) <= max(1.0e-8 * P, 1.0e-4)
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
                push!(roots, ((lo + hi) / 2.0) / q)
            end
            previous_eta = eta
            previous_f = f
        end
    end

    sort!(roots)
    distinct = Float64[]
    for root in roots
        if isempty(distinct) || abs(root - distinct[end]) >
                                1.0e-6 * max(root, distinct[end])
            push!(distinct, root)
        end
    end
    return distinct
end

function _select_root(T, P, roots, x, m, sigma, epsilon, kij, phase)
    isempty(roots) && return NaN

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    best = first(roots)
    best_g = Inf
    for rho in roots
        a = _ares(T, rho, x, m, sigma, epsilon, kij)
        Z = P / (rho * R * T)
        if Z > 0.0
            gres = a + Z - 1.0 - log(Z)
            if isfinite(gres) && gres < best_g
                best_g = gres
                best = rho
            end
        end
    end
    return best
end

function _failed_state(n)
    return (
        rho_mol_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        P_Pa=NaN,
        converged=false
    )
end

function _state_prepared(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    rho = _select_root(T, P, roots, x, m, sigma, epsilon, kij, phase)
    isfinite(rho) || return _failed_state(length(x))
    state = try
        _thermo_at_density(T, rho, x, m, sigma, epsilon, kij;
                           imposed_pressure=P, with_phi=true)
    catch
        _failed_state(length(x))
    end
    return state
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a fixed molar density. Temperature,
density, and pressure use K, mol/m^3, and Pa. Segment diameters are in
angstrom and `epsilon_K` is epsilon/k in K.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(T) && T > 0.0 || throw(ArgumentError("T_K must be positive"))
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be positive"))

    xv, mv, sv, ev, km, _ = _prepare(x, m, sigma_A, epsilon_K, kij)
    eta = rho * _packing_coefficient(T, xv, mv, sv, ev)
    if !(0.0 < eta < ETA_MAX)
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    end

    try
        a = _ares(T, rho, xv, mv, sv, ev, km)
        P, Z = _pressure_raw(T, rho, xv, mv, sv, ev, km)
        ok = all(isfinite, (P, Z, a))
        return (P_Pa=P, Z=Z, Ares_J_mol=R * T * a, converged=ok)
    catch
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    end
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve density and return PC-SAFT residual properties and fugacity
coefficients. `phase` is `"stable"`, `"vapor"`, or `"liquid"`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    isfinite(T) && T > 0.0 || throw(ArgumentError("T_K must be positive"))
    isfinite(P) && P > 0.0 || throw(ArgumentError("P_Pa must be positive"))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    xv, mv, sv, ev, km, _ =
        _prepare(x, m, sigma_A, epsilon_K, kij;
                 molar_mass=molar_mass_g_mol)
    return _state_prepared(T, P, xv, mv, sv, ev, km, ph)
end

function _bubble_at_pressure(T, P, x, m, sigma, epsilon, kij, yseed)
    liquid = _state_prepared(T, P, x, m, sigma, epsilon, kij, "liquid")
    liquid.converged || return (valid=false, F=NaN, y=copy(yseed),
                                liquid=liquid, vapor=_failed_state(2))

    y = copy(yseed)
    y ./= sum(y)
    vapor = _failed_state(2)
    converged_y = false
    S = NaN

    for iteration in 1:100
        vapor = _state_prepared(T, P, y, m, sigma, epsilon, kij, "vapor")
        vapor.converged ||
            return (valid=false, F=NaN, y=y, liquid=liquid, vapor=vapor)

        terms = similar(y)
        for i in eachindex(y)
            terms[i] = x[i] * exp(clamp(liquid.lnphi[i] -
                                       vapor.lnphi[i], -60.0, 60.0))
        end
        S = sum(terms)
        isfinite(S) && S > 0.0 ||
            return (valid=false, F=NaN, y=y, liquid=liquid, vapor=vapor)

        ynew = terms ./ S
        if maximum(abs.(ynew .- y)) < 1.0e-9
            y = ynew
            converged_y = true
            break
        end
        y .= 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)
    end

    vapor = _state_prepared(T, P, y, m, sigma, epsilon, kij, "vapor")
    vapor.converged ||
        return (valid=false, F=NaN, y=y, liquid=liquid, vapor=vapor)

    terms = x .* exp.(clamp.(liquid.lnphi .- vapor.lnphi, -60.0, 60.0))
    S = sum(terms)
    yfinal = terms ./ S

    distinct = liquid.rho_mol_m3 > 1.01 * vapor.rho_mol_m3
    valid = converged_y && distinct && isfinite(S)
    return (valid=valid, F=S - 1.0, y=yfinal,
            liquid=liquid, vapor=vapor)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by enforcing equality of
component fugacities in distinct liquid and vapor density roots.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 || throw(ArgumentError("T_K must be positive"))

    x, mv, sv, ev, km, _ =
        _prepare(x_liquid, m, sigma_A, epsilon_K, kij;
                 molar_mass=molar_mass_g_mol)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    all(v -> v > 0.0, x) ||
        throw(ArgumentError("binary bubble composition must contain both components"))

    pressures = exp.(range(log(1.0e2), log(1.0e9), length=72))
    yseed = copy(x)
    previous = nothing
    bracket = nothing

    for P in pressures
        trial = _bubble_at_pressure(T, P, x, mv, sv, ev, km, yseed)
        if trial.valid
            yseed = trial.y
            if abs(trial.F) < 1.0e-8
                return (
                    P_Pa=P,
                    y_vapor=trial.y,
                    rho_liquid_mol_m3=trial.liquid.rho_mol_m3,
                    rho_vapor_mol_m3=trial.vapor.rho_mol_m3,
                    converged=true
                )
            end
            if previous !== nothing && signbit(previous.trial.F) != signbit(trial.F)
                bracket = (previous.P, P, previous.trial, trial)
                break
            end
            previous = (P=P, trial=trial)
        end
    end

    if bracket === nothing
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    Plo, Phi, lo_trial, hi_trial = bracket
    flo = lo_trial.F
    final_trial = abs(flo) < abs(hi_trial.F) ? lo_trial : hi_trial
    Pfinal = abs(flo) < abs(hi_trial.F) ? Plo : Phi

    for iteration in 1:80
        Pmid = exp((log(Plo) + log(Phi)) / 2.0)
        ymid = (lo_trial.y .+ hi_trial.y) ./ 2.0
        trial = _bubble_at_pressure(T, Pmid, x, mv, sv, ev, km, ymid)
        if !trial.valid
            break
        end

        final_trial = trial
        Pfinal = Pmid
        if abs(trial.F) < 1.0e-9 ||
           abs(log(Phi / Plo)) < 1.0e-10
            return (
                P_Pa=Pmid,
                y_vapor=trial.y ./ sum(trial.y),
                rho_liquid_mol_m3=trial.liquid.rho_mol_m3,
                rho_vapor_mol_m3=trial.vapor.rho_mol_m3,
                converged=true
            )
        end

        if signbit(trial.F) == signbit(flo)
            Plo = Pmid
            flo = trial.F
            lo_trial = trial
        else
            Phi = Pmid
            hi_trial = trial
        end
    end

    ok = final_trial.valid && abs(final_trial.F) < 1.0e-6
    return (
        P_Pa=ok ? Pfinal : NaN,
        y_vapor=ok ? final_trial.y ./ sum(final_trial.y) : fill(NaN, 2),
        rho_liquid_mol_m3=ok ? final_trial.liquid.rho_mol_m3 : NaN,
        rho_vapor_mol_m3=ok ? final_trial.vapor.rho_mol_m3 : NaN,
        converged=ok
    )
end

end