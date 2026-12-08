module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.022e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = π / (3.0 * sqrt(2.0))

const A0 = [0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
            97.759208784, -159.59154087, 91.297774084]
const A1 = [-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
            -65.255885330, 83.318680481, -33.746922930]
const A2 = [-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
            -4.1302112531, 13.776631870, -8.6728470368]
const B0 = [0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
            26.855641363, 206.55133841, -355.60235612]
const B1 = [-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
            192.67226447, -161.82646165, -165.20769346]
const B2 = [0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
            -38.804430052, 93.626774077, -29.666905585]

_asvec(v) = v isa Number ? [Float64(v)] : Float64.(collect(v))

function _kij_matrix(kij, n)
    if kij isa Number
        n == 1 && return zeros(1, 1)
        n == 2 || throw(ArgumentError("scalar kij is only valid for binary systems"))
        k = Float64(kij)
        return [0.0 k; k 0.0]
    end

    ndims(kij) == 2 || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has the wrong dimensions"))
    Float64.(kij)
end

function _prepare(T, x, m, sigma, epsilon, mass, kij)
    T isa Real && isfinite(T) && T > 0 ||
        throw(ArgumentError("temperature must be positive"))

    xv = _asvec(x)
    n = length(xv)
    n == 1 || n == 2 ||
        throw(ArgumentError("only one- and two-component systems are supported"))

    mv = _asvec(m)
    sv = _asvec(sigma)
    ev = _asvec(epsilon)
    Mv = _asvec(mass)

    length(mv) == n || throw(ArgumentError("m has the wrong length"))
    length(sv) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ev) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(Mv) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))

    all(isfinite, xv) && all(xv .>= 0) ||
        throw(ArgumentError("composition must be finite and nonnegative"))
    sx = sum(xv)
    sx > 0 || throw(ArgumentError("composition sum must be positive"))
    xv ./= sx

    all(isfinite, mv) && all(mv .> 0) ||
        throw(ArgumentError("m must be positive"))
    all(isfinite, sv) && all(sv .> 0) ||
        throw(ArgumentError("sigma_A must be positive"))
    all(isfinite, ev) && all(ev .> 0) ||
        throw(ArgumentError("epsilon_K must be positive"))
    all(isfinite, Mv) && all(Mv .> 0) ||
        throw(ArgumentError("molar masses must be positive"))

    kv = _kij_matrix(kij, n)
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))

    for i in 1:n, j in 1:n
        abs(kv[i, j] - kv[j, i]) <= 1e-10 ||
            throw(ArgumentError("kij must be symmetric"))
        i == j && abs(kv[i, j]) > 1e-10 &&
            throw(ArgumentError("kij diagonal must be zero"))
        1.0 - kv[i, j] > 0 ||
            throw(ArgumentError("all 1-kij values must be positive"))
    end

    (T=Float64(T), x=xv, m=mv, sigma=sv, epsilon=ev, mass=Mv, kij=kv)
end

function _prepare_nomass(T, x, m, sigma, epsilon, kij)
    xv = _asvec(x)
    _prepare(T, xv, m, sigma, epsilon,
             ones(Float64, length(xv)), kij)
end

function _diameters(T, p)
    p.sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* p.epsilon ./ T))
end

function _rhoA_from_eta(eta, x, m, d)
    denom = sum(x .* m .* d.^3)
    denom > 0 || throw(ArgumentError("invalid segment-volume denominator"))
    6.0 * eta / (π * denom)
end

function _rho_from_eta(eta, x, m, d)
    _rhoA_from_eta(eta, x, m, d) * ANGSTROM3_PER_M3 / N_A
end

function _eta_from_rho(rho, x, m, d)
    rhoA = rho * N_A / ANGSTROM3_PER_M3
    π / 6.0 * rhoA * sum(x .* m .* d.^3)
end

function _moments(eta, x, m, d)
    rhoA = _rhoA_from_eta(eta, x, m, d)
    (
        rhoA * π / 6.0 * sum(x .* m),
        rhoA * π / 6.0 * sum(x .* m .* d),
        rhoA * π / 6.0 * sum(x .* m .* d.^2),
        rhoA * π / 6.0 * sum(x .* m .* d.^3)
    )
end

function _hard_sphere_a(eta, x, m, d)
    eta <= 0 && return 0.0
    eta < ETA_MAX ||
        throw(ArgumentError("packing fraction exceeds the hard-sphere limit"))

    ξ0, ξ1, ξ2, ξ3 = _moments(eta, x, m, d)
    q = 1.0 - ξ3

    (3.0 * ξ1 * ξ2 / q +
     ξ2^3 / (ξ3 * q^2) +
     (ξ2^3 / ξ3^2 - ξ0) * log(q)) / ξ0
end

function _gii(eta, x, m, d)
    eta <= 0 && return ones(Float64, length(d))

    ξ0, ξ1, ξ2, ξ3 = _moments(eta, x, m, d)
    q = 1.0 - ξ3
    g = similar(d)

    for i in eachindex(d)
        r = d[i] / 2.0
        g[i] = 1.0 / q +
               r * 3.0 * ξ2 / q^2 +
               r^2 * 2.0 * ξ2^2 / q^3
    end

    g
end

function _hard_chain_a(eta, x, m, d)
    mbar = sum(x .* m)
    mbar * _hard_sphere_a(eta, x, m, d) -
    sum(x .* (m .- 1.0) .* log.(_gii(eta, x, m, d)))
end

function _c1(eta, mbar)
    q = 1.0 - eta
    t1 = (8.0 * eta - 2.0 * eta^2) / q^4
    t2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (q * (2.0 - eta))^2
    1.0 / (1.0 + mbar * t1 + (1.0 - mbar) * t2)
end

function _series_coefficients(mbar)
    u = (mbar - 1.0) / mbar
    v = u * (mbar - 2.0) / mbar
    A0 .+ u .* A1 .+ v .* A2,
    B0 .+ u .* B1 .+ v .* B2
end

function _poly(c, eta)
    value = 0.0
    power = 1.0
    for z in c
        value += z * power
        power *= eta
    end
    value
end

function _dispersion_a(eta, T, p, d)
    eta <= 0 && return 0.0

    rhoA = _rhoA_from_eta(eta, p.x, p.m, d)
    mbar = sum(p.x .* p.m)
    ca, cb = _series_coefficients(mbar)
    I1 = _poly(ca, eta)
    I2 = _poly(cb, eta)
    C1 = _c1(eta, mbar)

    s1 = 0.0
    s2 = 0.0
    n = length(p.x)

    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1.0 - p.kij[i, j])
        w = p.x[i] * p.x[j] * p.m[i] * p.m[j] * sij^3
        s1 += w * eij / T
        s2 += w * (eij / T)^2
    end

    -2.0 * π * rhoA * I1 * s1 -
    π * rhoA * mbar * C1 * I2 * s2
end

function _ares_eta(eta, T, p)
    0 <= eta < ETA_MAX ||
        throw(ArgumentError("packing fraction is outside its valid range"))

    d = _diameters(T, p)
    _hard_chain_a(eta, p.x, p.m, d) +
    _dispersion_a(eta, T, p, d)
end

function _derivative_eta(eta, T, p)
    0 <= eta < ETA_MAX ||
        throw(ArgumentError("packing fraction is outside its valid range"))

    h = max(1e-8, min(2e-4, max(eta, 1e-8) * 1e-2))
    h = min(h, (ETA_MAX - eta) / 5.0)

    if eta >= 2.0 * h && eta + 2.0 * h < ETA_MAX
        (_ares_eta(eta - 2.0 * h, T, p) -
         8.0 * _ares_eta(eta - h, T, p) +
         8.0 * _ares_eta(eta + h, T, p) -
         _ares_eta(eta + 2.0 * h, T, p)) / (12.0 * h)
    elseif eta + 4.0 * h < ETA_MAX
        (-25.0 * _ares_eta(eta, T, p) +
         48.0 * _ares_eta(eta + h, T, p) -
         36.0 * _ares_eta(eta + 2.0 * h, T, p) +
         16.0 * _ares_eta(eta + 3.0 * h, T, p) -
         3.0 * _ares_eta(eta + 4.0 * h, T, p)) / (12.0 * h)
    else
        hb = min(h, eta / 4.0)
        hb > 0 || throw(ArgumentError("invalid derivative step"))

        (25.0 * _ares_eta(eta, T, p) -
         48.0 * _ares_eta(eta - hb, T, p) +
         36.0 * _ares_eta(eta - 2.0 * hb, T, p) -
         16.0 * _ares_eta(eta - 3.0 * hb, T, p) +
         3.0 * _ares_eta(eta - 4.0 * hb, T, p)) / (12.0 * hb)
    end
end

function _pressure_eta(eta, T, p)
    d = _diameters(T, p)
    rho = _rho_from_eta(eta, p.x, p.m, d)
    (1.0 + eta * _derivative_eta(eta, T, p)) * R * T * rho
end

function _ares_rho(T, rho, p)
    rho > 0 || throw(ArgumentError("density must be positive"))
    d = _diameters(T, p)
    eta = _eta_from_rho(rho, p.x, p.m, d)
    _ares_eta(eta, T, p)
end

function _temperature_derivative(T, rho, p)
    h = min(max(1e-3, 1e-4 * T), T / 3.0)

    (_ares_rho(T - 2.0 * h, rho, p) -
     8.0 * _ares_rho(T - h, rho, p) +
     8.0 * _ares_rho(T + h, rho, p) -
     _ares_rho(T + 2.0 * h, rho, p)) / (12.0 * h)
end

function _composition_derivatives(T, rho, p)
    result = zeros(length(p.x))

    for k in eachindex(p.x)
        h = max(1e-7, 1e-5 * max(p.x[k], 1.0))

        if p.x[k] > h
            xp = copy(p.x)
            xm = copy(p.x)
            xp[k] += h
            xm[k] -= h

            result[k] = (_ares_rho(T, rho, merge(p, (x=xp,))) -
                         _ares_rho(T, rho, merge(p, (x=xm,)))) / (2.0 * h)
        else
            xp = copy(p.x)
            xp[k] += h

            result[k] = (_ares_rho(T, rho, merge(p, (x=xp,))) -
                         _ares_rho(T, rho, p)) / h
        end
    end

    result
end

function _lnphi(T, rho, p, a, z)
    da = _composition_derivatives(T, rho, p)
    correction = sum(p.x .* da)
    a .+ z .- 1.0 .+ da .- correction .- log(z)
end

function _eta_grid()
    sort!(vcat(collect(range(0.0, stop=0.01, length=180)),
               collect(range(0.010001, stop=ETA_MAX - 1e-7, length=320))))
end

function _bisect_pressure(target, T, p, lo, hi, flo)
    a, b, fa = lo, hi, flo

    for _ in 1:90
        c = (a + b) / 2.0
        fc = _pressure_eta(c, T, p) - target

        abs(fc) <= 1e-9 * max(target, 1.0) && return c

        if signbit(fa) == signbit(fc)
            a, fa = c, fc
        else
            b = c
        end

        abs(b - a) <= 1e-11 * max(c, 1.0) &&
            return (a + b) / 2.0
    end

    (a + b) / 2.0
end

function _pressure_roots(target, T, p)
    target > 0 || throw(ArgumentError("pressure must be positive"))

    grid = _eta_grid()
    roots = Float64[]
    oldη = grid[1]
    oldf = _pressure_eta(oldη, T, p) - target

    for η in grid[2:end]
        f = _pressure_eta(η, T, p) - target

        if isfinite(oldf) && isfinite(f) &&
           signbit(oldf) != signbit(f)
            push!(roots, _bisect_pressure(target, T, p, oldη, η, oldf))
        end

        oldη, oldf = η, f
    end

    sort!(roots)

    unique_roots = Float64[]
    for r in roots
        if !isempty(unique_roots) &&
           abs(r - unique_roots[end]) <= 1e-6 * max(r, 1.0)
            continue
        end
        push!(unique_roots, r)
    end

    unique_roots
end

function _failed_state(n)
    (rho_mol_m3=NaN,
     mass_density_kg_m3=NaN,
     Z=NaN,
     Ares_J_mol=NaN,
     Hres_J_mol=NaN,
     Sres_J_mol_K=NaN,
     phi=fill(NaN, n),
     lnphi=fill(NaN, n),
     eta=NaN,
     converged=false)
end

function _state_from_eta(eta, T, p)
    d = _diameters(T, p)
    rho = _rho_from_eta(eta, p.x, p.m, d)
    a = _ares_eta(eta, T, p)
    z = 1.0 + eta * _derivative_eta(eta, T, p)

    isfinite(rho) && isfinite(a) && isfinite(z) && z > 0 ||
        return _failed_state(length(p.x))

    dadt = _temperature_derivative(T, rho, p)
    lnphi = _lnphi(T, rho, p, fill(a, length(p.x)), z)

    (rho_mol_m3=rho,
     mass_density_kg_m3=rho * sum(p.x .* p.mass) / 1000.0,
     Z=z,
     Ares_J_mol=R * T * a,
     Hres_J_mol=R * T * (-T * dadt + z - 1.0),
     Sres_J_mol_K=R * (-T * dadt - a),
     phi=exp.(lnphi),
     lnphi=lnphi,
     eta=eta,
     converged=all(isfinite, lnphi))
end

function _state_at_pressure(T, P, p, phase)
    roots = _pressure_roots(P, T, p)
    isempty(roots) && return _failed_state(length(p.x))

    candidates = [_state_from_eta(r, T, p) for r in roots]
    valid = [s for s in candidates if s.converged]
    isempty(valid) && return _failed_state(length(p.x))

    if phase == "vapor"
        valid[1]
    elseif phase == "liquid"
        valid[end]
    else
        g = [log(s.rho_mol_m3) + s.Ares_J_mol / (R * T) + s.Z - 1.0
             for s in valid]
        valid[argmin(g)]
    end
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase="stable")
    P_Pa isa Real && isfinite(P_Pa) && P_Pa > 0 ||
        throw(ArgumentError("pressure must be positive"))

    p = _prepare(T_K, x, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    _state_at_pressure(p.T, Float64(P_Pa), p, ph)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real && isfinite(rho_mol_m3) && rho_mol_m3 > 0 ||
        throw(ArgumentError("density must be positive"))

    p = _prepare_nomass(T_K, x, m, sigma_A, epsilon_K, kij)
    d = _diameters(p.T, p)
    η = _eta_from_rho(Float64(rho_mol_m3), p.x, p.m, d)

    0 <= η < ETA_MAX ||
        throw(ArgumentError("density exceeds the hard-sphere limit"))

    a = _ares_eta(η, p.T, p)
    z = 1.0 + η * _derivative_eta(η, p.T, p)

    (P_Pa=z * R * p.T * Float64(rho_mol_m3),
     Z=z,
     Ares_J_mol=R * p.T * a,
     converged=isfinite(z) && isfinite(a) && z > 0)
end

function _bubble_trial(T, P, x, p)
    liquid = _state_at_pressure(T, P, p, "liquid")
    liquid.converged || return nothing

    y = copy(x)

    for _ in 1:80
        vapor = _state_at_pressure(T, P, merge(p, (x=y,)), "vapor")
        vapor.converged || return nothing

        ycalc = x .* exp.(clamp.(liquid.lnphi .- vapor.lnphi,
                                  -50.0, 50.0))
        ynew = 0.5 .* y .+ 0.5 .* ycalc ./ sum(ycalc)

        if maximum(abs.(ynew .- y)) < 1e-9
            y = ynew
            break
        end

        y = ynew ./ sum(ynew)
    end

    vapor = _state_at_pressure(T, P, merge(p, (x=y,)), "vapor")
    vapor.converged || return nothing

    residual = sum(x .* exp.(clamp.(liquid.lnphi .- vapor.lnphi,
                                     -50.0, 50.0))) - 1.0

    (residual=residual,
     liquid=liquid,
     vapor=vapor,
     y=y ./ sum(y))
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    p = _prepare(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

    length(p.x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    all(p.x .> 0) ||
        throw(ArgumentError("bubble composition must be interior"))

    pressures = 10.0 .^ collect(range(0.0, stop=9.0, length=130))
    previous = nothing
    bracket = nothing

    for P in pressures
        trial = _bubble_trial(p.T, P, p.x, p)
        trial === nothing && continue

        if previous !== nothing &&
           signbit(previous.trial.residual) != signbit(trial.residual)
            bracket = (previous.P, P, previous.trial, trial)
            break
        end

        previous = (P=P, trial=trial)
    end

    bracket === nothing &&
        return (P_Pa=NaN,
                y_vapor=fill(NaN, 2),
                rho_liquid_mol_m3=NaN,
                rho_vapor_mol_m3=NaN,
                converged=false)

    lo, hi, tlo, thi = bracket

    for _ in 1:70
        mid = sqrt(lo * hi)
        tm = _bubble_trial(p.T, mid, p.x, p)
        tm === nothing && break

        if abs(tm.residual) < 1e-8
            lo = hi = mid
            tlo = thi = tm
            break
        elseif signbit(tlo.residual) == signbit(tm.residual)
            lo, tlo = mid, tm
        else
            hi, thi = mid, tm
        end

        (hi - lo) / mid < 1e-8 && break
    end

    result = abs(tlo.residual) < abs(thi.residual) ? tlo : thi
    pressure = abs(tlo.residual) < abs(thi.residual) ? lo : hi

    (P_Pa=pressure,
     y_vapor=result.y,
     rho_liquid_mol_m3=result.liquid.rho_mol_m3,
     rho_vapor_mol_m3=result.vapor.rho_mol_m3,
     converged=true)
end

end