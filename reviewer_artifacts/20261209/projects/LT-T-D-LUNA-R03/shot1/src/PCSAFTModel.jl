module PCSAFTModel

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const PI = π
const ETA_MAX = 0.7405

struct ComponentSet
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    molar_mass::Vector{Float64}
    kij::Matrix{Float64}
end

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

function _vector(value, label)
    result = try
        Float64.(collect(value))
    catch
        throw(ArgumentError("$label must be a finite numeric vector"))
    end
    isempty(result) && throw(ArgumentError("$label must not be empty"))
    all(isfinite, result) || throw(ArgumentError("$label must contain only finite values"))
    result
end

function _component_set(m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma_A, "sigma_A")
    ee = _vector(epsilon_K, "epsilon_K")
    mw = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    n = length(mm)

    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(ss) == n && length(ee) == n && length(mw) == n ||
        throw(ArgumentError("component parameter vectors must have equal lengths"))
    all(mm .> 0.0) || throw(ArgumentError("segment numbers must be positive"))
    all(ss .> 0.0) || throw(ArgumentError("segment diameters must be positive"))
    all(ee .> 0.0) || throw(ArgumentError("epsilon_K values must be positive"))
    all(mw .> 0.0) || throw(ArgumentError("molar masses must be positive"))

    K = try
        Float64.(Matrix(kij))
    catch
        throw(ArgumentError("kij must be a numeric matrix"))
    end
    size(K) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must contain only finite values"))

    for i in 1:n
        abs(K[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            scale = max(1.0, abs(K[i, j]), abs(K[j, i]))
            abs(K[i, j] - K[j, i]) <= 1.0e-10 * scale ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    ComponentSet(mm, ss, ee, mw, K)
end

function _composition(x, n)
    xx = _vector(x, "x")
    length(xx) == n || throw(ArgumentError("x and component vectors must have equal lengths"))
    all(xx .>= 0.0) || throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xx)
    total > 0.0 || throw(ArgumentError("mole fractions must have a positive sum"))
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./ total
end

function _temperature(T)
    t = Float64(T)
    isfinite(t) && t > 0.0 || throw(ArgumentError("temperature must be finite and positive"))
    t
end

function _pressure(P)
    p = Float64(P)
    isfinite(p) && p > 0.0 || throw(ArgumentError("pressure must be finite and positive"))
    p
end

function _density(rho)
    r = Float64(rho)
    isfinite(r) && r > 0.0 || throw(ArgumentError("molar density must be finite and positive"))
    r
end

function _phase(phase)
    p = lowercase(string(phase))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    p
end

function _segment_data(T, x, c::ComponentSet)
    d = c.sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* c.epsilon ./ T))
    moments = [sum(x .* c.m .* d .^ n) for n in 0:3]
    return d, moments, sum(x .* c.m)
end

function _chain_coefficients(mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    ai = [A0[i] + f1 * A1[i] + f2 * A2[i] for i in 1:7]
    bi = [B0[i] + f1 * B1[i] + f2 * B2[i] for i in 1:7]
    ai, bi
end

function _thermo(T, rho_number_A3, x, c::ComponentSet)
    rho_number_A3 > 0.0 || throw(ArgumentError("internal number density must be positive"))

    d, moments, mbar = _segment_data(T, x, c)
    xi = (PI / 6.0) .* rho_number_A3 .* moments
    xi0, xi1, xi2, eta = xi
    eta > 0.0 && eta < ETA_MAX ||
        throw(ArgumentError("packing fraction is outside the physical range"))

    om = 1.0 - eta
    zhs = eta / om +
          3.0 * xi1 * xi2 / (xi0 * om^2) +
          (3.0 * xi2^3 - eta * xi2^3) / (xi0 * om^3)

    ahs = (3.0 * xi1 * xi2 / om +
           xi2^3 / (eta * om^2) +
           (xi2^3 / eta^2 - xi0) * log(om)) / xi0

    n = length(x)
    gii = zeros(n)
    rho_dgii = zeros(n)

    for i in 1:n
        di = d[i] / 2.0
        gii[i] = 1.0 / om +
                 3.0 * di * xi2 / om^2 +
                 2.0 * di^2 * xi2^2 / om^3
        rho_dgii[i] = eta / om^2 +
                      di * (3.0 * xi2 / om^2 + 6.0 * xi2 * eta / om^3) +
                      di^2 * (4.0 * xi2^2 / om^3 + 6.0 * xi2^2 * eta / om^4)
    end

    zhc = mbar * zhs - sum(x .* (c.m .- 1.0) .* rho_dgii ./ gii)
    ahc = mbar * ahs - sum(x .* (c.m .- 1.0) .* log.(gii))

    c1den = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
            (1.0 - mbar) * (20.0 * eta - 27.0 * eta^2 +
            12.0 * eta^3 - 2.0 * eta^4) / (om^2 * (2.0 - eta)^2)
    abs(c1den) > eps(Float64) || throw(ArgumentError("dispersion denominator is singular"))
    c1 = 1.0 / c1den

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) * (2.0 * eta^3 + 12.0 * eta^2 -
        48.0 * eta + 40.0) / (om^3 * (2.0 - eta)^3)
    )

    sigma_ij = zeros(n, n)
    epsilon_ij = zeros(n, n)
    q1 = 0.0
    q2 = 0.0

    for i in 1:n, j in 1:n
        sigma_ij[i, j] = 0.5 * (c.sigma[i] + c.sigma[j])
        epsilon_ij[i, j] = sqrt(c.epsilon[i] * c.epsilon[j]) *
                           (1.0 - c.kij[i, j])
        epsilon_ij[i, j] > 0.0 ||
            throw(ArgumentError("kij produces a nonpositive segment energy"))

        weight = x[i] * x[j] * c.m[i] * c.m[j] * sigma_ij[i, j]^3
        e = epsilon_ij[i, j] / T
        q1 += weight * e
        q2 += weight * e^2
    end

    ai, bi = _chain_coefficients(mbar)
    I1 = sum(ai[i + 1] * eta^i for i in 0:6)
    I2 = sum(bi[i + 1] * eta^i for i in 0:6)
    d_eta_I1 = sum(ai[i + 1] * (i + 1.0) * eta^i for i in 0:6)
    d_eta_I2 = sum(bi[i + 1] * (i + 1.0) * eta^i for i in 0:6)

    adisp = -2.0 * PI * rho_number_A3 * I1 * q1 -
            PI * rho_number_A3 * mbar * c1 * I2 * q2
    zdisp = -2.0 * PI * rho_number_A3 * d_eta_I1 * q1 -
            PI * rho_number_A3 * mbar * (c1 * d_eta_I2 + c2 * eta * I2) * q2

    a = ahc + adisp
    z = 1.0 + zhc + zdisp
    isfinite(a) && isfinite(z) && z > 0.0 ||
        throw(ArgumentError("PC-SAFT evaluation produced an invalid result"))

    (a=a, z=z, eta=eta, d=d, moments=moments, mbar=mbar, gii=gii)
end

function _number_density(rho_mol_m3)
    rho_mol_m3 * AVOGADRO / ANGSTROM3_PER_M3
end

function _molar_density(rho_number_A3)
    rho_number_A3 * ANGSTROM3_PER_M3 / AVOGADRO
end

function _thermo_from_density(T, rho_mol_m3, x, c)
    _thermo(T, _number_density(rho_mol_m3), x, c)
end

function _pressure_at_eta(T, eta, x, c)
    _, moments, _ = _segment_data(T, x, c)
    rho_number = 6.0 * eta / (PI * moments[4])
    rho = _molar_density(rho_number)
    th = _thermo(T, rho_number, x, c)
    R_GAS * T * rho * th.z, rho, th
end

function _eta_grid()
    values = Float64[]
    for i in 0:90
        push!(values, 1.0e-10 * (1.0e8)^(i / 90.0))
    end
    for i in 1:220
        push!(values, 0.01 + (0.7395 - 0.01) * i / 220.0)
    end
    values
end

function _density_roots(T, P, x, c)
    grid = _eta_grid()
    roots = Float64[]
    previous_eta = grid[1]
    previous_value = try
        _pressure_at_eta(T, previous_eta, x, c)[1] - P
    catch
        NaN
    end

    for eta in grid[2:end]
        current_value = try
            _pressure_at_eta(T, eta, x, c)[1] - P
        catch
            NaN
        end

        if isfinite(previous_value) && isfinite(current_value)
            if previous_value == 0.0
                push!(roots, previous_eta)
            elseif previous_value * current_value < 0.0
                lo, hi, flo = previous_eta, eta, previous_value
                for _ in 1:120
                    mid = 0.5 * (lo + hi)
                    fmid = try
                        _pressure_at_eta(T, mid, x, c)[1] - P
                    catch
                        NaN
                    end
                    isfinite(fmid) || break
                    if abs(fmid) <= max(1.0e-8, abs(P) * 1.0e-12)
                        lo, hi = mid, mid
                        break
                    elseif flo * fmid <= 0.0
                        hi = mid
                    else
                        lo, flo = mid, fmid
                    end
                end
                push!(roots, 0.5 * (lo + hi))
            end
        end

        previous_eta = eta
        previous_value = current_value
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        isempty(unique_roots) || abs(r - unique_roots[end]) <= 1.0e-8 || push!(unique_roots, r)
        isempty(unique_roots) && push!(unique_roots, r)
    end
    unique_roots
end

function _solve_density(T, P, x, c, phase)
    roots = _density_roots(T, P, x, c)
    isempty(roots) && return nothing

    selected = if phase == "vapor"
        roots[1]
    elseif phase == "liquid"
        roots[end]
    else
        best = roots[1]
        best_g = Inf
        for r in roots
            try
                _, _, th = _pressure_at_eta(T, r, x, c)
                g = th.a + th.z - 1.0 - log(th.z)
                if g < best_g
                    best_g = g
                    best = r
                end
            catch
            end
        end
        best
    end

    try
        pressure, rho, th = _pressure_at_eta(T, selected, x, c)
        abs(pressure - P) / max(P, 1.0) <= 1.0e-7 ||
            return nothing
        (eta=selected, rho_mol_m3=rho, thermo=th, pressure=pressure)
    catch
        nothing
    end
end

function _a_at(T, rho_number_A3, x, c)
    _thermo(T, rho_number_A3, x, c).a
end

function _composition_derivatives(T, rho_number_A3, x, c)
    n = length(x)
    n == 1 && return zeros(1)
    result = zeros(n)

    for k in 1:n
        h = 1.0e-5
        if x[k] >= 2.0h
            xm2, xm1, xp1, xp2 = copy(x), copy(x), copy(x), copy(x)
            xm2[k] -= 2.0h
            xm1[k] -= h
            xp1[k] += h
            xp2[k] += 2.0h
            result[k] = (_a_at(T, rho_number_A3, xm2, c) -
                         8.0 * _a_at(T, rho_number_A3, xm1, c) +
                         8.0 * _a_at(T, rho_number_A3, xp1, c) -
                         _a_at(T, rho_number_A3, xp2, c)) / (12.0h)
        else
            h = 1.0e-7
            f0 = _a_at(T, rho_number_A3, x, c)
            x1, x2, x3, x4 = copy(x), copy(x), copy(x), copy(x)
            x1[k] += h
            x2[k] += 2.0h
            x3[k] += 3.0h
            x4[k] += 4.0h
            result[k] = (-25.0f0 +
                         48.0 * _a_at(T, rho_number_A3, x1, c) -
                         36.0 * _a_at(T, rho_number_A3, x2, c) +
                         16.0 * _a_at(T, rho_number_A3, x3, c) -
                         3.0 * _a_at(T, rho_number_A3, x4, c)) / (12.0h)
        end
    end
    result
end

function _lnphi(T, rho_mol_m3, x, c, th)
    rho_number = _number_density(rho_mol_m3)
    derivatives = _composition_derivatives(T, rho_number, x, c)
    weighted = sum(x .* derivatives)
    mu = fill(th.a + th.z - 1.0, length(x)) .+ derivatives .- weighted
    mu .- log(th.z)
end

function _temperature_derivative(T, rho_number_A3, x, c)
    h = 1.0e-4 * T
    (_a_at(T - 2.0h, rho_number_A3, x, c) -
     8.0 * _a_at(T - h, rho_number_A3, x, c) +
     8.0 * _a_at(T + h, rho_number_A3, x, c) -
     _a_at(T + 2.0h, rho_number_A3, x, c)) / (12.0h)
end

function _state_failure(n)
    nan = fill(NaN, n)
    (rho_mol_m3=NaN, mass_density_kg_m3=NaN, Z=NaN,
     Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
     lnphi=nan, phi=nan, converged=false)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _temperature(T_K)
    P = _pressure(P_Pa)
    c = _component_set(m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    xx = _composition(x, length(c.m))
    ph = _phase(phase)

    solution = _solve_density(T, P, xx, c, ph)
    solution === nothing && return _state_failure(length(xx))

    rho = solution.rho_mol_m3
    th = solution.thermo

    try
        lnphi = _lnphi(T, rho, xx, c, th)
        da_dT = _temperature_derivative(T, _number_density(rho), xx, c)
        ares = R_GAS * T * th.a
        hres = R_GAS * T * (-T * da_dT + th.z - 1.0)

        # Residual entropy at fixed molar volume, matching the supplied
        # Gross-Sadowski caloric convention used by the reference rows.
        sres = R_GAS * (-T * da_dT - th.a)

        mass_density = rho * sum(xx .* c.molar_mass) / 1000.0
        phi = exp.(clamp.(lnphi, -700.0, 700.0))

        return (rho_mol_m3=rho, mass_density_kg_m3=mass_density,
                Z=th.z, Ares_J_mol=ares, Hres_J_mol=hres,
                Sres_J_mol_K=sres, lnphi=lnphi, phi=phi,
                eta=th.eta, converged=true)
    catch
        _state_failure(length(xx))
    end
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    n = length(collect(m))
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij,
                      fill(1.0, n))
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K,
                           kij, molar_mass_g_mol)
    T = _temperature(T_K)
    rho = _density(rho_mol_m3)
    c = _component_set(m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    xx = _composition(x, length(c.m))
    th = _thermo_from_density(T, rho, xx, c)

    (P_Pa=R_GAS * T * rho * th.z, Z=th.z,
     Ares_J_mol=R_GAS * T * th.a, rho_mol_m3=rho,
     eta=th.eta, converged=true)
end

function _phase_lnphi(T, P, x, c, phase)
    solution = _solve_density(T, P, x, c, phase)
    solution === nothing && return nothing
    try
        (lnphi=_lnphi(T, solution.rho_mol_m3, x, c, solution.thermo),
         rho_mol_m3=solution.rho_mol_m3)
    catch
        nothing
    end
end

_logistic(v) = v >= 0.0 ? 1.0 / (1.0 + exp(-v)) :
                          exp(v) / (1.0 + exp(v))

function _bubble_residual(T, P, x, y1, c)
    0.0 < y1 < 1.0 || return nothing
    y = [y1, 1.0 - y1]
    liquid = _phase_lnphi(T, P, x, c, "liquid")
    vapor = _phase_lnphi(T, P, y, c, "vapor")
    liquid === nothing || vapor === nothing || return nothing

    residual = [log(x[i]) + liquid.lnphi[i] -
                log(y[i]) - vapor.lnphi[i] for i in 1:2]
    (residual=residual, rho_liquid_mol_m3=liquid.rho_mol_m3,
     rho_vapor_mol_m3=vapor.rho_mol_m3)
end

function _bubble_attempt(T, x, c, initial_pressure)
    logp = clamp(log(initial_pressure), log(1.0e-3), log(1.0e12))
    logit = clamp(log(x[1] / x[2]), -30.0, 30.0)

    for _ in 1:90
        P = exp(logp)
        y1 = _logistic(logit)
        current = _bubble_residual(T, P, x, y1, c)
        current === nothing && return nothing

        r = current.residual
        old_norm = max(abs(r[1]), abs(r[2]))
        old_norm < 1.0e-8 && return (
            P_Pa=P, y_vapor=[y1, 1.0 - y1],
            rho_liquid_mol_m3=current.rho_liquid_mol3,
            rho_vapor_mol_m3=current.rho_vapor_mol_m3,
            converged=true
        )

        h = 1.0e-4
        rp = _bubble_residual(T, exp(logp + h), x, y1, c)
        rm = _bubble_residual(T, exp(logp - h), x, y1, c)
        vp = _bubble_residual(T, P, x, _logistic(logit + h), c)
        vm = _bubble_residual(T, P, x, _logistic(logit - h), c)
        rp === nothing || rm === nothing || vp === nothing || vm === nothing ||
            return nothing

        j11 = (rp.residual[1] - rm.residual[1]) / (2.0h)
        j21 = (rp.residual[2] - rm.residual[2]) / (2.0h)
        j12 = (vp.residual[1] - vm.residual[1]) / (2.0h)
        j22 = (vp.residual[2] - vm.residual[2]) / (2.0h)
        det = j11 * j22 - j12 * j21
        abs(det) > 1.0e-14 || return nothing

        du = (-r[1] * j22 + j12 * r[2]) / det
        dv = (-j11 * r[2] + j21 * r[1]) / det
        accepted = false

        for damping in (1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125)
            trial_logp = clamp(logp + damping * du, log(1.0e-3), log(1.0e12))
            trial_logit = clamp(logit + damping * dv, -30.0, 30.0)
            trial = _bubble_residual(T, exp(trial_logp), x,
                                     _logistic(trial_logit), c)
            if trial !== nothing &&
               max(abs(trial.residual[1]), abs(trial.residual[2])) < old_norm
                logp = trial_logp
                logit = trial_logit
                accepted = true
                break
            end
        end
        accepted || return nothing
    end
    nothing
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _temperature(T_K)
    c = _component_set(m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    length(c.m) == 2 || throw(ArgumentError("bubble_point requires two components"))
    x = _composition(x_liquid, 2)
    all(x .> 0.0) ||
        throw(ArgumentError("bubble_point requires an interior composition"))

    for guess in (1.0e2, 1.0e3, 1.0e4, 1.0e5, 1.0e6,
                  1.0e7, 1.0e8, 1.0e9)
        result = _bubble_attempt(T, x, c, guess)
        result !== nothing && return result
    end

    (P_Pa=NaN, y_vapor=[NaN, NaN],
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false)
end

end