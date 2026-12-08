module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_PER_A3 = N_A * 1e-30
const COMPLEX_STEP = 1e-20

# Gross and Sadowski (2001), Table 1. Each row is one polynomial
# coefficient, ordered by powers eta^0 through eta^6.
const A_COEFF = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368)
)
const B_COEFF = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585)
)

struct Model
    x::Vector{Float64}
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _vector(values, label)
    (values isa AbstractVector || values isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    result = try
        Float64.(collect(values))
    catch
        throw(ArgumentError("$label must contain real numbers"))
    end
    all(isfinite, result) ||
        throw(ArgumentError("$label must contain finite numbers"))
    return result
end

function _model(x, m, sigma, epsilon, kij)
    xv = _vector(x, "x")
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    nc = length(xv)
    nc in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(mv) == length(sv) == length(ev) == nc ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(v -> v > 0, mv) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0, sv) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0, ev) ||
        throw(ArgumentError("segment energies must be positive"))
    all(v -> v >= 0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    abs(sx - 1.0) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (nc, nc) ||
        throw(ArgumentError("kij must have size ($nc, $nc)"))
    kv = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numbers"))
    end
    all(isfinite, kv) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:nc
        abs(kv[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):nc
            abs(kv[i, j] - kv[j, i]) <=
                1e-12 * max(1.0, abs(kv[i, j]), abs(kv[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            average = (kv[i, j] + kv[j, i]) / 2
            kv[i, j] = average
            kv[j, i] = average
        end
    end
    return Model(xv, mv, sv, ev, kv)
end

function _masses(values, nc)
    result = _vector(values, "molar_mass_g_mol")
    length(result) == nc ||
        throw(ArgumentError("molar masses must match the component count"))
    all(v -> v > 0, result) ||
        throw(ArgumentError("molar masses must be positive"))
    return result .* 1e-3
end

function _phase(value)
    (value isa AbstractString || value isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    result = lowercase(String(value))
    result in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return result
end

# eta = rho_mol_m3 * packing_volume. The volume is per mole in m^3/mol.
function _packing_volume(T, model::Model, x=model.x)
    return (pi / 6) * NUMBER_PER_A3 *
        sum(x[i] * model.m[i] *
            (model.sigma[i] *
             (1 - 0.12 * exp(-3 * model.epsilon[i] / T)))^3
            for i in eachindex(x))
end

# This kernel is analytic in T, rho and unconstrained composition.
# Complex arguments are used only internally to differentiate the equations.
function _terms(T, rho_mol_m3, model::Model, x=model.x)
    nc = length(x)
    m = model.m
    d = [model.sigma[i] *
         (1 - 0.12 * exp(-3 * model.epsilon[i] / T)) for i in 1:nc]
    moments = [sum(x[i] * m[i] * d[i]^k for i in 1:nc) for k in 0:3]
    c0, c1, c2, c3 = moments
    mbar = c0
    number_density = rho_mol_m3 * NUMBER_PER_A3
    eta = (pi / 6) * number_density * c3
    zeta2 = (pi / 6) * number_density * c2
    om = 1 - eta

    # Ratios of moments avoid divisions by density at the dilute limit.
    q12 = c1 * c2 / (c0 * c3)
    q222 = c2^3 / (c0 * c3^2)
    ahs = 3 * eta * q12 / om +
          eta * q222 / om^2 +
          (q222 - 1) * log1p(-eta)
    zhs = eta / om + 3 * eta * q12 / om^2 +
          (3 - eta) * eta^2 * q222 / om^3

    ahc = mbar * ahs
    zhc = mbar * zhs
    for i in 1:nc
        halfd = d[i] / 2
        g = 1 / om + halfd * 3 * zeta2 / om^2 +
            halfd^2 * 2 * zeta2^2 / om^3
        rho_dg = eta / om^2 +
            halfd * (3 * zeta2 / om^2 + 6 * zeta2 * eta / om^3) +
            halfd^2 * (4 * zeta2^2 / om^3 +
                        6 * zeta2^2 * eta / om^4)
        chain = x[i] * (m[i] - 1)
        ahc -= chain * log(g)
        zhc -= chain * rho_dg / g
    end

    c1disp = inv(1 +
        mbar * (8 * eta - 2 * eta^2) / om^4 +
        (1 - mbar) *
        (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (om^2 * (2 - eta)^2))
    c2disp = -c1disp^2 * (
        mbar * (-4 * eta^2 + 20 * eta + 8) / om^5 +
        (1 - mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (om^3 * (2 - eta)^3))

    f1 = (mbar - 1) / mbar
    f2 = f1 * (mbar - 2) / mbar
    i1 = zero(eta + T + x[1])
    i2 = zero(i1)
    di1 = zero(i1)
    di2 = zero(i1)
    for k in 0:6
        ac = A_COEFF[k + 1]
        bc = B_COEFF[k + 1]
        ai = ac[1] + f1 * ac[2] + f2 * ac[3]
        bi = bc[1] + f1 * bc[2] + f2 * bc[3]
        power = eta^k
        i1 += ai * power
        i2 += bi * power
        # d(eta*I)/deta, including the constant polynomial term.
        di1 += (k + 1) * ai * power
        di2 += (k + 1) * bi * power
    end

    e1 = zero(i1)
    e2 = zero(i1)
    for i in 1:nc, j in 1:nc
        sij = (model.sigma[i] + model.sigma[j]) / 2
        eij = sqrt(model.epsilon[i] * model.epsilon[j]) *
               (1 - model.kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        e1 += weight * eij
        e2 += weight * eij^2
    end

    adisp = -2 * pi * number_density * i1 * e1 -
        pi * number_density * mbar * c1disp * i2 * e2
    zdisp = -2 * pi * number_density * di1 * e1 -
        pi * number_density * mbar *
        (c1disp * di2 + c2disp * eta * i2) * e2
    return (a=ahc + adisp, Z=1 + zhc + zdisp, eta=eta)
end

function _pressure(T, rho, model, x=model.x)
    return rho * R * T * _terms(T, rho, model, x).Z
end

function _pressure_eta(T, eta, model, volume)
    return _pressure(T, eta / volume, model)
end

function _dp_eta(T, eta, model, volume)
    return imag(_pressure_eta(T, eta + COMPLEX_STEP * im, model, volume)) /
           COMPLEX_STEP
end

function _dp_rho(T, rho, model, x=model.x)
    h = COMPLEX_STEP * rho
    return imag(_pressure(T, rho + h * im, model, x)) / h
end

function _chemical_potentials(T, rho, model, x=model.x)
    base = _terms(T, rho, model, x)
    derivatives = zeros(length(x))
    for i in eachindex(x)
        xc = ComplexF64.(x)
        xc[i] += COMPLEX_STEP * im
        derivatives[i] = imag(_terms(T, rho, model, xc).a) / COMPLEX_STEP
    end
    average = sum(x .* derivatives)
    mu = [base.a + base.Z - 1 + derivatives[i] - average
          for i in eachindex(x)]
    return mu, base
end

function _bisect(f, low, high)
    fl = f(low)
    fh = f(high)
    isfinite(fl) && isfinite(fh) ||
        error("nonfinite value while bracketing a root")
    fl == 0 && return low
    fh == 0 && return high
    signbit(fl) != signbit(fh) || error("root is not bracketed")
    for iteration in 1:180
        middle = low + (high - low) / 2
        (middle == low || middle == high) && return middle
        fm = f(middle)
        isfinite(fm) || error("nonfinite value during root refinement")
        fm == 0 && return middle
        if signbit(fm) == signbit(fl)
            low = middle
            fl = fm
        else
            high = middle
            fh = fm
        end
        if high - low <= 2e-13 * max(abs(low), abs(high), 1e-300)
            return low + (high - low) / 2
        end
    end
    error("root refinement did not converge")
end

const ETA_GRID = sort!(unique(vcat(
    [0.0],
    exp.(range(log(1e-12), log(0.02), length=96)),
    collect(range(0.02, 0.97, length=512)),
    [0.98, 0.99, 0.995, 0.999, 0.9999, 0.99999,
     0.999999, 0.9999999, 0.99999999, 0.999999999,
     0.9999999999, 0.99999999999, 0.999999999999]
)))

# Locate pressure extrema first. This prevents narrow vapor/liquid root
# intervals from being missed simply because P-Ptarget changes sign twice.
function _density_roots(T, P, model)
    volume = _packing_volume(T, model)
    derivative(eta) = _dp_eta(T, eta, model, volume)
    extrema = Float64[]
    previous_eta = ETA_GRID[1]
    previous_d = derivative(previous_eta)
    for eta in ETA_GRID[2:end]
        current_d = derivative(eta)
        if isfinite(previous_d) && isfinite(current_d)
            if current_d == 0
                push!(extrema, eta)
            elseif previous_d != 0 &&
                   signbit(previous_d) != signbit(current_d)
                push!(extrema, _bisect(derivative, previous_eta, eta))
            end
        end
        previous_eta = eta
        previous_d = current_d
    end
    boundaries = sort!(unique(vcat([0.0], extrema, [last(ETA_GRID)])))
    residual(eta) = _pressure_eta(T, eta, model, volume) - P
    roots_eta = Float64[]
    for i in 1:(length(boundaries) - 1)
        low, high = boundaries[i], boundaries[i + 1]
        fl, fh = residual(low), residual(high)
        isfinite(fl) && isfinite(fh) || continue
        candidate = if fl == 0
            low
        elseif fh == 0
            high
        elseif signbit(fl) != signbit(fh)
            _bisect(residual, low, high)
        else
            continue
        end
        candidate > 0 || continue
        derivative(candidate) > 0 || continue
        abs(residual(candidate)) <= 1e-8 * max(P, 1e-30) || continue
        if isempty(roots_eta) ||
           abs(candidate - last(roots_eta)) >
                1e-8 * max(candidate, last(roots_eta))
            push!(roots_eta, candidate)
        end
    end
    return roots_eta ./ volume
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous non-associating PC-SAFT at positive molar density.
Pressure can be negative in the mechanically unstable part of an isotherm.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _positive(rho_mol_m3, "rho_mol_m3")
    model = _model(x, m, sigma_A, epsilon_K, kij)
    eta = rho * _packing_volume(T, model)
    eta < 1 || throw(ArgumentError("packing fraction must be less than one"))
    values = _terms(T, rho, model)
    P = rho * R * T * values.Z
    Ares = R * T * values.a
    success = all(isfinite, (P, values.Z, Ares))
    return (P_Pa=P, Z=values.Z, Ares_J_mol=Ares,
            eta=eta, converged=success)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density mechanically stable root for "vapor", the
highest-density root for "liquid", or the minimum-Gibbs-energy homogeneous
root for "stable". A single root is available to all three selections.

Ares and Sres use the ideal gas at the same temperature and molar density.
Hres uses the ideal-gas enthalpy at the same temperature.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    model = _model(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(model.x))
    selection = _phase(phase)
    roots = _density_roots(T, P, model)
    isempty(roots) &&
        error("no converged mechanically stable density root was found")
    index = if selection == "vapor"
        1
    elseif selection == "liquid"
        length(roots)
    else
        gibbs = [begin
            t = _terms(T, density, model)
            t.a + t.Z - 1 - log(t.Z)
        end for density in roots]
        argmin(gibbs)
    end
    rho = roots[index]
    mu, base = _chemical_potentials(T, rho, model)
    h = COMPLEX_STEP * T
    da_dT = imag(_terms(T + h * im, rho, model).a) / h
    Ares = R * T * base.a
    Ures = -R * T^2 * da_dT
    Hres = Ures + R * T * (base.Z - 1)
    Sres = -R * (base.a + T * da_dT)
    lnphi = mu .- log(base.Z)
    mass_density = rho * sum(model.x .* masses)
    success = all(isfinite, (rho, base.Z, Ares, Hres, Sres, mass_density)) &&
              all(isfinite, lnphi)
    return (
        rho_mol_m3=rho,
        rho_kg_m3=mass_density,
        Z=base.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        Ures_J_mol=Ures,
        Sres_TP_J_mol_K=Sres + R * log(base.Z),
        lnphi=lnphi,
        mu_res_RT=mu,
        eta=base.eta,
        P_Pa=P,
        T_K=T,
        phase=selection,
        converged=success
    )
end

# Both binary fractions are calculated independently to preserve the minor
# fraction even when subtraction from one would round it to zero.
function _binary_y(w)
    e = exp(-abs(w))
    if w >= 0
        return [1 / (1 + e), e / (1 + e)]
    else
        return [e / (1 + e), 1 / (1 + e)]
    end
end

# Bubble unknowns: log(liquid packing fraction), log(rhoV/rhoL),
# and, for a binary, log(y1/y2).
function _bubble_residual(T, model, u)
    nc = length(model.x)
    all(isfinite, u) || return nothing
    -25 < u[1] < log(0.985) || return nothing
    -600 < u[2] < log(0.9999) || return nothing
    nc == 1 || abs(u[3]) < 690 || return nothing
    etaL = exp(u[1])
    ratio = exp(u[2])
    y = nc == 1 ? [1.0] : _binary_y(u[3])
    rhoL = etaL / _packing_volume(T, model)
    rhoV = rhoL * ratio
    etaV = rhoV * _packing_volume(T, model, y)
    0 < etaV < 0.985 || return nothing
    muL, liquid = _chemical_potentials(T, rhoL, model)
    muV, vapor = _chemical_potentials(T, rhoV, model, y)
    f = zeros(nc + 1)
    f[1] = liquid.Z - ratio * vapor.Z
    for i in 1:nc
        f[i + 1] = log(model.x[i]) - log(y[i]) - u[2] +
                   muL[i] - muV[i]
    end
    all(isfinite, f) || return nothing
    data = (
        P_L=rhoL * R * T * liquid.Z,
        P_V=rhoV * R * T * vapor.Z,
        rhoL=rhoL, rhoV=rhoV, y=y
    )
    return f, data
end

function _valid_bubble(T, model, f, data)
    maximum(abs, f) < 2e-8 || return false
    isfinite(data.P_L) && isfinite(data.P_V) || return false
    data.P_L > 0 && data.P_V > 0 || return false
    abs(data.P_L - data.P_V) <=
        1e-7 * max(data.P_L, data.P_V) || return false
    data.rhoV < (1 - 1e-4) * data.rhoL || return false
    _dp_rho(T, data.rhoL, model) > 0 || return false
    _dp_rho(T, data.rhoV, model, data.y) > 0 || return false
    return true
end

function _newton_bubble(T, model, initial)
    u = copy(initial)
    for iteration in 1:100
        result = _bubble_residual(T, model, u)
        result === nothing && return nothing
        f, data = result
        if _valid_bubble(T, model, f, data)
            return merge(data, (iterations=iteration,))
        end
        n = length(u)
        jacobian = zeros(n, n)
        for j in 1:n
            h = 1e-5
            plus = copy(u)
            minus = copy(u)
            plus[j] += h
            minus[j] -= h
            fp = _bubble_residual(T, model, plus)
            fm = _bubble_residual(T, model, minus)
            if fp !== nothing && fm !== nothing
                jacobian[:, j] = (fp[1] .- fm[1]) ./ (2 * h)
            elseif fp !== nothing
                jacobian[:, j] = (fp[1] .- f) ./ h
            elseif fm !== nothing
                jacobian[:, j] = (f .- fm[1]) ./ h
            else
                return nothing
            end
        end
        step = try
            -(jacobian \ f)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        largest = maximum(abs, step)
        largest > 3 && (step .*= 3 / largest)
        old_merit = sum(abs2, f)
        accepted = false
        alpha = 1.0
        for backtrack in 1:24
            trial = u .+ alpha .* step
            next = _bubble_residual(T, model, trial)
            if next !== nothing &&
               sum(abs2, next[1]) < old_merit
                u = trial
                accepted = true
                break
            end
            alpha /= 2
        end
        accepted || return nothing
    end
    return nothing
end

function _solve_bubble(T, model)
    liquid_seeds = Float64[]
    # A low-pressure liquid root provides a useful physical initial guess.
    preliminary = try
        _density_roots(T, 1000.0, model)
    catch
        Float64[]
    end
    if !isempty(preliminary)
        eta = last(preliminary) * _packing_volume(T, model)
        0.05 < eta < 0.98 && push!(liquid_seeds, eta)
    end
    append!(liquid_seeds, [0.45, 0.35, 0.55, 0.25, 0.65, 0.15])
    for eta in unique(liquid_seeds)
        rhoL = eta / _packing_volume(T, model)
        muL, liquid = _chemical_potentials(T, rhoL, model)
        all(isfinite, muL) || continue
        logs = [log(model.x[i]) + muL[i] for i in eachindex(model.x)]
        largest = maximum(logs)
        logratio = largest + log(sum(exp.(logs .- largest)))
        ratio0 = exp(clamp(logratio, -80.0, log(0.6)))
        vapor_logit = length(model.x) == 2 ?
            clamp(logs[1] - logs[2], -680.0, 680.0) : 0.0
        for ratio in unique([ratio0, 0.01, 0.1, 0.4])
            initial = length(model.x) == 1 ?
                [log(eta), log(ratio)] :
                [log(eta), log(ratio), vapor_logit]
            answer = _newton_bubble(T, model, initial)
            answer !== nothing && return answer
        end
        if length(model.x) == 2
            initial = [log(eta), log(0.05),
                       log(model.x[1]) - log(model.x[2])]
            answer = _newton_bubble(T, model, initial)
            answer !== nothing && return answer
        end
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal coexistence with specified liquid composition.
Zero-fraction endpoints are treated as pure-fluid saturation calculations.
Failure, including absence of a distinct two-phase solution, returns
converged=false and NaN-valued outputs.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    full_model = _model(x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(full_model.x))
    length(full_model.x) == 2 ||
        throw(ArgumentError("bubble_point requires two component entries"))
    active = findall(v -> v > 0, full_model.x)
    model = Model(
        full_model.x[active],
        full_model.m[active],
        full_model.sigma[active],
        full_model.epsilon[active],
        full_model.kij[active, active]
    )
    answer = _solve_bubble(T, model)
    if answer === nothing
        return (
            P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false,
            message="No distinct, mechanically stable bubble point converged."
        )
    end
    y = zeros(2)
    y[active] = answer.y
    y ./= sum(y)
    return (
        P_Pa=(answer.P_L + answer.P_V) / 2,
        y_vapor=y,
        rho_liquid_mol_m3=answer.rhoL,
        rho_vapor_mol_m3=answer.rhoV,
        converged=true,
        iterations=answer.iterations,
        message="Pressure and component fugacities satisfy coexistence."
    )
end

end