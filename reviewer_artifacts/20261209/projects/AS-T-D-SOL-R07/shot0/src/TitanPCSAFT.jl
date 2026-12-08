module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const N_AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_LIMIT = 0.74048
const ETA_SCAN_MAX = 0.74040

# Rows correspond to powers 0:6; columns correspond to coefficients 0:2.
const A_COEFFICIENTS = [
      0.9105631445    -0.3084016918    -0.0906148351
      0.6361281449     0.1860531159     0.4527842806
      2.6861347891    -2.5030047259     0.5962700728
    -26.547362491     21.419793629     -1.7241829131
     97.759208784    -65.255885330     -4.1302112531
   -159.59154087      83.318680481     13.776631870
     91.297774084    -33.746922930     -8.6728470368
]

const B_COEFFICIENTS = [
      0.7240946941    -0.5755498075     0.0976883116
      2.2382791861     0.6995095521    -0.2557574982
     -4.0025849485     3.8925673390    -9.1558561530
    -21.003576815    -17.215471648     20.642075974
     26.855641363    192.67226447     -38.804430052
    206.55133841    -161.82646165      93.626774077
   -355.60235612    -165.20769346     -29.666905585
]

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _parameters(m, sigma_A, epsilon_K, kij)
    n = length(m)
    1 <= n <= 2 ||
        throw(ArgumentError("non-associating PC-SAFT supports one or two components"))
    length(sigma_A) == n ||
        throw(DimensionMismatch("sigma_A must have the same length as m"))
    length(epsilon_K) == n ||
        throw(DimensionMismatch("epsilon_K must have the same length as m"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))

    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    kv = Float64.(collect(kij))

    all(isfinite, mv) && all(v -> v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers m must be finite and positive"))
    all(isfinite, sv) && all(v -> v > 0.0, sv) ||
        throw(ArgumentError("all sigma_A values must be finite and positive"))
    all(isfinite, ev) && all(v -> v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be finite and positive"))
    all(isfinite, kv) || throw(ArgumentError("kij must contain finite values"))

    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        for j in (i + 1):n
            isapprox(kv[i, j], kv[j, i]; atol=1.0e-12, rtol=1.0e-10) ||
                throw(ArgumentError("kij must be symmetric"))
            kv[i, j] < 1.0 ||
                throw(ArgumentError("valid kij values must give 1-kij > 0"))
        end
    end

    return Parameters(mv, sv, ev, kv)
end

function _composition(x, n)
    length(x) == n ||
        throw(DimensionMismatch("composition and component-parameter lengths differ"))
    xv = Float64.(collect(x))
    all(isfinite, xv) || throw(ArgumentError("composition must be finite"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must be sum-normalized"))
    xv ./= sx
    return xv
end

function _validate_temperature(T_K)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))
    return T
end

function _validate_pressure(P_Pa)
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))
    return P
end

function _validate_density(rho_mol_m3)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))
    return rho
end

function _validate_molar_mass(molar_mass_g_mol, n)
    length(molar_mass_g_mol) == n ||
        throw(DimensionMismatch("molar_mass_g_mol must have one value per component"))
    mass = Float64.(collect(molar_mass_g_mol))
    all(isfinite, mass) && all(v -> v > 0.0, mass) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    return mass
end

function _diameters(T, p::Parameters)
    return p.sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* p.epsilon ./ T))
end

function _eta_factor(T, x, p::Parameters)
    d = _diameters(T, p)
    moment3 = sum(x .* p.m .* d .^ 3)
    return (pi / 6.0) * N_AVOGADRO * 1.0e-30 * moment3
end

function _core(T, rho_mol_m3, x, p::Parameters)
    rho_mol_m3 > 0.0 || throw(DomainError(rho_mol_m3, "density must be positive"))

    ncomp = length(x)
    rho_number = rho_mol_m3 * N_AVOGADRO * 1.0e-30
    d = _diameters(T, p)
    mbar = sum(x .* p.m)

    moments = zeros(Float64, 4)
    for q in 0:3
        moments[q + 1] = sum(x .* p.m .* d .^ q)
    end
    zeta = (pi / 6.0) .* rho_number .* moments
    zeta0, zeta1, zeta2, eta = zeta

    isfinite(eta) && 0.0 < eta < ETA_LIMIT ||
        throw(DomainError(eta, "packing fraction is outside the physical domain"))

    om = 1.0 - eta
    z_hs = eta / om +
           3.0 * zeta1 * zeta2 / (zeta0 * om^2) +
           (3.0 - eta) * zeta2^3 / (zeta0 * om^3)

    gii = zeros(Float64, ncomp)
    rho_dgii = zeros(Float64, ncomp)
    for i in 1:ncomp
        halfd = 0.5 * d[i]
        gii[i] = 1.0 / om +
                 halfd * 3.0 * zeta2 / om^2 +
                 halfd^2 * 2.0 * zeta2^2 / om^3

        rho_dgii[i] = eta / om^2 +
                      halfd * (3.0 * zeta2 / om^2 +
                               6.0 * zeta2 * eta / om^3) +
                      halfd^2 * (4.0 * zeta2^2 / om^3 +
                                 6.0 * zeta2^2 * eta / om^4)
    end

    z_hc = mbar * z_hs
    for i in 1:ncomp
        z_hc -= x[i] * (p.m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    c1den = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
            (1.0 - mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            (om^2 * (2.0 - eta)^2)
    c1 = inv(c1den)

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    chain1 = (mbar - 1.0) / mbar
    chain2 = (mbar - 1.0) * (mbar - 2.0) / mbar^2
    ai = zeros(Float64, 7)
    bi = zeros(Float64, 7)
    for q in 1:7
        ai[q] = A_COEFFICIENTS[q, 1] +
                chain1 * A_COEFFICIENTS[q, 2] +
                chain2 * A_COEFFICIENTS[q, 3]
        bi[q] = B_COEFFICIENTS[q, 1] +
                chain1 * B_COEFFICIENTS[q, 2] +
                chain2 * B_COEFFICIENTS[q, 3]
    end

    i1 = 0.0
    i2 = 0.0
    deta_i1 = 0.0
    deta_i2 = 0.0
    power = 1.0
    for q in 0:6
        i1 += ai[q + 1] * power
        i2 += bi[q + 1] * power
        deta_i1 += (q + 1.0) * ai[q + 1] * power
        deta_i2 += (q + 1.0) * bi[q + 1] * power
        power *= eta
    end

    mean1 = 0.0
    mean2 = 0.0
    for i in 1:ncomp, j in 1:ncomp
        sigmaij = 0.5 * (p.sigma[i] + p.sigma[j])
        epsilonij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1.0 - p.kij[i, j])
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        reduced_epsilon = epsilonij / T
        mean1 += weight * reduced_epsilon
        mean2 += weight * reduced_epsilon^2
    end

    z_disp = -2.0 * pi * rho_number * deta_i1 * mean1 -
             pi * rho_number * mbar *
             (c1 * deta_i2 + c2 * eta * i2) * mean2
    z = 1.0 + z_hc + z_disp

    a_hs = (
        3.0 * zeta1 * zeta2 / om +
        zeta2^3 / (eta * om^2) +
        (zeta2^3 / eta^2 - zeta0) * log1p(-eta)
    ) / zeta0

    a_hc = mbar * a_hs
    for i in 1:ncomp
        a_hc -= x[i] * (p.m[i] - 1.0) * log(gii[i])
    end

    a_disp = -2.0 * pi * rho_number * i1 * mean1 -
             pi * rho_number * mbar * c1 * i2 * mean2
    ares_reduced = a_hc + a_disp
    pressure = rho_mol_m3 * R_GAS * T * z

    return (
        P_Pa=pressure,
        Z=z,
        ares_reduced=ares_reduced,
        eta=eta,
        rho_number_A3=rho_number,
        z_hc=z_hc,
        z_disp=z_disp
    )
end

function _temperature_derivative(T, rho, x, p)
    h = max(1.0e-5, 1.0e-4 * T)
    if T - 2.0h <= 0.0
        h = 0.2 * T
    end
    am2 = _core(T - 2.0h, rho, x, p).ares_reduced
    am1 = _core(T - h, rho, x, p).ares_reduced
    ap1 = _core(T + h, rho, x, p).ares_reduced
    ap2 = _core(T + 2.0h, rho, x, p).ares_reduced
    return (am2 - 8.0 * am1 + 8.0 * ap1 - ap2) / (12.0h)
end

function _lnphi(T, rho, x, p)
    ncomp = length(x)
    volume = 1.0 / rho
    base_n = copy(x)

    function total_reduced_ares(nvec)
        ntotal = sum(nvec)
        ntotal > 0.0 || throw(DomainError(ntotal, "total amount must be positive"))
        xx = nvec ./ ntotal
        rrho = ntotal / volume
        return ntotal * _core(T, rrho, xx, p).ares_reduced
    end

    f0 = total_reduced_ares(base_n)
    mu_res = zeros(Float64, ncomp)
    h = 2.0e-6

    for k in 1:ncomp
        if base_n[k] > 10.0h
            np = copy(base_n)
            nm = copy(base_n)
            np[k] += h
            nm[k] -= h
            mu_res[k] = (total_reduced_ares(np) - total_reduced_ares(nm)) / (2.0h)
        else
            n1 = copy(base_n)
            n2 = copy(base_n)
            n1[k] += h
            n2[k] += 2.0h
            f1 = total_reduced_ares(n1)
            f2 = total_reduced_ares(n2)
            mu_res[k] = (-3.0 * f0 + 4.0 * f1 - f2) / (2.0h)
        end
    end

    z = _core(T, rho, x, p).Z
    z > 0.0 || throw(DomainError(z, "fugacity requires positive compressibility"))
    return mu_res .- log(z)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _validate_temperature(T_K)
    rho = _validate_density(rho_mol_m3)
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    c = _core(T, rho, xx, p)
    ok = all(isfinite, (c.P_Pa, c.Z, c.ares_reduced))
    return (
        P_Pa=c.P_Pa,
        Z=c.Z,
        Ares_J_mol=R_GAS * T * c.ares_reduced,
        converged=ok
    )
end

function _bisect_eta(T, target_pressure, x, p, lo, hi, flo, fhi)
    if flo == 0.0
        return lo
    elseif fhi == 0.0
        return hi
    end

    a, b = lo, hi
    fa, fb = flo, fhi
    for _ in 1:120
        mid = 0.5 * (a + b)
        rho = mid / _eta_factor(T, x, p)
        fm = _core(T, rho, x, p).P_Pa / target_pressure - 1.0
        if abs(fm) <= 2.0e-12 ||
           abs(b - a) <= 2.0e-13 * max(1.0, abs(mid))
            return mid
        end
        opposite = (fa <= 0.0 && fm >= 0.0) || (fa >= 0.0 && fm <= 0.0)
        if opposite
            b, fb = mid, fm
        else
            a, fa = mid, fm
        end
    end
    return 0.5 * (a + b)
end

function _pressure_roots(T, target_pressure, x, p)
    factor = _eta_factor(T, x, p)
    etagrid = Float64[]
    append!(etagrid, exp.(range(log(1.0e-14), log(1.0e-2); length=180)))
    append!(etagrid, range(1.0e-2, ETA_SCAN_MAX; length=560))
    sort!(etagrid)
    unique!(etagrid)

    roots_eta = Float64[]
    previous_eta = etagrid[1]
    previous_f = _core(T, previous_eta / factor, x, p).P_Pa / target_pressure - 1.0

    for eta in @view etagrid[2:end]
        current_f = _core(T, eta / factor, x, p).P_Pa / target_pressure - 1.0
        if isfinite(previous_f) && isfinite(current_f)
            if current_f == 0.0
                push!(roots_eta, eta)
            elseif (previous_f < 0.0 && current_f > 0.0) ||
                   (previous_f > 0.0 && current_f < 0.0)
                root = _bisect_eta(
                    T, target_pressure, x, p,
                    previous_eta, eta, previous_f, current_f
                )
                push!(roots_eta, root)
            end
        end
        previous_eta, previous_f = eta, current_f
    end

    sort!(roots_eta)
    deduplicated = Float64[]
    for eta in roots_eta
        if isempty(deduplicated) ||
           abs(eta - deduplicated[end]) > 1.0e-8 * max(eta, 1.0e-8)
            push!(deduplicated, eta)
        end
    end
    return deduplicated ./ factor
end

function _select_density(T, pressure, x, p, phase)
    roots = _pressure_roots(T, pressure, x, p)
    valid = Float64[]
    for rho in roots
        c = _core(T, rho, x, p)
        if isfinite(c.Z) && c.Z > 0.0 && isfinite(c.ares_reduced)
            push!(valid, rho)
        end
    end
    isempty(valid) && return nothing

    if phase == "vapor"
        return first(valid)
    elseif phase == "liquid"
        return last(valid)
    else
        best_rho = first(valid)
        best_g = Inf
        for rho in valid
            c = _core(T, rho, x, p)
            gres = c.ares_reduced + c.Z - 1.0 - log(c.Z)
            if gres < best_g
                best_g = gres
                best_rho = rho
            end
        end
        return best_rho
    end
end

function _basic_state(T, pressure, x, p, phase)
    rho = _select_density(T, pressure, x, p, phase)
    rho === nothing && return nothing
    c = _core(T, rho, x, p)
    if !(isfinite(c.Z) && c.Z > 0.0)
        return nothing
    end
    lnphi = _lnphi(T, rho, x, p)
    all(isfinite, lnphi) || return nothing
    return (rho=rho, core=c, lnphi=lnphi)
end

function _failed_state(n, phase)
    return (
        rho_mol_m3=NaN,
        rho_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        phase=phase,
        converged=false
    )
end

function evaluate_state(
    T_K,
    P_Pa,
    x,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
    phase
)
    T = _validate_temperature(T_K)
    pressure = _validate_pressure(P_Pa)
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    mass = _validate_molar_mass(molar_mass_g_mol, length(p.m))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    state = _basic_state(T, pressure, xx, p, phase_name)
    state === nothing && return _failed_state(length(xx), phase_name)

    c = state.core
    dadt = _temperature_derivative(T, state.rho, xx, p)
    ares = R_GAS * T * c.ares_reduced
    hres = R_GAS * T * (-T * dadt + c.Z - 1.0)

    # This is the residual entropy S(T,rho,x) = -d(Ares)/dT at
    # fixed molar density, matching the convention of the supplied
    # reference states.
    sres = R_GAS * (-c.ares_reduced - T * dadt)

    average_mass_kg_mol = sum(xx .* mass) / 1000.0
    rho_mass = state.rho * average_mass_kg_mol
    phiv = exp.(state.lnphi)
    ok = all(isfinite, (
        state.rho, rho_mass, c.Z, ares, hres, sres
    )) && all(isfinite, state.lnphi)

    return (
        rho_mol_m3=state.rho,
        rho_kg_m3=rho_mass,
        Z=c.Z,
        Ares_J_mol=ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        lnphi=state.lnphi,
        phi=phiv,
        phase=phase_name,
        converged=ok
    )
end

_logistic(v) = v >= 0.0 ? inv(1.0 + exp(-v)) : exp(v) / (1.0 + exp(v))
_logit(y) = log(y / (1.0 - y))

function _bubble_eval(T, u, v, x, p)
    pressure = exp(u)
    y1 = _logistic(v)
    y = [y1, 1.0 - y1]

    liquid = _basic_state(T, pressure, x, p, "liquid")
    vapor = _basic_state(T, pressure, y, p, "vapor")
    (liquid === nothing || vapor === nothing) && return nothing
    liquid.rho > 1.0001 * vapor.rho || return nothing

    residual = (
        log(x[1]) + liquid.lnphi[1] - log(y[1]) - vapor.lnphi[1],
        log(x[2]) + liquid.lnphi[2] - log(y[2]) - vapor.lnphi[2]
    )
    all(isfinite, residual) || return nothing
    return (
        residual=residual,
        P=pressure,
        y=y,
        liquid=liquid,
        vapor=vapor
    )
end

_residual_norm(evaluation) =
    max(abs(evaluation.residual[1]), abs(evaluation.residual[2]))

function _refine_bubble(T, initial_u, initial_v, x, p)
    logp_min = log(1.0)
    logp_max = log(1.0e10)
    u = clamp(initial_u, logp_min, logp_max)
    v = clamp(initial_v, -30.0, 30.0)
    current = _bubble_eval(T, u, v, x, p)
    current === nothing && return (nothing, 0, false)

    best = current
    bestnorm = _residual_norm(current)

    for iteration in 1:45
        currentnorm = _residual_norm(current)
        if currentnorm < 2.0e-9
            return (current, iteration, true)
        end

        h = 2.0e-4
        up = _bubble_eval(T, u + h, v, x, p)
        um = _bubble_eval(T, u - h, v, x, p)
        vp = _bubble_eval(T, u, v + h, x, p)
        vm = _bubble_eval(T, u, v - h, x, p)
        if up === nothing || um === nothing || vp === nothing || vm === nothing
            break
        end

        j11 = (up.residual[1] - um.residual[1]) / (2.0h)
        j21 = (up.residual[2] - um.residual[2]) / (2.0h)
        j12 = (vp.residual[1] - vm.residual[1]) / (2.0h)
        j22 = (vp.residual[2] - vm.residual[2]) / (2.0h)
        determinant = j11 * j22 - j12 * j21
        if !isfinite(determinant) || abs(determinant) < 1.0e-12
            break
        end

        r1, r2 = current.residual
        du = (-r1 * j22 + j12 * r2) / determinant
        dv = (j21 * r1 - j11 * r2) / determinant
        du = clamp(du, -2.0, 2.0)
        dv = clamp(dv, -3.0, 3.0)

        accepted = false
        for line_search in 0:13
            alpha = 0.5^line_search
            unew = clamp(u + alpha * du, logp_min, logp_max)
            vnew = clamp(v + alpha * dv, -30.0, 30.0)
            candidate = _bubble_eval(T, unew, vnew, x, p)
            candidate === nothing && continue
            candidatenorm = _residual_norm(candidate)

            if candidatenorm < bestnorm
                best = candidate
                bestnorm = candidatenorm
            end
            if candidatenorm < currentnorm
                u, v, current = unew, vnew, candidate
                accepted = true
                break
            end
        end
        accepted || break
    end

    return (best, 45, bestnorm < 1.0e-7)
end

function _pure_bubble(T, x, p, active)
    logpressures = range(log(1.0), log(1.0e10); length=100)
    previous = nothing
    best = nothing
    bestabs = Inf

    function saturation_residual(u)
        pressure = exp(u)
        roots = _pressure_roots(T, pressure, x, p)
        length(roots) >= 2 || return nothing
        vapor_rho = first(roots)
        liquid_rho = last(roots)
        liquid_rho > 1.0001 * vapor_rho || return nothing
        vapor_lnphi = _lnphi(T, vapor_rho, x, p)
        liquid_lnphi = _lnphi(T, liquid_rho, x, p)
        return (
            value=liquid_lnphi[active] - vapor_lnphi[active],
            P=pressure,
            vapor_rho=vapor_rho,
            liquid_rho=liquid_rho
        )
    end

    for u in logpressures
        current = saturation_residual(u)
        current === nothing && continue
        if abs(current.value) < bestabs
            best, bestabs = current, abs(current.value)
        end
        if previous !== nothing &&
           ((previous.result.value <= 0.0 && current.value >= 0.0) ||
            (previous.result.value >= 0.0 && current.value <= 0.0))
            lo, hi = previous.u, u
            flo = previous.result.value
            result = current
            for _ in 1:100
                mid = 0.5 * (lo + hi)
                trial = saturation_residual(mid)
                trial === nothing && break
                result = trial
                if abs(trial.value) < 2.0e-9 || abs(hi - lo) < 1.0e-11
                    break
                end
                if (flo <= 0.0 && trial.value >= 0.0) ||
                   (flo >= 0.0 && trial.value <= 0.0)
                    hi = mid
                else
                    lo = mid
                    flo = trial.value
                end
            end
            return (result, true)
        end
        previous = (u=u, result=current)
    end

    return (best, best !== nothing && bestabs < 1.0e-7)
end

function _failed_bubble(x; iterations=0)
    return (
        P_Pa=NaN,
        y_vapor=copy(x),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        iterations=iterations,
        converged=false
    )
end

function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij
)
    T = _validate_temperature(T_K)
    p = _parameters(m, sigma_A, epsilon_K, kij)
    length(p.m) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    x = _composition(x_liquid, 2)
    _validate_molar_mass(molar_mass_g_mol, 2)

    if x[1] <= 1.0e-12 || x[2] <= 1.0e-12
        active = x[1] > x[2] ? 1 : 2
        result, ok = _pure_bubble(T, x, p, active)
        if result === nothing
            return _failed_bubble(x)
        end
        return (
            P_Pa=result.P,
            y_vapor=copy(x),
            rho_liquid_mol_m3=result.liquid_rho,
            rho_vapor_mol_m3=result.vapor_rho,
            iterations=0,
            converged=ok
        )
    end

    candidates = Any[]
    yguesses = [_logistic(v) for v in range(-8.0, 8.0; length=17)]
    push!(yguesses, x[1])
    sort!(yguesses)
    unique!(yguesses)

    for u in range(log(1.0), log(1.0e10); length=52)
        for y1 in yguesses
            evaluation = _bubble_eval(T, u, _logit(y1), x, p)
            evaluation === nothing && continue
            push!(candidates, (
                norm=_residual_norm(evaluation),
                u=u,
                v=_logit(y1)
            ))
        end
    end

    isempty(candidates) && return _failed_bubble(x)
    sort!(candidates; by=c -> c.norm)

    best = nothing
    bestnorm = Inf
    bestiterations = 0
    converged = false
    attempts = min(10, length(candidates))

    for candidate in @view candidates[1:attempts]
        result, iterations, ok =
            _refine_bubble(T, candidate.u, candidate.v, x, p)
        result === nothing && continue
        norm = _residual_norm(result)
        if norm < bestnorm
            best = result
            bestnorm = norm
            bestiterations = iterations
        end
        if ok
            best = result
            bestiterations = iterations
            converged = true
            break
        end
    end

    best === nothing && return _failed_bubble(x)
    y = best.y ./ sum(best.y)
    return (
        P_Pa=best.P,
        y_vapor=y,
        rho_liquid_mol_m3=best.liquid.rho,
        rho_vapor_mol_m3=best.vapor.rho,
        iterations=bestiterations,
        converged=converged || bestnorm < 1.0e-7
    )
end

end