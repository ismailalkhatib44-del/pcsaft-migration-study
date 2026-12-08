module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R, N_A

"""
Molar gas constant, J/(mol K), as specified by the submission contract.
"""
const R = 8.31446261815324

"""
Avogadro constant, mol^-1 (exact SI value).
"""
const N_A = 6.02214076e23

const ANGSTROM_CUBED = 1.0e-30
const COMPLEX_STEP = 1.0e-24
const ETA_LIMIT = 1.0 - 1.0e-8

struct ConvergenceError <: Exception
    message::String
end

Base.showerror(io::IO, err::ConvergenceError) = print(io, err.message)

# Gross and Sadowski (2001), Table 1, as supplied in Titan's univ_cst.
# Entries are ordered by polynomial degree 0 through 6.
const A0 = (0.9105631445, 0.6361281449, 2.6861347891,
            -26.547362491, 97.759208784, -159.59154087, 91.297774084)
const A1 = (-0.3084016918, 0.1860531159, -2.5030047259,
            21.419793629, -65.255885330, 83.318680481, -33.746922930)
const A2 = (-0.0906148351, 0.4527842806, 0.5962700728,
            -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368)
const B0 = (0.7240946941, 2.2382791861, -4.0025849485,
            -21.003576815, 26.855641363, 206.55133841, -355.60235612)
const B1 = (-0.5755498075, 0.6995095521, 3.8925673390,
            -17.215471648, 192.67226447, -161.82646165, -165.20769346)
const B2 = (0.0976883116, -0.2557574982, -9.1558561530,
            20.642075974, -38.804430052, 93.626774077, -29.666905585)

# No component database, global work arrays, or mutable calculation caches.
struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0 ||
        throw(ArgumentError("$label must be finite and strictly positive"))
    return v
end

function _vector(values, label)
    (values isa AbstractVector || values isa Tuple) ||
        throw(ArgumentError("$label must be a vector or tuple"))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("$label must contain real numbers"))
    result = Float64[v for v in values]
    all(isfinite, result) ||
        throw(ArgumentError("$label must contain finite numbers"))
    return result
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive(T, "temperature")
    xx = _vector(x, "composition")
    mm = _vector(m, "segment numbers")
    ss = _vector(sigma, "segment diameters")
    ee = _vector(epsilon, "segment energies")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("all component vectors must have the same length"))
    all(v -> v >= 0, xx) ||
        throw(ArgumentError("mole fractions cannot be negative"))
    total = sum(xx)
    total > 0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one (tolerance 1e-8)"))
    xx ./= total
    all(v -> v > 0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0, ee) ||
        throw(ArgumentError("segment energies epsilon/k must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            value = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = value
            kk[j, i] = value
        end
    end
    return temperature, xx, Parameters(mm, ss, ee, kk)
end

function _masses(values, n)
    masses = _vector(values, "molar masses")
    length(masses) == n ||
        throw(ArgumentError("molar masses must match the component count"))
    all(v -> v > 0, masses) ||
        throw(ArgumentError("molar masses must be positive, in g/mol"))
    return masses ./ 1000.0
end

# Prepare composition- and temperature-dependent quantities once per isotherm.
# This function intentionally accepts complex T or x. Public validation is
# separate so derivatives do not normalize perturbed composition coordinates.
function _prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
         for i in 1:n]
    w0 = sum(x[i] * p.m[i] for i in 1:n)
    w1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    w2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    w3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)
    f1 = (w0 - 1) / w0
    f2 = f1 * (w0 - 2) / w0
    aa = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bb = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    s1 = zero(T + x[1])
    s2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij_T = sqrt(p.epsilon[i] * p.epsilon[j]) *
                (1 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 += weight * eij_T
        s2 += weight * eij_T^2
    end
    return (
        T=T, d=d, mb=w0,
        q1=w1 * w2 / (w0 * w3),
        q2=w2^3 / (w0 * w3^2),
        z2_per_eta=w2 / w3,
        number_per_eta=6 / (pi * w3),
        eta_per_rho=(pi / 6) * N_A * ANGSTROM_CUBED * w3,
        chain=[x[i] * (p.m[i] - 1) for i in 1:n],
        acoeff=aa, bcoeff=bb, s1=s1, s2=s2
    )
end

# a = Ares/(RT). Z includes the ideal-gas contribution.
# Algebra in terms of moment ratios avoids divisions by density and is valid
# at eta=0. The analytic density derivative is used for Z.
function _core(eta, q)
    u = 1 - eta
    z2 = eta * q.z2_per_eta

    ahs = 3 * q.q1 * eta / u +
          q.q2 * eta / u^2 +
          (q.q2 - 1) * log1p(-eta)
    Zhs = eta / u +
          3 * q.q1 * eta / u^2 +
          q.q2 * (3 - eta) * eta^2 / u^3

    ahc = q.mb * ahs
    Zhc = q.mb * Zhs
    for i in eachindex(q.d)
        di = q.d[i]
        g = 1 / u + 1.5 * di * z2 / u^2 +
            0.5 * di^2 * z2^2 / u^3
        rho_dg = eta / u^2 +
                 (di / 2) * (3 * z2 / u^2 + 6 * z2 * eta / u^3) +
                 (di^2 / 4) * (4 * z2^2 / u^3 +
                                6 * z2^2 * eta / u^4)
        ahc -= q.chain[i] * log(g)
        Zhc -= q.chain[i] * rho_dg / g
    end

    C1 = 1 / (
        1 + q.mb * (8 * eta - 2 * eta^2) / u^4 +
        (1 - q.mb) * (20 * eta - 27 * eta^2 +
                      12 * eta^3 - 2 * eta^4) / (u^2 * (2 - eta)^2)
    )
    C2 = -C1^2 * (
        q.mb * (-4 * eta^2 + 20 * eta + 8) / u^5 +
        (1 - q.mb) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (u^3 * (2 - eta)^3)
    )

    I1 = zero(eta + q.acoeff[1])
    I2 = zero(eta + q.bcoeff[1])
    J1 = zero(I1)
    J2 = zero(I2)
    for i in 7:-1:1
        I1 = I1 * eta + q.acoeff[i]
        I2 = I2 * eta + q.bcoeff[i]
        # J = d(eta*I)/deta; coefficient i has polynomial degree i-1.
        J1 = J1 * eta + i * q.acoeff[i]
        J2 = J2 * eta + i * q.bcoeff[i]
    end

    number_density = eta * q.number_per_eta
    adisp = -2 * pi * number_density * I1 * q.s1 -
            pi * number_density * q.mb * C1 * I2 * q.s2
    Zdisp = -2 * pi * number_density * J1 * q.s1 -
            pi * number_density * q.mb *
            (C1 * J2 + C2 * eta * I2) * q.s2
    return (a=ahc + adisp, Z=1 + Zhc + Zdisp, eta=eta)
end

function _at_density(T, rho, x, p)
    q = _prepare(T, x, p)
    return _core(rho * q.eta_per_rho, q)
end

# Residual chemical potentials / (RT), with the ideal reference at the same
# temperature, total molar density, and composition.
function _chemical(T, rho, x, p, a, Z)
    n = length(x)
    n == 1 && return [a + Z - 1]
    ax = zeros(n)
    for i in 1:n
        xc = ComplexF64.(x)
        xc[i] += complex(0.0, COMPLEX_STEP)
        ax[i] = imag(_at_density(T, rho, xc, p).a) / COMPLEX_STEP
    end
    average = sum(x[i] * ax[i] for i in 1:n)
    return [a + Z - 1 + ax[i] - average for i in 1:n]
end

_reduced_pressure(eta, q) = eta * _core(eta, q).Z

# dP/drho divided by RT, evaluated by a complex-step derivative of eta*Z.
function _slope(eta, q)
    z = complex(eta, COMPLEX_STEP)
    return imag(z * _core(z, q).Z) / COMPLEX_STEP
end

function _bisect_zero(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    flo == 0 && return lo
    fhi == 0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ConvergenceError("internal root bracket does not straddle zero"))
    for iteration in 1:100
        mid = (lo + hi) / 2
        fm = f(mid)
        if fm == 0 || hi - lo <= 8 * eps(Float64) * max(abs(mid), 1.0e-12)
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2
end

function _minimum_location(f, lo, hi)
    ratio = (sqrt(5.0) - 1) / 2
    left = hi - ratio * (hi - lo)
    right = lo + ratio * (hi - lo)
    fl = f(left)
    fr = f(right)
    for iteration in 1:70
        hi - lo <= 2.0e-14 && break
        if fl < fr
            hi = right
            right = left
            fr = fl
            left = hi - ratio * (hi - lo)
            fl = f(left)
        else
            lo = left
            left = right
            fl = fr
            right = lo + ratio * (hi - lo)
            fr = f(right)
        end
    end
    return fl < fr ? left : right
end

# Locate spinodals, then use monotonic stable intervals to bracket densities.
# The logarithmic grid resolves low-density extrema. Local extrema of the
# slope are refined to detect a narrow near-critical negative-slope pocket.
function _intervals(q)
    grid = vcat(
        [0.0],
        [10.0^v for v in range(-14.0, -2.0; length=65)],
        [ETA_LIMIT * (j / 256)^2 for j in 1:256]
    )
    sort!(grid)
    unique!(grid)
    slopes = [_slope(e, q) for e in grid]
    all(isfinite, slopes) ||
        throw(ConvergenceError("nonfinite EOS derivative during density search"))
    roots = Float64[]
    f = e -> _slope(e, q)
    for i in 1:(length(grid) - 1)
        slopes[i] == 0 && push!(roots, grid[i])
        if signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(roots, _bisect_zero(f, grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        if slopes[i] > 0 &&
           slopes[i] <= slopes[i - 1] && slopes[i] <= slopes[i + 1]
            e = _minimum_location(f, grid[i - 1], grid[i + 1])
            if f(e) < 0
                push!(roots, _bisect_zero(f, grid[i - 1], e))
                push!(roots, _bisect_zero(f, e, grid[i + 1]))
            end
        elseif slopes[i] < 0 &&
               slopes[i] >= slopes[i - 1] && slopes[i] >= slopes[i + 1]
            e = _minimum_location(t -> -f(t), grid[i - 1], grid[i + 1])
            if f(e) > 0
                push!(roots, _bisect_zero(f, grid[i - 1], e))
                push!(roots, _bisect_zero(f, e, grid[i + 1]))
            end
        end
    end
    sort!(roots)
    clean = Float64[]
    for e in roots
        if 0 < e < ETA_LIMIT &&
           (isempty(clean) || e - last(clean) > 32 * eps(Float64))
            push!(clean, e)
        end
    end
    edges = vcat([0.0], clean, [ETA_LIMIT])
    result = Tuple{Float64,Float64}[]
    for i in 1:(length(edges) - 1)
        lo, hi = edges[i], edges[i + 1]
        if _slope((lo + hi) / 2, q) > 0
            push!(result, (lo, hi))
        end
    end
    isempty(result) &&
        throw(ConvergenceError("no mechanically stable density interval found"))
    return result
end

function _eta_root(q, pstar, lo, hi)
    eta = lo == 0 ? clamp(pstar, lo, hi) : (lo + hi) / 2
    lo < eta < hi || (eta = (lo + hi) / 2)
    best = eta
    best_error = Inf
    for iteration in 1:140
        f = _reduced_pressure(eta, q) - pstar
        if abs(f) < best_error
            best = eta
            best_error = abs(f)
        end
        if f == 0 || abs(f) <= 2.0e-13 * pstar
            return eta
        end
        if f < 0
            lo = eta
        else
            hi = eta
        end
        if hi - lo <= 8 * eps(Float64) * max(abs(eta), floatmin(Float64))
            return best
        end
        derivative = _slope(eta, q)
        trial = eta - f / derivative
        if !isfinite(trial) || !(lo < trial < hi)
            trial = (lo + hi) / 2
        end
        trial == eta && return best
        eta = trial
    end
    return best
end

function _root_on(q, pstar, interval)
    lo, hi = interval
    flo = _reduced_pressure(lo, q) - pstar
    fhi = _reduced_pressure(hi, q) - pstar
    isfinite(flo) && isfinite(fhi) || return nothing
    flo <= 0 && fhi >= 0 || return nothing
    eta = if flo == 0
        lo
    elseif fhi == 0
        hi
    else
        _eta_root(q, pstar, lo, hi)
    end
    eta > 0 || return nothing
    eos = _core(eta, q)
    error = abs(eta * eos.Z - pstar)
    # The second term accounts for cancellation at a dense, low-pressure root.
    tolerance = 2.0e-8 * pstar +
                2.0e-12 * eta * max(1.0, abs(eos.Z))
    isfinite(error) && error <= tolerance || return nothing
    return eta
end

function _density_roots(q, P, intervals)
    pstar = P * q.eta_per_rho / (R * q.T)
    isfinite(pstar) && pstar > 0 ||
        throw(ConvergenceError("pressure cannot be represented in EOS units"))
    roots = Float64[]
    for interval in intervals
        eta = _root_on(q, pstar, interval)
        if eta !== nothing &&
           (isempty(roots) || abs(eta - last(roots)) > 32 * eps(Float64))
            push!(roots, eta)
        end
    end
    return roots, pstar
end

function _gibbs(q, eta, pstar)
    a = _core(eta, q).a
    Z = pstar / eta
    return a + Z - 1 - log(Z)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous non-associating PC-SAFT at a prescribed molar density.
Returns P_Pa, full Z, Ares_J_mol, and converged. Zero density is supported as
the ideal-gas limit. Negative calculated pressures are allowed at prescribed
density; this routine does not assert mechanical or phase stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("molar density must be a real number"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    q = _prepare(T, xx, p)
    eta = rho * q.eta_per_rho
    0 <= eta < 1 ||
        throw(ArgumentError("density gives a packing fraction outside [0,1)"))
    eos = _core(eta, q)
    pressure = rho * R * T * eos.Z
    Ares = R * T * eos.a
    all(isfinite, (pressure, eos.Z, Ares)) ||
        throw(ConvergenceError("nonfinite fixed-density EOS result"))
    return (P_Pa=pressure, Z=eos.Z, Ares_J_mol=Ares,
            eta=eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase="stable")

Return a homogeneous state. "vapor" selects the least dense mechanically
stable pressure root; "liquid" selects the densest. "stable" minimizes molar
Gibbs energy among those roots at the supplied composition.

Ares and Sres use an ideal gas at the same T, density and composition.
Hres is the departure from ideal-gas enthalpy at the same T.
lnphi contains natural logarithms of pressure-based fugacity coefficients.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase="stable")
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    masses = _masses(molar_mass_g_mol, length(xx))
    selected_phase = lowercase(string(phase))
    selected_phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    q = _prepare(T, xx, p)
    intervals = _intervals(q)
    roots, pstar = _density_roots(q, P, intervals)
    isempty(roots) &&
        throw(ConvergenceError("no stable pressure root found below eta=$ETA_LIMIT"))

    eta = if selected_phase == "vapor"
        first(roots)
    elseif selected_phase == "liquid"
        last(roots)
    else
        roots[argmin([_gibbs(q, e, pstar) for e in roots])]
    end
    rho = eta / q.eta_per_rho
    eos = _core(eta, q)
    # At a converged root this agrees with the analytic EOS Z. Using the
    # specified pressure avoids loss of relative accuracy when Z is tiny.
    Z = P / (rho * R * T)
    aT = imag(_at_density(complex(T, COMPLEX_STEP), rho, xx, p).a) /
         COMPLEX_STEP
    mu = _chemical(T, rho, xx, p, eos.a, Z)
    lnphi = mu .- log(Z)

    Ares = R * T * eos.a
    Hres = R * T * (Z - 1 - T * aT)
    Sres = -R * (eos.a + T * aT)
    all(isfinite, (rho, Z, Ares, Hres, Sres)) && all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite thermodynamic state"))
    return (
        T_K=T, P_Pa=P, rho_mol_m3=rho,
        rho_mass_kg_m3=rho * sum(xx .* masses),
        Z=Z, Ares_J_mol=Ares, Hres_J_mol=Hres,
        Sres_J_mol_K=Sres, lnphi=lnphi,
        eta=eta, phase=selected_phase, converged=true
    )
end

# Saturation for an isotherm having distinct vapor and liquid branches.
# Used for binary endpoint compositions and for bubble-point initialization.
function _saturation(q, intervals)
    length(intervals) >= 2 || return nothing
    vapor_interval = first(intervals)
    liquid_interval = last(intervals)
    pmin = max(0.0, _reduced_pressure(liquid_interval[1], q))
    pmax = _reduced_pressure(vapor_interval[2], q)
    isfinite(pmin) && isfinite(pmax) && pmax > pmin || return nothing
    gap = pmax - pmin
    gap > 1.0e-13 * max(pmax, 1.0e-10) || return nothing

    low = pmin > 0 ? pmin + 1.0e-8 * gap : pmax * 1.0e-12
    high = pmax - 1.0e-8 * gap
    0 < low < high || return nothing

    function difference(logp)
        pstar = exp(logp)
        ev = _root_on(q, pstar, vapor_interval)
        el = _root_on(q, pstar, liquid_interval)
        ev === nothing && return nothing
        el === nothing && return nothing
        value = _gibbs(q, el, pstar) - _gibbs(q, ev, pstar)
        isfinite(value) || return nothing
        return (value=value, etaL=el, etaV=ev, pstar=pstar)
    end

    lo = log(low)
    hi = log(high)
    fl = difference(lo)
    fh = difference(hi)
    fl === nothing && return nothing
    fh === nothing && return nothing
    if pmin == 0
        for iteration in 1:50
            fl.value >= 0 && break
            lo -= log(1.0e4)
            lo > -680 || return nothing
            fl = difference(lo)
            fl === nothing && return nothing
        end
    end
    fl.value >= 0 && fh.value <= 0 || return nothing
    best = abs(fl.value) < abs(fh.value) ? fl : fh
    for iteration in 1:110
        mid = (lo + hi) / 2
        fm = difference(mid)
        fm === nothing && return nothing
        abs(fm.value) < abs(best.value) && (best = fm)
        if abs(fm.value) < 2.0e-11 || hi - lo < 2.0e-12
            best = fm
            break
        end
        if fm.value > 0
            lo = mid
        else
            hi = mid
        end
    end
    abs(best.value) <= 1.0e-7 || return nothing
    best.etaL > best.etaV * (1 + 1.0e-6) || return nothing
    return (
        P=best.pstar * R * q.T / q.eta_per_rho,
        rhol=best.etaL / q.eta_per_rho,
        rhov=best.etaV / q.eta_per_rho,
        residual=abs(best.value)
    )
end

function _vapor_composition(v)
    if v >= 0
        t = exp(-v)
        return [1 / (1 + t), t / (1 + t)]
    else
        t = exp(v)
        return [t / (1 + t), 1 / (1 + t)]
    end
end

function _bubble_evaluation(u, v, T, x, p, qL, intervalsL)
    isfinite(u) && isfinite(v) && abs(u) < 650 && abs(v) < 650 ||
        return nothing
    P = exp(u)
    y = _vapor_composition(v)
    all(t -> t > 0, y) || return nothing
    pL = P * qL.eta_per_rho / (R * T)
    etaL = _root_on(qL, pL, last(intervalsL))
    etaL === nothing && return nothing

    qV = _prepare(T, y, p)
    intervalsV = _intervals(qV)
    pV = P * qV.eta_per_rho / (R * T)
    etaV = _root_on(qV, pV, first(intervalsV))
    etaV === nothing && return nothing

    rhoL = etaL / qL.eta_per_rho
    rhoV = etaV / qV.eta_per_rho
    # Exclude the ubiquitous single-phase, equal-composition solution.
    # Critical endpoints closer than this require a specialized continuation.
    rhoL > rhoV * (1 + 1.0e-4) || return nothing

    aL = _core(etaL, qL).a
    aV = _core(etaV, qV).a
    ZL = pL / etaL
    ZV = pV / etaV
    ZL > 0 && ZV > 0 || return nothing
    muL = _chemical(T, rhoL, x, p, aL, ZL)
    muV = _chemical(T, rhoV, y, p, aV, ZV)
    F = (
        log(x[1]) + muL[1] - log(ZL) -
        log(y[1]) - muV[1] + log(ZV),
        log(x[2]) + muL[2] - log(ZL) -
        log(y[2]) - muV[2] + log(ZV)
    )
    all(isfinite, F) || return nothing
    return (F=F, P=P, y=y, rhol=rhoL, rhov=rhoV)
end

function _try_bubble(args...)
    try
        return _bubble_evaluation(args...)
    catch err
        if err isa ConvergenceError || err isa DomainError || err isa OverflowError
            return nothing
        end
        rethrow()
    end
end

_bubble_norm(e) = max(abs(e.F[1]), abs(e.F[2]))

function _jacobian_column(plus, minus, current, step, fallback)
    if plus !== nothing && minus !== nothing
        return ((plus.F[1] - minus.F[1]) / (2 * step),
                (plus.F[2] - minus.F[2]) / (2 * step))
    elseif plus !== nothing
        return ((plus.F[1] - current.F[1]) / step,
                (plus.F[2] - current.F[2]) / step)
    elseif minus !== nothing
        return ((current.F[1] - minus.F[1]) / step,
                (current.F[2] - minus.F[2]) / step)
    end
    return fallback
end

function _bubble_newton(u, v, T, x, p, qL, intervalsL, maxiter, tol)
    current = _try_bubble(u, v, T, x, p, qL, intervalsL)
    current === nothing && return nothing
    step = 2.0e-4
    for iteration in 1:maxiter
        residual = _bubble_norm(current)
        residual <= tol && return (state=current, iterations=iteration - 1)

        plusP = _try_bubble(u + step, v, T, x, p, qL, intervalsL)
        minusP = _try_bubble(u - step, v, T, x, p, qL, intervalsL)
        plusY = _try_bubble(u, v + step, T, x, p, qL, intervalsL)
        minusY = _try_bubble(u, v - step, T, x, p, qL, intervalsL)
        jp = _jacobian_column(plusP, minusP, current, step, (-1.0, -1.0))
        y1 = current.y[1]
        jy = _jacobian_column(plusY, minusY, current, step, (y1 - 1, y1))

        determinant = jp[1] * jy[2] - jy[1] * jp[2]
        scale = max(1.0, abs(jp[1] * jy[2]), abs(jy[1] * jp[2]))
        f1, f2 = current.F
        if isfinite(determinant) && abs(determinant) > 1.0e-11 * scale
            du = (-f1 * jy[2] + jy[1] * f2) / determinant
            dv = (jp[2] * f1 - jp[1] * f2) / determinant
        else
            du = current.y[1] * f1 + current.y[2] * f2
            dv = f1 - f2
        end
        all(isfinite, (du, dv)) || return nothing
        limiter = max(1.0, abs(du) / 1.5, abs(dv) / 4.0)
        du /= limiter
        dv /= limiter

        accepted = false
        damping = 1.0
        for trial in 1:16
            unew = u + damping * du
            vnew = v + damping * dv
            candidate = _try_bubble(unew, vnew, T, x, p, qL, intervalsL)
            if candidate !== nothing &&
               (_bubble_norm(candidate) < residual * (1 - 1.0e-4 * damping) ||
                _bubble_norm(candidate) <= tol)
                u, v = unew, vnew
                current = candidate
                accepted = true
                break
            end
            damping /= 2
        end
        accepted || return nothing
    end
    _bubble_norm(current) <= tol &&
        return (state=current, iterations=maxiter)
    return nothing
end

function _logsum2(a, b)
    largest = max(a, b)
    return largest + log(exp(a - largest) + exp(b - largest))
end

function _add_base!(bases, logP, logit)
    if isfinite(logP) && isfinite(logit) &&
       abs(logP) < 640 && abs(logit) < 640
        push!(bases, (Float64(logP), Float64(logit)))
    end
    return nothing
end

function _density_base!(bases, eta, T, x, p, q)
    eos = _core(eta, q)
    rho = eta / q.eta_per_rho
    mu = _chemical(T, rho, x, p, eos.a, eos.Z)
    l1 = log(x[1]) + mu[1] + log(rho * R * T)
    l2 = log(x[2]) + mu[2] + log(rho * R * T)
    _add_base!(bases, _logsum2(l1, l2), l1 - l2)
    return nothing
end

function _bubble_failure(message)
    return (
        P_Pa=NaN, y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message
    )
end

function _bubble_success(result)
    e = result.state
    return (
        P_Pa=e.P, y_vapor=e.y,
        rho_liquid_mol_m3=e.rhol, rho_vapor_mol_m3=e.rhov,
        converged=true, residual=_bubble_norm(e),
        iterations=result.iterations
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij; maxiter=60, tol=1e-9)

Solve binary isothermal vapor-liquid equilibrium using pressure and vapor
log-odds as unknowns. Both component fugacities must agree. Input endpoint
compositions are treated as pure-fluid saturation.

On numerical failure or absence of a resolved two-phase solution, return
converged=false, a message, and NaN-valued result fields. Invalid inputs throw
ArgumentError. This is a bubble calculation, not a general multiphase flash.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij; maxiter=60, tol=1.0e-9)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _masses(molar_mass_g_mol, 2)
    maxiter isa Integer && maxiter > 0 ||
        throw(ArgumentError("maxiter must be a positive integer"))
    tolerance = _positive(tol, "bubble tolerance")

    qL = _prepare(T, x, p)
    intervalsL = _intervals(qL)
    if x[1] == 0 || x[2] == 0
        saturation = _saturation(qL, intervalsL)
        saturation === nothing &&
            return _bubble_failure("no distinct pure-fluid saturation solution found")
        return (
            P_Pa=saturation.P, y_vapor=copy(x),
            rho_liquid_mol_m3=saturation.rhol,
            rho_vapor_mol_m3=saturation.rhov,
            converged=true, residual=saturation.residual, iterations=0
        )
    end

    bases = Tuple{Float64,Float64}[]

    # A dense-liquid chemical-potential estimate gives ideal-vapor fugacities.
    # It is only an initial guess; all returned states satisfy the full EOS.
    if length(intervalsL) >= 2
        bottom = _reduced_pressure(last(intervalsL)[1], qL)
        probe = max(1.0e-8, bottom + 1.0e-6 * max(1.0, abs(bottom)))
        eta = _root_on(qL, probe, last(intervalsL))
        eta !== nothing && _density_base!(bases, eta, T, x, p, qL)
    else
        for eta in (0.25, 0.40, 0.55)
            _density_base!(bases, eta, T, x, p, qL)
        end
    end

    # Parameterized pure-fluid saturation estimates supply another start.
    # For a supercritical component the expression below is only a seed.
    logPs = zeros(2)
    for i in 1:2
        pure = Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
        qi = _prepare(T, [1.0], pure)
        sat = _saturation(qi, _intervals(qi))
        if sat === nothing
            temperature_seed = p.epsilon[i] * (0.70 + 0.55 * p.m[i])
            logPs[i] = log(R * T / qi.eta_per_rho) + log(0.03) +
                       5 * (1 - temperature_seed / T)
        else
            logPs[i] = log(sat.P)
        end
    end
    l1 = log(x[1]) + logPs[1]
    l2 = log(x[2]) + logPs[2]
    _add_base!(bases, _logsum2(l1, l2), l1 - l2)

    for (u, v) in bases
        for shift in (0.0, -1.2, 1.2, -2.5, 2.5)
            result = _bubble_newton(u + shift, v, T, x, p, qL,
                                    intervalsL, maxiter, tolerance)
            result !== nothing && return _bubble_success(result)
        end
    end
    # Composition restarts help when nonideality invalidates a Raoult-like seed.
    if !isempty(bases)
        u, v = last(bases)
        for vnew in (v - 3.0, v + 3.0, 0.0)
            for shift in (-2.0, 0.0, 2.0)
                result = _bubble_newton(u + shift, vnew, T, x, p, qL,
                                        intervalsL, maxiter, tolerance)
                result !== nothing && return _bubble_success(result)
            end
        end
    end
    return _bubble_failure(
        "no separated bubble solution converged; the state may be outside " *
        "the vapor-liquid region or too close to a critical endpoint"
    )
end

end