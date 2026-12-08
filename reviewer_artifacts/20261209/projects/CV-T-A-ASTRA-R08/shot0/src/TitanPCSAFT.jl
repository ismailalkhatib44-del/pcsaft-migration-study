module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const ETA_MAX = (pi / (3 * sqrt(2.0))) * (1 - 1.0e-10)
const CS_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1. Rows correspond to powers 0:6.
const AC = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const BC = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v > 0 || throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _vector(value, label)
    value isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    all(t -> t isa Real, value) || throw(ArgumentError("$label must be real"))
    v = collect(Float64.(value))
    all(isfinite, v) || throw(ArgumentError("$label contains nonfinite values"))
    return v
end

function _parameters(T, x, m, sigma, epsilon, kij)
    t = _positive(T, "temperature")
    xc = _vector(x, "composition")
    n = length(xc)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    all(t -> t >= 0, xc) || throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xc)
    sx > 0 && abs(sx - 1) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xc ./= sx

    mc = _vector(m, "segment numbers")
    sc = _vector(sigma, "segment diameters")
    ec = _vector(epsilon, "segment energies")
    for (a, label) in ((mc, "m"), (sc, "sigma_A"), (ec, "epsilon_K"))
        length(a) == n || throw(DimensionMismatch("$label and composition differ in length"))
        all(t -> t > 0, a) || throw(ArgumentError("$label must be positive"))
    end

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be n by n"))
    all(t -> t isa Real, kij) || throw(ArgumentError("kij must be real"))
    kc = Matrix{Float64}(kij)
    all(isfinite, kc) || throw(ArgumentError("kij contains nonfinite values"))
    for i in 1:n
        abs(kc[i, i]) <= 1.0e-12 || throw(ArgumentError("kij must have zero diagonal"))
        for j in 1:n
            abs(kc[i, j] - kc[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    kc = (kc + transpose(kc)) / 2
    for i in 1:n
        kc[i, i] = 0.0
    end
    return t, xc, mc, sc, ec, kc
end

function _masses(masses, n)
    mw = _vector(masses, "molar masses")
    length(mw) == n || throw(DimensionMismatch("molar masses and composition differ in length"))
    all(t -> t > 0, mw) || throw(ArgumentError("molar masses must be positive"))
    return mw
end

# This internal function deliberately does not normalize x: independent
# composition derivatives in Appendix A.33 require unconstrained coordinates.
# It is analytic for real or complex T and x within the physical domain.
function _prepare(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1 - 0.12 * exp(-3 * epsilon[i] / T)) for i in 1:n]
    s0 = sum(x[i] * m[i] for i in 1:n)
    s1 = sum(x[i] * m[i] * d[i] for i in 1:n)
    s2 = sum(x[i] * m[i] * d[i]^2 for i in 1:n)
    s3 = sum(x[i] * m[i] * d[i]^3 for i in 1:n)
    f1 = (s0 - 1) / s0
    f2 = f1 * (s0 - 2) / s0
    ac = ntuple(i -> AC[i][1] + f1 * AC[i][2] + f2 * AC[i][3], 7)
    bc = ntuple(i -> BC[i][1] + f1 * BC[i][2] + f2 * BC[i][3], 7)

    mix1 = zero(T + s0)
    mix2 = zero(T + s0)
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2
        eij = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        mix1 += weight * eij
        mix2 += weight * eij^2
    end
    vfac = (pi / 6) * N_A * ANGSTROM3 * s3
    return (; x, m, d, mbar=s0, s0, s1, s2, s3, ac, bc, mix1, mix2, vfac)
end

# Returns reduced residual Helmholtz energy a=Ares/(RT), and TOTAL Z.
# The hard-sphere expression is rearranged using moment ratios to retain
# its continuous zero-density limit without divisions by density.
function _az(eta, q)
    u = 1 - eta
    z2 = eta * q.s2 / q.s3
    r1 = q.s1 * q.s2 / (q.s0 * q.s3)
    r2 = q.s2^3 / (q.s0 * q.s3^2)

    ahs = 3 * eta * r1 / u + eta * r2 / u^2 + (r2 - 1) * log1p(-eta)
    zhs = eta / u + 3 * eta * r1 / u^2 + eta^2 * (3 - eta) * r2 / u^3
    ahc = q.mbar * ahs
    zhc = q.mbar * zhs

    for i in eachindex(q.x)
        halfd = q.d[i] / 2
        gm1 = eta / u + 3 * halfd * z2 / u^2 + 2 * halfd^2 * z2^2 / u^3
        rhodg = eta / u^2 +
                halfd * (3 * z2 / u^2 + 6 * z2 * eta / u^3) +
                halfd^2 * (4 * z2^2 / u^3 + 6 * z2^2 * eta / u^4)
        weight = q.x[i] * (q.m[i] - 1)
        ahc -= weight * log1p(gm1)
        zhc -= weight * rhodg / (1 + gm1)
    end

    c1 = inv(1 + q.mbar * (8 * eta - 2 * eta^2) / u^4 +
             (1 - q.mbar) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
             (u^2 * (2 - eta)^2))
    c2 = -c1^2 * (
        q.mbar * (-4 * eta^2 + 20 * eta + 8) / u^5 +
        (1 - q.mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (u^3 * (2 - eta)^3)
    )

    i1 = zero(eta + q.mbar)
    i2 = zero(i1)
    di1 = zero(i1)
    di2 = zero(i1)
    for j in 7:-1:1
        i1 = i1 * eta + q.ac[j]
        i2 = i2 * eta + q.bc[j]
        di1 = di1 * eta + j * q.ac[j]
        di2 = di2 * eta + j * q.bc[j]
    end

    number_density_A3 = 6 * eta / (pi * q.s3)
    adisp = -2 * pi * number_density_A3 * i1 * q.mix1 -
            pi * number_density_A3 * q.mbar * c1 * i2 * q.mix2
    zdisp = -2 * pi * number_density_A3 * di1 * q.mix1 -
            pi * number_density_A3 * q.mbar * (c1 * di2 + c2 * eta * i2) * q.mix2
    return ahc + adisp, 1 + zhc + zdisp
end

function _helmholtz(T, rho, x, m, sigma, epsilon, kij)
    q = _prepare(T, x, m, sigma, epsilon, kij)
    return first(_az(rho * q.vfac, q))
end

function _pressure_eta(eta, T, q)
    _, z = _az(eta, q)
    return (R * T / q.vfac) * eta * z
end

# d(eta*Z)/deta: positive precisely when the homogeneous branch is
# mechanically stable. Complex differentiation avoids subtractive error.
function _slope(eta, q)
    e = complex(eta, CS_STEP)
    _, z = _az(e, q)
    return imag(e * z) / CS_STEP
end

function _bisect(f, left, right; ftol=0.0)
    a, b = Float64(left), Float64(right)
    fa, fb = f(a), f(b)
    isfinite(fa) && isfinite(fb) || throw(ErrorException("nonfinite root bracket"))
    abs(fa) <= ftol && return a
    abs(fb) <= ftol && return b
    signbit(fa) != signbit(fb) || throw(ArgumentError("root is not bracketed"))
    best, bestf = abs(fa) < abs(fb) ? (a, abs(fa)) : (b, abs(fb))
    for iteration in 1:110
        c = a + (b - a) / 2
        (c == a || c == b) && break
        fc = f(c)
        isfinite(fc) || throw(ErrorException("nonfinite value inside root bracket"))
        if abs(fc) < bestf
            best, bestf = c, abs(fc)
        end
        abs(fc) <= ftol && return c
        if signbit(fa) != signbit(fc)
            b, fb = c, fc
        else
            a, fa = c, fc
        end
    end
    return best
end

function _golden_minimum(f, a, b)
    ratio = (sqrt(5.0) - 1) / 2
    c, d = b - ratio * (b - a), a + ratio * (b - a)
    fc, fd = f(c), f(d)
    for iteration in 1:48
        if fc < fd
            b, d, fd = d, c, fc
            c = b - ratio * (b - a)
            fc = f(c)
        else
            a, c, fc = c, d, fd
            d = a + ratio * (b - a)
            fd = f(d)
        end
    end
    return fc < fd ? c : d
end

function _deduplicate(values; tolerance=2.0e-11)
    sort!(values)
    out = Float64[]
    for v in values
        if isempty(out) || abs(v - out[end]) > tolerance
            push!(out, v)
        end
    end
    return out
end

# Locate spinodals first, then solve pressure on monotone intervals.
# Refined local extrema of the slope help resolve narrow critical loops.
function _spinodals(q)
    grid = sort!(unique!(vcat(
        collect(range(0.0, ETA_MAX; length=513)),
        10.0 .^ collect(range(-14.0, -2.0; length=97)),
    )))
    slope = [_slope(e, q) for e in grid]
    additions = Float64[]
    for i in 2:(length(grid) - 1)
        all(isfinite, (slope[i-1], slope[i], slope[i+1])) || continue
        if 0 < slope[i] < min(slope[i-1], slope[i+1])
            e = _golden_minimum(t -> _slope(t, q), grid[i-1], grid[i+1])
            _slope(e, q) < 0 && push!(additions, e)
        elseif max(slope[i-1], slope[i+1]) < slope[i] < 0
            e = _golden_minimum(t -> -_slope(t, q), grid[i-1], grid[i+1])
            _slope(e, q) > 0 && push!(additions, e)
        end
    end
    if !isempty(additions)
        grid = sort!(unique!(vcat(grid, additions)))
        slope = [_slope(e, q) for e in grid]
    end
    roots = Float64[]
    for i in 1:(length(grid) - 1)
        a, b = slope[i], slope[i+1]
        isfinite(a) && isfinite(b) || continue
        if a == 0
            push!(roots, grid[i])
        elseif signbit(a) != signbit(b)
            push!(roots, _bisect(e -> _slope(e, q), grid[i], grid[i+1]; ftol=1.0e-13))
        end
    end
    return _deduplicate(roots)
end

function _density_roots(T, P, q; spinodals=nothing)
    sp = spinodals === nothing ? _spinodals(q) : spinodals
    edges = vcat(0.0, sp, ETA_MAX)
    roots = Float64[]
    f(e) = _pressure_eta(e, T, q) - P
    for i in 1:(length(edges) - 1)
        lo, hi = edges[i], edges[i+1]
        flo, fhi = f(lo), f(hi)
        isfinite(flo) && isfinite(fhi) || continue
        if flo == 0 || fhi == 0 || signbit(flo) != signbit(fhi)
            e = _bisect(f, lo, hi; ftol=max(1.0e-8, abs(P) * 2.0e-12))
            if e > 0 && _slope(e, q) > 0 &&
               abs(f(e)) <= max(2.0e-5, abs(P) * 2.0e-8)
                push!(roots, e)
            end
        end
    end
    return _deduplicate(roots)
end

function _chemical(T, rho, x, m, sigma, epsilon, kij; prepared=nothing)
    q = prepared === nothing ? _prepare(T, x, m, sigma, epsilon, kij) : prepared
    a, z = _az(rho * q.vfac, q)
    ax = zeros(length(x))
    for i in eachindex(x)
        xc = ComplexF64.(x)
        xc[i] += complex(0.0, CS_STEP)
        ax[i] = imag(_helmholtz(T, rho, xc, m, sigma, epsilon, kij)) / CS_STEP
    end
    meanax = sum(x .* ax)
    mu = [a + z - 1 + ax[i] - meanax for i in eachindex(x)]
    return a, z, mu
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous state at fixed molar density. Pressure is in Pa,
Ares is in J/mol, and Z includes the ideal-gas contribution. Zero density
is accepted as the continuous ideal-gas limit. Negative calculated
pressures are retained; this interface does not select a stable phase.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, x, m, sigma, epsilon, k = _parameters(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("molar density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    q = _prepare(T, x, m, sigma, epsilon, k)
    eta = rho * q.vfac
    eta < ETA_MAX || throw(DomainError(eta, "packing fraction exceeds the physical search domain"))
    a, z = _az(eta, q)
    P = rho * R * T * z
    A = R * T * a
    good = all(isfinite, (P, z, A))
    return (; P_Pa=P, Z=z, Ares_J_mol=A, converged=good, eta,
            mechanically_stable=_slope(eta, q) > 0)
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN, Ares_J_mol=NaN,
        Hres_J_mol=NaN, Sres_J_mol_K=NaN, Sres_PT_J_mol_K=NaN,
        lnphi=fill(NaN, n), phi=fill(NaN, n), converged=false,
        message=message,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Select the lowest-density ("vapor"), highest-density ("liquid"), or
lowest homogeneous Gibbs-energy ("stable") mechanically stable root.

Sres_J_mol_K follows the supplied public reference: residual entropy
relative to the ideal gas at the same T and density. Sres_PT_J_mol_K
additionally supplies the same-T,P residual entropy of Appendix A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, x, m, sigma, epsilon, k = _parameters(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    mw = _masses(molar_mass_g_mol, length(x))
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    q = _prepare(T, x, m, sigma, epsilon, k)
    roots = _density_roots(T, P, q)
    isempty(roots) && return _state_failure(length(x), "No mechanically stable pressure root found")
    e = first(roots)
    if ph == "liquid"
        e = last(roots)
    elseif ph == "stable"
        bestg = Inf
        for candidate in roots
            a, z = _az(candidate, q)
            z > 0 || continue
            g = a + z - 1 - log(z)
            if g < bestg
                bestg, e = g, candidate
            end
        end
    end

    rho = e / q.vfac
    a, z, mu = _chemical(T, rho, x, m, sigma, epsilon, k; prepared=q)
    z > 0 || return _state_failure(length(x), "Selected root has nonpositive compressibility")
    aT = imag(_helmholtz(complex(T, CS_STEP), rho, x, m, sigma, epsilon, k)) / CS_STEP
    A = R * T * a
    H = R * T * (-T * aT + z - 1)
    Srho = -R * (a + T * aT)
    SPT = Srho + R * log(z)
    lnphi = mu .- log(z)
    calculated_pressure = rho * R * T * z
    residual = calculated_pressure - P
    good = all(isfinite, (rho, z, A, H, Srho, SPT)) && all(isfinite, lnphi) &&
           abs(residual) <= 2.0e-5 + 5.0e-8 * P
    return (
        rho_mol_m3=rho, rho_kg_m3=rho * sum(x .* mw) / 1000,
        Z=z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=Srho,
        Sres_PT_J_mol_K=SPT, lnphi=lnphi, phi=exp.(lnphi),
        mu_res_over_RT=mu, eta=e, P_Pa=calculated_pressure,
        pressure_residual_Pa=residual, root_count=length(roots),
        converged=good, phase=ph,
        message=good ? "converged" : "Final pressure or finiteness check failed",
    )
end

_logistic(z) = z >= 0 ? inv(1 + exp(-z)) : exp(z) / (1 + exp(z))
_logit(x) = log(x) - log1p(-x)

# Bubble calculations use chemical potentials at fixed densities. The ideal
# term is log(rho*x), so no logarithm of a negative trial pressure is needed.
# Unknowns are log(rhoL), log(rhoV), and logit(y1).
function _bubble_evaluation(z, T, x, m, sigma, epsilon, k, qL)
    all(isfinite, z) || return nothing
    abs(z[1]) < 700 && abs(z[2]) < 700 || return nothing
    rhoL, rhoV = exp(z[1]), exp(z[2])
    rhoL > rhoV * (1 + 1.0e-7) || return nothing
    y1 = _logistic(z[3])
    0 < y1 < 1 || return nothing
    y = [y1, 1 - y1]
    qV = _prepare(T, y, m, sigma, epsilon, k)
    etaL, etaV = rhoL * qL.vfac, rhoV * qV.vfac
    0 < etaL < ETA_MAX && 0 < etaV < ETA_MAX || return nothing
    _, zL, muL = _chemical(T, rhoL, x, m, sigma, epsilon, k; prepared=qL)
    _, zV, muV = _chemical(T, rhoV, y, m, sigma, epsilon, k; prepared=qV)
    ratio = rhoV / rhoL
    F = [
        zL - ratio * zV,
        log(rhoL / rhoV) + log(x[1]) - log(y[1]) + muL[1] - muV[1],
        log(rhoL / rhoV) + log(x[2]) - log(y[2]) + muL[2] - muV[2],
    ]
    all(isfinite, F) || return nothing
    return (; F, rhoL, rhoV, y, etaL, etaV, qV,
            PL=rhoL * R * T * zL, PV=rhoV * R * T * zV)
end

function _bubble_newton(seed, T, x, m, sigma, epsilon, k, qL)
    z = copy(seed)
    for iteration in 1:120
        current = _bubble_evaluation(z, T, x, m, sigma, epsilon, k, qL)
        current === nothing && return nothing
        maximum(abs, current.F) < 1.0e-10 && return current
        merit = sum(abs2, current.F)
        J = zeros(3, 3)
        h = 1.0e-5
        for j in 1:3
            zp, zm = copy(z), copy(z)
            zp[j] += h
            zm[j] -= h
            plus = _bubble_evaluation(zp, T, x, m, sigma, epsilon, k, qL)
            minus = _bubble_evaluation(zm, T, x, m, sigma, epsilon, k, qL)
            (plus === nothing || minus === nothing) && return nothing
            J[:, j] = (plus.F - minus.F) / (2 * h)
        end
        all(isfinite, J) || return nothing
        accepted = false
        for damping in (0.0, 1.0e-6, 1.0e-3, 0.1, 10.0)
            step = try
                if damping == 0
                    -(J \ current.F)
                else
                    -((transpose(J) * J + damping * I) \ (transpose(J) * current.F))
                end
            catch
                continue
            end
            all(isfinite, step) || continue
            scale = max(1.0, abs(step[1]) / 0.7, abs(step[2]) / 1.2, abs(step[3]) / 2.5)
            step ./= scale
            factor = 1.0
            for backtrack in 1:20
                trialz = z + factor * step
                trial = _bubble_evaluation(trialz, T, x, m, sigma, epsilon, k, qL)
                if trial !== nothing && sum(abs2, trial.F) < merit * (1 - 1.0e-4 * factor)
                    z = trialz
                    accepted = true
                    break
                end
                factor /= 2
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _verified_bubble(candidate, T, qL, spL)
    candidate === nothing && return false
    c = candidate
    P = (c.PL + c.PV) / 2
    isfinite(P) && P > 0 || return false
    c.rhoL > c.rhoV * (1 + 1.0e-5) || return false
    abs(c.PL - c.PV) <= max(1.0e-3, 1.0e-7 * P) || return false
    maximum(abs, c.F[2:3]) < 1.0e-8 || return false
    _slope(c.etaL, qL) > 0 && _slope(c.etaV, c.qV) > 0 || return false

    # Exclude convergence to intermediate-density or homogeneous solutions.
    rL = _density_roots(T, P, qL; spinodals=spL)
    rV = _density_roots(T, P, c.qV)
    isempty(rL) && return false
    isempty(rV) && return false
    abs(last(rL) / qL.vfac / c.rhoL - 1) < 1.0e-5 || return false
    abs(first(rV) / c.qV.vfac / c.rhoV - 1) < 1.0e-5 || return false
    return true
end

function _bubble_failure(message)
    return (
        P_Pa=NaN, y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message,
    )
end

# Pure saturation is also used at the endpoints of a binary liquid curve.
function _pure_saturation(T, m, sigma, epsilon)
    x, k = [1.0], zeros(1, 1)
    q = _prepare(T, x, [m], [sigma], [epsilon], k)
    sp = _spinodals(q)
    length(sp) >= 2 || return nothing
    pressures = [_pressure_eta(e, T, q) for e in sp]
    pmax = maximum(pressures)
    pmax > 0 || return nothing
    pmin = max(0.0, minimum(pressures))
    lo = max(pmax * 1.0e-12, pmin + pmax * 1.0e-10)
    hi = pmax * (1 - 1.0e-10)
    lo < hi || return nothing

    function coexistence(P)
        roots = _density_roots(T, P, q; spinodals=sp)
        length(roots) >= 2 || return nothing
        ev, el = first(roots), last(roots)
        el > ev * (1 + 1.0e-5) || return nothing
        av, zv = _az(ev, q)
        al, zl = _az(el, q)
        # Equality of full chemical potentials; ideal density terms included.
        f = al + zl - av - zv + log(el / ev)
        return (; f, rhoL=el / q.vfac, rhoV=ev / q.vfac)
    end

    grid = sort!(unique!(vcat(
        exp.(collect(range(log(lo), log(hi); length=100))),
        collect(range(lo, hi; length=100)),
    )))
    previous = nothing
    previousP = NaN
    for P in grid
        c = coexistence(P)
        c === nothing && continue
        if abs(c.f) < 1.0e-10
            return (; P, rhoL=c.rhoL, rhoV=c.rhoV)
        end
        if previous !== nothing && signbit(previous.f) != signbit(c.f)
            f(p) = begin
                result = coexistence(p)
                result === nothing && throw(ErrorException("Saturation bracket lost its two roots"))
                result.f
            end
            psat = _bisect(f, previousP, P; ftol=1.0e-10)
            final = coexistence(psat)
            final === nothing && return nothing
            abs(final.f) < 1.0e-7 || return nothing
            return (; P=psat, rhoL=final.rhoL, rhoV=final.rhoV)
        end
        previous, previousP = c, P
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid equilibrium at specified liquid
composition. A damped density/composition Newton method enforces equal
pressures and component fugacities. Distinct, mechanically stable phase
roots are required. Failure returns converged=false and NaN outputs.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    T, x, m, sigma, epsilon, k = _parameters(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)

    if x[1] == 0 || x[2] == 0
        i = x[1] == 0 ? 2 : 1
        sat = _pure_saturation(T, m[i], sigma[i], epsilon[i])
        sat === nothing && return _bubble_failure("No distinct pure-component saturation phases found")
        return (
            P_Pa=sat.P, y_vapor=copy(x),
            rho_liquid_mol_m3=sat.rhoL, rho_vapor_mol_m3=sat.rhoV,
            converged=true, message="converged at a pure-component endpoint",
        )
    end

    qL = _prepare(T, x, m, sigma, epsilon, k)
    spL = _spinodals(qL)
    zero_roots = _density_roots(T, 0.0, qL; spinodals=spL)
    etas = Float64[]
    if !isempty(zero_roots) && last(zero_roots) > 0.02
        push!(etas, last(zero_roots))
    end
    if !isempty(spL)
        push!(etas, min(0.65, last(spL) + 0.04))
    end
    append!(etas, [0.40, 0.35, 0.45, 0.55, 0.25])
    etas = unique(etas)
    seeds = Vector{Vector{Float64}}()

    # Liquid chemical potentials provide parameter-dependent ideal-vapor
    # estimates. No critical-property correlations or reference cases enter.
    for eta in etas
        rhoL = eta / qL.vfac
        _, _, mu = _chemical(T, rhoL, x, m, sigma, epsilon, k; prepared=qL)
        all(isfinite, mu) || continue
        weights = log.(x) .+ mu
        wmax = maximum(weights)
        w = exp.(weights .- wmax)
        logsum = wmax + log(sum(w))
        y1 = clamp(w[1] / sum(w), 1.0e-10, 1 - 1.0e-10)
        logrv = clamp(log(rhoL) + logsum, log(rhoL) - 18, log(rhoL) + log(0.35))
        push!(seeds, [log(rhoL), logrv, _logit(y1)])
        push!(seeds, [log(rhoL), log(rhoL * 0.03), _logit(y1)])
    end

    # Symmetric additional starts cover either ordering of volatility.
    for eta in (0.40, 0.30), shift in (-4.0, -2.0, 0.0, 2.0, 4.0), ratio in (0.03, 0.15)
        rhoL = eta / qL.vfac
        push!(seeds, [log(rhoL), log(rhoL * ratio), _logit(x[1]) + shift])
    end

    for seed in seeds
        candidate = _bubble_newton(seed, T, x, m, sigma, epsilon, k, qL)
        if _verified_bubble(candidate, T, qL, spL)
            c = candidate
            return (
                P_Pa=(c.PL + c.PV) / 2,
                y_vapor=c.y,
                rho_liquid_mol_m3=c.rhoL,
                rho_vapor_mol_m3=c.rhoV,
                pressure_residual_Pa=c.PL - c.PV,
                chemical_potential_residual=c.F[2:3],
                converged=true, message="converged",
            )
        end
    end
    return _bubble_failure("No distinct stable vapor-liquid solution converged from the bounded starts")
end

end