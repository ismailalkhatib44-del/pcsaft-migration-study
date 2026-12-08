module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_LIMIT = ETA_MAX * (1.0 - 1.0e-12)
const COMPLEX_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1. Indices correspond to powers 0:6.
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

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _scalar(value, label; allowzero=false)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) || throw(ArgumentError("$label must be finite"))
    if allowzero
        v >= 0.0 || throw(ArgumentError("$label must be nonnegative"))
    else
        v > 0.0 || throw(ArgumentError("$label must be positive"))
    end
    return v
end

function _vector(values, n, label; allowzero=false)
    values isa AbstractVector ||
        throw(ArgumentError("$label must be a vector"))
    length(values) == n ||
        throw(DimensionMismatch("$label must have length $n"))
    return [_scalar(v, label; allowzero=allowzero) for v in values]
end

function _composition(x, n)
    xx = _vector(x, n, "composition"; allowzero=true)
    s = sum(xx)
    s > 0.0 || throw(ArgumentError("composition cannot be all zero"))
    abs(s - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xx ./ s
end

function _inputs(T, x, m, sigma, epsilon, kij)
    t = _scalar(T, "temperature")
    m isa AbstractVector || throw(ArgumentError("m must be a vector"))
    n = length(m)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    mm = _vector(m, n, "segment number")
    ss = _vector(sigma, n, "sigma_A")
    ee = _vector(epsilon, n, "epsilon_K"; allowzero=true)
    xx = _composition(x, n)
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an $n by $n matrix"))
    all(v -> v isa Real && isfinite(v), kij) ||
        throw(ArgumentError("kij entries must be finite and real"))
    kk = Float64.(kij)
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return t, xx, Parameters(mm, ss, ee, kk)
end

# This internal function intentionally does not normalize x. Its analytic
# continuation is used for derivatives of the Helmholtz energy.
function _context(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    xm = x .* p.m
    s0 = sum(xm)
    s1 = sum(xm .* d)
    s2 = sum(xm .* d.^2)
    s3 = sum(xm .* d.^3)
    q1 = (s0 - 1.0) / s0
    q2 = q1 * (s0 - 2.0) / s0
    aa = [A0[i] + q1 * A1[i] + q2 * A2[i] for i in 1:7]
    bb = [B0[i] + q1 * B1[i] + q2 * B2[i] for i in 1:7]
    mix1 = zero(s0 / T)
    mix2 = zero(s0 / T)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eijT = sqrt(p.epsilon[i] * p.epsilon[j]) *
               (1.0 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        mix1 += w * eijT
        mix2 += w * eijT^2
    end
    return (
        mbar=s0,
        d=d,
        chainweights=x .* (p.m .- 1.0),
        beta=s2 / s3,
        q=s1 * s2 / (s0 * s3),
        r=s2^3 / (s0 * s3^2),
        eta_factor=(pi / 6.0) * NUMBER_DENSITY_FACTOR * s3,
        number_per_eta=6.0 / (pi * s3),
        mix1=mix1,
        mix2=mix2,
        aa=aa,
        bb=bb,
    )
end

# Returns I and d(eta I)/deta, evaluated with Horner's rule.
function _polynomial(coefficients, eta)
    p = zero(eta)
    q = zero(eta)
    for i in 7:-1:1
        p = p * eta + coefficients[i]
        q = q * eta + i * coefficients[i]
    end
    return p, q
end

# Reduced residual molar Helmholtz energy and TOTAL compressibility.
# Moment ratios remove the removable singularities at zero density.
function _core(eta, c)
    u = 1.0 - eta
    zeta2 = eta * c.beta
    ahs = 3.0 * c.q * eta / u +
          c.r * eta / u^2 +
          (c.r - 1.0) * log1p(-eta)
    zhs = eta / u +
          3.0 * c.q * eta / u^2 +
          c.r * eta^2 * (3.0 - eta) / u^3

    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.d)
        h = c.d[i] / 2.0
        gm1 = eta / u + 3.0 * h * zeta2 / u^2 +
              2.0 * h^2 * zeta2^2 / u^3
        g = 1.0 + gm1
        rhodg = eta / u^2 +
                h * (3.0 * zeta2 / u^2 + 6.0 * zeta2 * eta / u^3) +
                h^2 * (4.0 * zeta2^2 / u^3 +
                       6.0 * zeta2^2 * eta / u^4)
        ahc -= c.chainweights[i] * log1p(gm1)
        zhc -= c.chainweights[i] * rhodg / g
    end

    first = (8.0 * eta - 2.0 * eta^2) / u^4
    second = (20.0 * eta - 27.0 * eta^2 +
              12.0 * eta^3 - 2.0 * eta^4) / (u^2 * (2.0 - eta)^2)
    c1 = inv(1.0 + c.mbar * first + (1.0 - c.mbar) * second)
    c2 = -c1^2 * (
        c.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
        (1.0 - c.mbar) * (2.0 * eta^3 + 12.0 * eta^2 -
                          48.0 * eta + 40.0) / (u^3 * (2.0 - eta)^3)
    )
    i1, j1 = _polynomial(c.aa, eta)
    i2, j2 = _polynomial(c.bb, eta)
    number_density = eta * c.number_per_eta
    adisp = -2.0 * pi * number_density * i1 * c.mix1 -
             pi * number_density * c.mbar * c1 * i2 * c.mix2
    zdisp = -2.0 * pi * number_density * j1 * c.mix1 -
             pi * number_density * c.mbar *
             (c1 * j2 + c2 * eta * i2) * c.mix2
    return ahc + adisp, 1.0 + zhc + zdisp
end

function _pressure_eta(T, eta, c)
    _, Z = _core(eta, c)
    return R * T * (eta / c.eta_factor) * Z
end

function _pressure_slope(T, eta, c)
    return imag(_pressure_eta(T, complex(eta, COMPLEX_STEP), c)) /
           COMPLEX_STEP
end

# mu is the residual chemical potential divided by RT.
# For a binary, a constrained composition derivative suffices:
# mu1 = a + Z - 1 + x2 da/dx1, mu2 = a + Z - 1 - x1 da/dx1.
function _chemical(T, rho, x, p, c=_context(T, x, p))
    a, Z = _core(rho * c.eta_factor, c)
    common = a + Z - 1.0
    if length(x) == 1
        return [common], a, Z
    end
    xc = ComplexF64[complex(x[1], COMPLEX_STEP),
                    complex(x[2], -COMPLEX_STEP)]
    cc = _context(T, xc, p)
    ac, _ = _core(rho * cc.eta_factor, cc)
    derivative = imag(ac) / COMPLEX_STEP
    mu = [common + x[2] * derivative,
          common - x[1] * derivative]
    return mu, a, Z
end

# Bisection uses a relative abscissa criterion, also at very low density.
function _bisect(f, lo, hi; maxiter=160)
    flo = f(lo)
    fhi = f(hi)
    isfinite(flo) && isfinite(fhi) ||
        throw(ErrorException("nonfinite value in root bracket"))
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ArgumentError("root is not bracketed"))
    for _ in 1:maxiter
        mid = lo + (hi - lo) / 2.0
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("nonfinite root iteration"))
        if fm == 0.0 || mid == lo || mid == hi
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
        if hi - lo <= 8.0e-15 * max(abs(mid), 1.0e-14)
            return lo + (hi - lo) / 2.0
        end
    end
    return lo + (hi - lo) / 2.0
end

# Locate changes in mechanical stability. A logarithmic dilute grid and
# a dense uniform grid supply brackets; roots are then refined.
function _spinodals(T, c)
    grid = sort!(unique!(vcat(
        [0.0],
        10.0 .^ collect(range(-14.0, -2.0; length=100)),
        collect(range(0.0, ETA_LIMIT; length=1201)),
    )))
    turns = Float64[]
    left = grid[1]
    fl = _pressure_slope(T, left, c)
    for right in grid[2:end]
        fr = _pressure_slope(T, right, c)
        if isfinite(fl) && isfinite(fr)
            if fr == 0.0
                push!(turns, right)
            elseif fl != 0.0 && signbit(fl) != signbit(fr)
                root = _bisect(e -> _pressure_slope(T, e, c), left, right)
                push!(turns, root)
            end
        end
        left = right
        fl = fr
    end
    sort!(turns)
    result = Float64[]
    for e in turns
        if 0.0 < e < ETA_LIMIT &&
           (isempty(result) || abs(e - result[end]) > 1.0e-11)
            push!(result, e)
        end
    end
    return result
end

function _roots_context(T, P, c, turns)
    edges = vcat(0.0, turns, ETA_LIMIT)
    roots = Float64[]
    for j in 1:(length(edges) - 1)
        lo, hi = edges[j], edges[j + 1]
        _pressure_slope(T, (lo + hi) / 2.0, c) > 0.0 || continue
        flo = _pressure_eta(T, lo, c) - P
        fhi = _pressure_eta(T, hi, c) - P
        isfinite(flo) && isfinite(fhi) || continue
        if flo == 0.0
            eta = lo
        elseif fhi == 0.0
            eta = hi
        elseif signbit(flo) != signbit(fhi)
            eta = _bisect(e -> _pressure_eta(T, e, c) - P, lo, hi)
        else
            continue
        end
        eta > 0.0 || continue
        _pressure_slope(T, eta, c) > 0.0 || continue
        rho = eta / c.eta_factor
        if isfinite(rho) && rho > 0.0 &&
           (isempty(roots) || abs(rho - roots[end]) > 1.0e-9 * rho)
            push!(roots, rho)
        end
    end
    return roots
end

function _density_roots(T, P, x, p)
    c = _context(T, x, p)
    roots = _roots_context(T, P, c, _spinodals(T, c))
    return roots, c
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous non-associating PC-SAFT EOS at fixed molar
density. Zero density is allowed and returns the ideal-gas limit.
Ares is relative to an ideal gas at the same temperature and density.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _scalar(rho_mol_m3, "molar density"; allowzero=true)
    c = _context(T, xx, p)
    eta = rho * c.eta_factor
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the supported fluid domain"))
    a, Z = _core(eta, c)
    P = rho * R * T * Z
    good = all(isfinite, (P, a, Z))
    return (
        P_Pa=P,
        Z=Z,
        Ares_J_mol=R * T * a,
        converged=good,
        eta=eta,
    )
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN, Ures_J_mol=NaN, Gres_J_mol=NaN,
        lnphi=fill(NaN, n), phi=fill(NaN, n),
        converged=false, pressure_residual=Inf, message=message,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

phase is "vapor", "liquid", or "stable". Vapor/liquid select the lowest/
highest mechanically stable density root. Stable minimizes Gibbs energy
among homogeneous density roots at the specified composition.

Sres_J_mol_K uses the fixed-density ideal reference of the supplied public
table. Sres_TP_J_mol_K additionally provides the same-T,P ideal reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _scalar(P_Pa, "pressure")
    mass = _vector(molar_mass_g_mol, length(xx), "molar mass")
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots, c = _density_roots(T, P, xx, p)
    isempty(roots) &&
        return _state_failure(length(xx), "no mechanically stable density root found")

    if ph == "vapor"
        rho = first(roots)
    elseif ph == "liquid"
        rho = last(roots)
    else
        energies = Float64[]
        for rr in roots
            aa, zz = _core(rr * c.eta_factor, c)
            push!(energies, zz > 0.0 ? aa + zz - 1.0 - log(zz) : Inf)
        end
        rho = roots[argmin(energies)]
    end

    mu, a, Z = _chemical(T, rho, xx, p, c)
    Z > 0.0 ||
        return _state_failure(length(xx), "selected density has nonpositive pressure")
    ct = _context(complex(T, COMPLEX_STEP), xx, p)
    at, _ = _core(rho * ct.eta_factor, ct)
    aT = imag(at) / COMPLEX_STEP

    lnphi = mu .- log(Z)
    A = R * T * a
    U = -R * T^2 * aT
    H = U + R * T * (Z - 1.0)
    S = R * (-a - T * aT)
    STP = S + R * log(Z)
    G = R * T * (a + Z - 1.0 - log(Z))
    residual = abs(rho * R * T * Z - P) / P
    good = all(isfinite, (rho, Z, A, U, H, S, STP, G)) &&
           all(isfinite, lnphi) && residual <= 1.0e-7
    return (
        rho_mol_m3=rho,
        rho_kg_m3=rho * sum(xx .* mass) * 1.0e-3,
        Z=Z,
        Ares_J_mol=A,
        Hres_J_mol=H,
        Sres_J_mol_K=S,
        Sres_TP_J_mol_K=STP,
        Ures_J_mol=U,
        Gres_J_mol=G,
        lnphi=lnphi,
        phi=exp.(lnphi),
        converged=good,
        pressure_residual=residual,
        density_roots_mol_m3=roots,
        message=good ? "converged" : "state failed its numerical residual check",
    )
end

# Congruent coexistence at fixed composition. For a pure fluid this is
# saturation; for a mixture it is used only to generate initial guesses.
function _congruent_coexistence(T, c, turns)
    length(turns) >= 2 || return nothing
    pmax = _pressure_eta(T, first(turns), c)
    pmin = _pressure_eta(T, last(turns), c)
    isfinite(pmax) && isfinite(pmin) || return nothing
    pmax > max(pmin, 0.0) || return nothing
    lo = max(pmax * 1.0e-9, pmin + 1.0e-9 * (pmax - pmin))
    hi = pmax - 1.0e-9 * (pmax - max(pmin, 0.0))
    0.0 < lo < hi || return nothing

    function difference(P)
        roots = _roots_context(T, P, c, turns)
        length(roots) >= 2 || return NaN
        rv, rl = first(roots), last(roots)
        av, _ = _core(rv * c.eta_factor, c)
        al, _ = _core(rl * c.eta_factor, c)
        zv = P / (rv * R * T)
        zl = P / (rl * R * T)
        return al + zl - log(zl) - av - zv + log(zv)
    end

    # Usually the endpoints bracket saturation. The extra grid also
    # handles a failed endpoint very close to a spinodal.
    grid = exp.(collect(range(log(lo), log(hi); length=65)))
    prevP = grid[1]
    prevF = difference(prevP)
    for P in grid[2:end]
        f = difference(P)
        if isfinite(f) && isfinite(prevF) &&
           (f == 0.0 || prevF == 0.0 || signbit(f) != signbit(prevF))
            ps = if f == 0.0
                P
            elseif prevF == 0.0
                prevP
            else
                _bisect(difference, prevP, P)
            end
            rr = _roots_context(T, ps, c, turns)
            length(rr) >= 2 || return nothing
            return (P=ps, rhoL=last(rr), rhoV=first(rr))
        end
        prevP, prevF = P, f
    end
    return nothing
end

function _bubble_failure(n, message)
    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        pressure_residual=Inf,
        fugacity_residual=Inf,
        message=message,
    )
end

_logit(y) = log(y) - log1p(-y)
function _logistic(t)
    if t >= 0.0
        return inv(1.0 + exp(-t))
    else
        q = exp(t)
        return q / (1.0 + q)
    end
end

# Unknowns: log(rhoL), log(rhoV), logit(y1).
# Chemical-potential equations avoid log(P) so Newton may safely pass
# through a negative-pressure trial while seeking positive-pressure VLE.
function _bubble_trial(T, u, x, p, cL)
    all(isfinite, u) || return nothing
    abs(u[1]) < 700.0 && abs(u[2]) < 700.0 && abs(u[3]) < 35.0 ||
        return nothing
    rhoL, rhoV = exp(u[1]), exp(u[2])
    rhoL > rhoV * (1.0 + 1.0e-5) || return nothing
    y1 = _logistic(u[3])
    y = [y1, 1.0 - y1]
    all(v -> 0.0 < v < 1.0, y) || return nothing
    cV = _context(T, y, p)
    etaL, etaV = rhoL * cL.eta_factor, rhoV * cV.eta_factor
    0.0 < etaL < ETA_LIMIT && 0.0 < etaV < ETA_LIMIT || return nothing
    muL, _, zL = _chemical(T, rhoL, x, p, cL)
    muV, _, zV = _chemical(T, rhoV, y, p, cV)
    PL, PV = rhoL * R * T * zL, rhoV * R * T * zV
    f = [
        (PL - PV) / (R * T * rhoL),
        log(x[1]) + u[1] + muL[1] - log(y[1]) - u[2] - muV[1],
        log(x[2]) + u[1] + muL[2] - log(y[2]) - u[2] - muV[2],
    ]
    all(isfinite, f) && isfinite(PL) && isfinite(PV) || return nothing
    return (f=f, PL=PL, PV=PV, rhoL=rhoL, rhoV=rhoV, y=y)
end

function _accept_bubble(T, trial, x, p, iterations)
    trial.PL > 0.0 && trial.PV > 0.0 || return nothing
    P = (trial.PL + trial.PV) / 2.0
    pres = abs(trial.PL - trial.PV) / P
    fres = maximum(abs, trial.f[2:3])
    pres <= 1.0e-7 && fres <= 2.0e-8 || return nothing
    trial.rhoL > trial.rhoV * (1.0 + 1.0e-4) || return nothing

    rootsL, cL = _density_roots(T, P, x, p)
    rootsV, cV = _density_roots(T, P, trial.y, p)
    isempty(rootsL) || isempty(rootsV) || begin
        # Reject unstable roots, dense/dense solutions, and the trivial
        # same-phase solution approached from two nearby densities.
        abs(last(rootsL) / trial.rhoL - 1.0) <= 2.0e-6 || return nothing
        abs(first(rootsV) / trial.rhoV - 1.0) <= 2.0e-6 || return nothing
        _pressure_slope(T, trial.rhoL * cL.eta_factor, cL) > 0.0 ||
            return nothing
        _pressure_slope(T, trial.rhoV * cV.eta_factor, cV) > 0.0 ||
            return nothing
        return (
            P_Pa=P,
            y_vapor=trial.y,
            rho_liquid_mol_m3=trial.rhoL,
            rho_vapor_mol_m3=trial.rhoV,
            converged=true,
            pressure_residual=pres,
            fugacity_residual=fres,
            iterations=iterations,
            message="converged",
        )
    end
    return nothing
end

function _bubble_newton(T, start, x, p, cL)
    u = copy(start)
    trial = _bubble_trial(T, u, x, p, cL)
    trial === nothing && return nothing
    for iteration in 1:90
        f = trial.f
        merit = maximum(abs, f)
        if merit < 2.0e-10
            return _accept_bubble(T, trial, x, p, iteration)
        end

        J = zeros(3, 3)
        for j in 1:3
            h = 1.0e-5
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            tp = _bubble_trial(T, up, x, p, cL)
            tm = _bubble_trial(T, um, x, p, cL)
            if tp !== nothing && tm !== nothing
                J[:, j] = (tp.f .- tm.f) ./ (2.0 * h)
            elseif tp !== nothing
                J[:, j] = (tp.f .- f) ./ h
            elseif tm !== nothing
                J[:, j] = (f .- tm.f) ./ h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing

        accepted = false
        # Try Newton first, then damped least-squares directions if needed.
        for mode in 0:4
            step = try
                if mode == 0
                    -(J \ f)
                else
                    damping = 10.0^(-6.0 + 2.0 * (mode - 1))
                    -((transpose(J) * J + damping * I) \ (transpose(J) * f))
                end
            catch err
                if err isa SingularException || err isa PosDefException ||
                   err isa LAPACKException
                    continue
                end
                rethrow()
            end
            all(isfinite, step) || continue
            step ./= max(1.0, maximum(abs, step) / 2.0)
            alpha = 1.0
            for _ in 1:25
                candidate_u = u .+ alpha .* step
                candidate = _bubble_trial(T, candidate_u, x, p, cL)
                if candidate !== nothing &&
                   maximum(abs, candidate.f) < merit * (1.0 - 1.0e-4 * alpha)
                    u = candidate_u
                    trial = candidate
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid equilibrium with specified liquid
composition. Pure endpoints are supported. Returns converged=false if
a distinct, mechanically stable vapor/liquid pair cannot be verified.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    _vector(molar_mass_g_mol, length(x), "molar mass")
    cL = _context(T, x, p)
    turns = _spinodals(T, cL)
    congruent = _congruent_coexistence(T, cL, turns)

    if length(x) == 1 || any(iszero, x)
        congruent === nothing &&
            return _bubble_failure(length(x), "no pure-fluid coexistence bracket found")
        P, rhoL, rhoV = congruent.P, congruent.rhoL, congruent.rhoV
        rhoL > rhoV * (1.0 + 1.0e-4) ||
            return _bubble_failure(length(x), "coexisting densities are not distinct")
        aL, zL = _core(rhoL * cL.eta_factor, cL)
        aV, zV = _core(rhoV * cL.eta_factor, cL)
        zL > 0.0 && zV > 0.0 ||
            return _bubble_failure(length(x), "nonpositive coexistence pressure")
        pres = max(abs(rhoL * R * T * zL - P),
                   abs(rhoV * R * T * zV - P)) / P
        fres = abs(aL + zL - log(zL) - aV - zV + log(zV))
        good = pres <= 1.0e-7 && fres <= 1.0e-7
        return (
            P_Pa=P,
            y_vapor=copy(x),
            rho_liquid_mol_m3=rhoL,
            rho_vapor_mol_m3=rhoV,
            converged=good,
            pressure_residual=pres,
            fugacity_residual=fres,
            message=good ? "converged" : "pure coexistence failed residual checks",
        )
    end

    liquid_etas = Float64[]
    if congruent !== nothing
        push!(liquid_etas, congruent.rhoL * cL.eta_factor)
    end
    scaleP = R * T / cL.eta_factor
    seed_roots = _roots_context(T, max(1.0e-6, 0.005 * scaleP), cL, turns)
    if !isempty(seed_roots)
        e = last(seed_roots) * cL.eta_factor
        e > 0.15 && push!(liquid_etas, e)
    end
    if !isempty(turns)
        push!(liquid_etas, min(0.65, last(turns) + 0.025))
    end
    append!(liquid_etas, [0.35, 0.45, 0.28, 0.52, 0.60, 0.20])

    # Ideal-vapor chemical potentials provide parameter-based seeds.
    # No compound identifiers, fitted critical properties, or reference
    # state lookup tables enter this procedure.
    for etaL in unique(liquid_etas)
        0.0 < etaL < ETA_LIMIT || continue
        rhoL = etaL / cL.eta_factor
        muL, _, _ = _chemical(T, rhoL, x, p, cL)
        logq = log.(x) .+ log(rhoL) .+ muL
        all(isfinite, logq) || continue
        shift = maximum(logq)
        q = exp.(logq .- shift)
        y1 = clamp(q[1] / sum(q), 1.0e-12, 1.0 - 1.0e-12)
        y = [y1, 1.0 - y1]
        cV = _context(T, y, p)
        logrv = clamp(shift + log(sum(q)),
                      log(rhoL) - 18.0, log(rhoL) + log(0.65))
        for factor in (1.0, 0.3, 3.0)
            rhoV = min(exp(logrv) * factor, 0.7 * rhoL,
                       0.40 / cV.eta_factor)
            start = [log(rhoL), log(rhoV), _logit(y1)]
            result = _bubble_newton(T, start, x, p, cL)
            result !== nothing && return result
        end
    end

    # Broader deterministic restarts cover reversed volatility and
    # mixtures whose congruent isotherm has no van der Waals loop.
    for etaL in (0.30, 0.42, 0.54), y1 in (0.01, 0.10, 0.50, 0.90, 0.99)
        rhoL = etaL / cL.eta_factor
        y = [y1, 1.0 - y1]
        cV = _context(T, y, p)
        for ratio in (0.01, 0.10, 0.35)
            rhoV = min(ratio * rhoL, 0.35 / cV.eta_factor)
            start = [log(rhoL), log(rhoV), _logit(y1)]
            result = _bubble_newton(T, start, x, p, cL)
            result !== nothing && return result
        end
    end
    return _bubble_failure(length(x),
        "no distinct stable vapor-liquid solution passed the equilibrium checks")
end

end