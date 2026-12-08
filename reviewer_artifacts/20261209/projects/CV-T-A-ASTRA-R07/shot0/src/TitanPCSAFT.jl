module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-10
const COMPLEX_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1. Each tuple contains a0i, a1i, a2i.
const A_COEFF = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const B_COEFF = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(values, name)
    values isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("$name must contain real values"))
    v = Float64.(collect(values))
    all(isfinite, v) || throw(ArgumentError("$name must contain finite values"))
    return v
end

function _parameters(m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    n >= 1 || throw(ArgumentError("at least one component is required"))
    length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component parameter lengths must agree"))
    all(v -> v > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(v -> v isa Real && isfinite(v), kij) ||
        throw(ArgumentError("kij must contain finite real values"))
    kk = Matrix{Float64}(kij)
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return Parameters(mm, ss, ee, kk)
end

function _composition(x, n)
    xx = _vector(x, "x")
    length(xx) == n ||
        throw(ArgumentError("composition and parameter lengths must agree"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    isfinite(sx) && sx > 0.0 && abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xx ./ sx
end

function _masses(mass, n)
    mm = _vector(mass, "molar_mass_g_mol")
    length(mm) == n ||
        throw(ArgumentError("molar mass and parameter lengths must agree"))
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("molar masses must be positive"))
    return mm
end

function _phase(phase)
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return ph
end

# This internal constructor deliberately does not normalize x:
# unconstrained composition derivatives are taken at fixed molecular density.
# It accepts real or complex T and x for complex-step differentiation.
function _context(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    s0 = sum(x[i] * p.m[i] for i in 1:n)
    s1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    s2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    s3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)
    f1 = (s0 - 1.0) / s0
    f2 = f1 * (s0 - 2.0) / s0
    aa = [a[1] + f1 * a[2] + f2 * a[3] for a in A_COEFF]
    bb = [b[1] + f1 * b[2] + f2 * b[3] for b in B_COEFF]
    D1 = zero(s0 + T)
    D2 = zero(s0 + T)
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) *
              (1.0 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        D1 += weight * eij
        D2 += weight * eij^2
    end
    return (
        T=T, x=x, p=p, d=d, mbar=s0, s2=s2, s3=s3,
        q12=s1 * s2 / (s0 * s3),
        q23=s2^3 / (s0 * s3^2),
        scale=(pi / 6.0) * N_A * ANGSTROM3 * s3,
        aa=aa, bb=bb, D1=D1, D2=D2,
    )
end

function _poly(a, eta)
    v = a[end]
    for i in (length(a) - 1):-1:1
        v = v * eta + a[i]
    end
    return v
end

# Derivative of eta * polynomial(eta).
function _eta_poly_derivative(a, eta)
    v = length(a) * a[end]
    for i in (length(a) - 1):-1:1
        v = v * eta + i * a[i]
    end
    return v
end

# Reduced residual Helmholtz energy and total compressibility.
# Moment ratios remove removable zero-density singularities in A.6 and A.26.
function _eos(c, eta)
    u = 1.0 - eta
    zeta2 = eta * c.s2 / c.s3
    ahs = 3.0 * c.q12 * eta / u +
          c.q23 * eta / u^2 +
          (c.q23 - 1.0) * log1p(-eta)
    Zhs = eta / u +
          3.0 * c.q12 * eta / u^2 +
          c.q23 * eta^2 * (3.0 - eta) / u^3

    ahc = c.mbar * ahs
    Zhc = c.mbar * Zhs
    for i in eachindex(c.x)
        h = c.d[i] / 2.0
        gm1 = eta / u + 3.0 * h * zeta2 / u^2 +
              2.0 * h^2 * zeta2^2 / u^3
        rhodg = eta / u^2 +
                h * (3.0 * zeta2 / u^2 + 6.0 * zeta2 * eta / u^3) +
                h^2 * (4.0 * zeta2^2 / u^3 +
                       6.0 * zeta2^2 * eta / u^4)
        chainweight = c.x[i] * (c.p.m[i] - 1.0)
        ahc -= chainweight * log1p(gm1)
        Zhc -= chainweight * rhodg / (1.0 + gm1)
    end

    I1 = _poly(c.aa, eta)
    I2 = _poly(c.bb, eta)
    J1 = _eta_poly_derivative(c.aa, eta)
    J2 = _eta_poly_derivative(c.bb, eta)

    C1 = inv(1.0 +
             c.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
             (1.0 - c.mbar) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (u^2 * (2.0 - eta)^2))
    C2 = -C1^2 *
         (c.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
          (1.0 - c.mbar) *
          (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (u^3 * (2.0 - eta)^3))

    number_density_A3 = 6.0 * eta / (pi * c.s3)
    adisp = -2.0 * pi * number_density_A3 * I1 * c.D1 -
            pi * number_density_A3 * c.mbar * C1 * I2 * c.D2
    Zdisp = -2.0 * pi * number_density_A3 * J1 * c.D1 -
            pi * number_density_A3 * c.mbar *
            (C1 * J2 + C2 * eta * I2) * c.D2
    return (a=ahc + adisp, Z=1.0 + Zhc + Zdisp)
end

_pressure(c, eta) = (eta / c.scale) * R * c.T * _eos(c, eta).Z

function _slope(c, eta)
    return imag(_pressure(c, complex(eta, COMPLEX_STEP))) / COMPLEX_STEP
end

function _helmholtz(T, rho, x, p)
    c = _context(T, x, p)
    return _eos(c, rho * c.scale).a
end

function _lnphi(c, eta)
    s = _eos(c, eta)
    s.Z > 0.0 || throw(DomainError(s.Z, "fugacity requires positive Z"))
    rho = eta / c.scale
    derivatives = Vector{Float64}(undef, length(c.x))
    for k in eachindex(c.x)
        xc = ComplexF64.(c.x)
        xc[k] += complex(0.0, COMPLEX_STEP)
        derivatives[k] = imag(_helmholtz(c.T, rho, xc, c.p)) / COMPLEX_STEP
    end
    correction = sum(c.x .* derivatives)
    return [s.a + s.Z - 1.0 + derivatives[k] - correction - log(s.Z)
            for k in eachindex(c.x)]
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed temperature and molar density.
Density zero returns the ideal-gas limiting values. Negative pressures on
homogeneous unstable or stretched branches are returned without taking log(Z).
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    c = _context(T, xx, p)
    eta = rho * c.scale
    isfinite(eta) && 0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must lie in [0, pi/(3sqrt(2)))"))
    s = _eos(c, eta)
    P = rho * R * T * s.Z
    A = R * T * s.a
    ok = all(isfinite, (P, s.Z, A))
    return (P_Pa=P, Z=s.Z, Ares_J_mol=A, converged=ok, eta=eta)
end

# Bounded scalar bisection, used for stationary points and coexistence.
function _bisect(f, lo, hi, flo=f(lo), fhi=f(hi))
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ArgumentError("root is not bracketed"))
    for iteration in 1:100
        mid = lo + (hi - lo) / 2.0
        (mid == lo || mid == hi) && return mid
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("nonfinite value in root refinement"))
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
    end
    return lo + (hi - lo) / 2.0
end

function _golden_minimum(f, lo, hi)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a = hi - ratio * (hi - lo)
    b = lo + ratio * (hi - lo)
    fa, fb = f(a), f(b)
    for iteration in 1:48
        if fa < fb
            hi, b, fb = b, a, fa
            a = hi - ratio * (hi - lo)
            fa = f(a)
        else
            lo, a, fa = a, b, fb
            b = lo + ratio * (hi - lo)
            fb = f(b)
        end
    end
    return fa < fb ? a : b
end

# Split the isotherm at stationary pressures. The logarithmic part resolves
# dilute roots; local extremum refinement also detects narrow critical loops.
function _cuts(c)
    grid = vcat(
        [0.0],
        exp.(range(log(1.0e-16), log(0.02); length=100)),
        collect(range(0.0, ETA_MAX; length=801)),
    )
    sort!(grid)
    unique!(grid)
    slopes = [_slope(c, eta) for eta in grid]
    all(isfinite, slopes) ||
        throw(ErrorException("nonfinite pressure derivative while locating branches"))
    turns = Float64[]
    f = eta -> _slope(c, eta)
    for i in 1:(length(grid) - 1)
        a, b = grid[i], grid[i + 1]
        fa, fb = slopes[i], slopes[i + 1]
        if fa == 0.0 && a > 0.0
            push!(turns, a)
        elseif fa != 0.0 && fb != 0.0 && signbit(fa) != signbit(fb)
            push!(turns, _bisect(f, a, b, fa, fb))
        end
    end

    # A pair of spinodals can lie inside a grid interval near a critical point.
    for i in 2:(length(grid) - 1)
        dl, dm, dr = slopes[i - 1], slopes[i], slopes[i + 1]
        if dl != 0.0 && dm != 0.0 && dr != 0.0 &&
           signbit(dl) == signbit(dm) && signbit(dm) == signbit(dr)
            sense = dm > 0.0 ? 1.0 : -1.0
            if sense * dm < sense * dl && sense * dm < sense * dr
                objective = eta -> sense * _slope(c, eta)
                q = _golden_minimum(objective, grid[i - 1], grid[i + 1])
                dq = f(q)
                if sense * dq < 0.0
                    push!(turns, _bisect(f, grid[i - 1], q, dl, dq))
                    push!(turns, _bisect(f, q, grid[i + 1], dq, dr))
                end
            end
        end
    end

    sort!(turns)
    cuts = [0.0]
    for eta in turns
        if 0.0 < eta < ETA_MAX &&
           eta - cuts[end] > 1.0e-12 * max(eta, 1.0e-12)
            push!(cuts, eta)
        end
    end
    push!(cuts, ETA_MAX)
    return cuts
end

function _pressure_root(c, P, lo, hi)
    flo = _pressure(c, lo) - P
    fhi = _pressure(c, hi) - P
    flo <= 0.0 && fhi >= 0.0 || return nothing
    eta = lo + (hi - lo) / 2.0
    for iteration in 1:100
        eta = lo + (hi - lo) / 2.0
        fm = _pressure(c, eta) - P
        isfinite(fm) || return nothing
        abs(fm) <= 2.0e-12 * P + 1.0e-7 && break
        (eta == lo || eta == hi) && break
        if fm < 0.0
            lo = eta
        else
            hi = eta
        end
    end
    residual = abs(_pressure(c, eta) - P)
    residual <= 1.0e-7 * P + 1.0e-5 || return nothing
    eta > 0.0 && _slope(c, eta) > 0.0 || return nothing
    _eos(c, eta).Z > 0.0 || return nothing
    return eta
end

function _density_roots(c, P, cuts)
    roots = Float64[]
    for i in 1:(length(cuts) - 1)
        lo, hi = cuts[i], cuts[i + 1]
        _slope(c, (lo + hi) / 2.0) > 0.0 || continue
        pl, ph = _pressure(c, lo), _pressure(c, hi)
        if isfinite(pl) && isfinite(ph) && pl <= P <= ph
            eta = _pressure_root(c, P, lo, hi)
            if eta !== nothing
                if isempty(roots) ||
                   abs(eta - roots[end]) > 1.0e-9 * max(eta, 1.0e-14)
                    push!(roots, eta)
                end
            end
        end
    end
    return roots
end

function _select_root(c, P, phase, cuts)
    roots = _density_roots(c, P, cuts)
    isempty(roots) && return nothing
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    best = roots[1]
    bestg = Inf
    for eta in roots
        s = _eos(c, eta)
        g = s.a + s.Z - 1.0 - log(s.Z)
        if g < bestg
            bestg = g
            best = eta
        end
    end
    return best
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Return a homogeneous state. Vapor and liquid select the lowest and highest
mechanically stable density roots; stable minimizes homogeneous molar Gibbs
energy among those roots.

Sres_J_mol_K is the residual entropy relative to an ideal gas at the same
T and density, matching the supplied numerical reference convention.
Sres_PT_J_mol_K additionally provides the same-T-and-P convention.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    masses = _masses(molar_mass_g_mol, length(p.m))
    ph = _phase(phase)
    c = _context(T, xx, p)
    eta = _select_root(c, P, ph, _cuts(c))
    eta === nothing &&
        throw(ErrorException("no converged mechanically stable density root at the requested T and P"))

    rho = eta / c.scale
    s = _eos(c, eta)
    aT = imag(_helmholtz(complex(T, COMPLEX_STEP), rho, xx, p)) / COMPLEX_STEP
    A = R * T * s.a
    H = R * T * (s.Z - 1.0 - T * aT)
    Srho = -R * (s.a + T * aT)
    SPT = Srho + R * log(s.Z)
    lnphi = _lnphi(c, eta)
    Pcalc = _pressure(c, eta)
    ok = all(isfinite, (rho, s.Z, A, H, Srho, SPT)) && all(isfinite, lnphi)
    ok || throw(ErrorException("nonfinite thermodynamic state"))

    return (
        T_K=T, P_Pa=Pcalc, rho_mol_m3=rho,
        rho_mass_kg_m3=rho * sum(xx .* masses) / 1000.0,
        Z=s.Z, Ares_J_mol=A, Hres_J_mol=H,
        Sres_J_mol_K=Srho, Sres_PT_J_mol_K=SPT,
        lnphi=lnphi, converged=true, eta=eta, phase=ph,
        pressure_residual=(Pcalc - P) / P,
        dP_drho_T=_slope(c, eta) * c.scale,
    )
end

# Stable logistic coordinates keep both vapor fractions positive.
function _binary_composition(v)
    if v >= 0.0
        q = exp(-v)
        return [1.0 / (1.0 + q), q / (1.0 + q)]
    else
        q = exp(v)
        return [q / (1.0 + q), 1.0 / (1.0 + q)]
    end
end

function _logsumexp2(a, b)
    q = max(a, b)
    return q + log(exp(a - q) + exp(b - q))
end

function _bubble_eval(cL, cutsL, u, v)
    isfinite(u) && isfinite(v) && abs(u) < 700.0 && abs(v) < 600.0 ||
        return nothing
    P = exp(u)
    P > 0.0 && isfinite(P) || return nothing
    y = _binary_composition(v)
    etaL = _select_root(cL, P, "liquid", cutsL)
    etaL === nothing && return nothing
    cV = _context(cL.T, y, cL.p)
    etaV = _select_root(cV, P, "vapor", _cuts(cV))
    etaV === nothing && return nothing
    rhoL = etaL / cL.scale
    rhoV = etaV / cV.scale

    # Reject the identical-phase solution of the fugacity equations.
    rhoL > rhoV * (1.0 + 1.0e-4) || return nothing
    lpL = _lnphi(cL, etaL)
    lpV = _lnphi(cV, etaV)
    F = [log(cL.x[i]) + lpL[i] - log(y[i]) - lpV[i] for i in 1:2]
    all(isfinite, F) || return nothing
    return (
        F=F, P=P, y=y, rhoL=rhoL, rhoV=rhoV,
        pressure_error_L=(_pressure(cL, etaL) - P) / P,
        pressure_error_V=(_pressure(cV, etaV) - P) / P,
    )
end

function _bubble_column(cL, cutsL, u, v, current, column)
    h = 2.0e-4
    if column == 1
        plus = _bubble_eval(cL, cutsL, u + h, v)
        minus = _bubble_eval(cL, cutsL, u - h, v)
    else
        plus = _bubble_eval(cL, cutsL, u, v + h)
        minus = _bubble_eval(cL, cutsL, u, v - h)
    end
    if plus !== nothing && minus !== nothing
        return (plus.F .- minus.F) ./ (2.0 * h)
    elseif plus !== nothing
        return (plus.F .- current.F) ./ h
    elseif minus !== nothing
        return (current.F .- minus.F) ./ h
    end
    return nothing
end

function _bubble_newton(cL, cutsL, u, v)
    current = _bubble_eval(cL, cutsL, u, v)
    current === nothing && return nothing
    for iteration in 1:100
        err = maximum(abs, current.F)
        if err < 2.0e-8
            return current
        end

        j1 = _bubble_column(cL, cutsL, u, v, current, 1)
        j2 = _bubble_column(cL, cutsL, u, v, current, 2)
        directions = Tuple{Float64,Float64}[]
        if j1 !== nothing && j2 !== nothing
            det = j1[1] * j2[2] - j2[1] * j1[2]
            if isfinite(det) && abs(det) > 1.0e-12
                f1, f2 = current.F
                du = (-f1 * j2[2] + j2[1] * f2) / det
                dv = (-j1[1] * f2 + f1 * j1[2]) / det
                push!(directions, (du, dv))
            end
        end

        # Successive-substitution direction is a fallback for a poor Jacobian.
        w1 = log(current.y[1]) + current.F[1]
        w2 = log(current.y[2]) + current.F[2]
        push!(directions, (_logsumexp2(w1, w2), current.F[1] - current.F[2]))

        accepted = false
        for (du0, dv0) in directions
            all(isfinite, (du0, dv0)) || continue
            divisor = max(1.0, abs(du0) / 1.5, abs(dv0) / 3.0)
            du, dv = du0 / divisor, dv0 / divisor
            fraction = 1.0
            for backtrack in 1:18
                unew = u + fraction * du
                vnew = v + fraction * dv
                trial = _bubble_eval(cL, cutsL, unew, vnew)
                if trial !== nothing &&
                   maximum(abs, trial.F) < err * (1.0 - 1.0e-4 * fraction)
                    u, v, current = unew, vnew, trial
                    accepted = true
                    break
                end
                fraction *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _coexistence_at_pressure(c, cuts, P)
    roots = _density_roots(c, P, cuts)
    length(roots) >= 2 || return nothing
    ev, el = first(roots), last(roots)
    el > ev * (1.0 + 1.0e-4) || return nothing
    sv, sl = _eos(c, ev), _eos(c, el)
    gv = sv.a + sv.Z - 1.0 - log(sv.Z)
    gl = sl.a + sl.Z - 1.0 - log(sl.Z)
    return (F=gl - gv, P=P, rhoL=el / c.scale, rhoV=ev / c.scale)
end

# Pure-component saturation handles binary composition endpoints.
function _pure_saturation(T, p, i)
    pp = Parameters(p.m[i:i], p.sigma[i:i], p.epsilon[i:i], zeros(1, 1))
    c = _context(T, [1.0], pp)
    cuts = _cuts(c)
    length(cuts) >= 4 || return nothing
    extrema = [_pressure(c, q) for q in cuts[2:(end - 1)]]
    upper = maximum(extrema)
    lower = max(0.0, minimum(extrema))
    upper > lower && upper > 0.0 || return nothing
    plo = max(upper * 1.0e-14, lower * (1.0 + 1.0e-8))
    phi = upper * (1.0 - 1.0e-8)
    0.0 < plo < phi || return nothing
    previous = nothing
    previous_u = 0.0
    for u in range(log(plo), log(phi); length=180)
        current = _coexistence_at_pressure(c, cuts, exp(u))
        current === nothing && continue
        abs(current.F) < 2.0e-9 && return current
        if previous !== nothing && signbit(previous.F) != signbit(current.F)
            lo, hi = previous_u, u
            flo = previous.F
            for iteration in 1:100
                mid = (lo + hi) / 2.0
                q = _coexistence_at_pressure(c, cuts, exp(mid))
                q === nothing && return nothing
                abs(q.F) < 2.0e-9 && return q
                if signbit(q.F) == signbit(flo)
                    lo, flo = mid, q.F
                else
                    hi = mid
                end
            end
            return nothing
        end
        previous, previous_u = current, u
    end
    return nothing
end

function _bubble_failure(message)
    return (
        P_Pa=NaN, y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal bubble equilibrium using equality of both fugacities.
The unknown coordinates are log pressure and vapor-composition log odds.
Returns converged=false if a distinct liquid/vapor solution cannot be found.
No critical-property correlations or component-name database are used.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    length(p.m) == 2 || throw(ArgumentError("bubble_point requires two components"))
    x = _composition(x_liquid, 2)
    _masses(molar_mass_g_mol, 2)

    if x[1] == 0.0 || x[2] == 0.0
        index = x[1] > 0.0 ? 1 : 2
        q = _pure_saturation(T, p, index)
        q === nothing && return _bubble_failure("no converged pure-endpoint coexistence")
        return (
            P_Pa=q.P, y_vapor=copy(x),
            rho_liquid_mol_m3=q.rhoL, rho_vapor_mol_m3=q.rhoV,
            converged=true, fugacity_log_residual=abs(q.F),
        )
    end

    cL = _context(T, x, p)
    cutsL = _cuts(cL)
    pressure_scale = R * T / cL.scale
    # Start just above the lower-pressure end of the dense stable branch.
    dense_lower_pressure = max(0.0, _pressure(cL, cutsL[end - 1]))
    baseP = max(pressure_scale * 1.0e-7,
                dense_lower_pressure * 1.02 + pressure_scale * 1.0e-9)
    isfinite(baseP) && baseP > 0.0 ||
        return _bubble_failure("invalid pressure scale")

    for factor in (1.0, 10.0, 100.0, 1000.0)
        P0 = baseP * factor
        etaL = _select_root(cL, P0, "liquid", cutsL)
        etaL === nothing && continue
        lpL = _lnphi(cL, etaL)
        w1, w2 = log(x[1]) + lpL[1], log(x[2]) + lpL[2]
        vseed = clamp(w1 - w2, -50.0, 50.0)
        q = _bubble_newton(cL, cutsL, log(P0), vseed)
        if q !== nothing
            return (
                P_Pa=q.P, y_vapor=q.y,
                rho_liquid_mol_m3=q.rhoL, rho_vapor_mol_m3=q.rhoV,
                converged=true,
                fugacity_log_residual=maximum(abs, q.F),
                pressure_residual_liquid=q.pressure_error_L,
                pressure_residual_vapor=q.pressure_error_V,
            )
        end
    end
    return _bubble_failure("bounded bubble solver did not find distinct coexisting phases")
end

end