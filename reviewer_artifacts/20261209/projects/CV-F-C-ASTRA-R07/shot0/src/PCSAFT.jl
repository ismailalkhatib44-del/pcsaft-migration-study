module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1e-30
const ETA_MAX = pi / (3 * sqrt(2.0)) - 1e-9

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

# Small forward-mode derivative type. Coordinates used for properties are
# temperature, molar density, and the two unconstrained mole fractions.
struct Jet
    v::Float64
    g::NTuple{4,Float64}
end

seed(v, j) = Jet(Float64(v), ntuple(i -> i == j ? 1.0 : 0.0, 4))

Base.:+(a::Jet, b::Jet) =
    Jet(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], 4))
Base.:+(a::Jet, b::Real) = Jet(a.v + b, a.g)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, ntuple(i -> -a.g[i], 4))
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = a + (-b)
Base.:*(a::Jet, b::Jet) =
    Jet(a.v * b.v, ntuple(i -> a.g[i] * b.v + a.v * b.g[i], 4))
Base.:*(a::Jet, b::Real) =
    Jet(a.v * b, ntuple(i -> a.g[i] * b, 4))
Base.:*(a::Real, b::Jet) = b * a

function Base.:/(a::Jet, b::Jet)
    q = a.v / b.v
    Jet(q, ntuple(i -> (a.g[i] - q * b.g[i]) / b.v, 4))
end
Base.:/(a::Jet, b::Real) =
    Jet(a.v / b, ntuple(i -> a.g[i] / b, 4))
Base.:/(a::Real, b::Jet) =
    Jet(a / b.v, ntuple(i -> -a * b.g[i] / b.v^2, 4))

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0, (0.0, 0.0, 0.0, 0.0))
    q = a.v^n
    f = n * a.v^(n - 1)
    Jet(q, ntuple(i -> f * a.g[i], 4))
end

function Base.exp(a::Jet)
    q = exp(a.v)
    Jet(q, ntuple(i -> q * a.g[i], 4))
end
Base.log(a::Jet) = Jet(log(a.v), ntuple(i -> a.g[i] / a.v, 4))
Base.log1p(a::Jet) = Jet(log1p(a.v), ntuple(i -> a.g[i] / (1 + a.v), 4))

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function positive(v, name)
    q = Float64(v)
    isfinite(q) && q > 0 || throw(ArgumentError("$name must be finite and positive"))
    q
end

function vector_input(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    Float64.(collect(v))
end

function prepare(x, m, sigma, epsilon, kij)
    xx = vector_input(x, "x")
    mm = vector_input(m, "m")
    ss = vector_input(sigma, "sigma_A")
    ee = vector_input(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    length(mm) == length(ss) == length(ee) == n ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(t -> isfinite(t) && t >= 0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    sx = sum(xx)
    sx > 0 && isapprox(sx, 1.0; atol=1e-10, rtol=1e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    for (v, name) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        all(t -> isfinite(t) && t > 0, v) ||
            throw(ArgumentError("$name entries must be finite and positive"))
    end
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has incorrect dimensions"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij entries must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            isapprox(kk[i, j], kk[j, i]; atol=1e-12, rtol=1e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = kk[j, i] = v
        end
    end
    xx, Parameters(mm, ss, ee, kk)
end

function masses(v, n)
    mm = vector_input(v, "molar_mass_g_mol")
    length(mm) == n || throw(ArgumentError("molar mass vector has incorrect length"))
    all(t -> isfinite(t) && t > 0, mm) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    mm
end

# Temperature/composition quantities can be reused for a complete isotherm.
# This routine also accepts Jet inputs without normalizing composition, which
# is essential to the chemical-potential derivative in Appendix A.
function kernel(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T)) for i in 1:n]
    q = ntuple(4) do j
        s = 0.0 * T
        for i in 1:n
            s += x[i] * p.m[i] * d[i]^(j - 1)
        end
        s
    end
    mb = q[1]
    f1 = (mb - 1) / mb
    f2 = f1 * (mb - 2) / mb
    ai = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bi = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    s1 = 0.0 * T
    s2 = 0.0 * T
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 += w * eij
        s2 += w * eij^2
    end
    c = (pi / 6) * NUMBER_DENSITY_FACTOR * q[4]
    c12 = q[2] * q[3] / (q[1] * q[4])
    c23 = q[3]^3 / (q[1] * q[4]^2)
    (; T, x, p, d, mb, ai, bi, s1, s2, c, c12, c23, q)
end

# Reduced residual Helmholtz energy and total compressibility.
# The moment-ratio form of A.6 has a regular zero-density limit.
function eos(k, rho)
    eta = rho * k.c
    u = 1 - eta
    z2 = eta * k.q[3] / k.q[4]
    ahs = 3 * k.c12 * eta / u +
          k.c23 * eta / u^2 + (k.c23 - 1) * log1p(-eta)
    zhs = eta / u + 3 * k.c12 * eta / u^2 +
          k.c23 * eta^2 * (3 - eta) / u^3
    ahc = k.mb * ahs
    zhc = k.mb * zhs
    for i in eachindex(k.x)
        h = k.d[i] / 2
        gm1 = eta / u + h * 3 * z2 / u^2 + h^2 * 2 * z2^2 / u^3
        rdg = eta / u^2 +
              h * (3 * z2 / u^2 + 6 * z2 * eta / u^3) +
              h^2 * (4 * z2^2 / u^3 + 6 * z2^2 * eta / u^4)
        weight = k.x[i] * (k.p.m[i] - 1)
        ahc -= weight * log1p(gm1)
        zhc -= weight * rdg / (1 + gm1)
    end
    i1 = 0.0 * eta
    i2 = 0.0 * eta
    j1 = 0.0 * eta
    j2 = 0.0 * eta
    for j in 7:-1:1
        i1 = i1 * eta + k.ai[j]
        i2 = i2 * eta + k.bi[j]
        j1 = j1 * eta + j * k.ai[j]
        j2 = j2 * eta + j * k.bi[j]
    end
    c1 = 1 / (1 + k.mb * (8 * eta - 2 * eta^2) / u^4 +
              (1 - k.mb) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
              (u * (2 - eta))^2)
    c2 = -c1^2 * (k.mb * (-4 * eta^2 + 20 * eta + 8) / u^5 +
          (1 - k.mb) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
          (u * (2 - eta))^3)
    numberrho = rho * NUMBER_DENSITY_FACTOR
    adisp = -pi * numberrho * (2 * i1 * k.s1 + k.mb * c1 * i2 * k.s2)
    zdisp = -pi * numberrho *
            (2 * j1 * k.s1 + k.mb * (c1 * j2 + c2 * eta * i2) * k.s2)
    ahc + adisp, 1 + zhc + zdisp
end

function pressure_eta(k, eta)
    rho = eta / k.c
    _, z = eos(k, rho)
    R * k.T * rho * z
end

function pressure_slope(k, eta)
    r = seed(eta, 1) / k.c
    _, z = eos(k, r)
    p = R * k.T * r * z
    p.v, p.g[1]
end

struct Branch
    lo::Float64
    hi::Float64
    plo::Float64
    phi::Float64
end

function spinodal(k, lo, hi, flo)
    for _ in 1:75
        mid = (lo + hi) / 2
        _, fm = pressure_slope(k, mid)
        if fm == 0 || hi - lo < 2e-14
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    (lo + hi) / 2
end

# Locate mechanically stable intervals using exact pressure derivatives.
function isotherm(k)
    points = vcat([0.0], 10.0 .^ collect(range(-11.0, -2.0; length=50)),
                  collect(range(0.012, ETA_MAX; length=360)))
    boundaries = Float64[0.0]
    lasteta = points[1]
    _, lastd = pressure_slope(k, lasteta)
    for eta in points[2:end]
        _, d = pressure_slope(k, eta)
        isfinite(d) && isfinite(lastd) ||
            throw(ErrorException("nonfinite pressure derivative in density search"))
        if d == 0
            push!(boundaries, eta)
        elseif lastd != 0 && signbit(d) != signbit(lastd)
            push!(boundaries, spinodal(k, lasteta, eta, lastd))
        end
        lasteta, lastd = eta, d
    end
    push!(boundaries, ETA_MAX)
    sort!(boundaries)
    filtered = Float64[]
    for b in boundaries
        if isempty(filtered) || b - filtered[end] > 1e-12
            push!(filtered, b)
        end
    end
    result = Branch[]
    for i in 1:(length(filtered) - 1)
        lo, hi = filtered[i], filtered[i + 1]
        _, d = pressure_slope(k, (lo + hi) / 2)
        if d > 0
            plo, phi = pressure_eta(k, lo), pressure_eta(k, hi)
            if isfinite(plo) && isfinite(phi) && phi > plo
                push!(result, Branch(lo, hi, plo, phi))
            end
        end
    end
    result
end

function branch_density(k, b::Branch, P)
    tol = max(1e-8, 2e-12 * P)
    (b.plo - tol <= P <= b.phi + tol) || return nothing
    lo, hi = b.lo, b.hi
    eta = clamp(P * k.c / (R * k.T), lo, hi)
    if eta <= lo || eta >= hi
        eta = (lo + hi) / 2
    end
    for iteration in 1:100
        pc, dp = pressure_slope(k, eta)
        f = pc - P
        abs(f) <= tol && return eta / k.c
        if f > 0
            hi = eta
        else
            lo = eta
        end
        proposal = eta - f / dp
        if !isfinite(proposal) || proposal <= lo || proposal >= hi || iteration % 7 == 0
            proposal = (lo + hi) / 2
        end
        eta = proposal
    end
    abs(pressure_eta(k, eta) - P) <= max(1e-6, 1e-9 * P) ?
        eta / k.c : nothing
end

function density_roots(k, branches, P)
    result = Float64[]
    for b in branches
        r = branch_density(k, b, P)
        if r !== nothing && r > 0
            if isempty(result) || abs(r - result[end]) > 1e-8 * max(1.0, r)
                push!(result, r)
            end
        end
    end
    sort!(result)
    result
end

function select_density(k, branches, P, phase)
    roots = density_roots(k, branches, P)
    isempty(roots) && return nothing
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    best = first(roots)
    bestg = Inf
    for rho in roots
        a, z = eos(k, rho)
        z > 0 || continue
        g = a + z - 1 - log(z)
        if g < bestg
            best, bestg = rho, g
        end
    end
    isfinite(bestg) ? best : nothing
end

function properties(T, rho, x, p)
    xx = [seed(x[i], i + 2) for i in eachindex(x)]
    kk = kernel(seed(T, 1), xx, p)
    a, z = eos(kk, seed(rho, 2))
    z.v > 0 || throw(ErrorException("fugacity requires positive pressure and Z"))
    weighted = sum(x[i] * a.g[i + 2] for i in eachindex(x))
    lp = [a.v + z.v - 1 + a.g[i + 2] - weighted - log(z.v)
          for i in eachindex(x)]
    (; a=a.v, Z=z.v, aT=a.g[1], arho=a.g[2], lnphi=lp)
end

function state_failure(n, message)
    (; rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
       Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
       Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
       lnphi=fill(NaN, n), converged=false, message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous density, including the zero-density limit.
Pressure is in Pa; Helmholtz energy is residual molar energy in J/mol.
A negative calculated pressure is allowed on a specified homogeneous density.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive(T_K, "temperature")
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    xx, p = prepare(x, m, sigma_A, epsilon_K, kij)
    k = kernel(T, xx, p)
    eta = rho * k.c
    eta <= ETA_MAX || throw(DomainError(eta, "packing fraction exceeds the physical search limit"))
    a, z = eos(k, rho)
    P = R * T * rho * z
    ok = all(isfinite, (a, z, P))
    (; P_Pa=P, Z=z, Ares_J_mol=R * T * a,
       packing_fraction=eta, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

`phase` selects the smallest density, largest density, or minimum homogeneous
Gibbs energy among mechanically stable roots ("vapor", "liquid", "stable").
Sres_J_mol_K uses the fixed-T,density ideal-gas reference of the supplied
public table. Sres_TP_J_mol_K supplies the fixed-T,P convention of A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = positive(T_K, "temperature")
    P = positive(P_Pa, "pressure")
    xx, p = prepare(x, m, sigma_A, epsilon_K, kij)
    mass = masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("unrecognized phase"))
    k = kernel(T, xx, p)
    branches = isotherm(k)
    rho = select_density(k, branches, P, phase)
    rho === nothing && return state_failure(length(xx), "no converged mechanical density root")
    s = properties(T, rho, xx, p)
    H = R * T * (-T * s.aT + s.Z - 1)
    S = -R * (s.a + T * s.aT)
    A = R * T * s.a
    G = R * T * (s.a + s.Z - 1 - log(s.Z))
    pc = R * T * rho * s.Z
    ok = all(isfinite, (rho, s.Z, H, S, A, G)) && all(isfinite, s.lnphi) &&
         abs(pc - P) <= max(1e-5, 2e-9 * P)
    (; rho_mol_m3=rho, rho_mass_kg_m3=rho * sum(xx .* mass) / 1000,
       Z=s.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
       Sres_TP_J_mol_K=S + R * log(s.Z), Gres_J_mol=G,
       lnphi=s.lnphi, packing_fraction=rho * k.c,
       pressure_residual_Pa=pc - P, converged=ok,
       message=ok ? "converged" : "property or pressure verification failed")
end

# Equal-composition coexistence. For a pure fluid this is saturation;
# for a binary fluid this is only an initialization for the full VLE equations.
function congruent_value(k, branches, P)
    rr = density_roots(k, branches, P)
    length(rr) >= 2 || return nothing
    rv, rl = first(rr), last(rr)
    rl > rv * (1 + 1e-6) || return nothing
    al, zl = eos(k, rl)
    av, zv = eos(k, rv)
    zl > 0 && zv > 0 || return nothing
    f = al + zl - 1 - log(zl) - (av + zv - 1 - log(zv))
    (; f, P, rl, rv)
end

function congruent_saturation(k, branches)
    length(branches) >= 2 || return nothing
    lower = max(0.0, first(branches).plo, last(branches).plo)
    upper = min(first(branches).phi, last(branches).phi)
    upper > lower && upper > 0 || return nothing
    width = upper - lower
    low = max(upper * 1e-14, lower + width * 1e-12)
    high = upper - width * 1e-10
    low < high || return nothing
    pressures = sort!(unique!(vcat(
        exp.(collect(range(log(low), log(high); length=55))),
        collect(range(low, high; length=30)))))
    previous = nothing
    bracket = nothing
    for P in pressures
        s = congruent_value(k, branches, P)
        s === nothing && continue
        abs(s.f) < 1e-10 && return s
        if previous !== nothing && signbit(previous.f) != signbit(s.f)
            bracket = (previous, s)
            break
        end
        previous = s
    end
    bracket === nothing && return nothing
    left, right = bracket
    lo, hi = log(left.P), log(right.P)
    for _ in 1:100
        mid = (lo + hi) / 2
        s = congruent_value(k, branches, exp(mid))
        s === nothing && return nothing
        abs(s.f) < 2e-10 && return s
        if signbit(s.f) == signbit(left.f)
            lo = mid
            left = s
        else
            hi = mid
            right = s
        end
    end
    nothing
end

function pure_parameters(p, i)
    Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
end

function vapor_composition(q)
    if q >= 0
        e = exp(-q)
        [1 / (1 + e), e / (1 + e)]
    else
        e = exp(q)
        [e / (1 + e), 1 / (1 + e)]
    end
end

logodds(y) = log(y[1]) - log(y[2])
residual_norm(e) = max(abs(e.f[1]), abs(e.f[2]))

function bubble_evaluation(T, lp, q, x, p, kl, bl)
    isfinite(lp) && isfinite(q) && -650 < lp < 650 && abs(q) < 650 ||
        return nothing
    P = exp(lp)
    rl = select_density(kl, bl, P, "liquid")
    rl === nothing && return nothing
    y = vapor_composition(q)
    all(t -> t > 0, y) || return nothing
    kv = kernel(T, y, p)
    bv = isotherm(kv)
    rv = select_density(kv, bv, P, "vapor")
    rv === nothing && return nothing
    # Exclude the ever-present identical-phase solution.
    rl > rv * (1 + 1e-5) || return nothing
    sl = properties(T, rl, x, p)
    sv = properties(T, rv, y, p)
    f = (log(x[1]) + sl.lnphi[1] - log(y[1]) - sv.lnphi[1],
         log(x[2]) + sl.lnphi[2] - log(y[2]) - sv.lnphi[2])
    all(isfinite, f) || return nothing
    (; f, P, y, rl, rv, lpl=sl.lnphi, lpv=sv.lnphi)
end

function difference_column(plus, minus, center, h)
    if plus !== nothing && minus !== nothing
        ((plus.f[1] - minus.f[1]) / (2 * h),
         (plus.f[2] - minus.f[2]) / (2 * h))
    elseif plus !== nothing
        ((plus.f[1] - center.f[1]) / h,
         (plus.f[2] - center.f[2]) / h)
    elseif minus !== nothing
        ((center.f[1] - minus.f[1]) / h,
         (center.f[2] - minus.f[2]) / h)
    else
        nothing
    end
end

function bubble_newton(T, P0, y0, x, p, kl, bl)
    lp, q = log(P0), logodds(y0)
    current = bubble_evaluation(T, lp, q, x, p, kl, bl)
    current === nothing && return nothing
    for _ in 1:50
        norm0 = residual_norm(current)
        norm0 < 2e-8 && return current
        h = 2e-4
        ep = bubble_evaluation(T, lp + h, q, x, p, kl, bl)
        em = bubble_evaluation(T, lp - h, q, x, p, kl, bl)
        c1 = difference_column(ep, em, current, h)
        ep = bubble_evaluation(T, lp, q + h, x, p, kl, bl)
        em = bubble_evaluation(T, lp, q - h, x, p, kl, bl)
        c2 = difference_column(ep, em, current, h)
        accepted = false
        if c1 !== nothing && c2 !== nothing
            a, c = c1
            b, d = c2
            determinant = a * d - b * c
            if isfinite(determinant) && abs(determinant) > 1e-13
                dl = (-d * current.f[1] + b * current.f[2]) / determinant
                dq = (c * current.f[1] - a * current.f[2]) / determinant
                scale = max(1.0, abs(dl) / 1.5, abs(dq) / 3.0)
                dl /= scale
                dq /= scale
                alpha = 1.0
                for _ in 1:13
                    trial = bubble_evaluation(T, lp + alpha * dl, q + alpha * dq,
                                              x, p, kl, bl)
                    if trial !== nothing && residual_norm(trial) < norm0
                        lp += alpha * dl
                        q += alpha * dq
                        current = trial
                        accepted = true
                        break
                    end
                    alpha /= 2
                end
            end
        end
        if !accepted
            # Damped fugacity substitution provides a fallback near a poor
            # finite-difference Jacobian or a phase-branch boundary.
            t1 = log(x[1]) + current.lpl[1] - current.lpv[1]
            t2 = log(x[2]) + current.lpl[2] - current.lpv[2]
            mx = max(t1, t2)
            logsum = mx + log(exp(t1 - mx) + exp(t2 - mx))
            dl = clamp(logsum, -1.0, 1.0)
            dq = clamp(t1 - t2 - q, -3.0, 3.0)
            for alpha in (0.5, 0.25, 0.125, 0.0625)
                trial = bubble_evaluation(T, lp + alpha * dl, q + alpha * dq,
                                          x, p, kl, bl)
                if trial !== nothing && residual_norm(trial) < norm0
                    lp += alpha * dl
                    q += alpha * dq
                    current = trial
                    accepted = true
                    break
                end
            end
        end
        accepted || return nothing
    end
    nothing
end

function bubble_failure(message)
    (; P_Pa=NaN, y_vapor=[NaN, NaN],
       rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
       converged=false, message)
end

function bubble_success(s)
    (; P_Pa=s.P, y_vapor=s.y ./ sum(s.y),
       rho_liquid_mol_m3=s.rl, rho_vapor_mol_m3=s.rv,
       fugacity_log_residual=collect(s.f), converged=true,
       message="converged distinct liquid and vapor phases")
end

function ideal_vapor_seed(T, P, x, p, kl, bl)
    rl = select_density(kl, bl, P, "liquid")
    rl === nothing && return nothing
    sl = properties(T, rl, x, p)
    t = [log(x[i]) + sl.lnphi[i] for i in 1:2]
    mx = maximum(t)
    y = exp.(t .- mx)
    sy = sum(y)
    y ./= sy
    logguess = log(P) + mx + log(sy)
    isfinite(logguess) && -650 < logguess < 650 || return nothing
    all(t -> t > 0, y) || return nothing
    (; P=exp(logguess), y)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve equality of both component fugacities with distinct mechanical
liquid/vapor density roots. Pure composition endpoints are supported.
Failure to locate a distinct equilibrium returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = positive(T_K, "temperature")
    x, p = prepare(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    masses(molar_mass_g_mol, 2)
    if x[1] == 0 || x[2] == 0
        i = x[1] == 0 ? 2 : 1
        kp = kernel(T, [1.0], pure_parameters(p, i))
        sat = congruent_saturation(kp, isotherm(kp))
        sat === nothing && return bubble_failure("no pure-fluid saturation found at this temperature")
        return (; P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rl, rho_vapor_mol_m3=sat.rv,
                converged=true, message="converged pure-composition endpoint")
    end

    kl = kernel(T, x, p)
    bl = isotherm(kl)
    isempty(bl) && return bubble_failure("no mechanical liquid interval found")
    pressure_scale = R * T / kl.c
    starts = Tuple{Float64,Vector{Float64}}[]

    # A metastable liquid at low pressure gives useful component fugacity
    # scales without requiring critical constants or a compound database.
    b = last(bl)
    pref = max(pressure_scale * 1e-8, b.plo + pressure_scale * 1e-6)
    if pref < b.phi
        initial = ideal_vapor_seed(T, pref, x, p, kl, bl)
        if initial !== nothing
            for f in (1.0, 0.4, 2.0)
                push!(starts, (initial.P * f, initial.y))
            end
        end
    end

    pseudo = congruent_saturation(kl, bl)
    if pseudo !== nothing
        initial = ideal_vapor_seed(T, pseudo.P, x, p, kl, bl)
        if initial !== nothing
            push!(starts, (pseudo.P, initial.y))
            push!(starts, (initial.P, initial.y))
        end
        push!(starts, (pseudo.P, copy(x)))
    end

    pure_sats = Vector{Union{Nothing,Float64}}(undef, 2)
    for i in 1:2
        kp = kernel(T, [1.0], pure_parameters(p, i))
        sp = congruent_saturation(kp, isotherm(kp))
        pure_sats[i] = sp === nothing ? nothing : sp.P
    end
    if all(t -> t !== nothing, pure_sats)
        pp = [Float64(pure_sats[i]) for i in 1:2]
        ps = sum(x .* pp)
        ys = x .* pp ./ ps
        for f in (1.0, 0.5, 2.0)
            push!(starts, (ps * f, ys))
        end
    end

    # Parameter-based multistart coverage also handles a supercritical
    # individual component, for which a pure saturation seed does not exist.
    for f in (0.003, 0.01, 0.03, 0.08, 0.2, 0.5)
        P = max(pressure_scale * f, b.plo + pressure_scale * 1e-7)
        P < b.phi || continue
        initial = ideal_vapor_seed(T, P, x, p, kl, bl)
        if initial !== nothing
            push!(starts, (P, initial.y))
        end
        push!(starts, (P, [0.98, 0.02]))
        push!(starts, (P, [0.02, 0.98]))
    end

    for (P0, y0) in starts
        isfinite(P0) && P0 > 0 && all(t -> isfinite(t) && t > 0, y0) || continue
        result = bubble_newton(T, P0, y0, x, p, kl, bl)
        if result !== nothing
            # Re-evaluate the final equilibrium independently of the last
            # accepted Newton step before reporting convergence.
            checked = bubble_evaluation(T, log(result.P), logodds(result.y), x, p, kl, bl)
            if checked !== nothing && residual_norm(checked) < 2e-8
                return bubble_success(checked)
            end
        end
    end
    bubble_failure("no distinct binary bubble point converged; equilibrium may be absent or outside the resolved branches")
end

end