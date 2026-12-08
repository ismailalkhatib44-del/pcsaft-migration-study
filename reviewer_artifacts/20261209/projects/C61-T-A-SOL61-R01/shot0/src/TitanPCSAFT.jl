module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))

# Gross and Sadowski (2001), Table 1. Rows correspond to powers 0:6.
const A = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const B = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

# A small, private forward differentiation type. It differentiates the
# Helmholtz expression itself, including unconstrained composition derivatives.
struct D1
    value::Float64
    gradient::Vector{Float64}
end

Base.:+(a::D1, b::D1) =
    D1(a.value + b.value, a.gradient + b.gradient)
Base.:+(a::D1, b::Real) = D1(a.value + b, copy(a.gradient))
Base.:+(a::Real, b::D1) = b + a
Base.:-(a::D1) = D1(-a.value, -a.gradient)
Base.:-(a::D1, b::D1) =
    D1(a.value - b.value, a.gradient - b.gradient)
Base.:-(a::D1, b::Real) = D1(a.value - b, copy(a.gradient))
Base.:-(a::Real, b::D1) = D1(a - b.value, -b.gradient)
Base.:*(a::D1, b::D1) =
    D1(a.value * b.value, b.value * a.gradient + a.value * b.gradient)
Base.:*(a::D1, b::Real) = D1(a.value * b, a.gradient * b)
Base.:*(a::Real, b::D1) = b * a
Base.:/(a::D1, b::D1) =
    D1(a.value / b.value,
       (a.gradient - (a.value / b.value) * b.gradient) / b.value)
Base.:/(a::D1, b::Real) = D1(a.value / b, a.gradient / b)
Base.:/(a::Real, b::D1) =
    D1(a / b.value, (-a / b.value^2) * b.gradient)
Base.inv(a::D1) = 1.0 / a
function Base.:^(a::D1, n::Integer)
    n == 0 && return D1(1.0, zeros(length(a.gradient)))
    return D1(a.value^n, (n * a.value^(n - 1)) * a.gradient)
end
Base.exp(a::D1) = D1(exp(a.value), exp(a.value) * a.gradient)
Base.log(a::D1) = D1(log(a.value), a.gradient / a.value)
Base.log1p(a::D1) = D1(log1p(a.value), a.gradient / (1.0 + a.value))

function _seed(v, i, n)
    g = zeros(n)
    g[i] = 1.0
    return D1(Float64(v), g)
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    f = Float64(v)
    isfinite(f) && f > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return f
end

function _vector(v, name)
    v isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    out = Float64.(collect(v))
    all(isfinite, out) ||
        throw(ArgumentError("$name must contain finite values"))
    return out
end

function _validate(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(t -> t > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(t -> t > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(t -> t > 0.0, ee) ||
        throw(ArgumentError("segment energies must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return xx, mm, ss, ee, kk
end

function _masses(mw, n)
    out = _vector(mw, "molar_mass_g_mol")
    length(out) == n ||
        throw(ArgumentError("molar masses must match the component count"))
    all(t -> t > 0.0, out) ||
        throw(ArgumentError("molar masses must be positive"))
    return out
end

# Temperature/composition dependent quantities, shared by all density routes.
# T and x can be Float64 or D1; component parameters remain constants.
function _cache(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in 1:n]
    s0 = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    for i in 1:n
        wi = x[i] * m[i]
        s0 = s0 + wi
        s1 = s1 + wi * d[i]
        s2 = s2 + wi * d[i]^2
        s3 = s3 + wi * d[i]^3
    end
    f1 = (s0 - 1.0) / s0
    f2 = f1 * (s0 - 2.0) / s0
    ai = [A[i][1] + f1 * A[i][2] + f2 * A[i][3] for i in 1:7]
    bi = [B[i][1] + f1 * B[i][2] + f2 * B[i][3] for i in 1:7]
    e1 = 0.0
    e2 = 0.0
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2.0
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        wij = x[i] * x[j] * m[i] * m[j] * sij^3
        e1 = e1 + wij * (eij / T)
        e2 = e2 + wij * (eij / T)^2
    end
    chain = [x[i] * (m[i] - 1.0) for i in 1:n]
    return (; d, s0, s1, s2, s3, ai, bi, e1, e2, chain,
            volume_A3 = (pi / 6.0) * s3)
end

function _polynomial(coeff, eta)
    v = coeff[7]
    for j in 6:-1:1
        v = v * eta + coeff[j]
    end
    return v
end

function _eta_polynomial_derivative(coeff, eta)
    # d(eta*I)/deta. No negative powers, including at eta=0.
    v = 7.0 * coeff[7]
    for j in 6:-1:1
        v = v * eta + j * coeff[j]
    end
    return v
end

# Returns a = Ares/(RT) and the total compressibility factor Z.
# Moment ratios avoid the removable singularities of A.6 at small density.
function _eos(eta, c)
    q = 1.0 - eta
    u = c.s1 / c.s3
    v = c.s2 / c.s3
    w = c.s0 / c.s3
    z2 = eta * v
    number_A3 = eta / c.volume_A3

    ahs = (3.0 * u * v * eta / q +
           v^3 * eta / q^2 +
           (v^3 - w) * log1p(-eta)) / w
    zhs = eta / q +
          3.0 * u * v * eta / (w * q^2) +
          v^3 * eta^2 * (3.0 - eta) / (w * q^3)

    ahc = c.s0 * ahs
    zhc = c.s0 * zhs
    for i in eachindex(c.d)
        h = c.d[i] / 2.0
        g = 1.0 / q + h * 3.0 * z2 / q^2 +
            h^2 * 2.0 * z2^2 / q^3
        rg = eta / q^2 +
             h * (3.0 * z2 / q^2 + 6.0 * z2 * eta / q^3) +
             h^2 * (4.0 * z2^2 / q^3 + 6.0 * z2^2 * eta / q^4)
        ahc = ahc - c.chain[i] * log(g)
        zhc = zhc - c.chain[i] * rg / g
    end

    f = (8.0 * eta - 2.0 * eta^2) / q^4
    h = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
         2.0 * eta^4) / (q^2 * (2.0 - eta)^2)
    c1 = 1.0 / (1.0 + c.s0 * f + (1.0 - c.s0) * h)
    c2 = -c1^2 * (
        c.s0 * (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
        (1.0 - c.s0) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (q^3 * (2.0 - eta)^3)
    )
    i1 = _polynomial(c.ai, eta)
    i2 = _polynomial(c.bi, eta)
    di1 = _eta_polynomial_derivative(c.ai, eta)
    di2 = _eta_polynomial_derivative(c.bi, eta)

    adisp = -2.0 * pi * number_A3 * i1 * c.e1 -
            pi * number_A3 * c.s0 * c1 * i2 * c.e2
    zdisp = -2.0 * pi * number_A3 * di1 * c.e1 -
            pi * number_A3 * c.s0 *
            (c1 * di2 + c2 * eta * i2) * c.e2
    return ahc + adisp, 1.0 + zhc + zdisp
end

function _pressure_eta(eta, c, T)
    _, z = _eos(eta, c)
    rho = eta / (c.volume_A3 * N_A * ANGSTROM3)
    return rho * R * T * z
end

function _slope_eta(eta, c, T)
    # Differentiate the same analytic Z expression, without finite differences.
    ed = _seed(eta, 1, 1)
    _, zd = _eos(ed, c)
    scale = R * T / (c.volume_A3 * N_A * ANGSTROM3)
    return scale * (zd.value + eta * zd.gradient[1])
end

function _bisect(f, lo, hi; xtol=3.0e-14, ftol=0.0, maxiter=120)
    flo = f(lo)
    fhi = f(hi)
    isfinite(flo) && isfinite(fhi) ||
        return NaN
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) == signbit(fhi) && return NaN
    best = abs(flo) < abs(fhi) ? lo : hi
    bestf = min(abs(flo), abs(fhi))
    for _ in 1:maxiter
        mid = lo + (hi - lo) / 2.0
        fm = f(mid)
        isfinite(fm) || return NaN
        if abs(fm) < bestf
            best, bestf = mid, abs(fm)
        end
        if abs(fm) <= ftol ||
           hi - lo <= xtol * max(abs(mid), 1.0e-16)
            return best
        end
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
    end
    return best
end

# Enumerate roots using both a logarithmic dilute grid and a dense grid.
# Spinodal brackets supplement pressure sign brackets, so a pressure root
# close to a sampled turning point is not lost.
function _roots(T, P, c)
    top = ETA_MAX * (1.0 - 1.0e-10)
    grid = vcat([0.0],
                exp.(range(log(1.0e-16), log(0.01); length=145)),
                collect(range(0.01, top; length=901))[2:end])
    f(e) = _pressure_eta(e, c, T) - P
    roots = Float64[]
    prev = grid[1]
    fp = f(prev)
    for e in grid[2:end]
        fe = f(e)
        if isfinite(fp) && isfinite(fe)
            if fe == 0.0
                push!(roots, e)
            elseif signbit(fp) != signbit(fe)
                r = _bisect(f, prev, e; ftol=max(1.0e-7, P * 1.0e-12))
                isfinite(r) && push!(roots, r)
            end
        end
        prev, fp = e, fe
    end

    # Search turning points when the isotherm is nonmonotone. The derivative
    # uses analytic differentiation; checking a coarser grid is sufficient to
    # supplement the finer direct pressure scan in normal fluid regimes.
    turns = Float64[]
    tgrid = collect(range(0.0, top; length=241))
    prev = tgrid[1]
    dp = _slope_eta(prev, c, T)
    for e in tgrid[2:end]
        de = _slope_eta(e, c, T)
        if isfinite(dp) && isfinite(de) && signbit(dp) != signbit(de)
            r = _bisect(q -> _slope_eta(q, c, T), prev, e)
            isfinite(r) && push!(turns, r)
        end
        prev, dp = e, de
    end
    if !isempty(turns)
        edges = vcat([0.0], sort(turns), [top])
        for j in 1:(length(edges) - 1)
            lo, hi = edges[j], edges[j + 1]
            fl, fh = f(lo), f(hi)
            if isfinite(fl) && isfinite(fh) && signbit(fl) != signbit(fh)
                r = _bisect(f, lo, hi; ftol=max(1.0e-7, P * 1.0e-12))
                isfinite(r) && push!(roots, r)
            end
        end
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        r > 0.0 && r < ETA_MAX || continue
        if isempty(unique_roots) ||
           abs(r - unique_roots[end]) > 1.0e-9 * max(r, 1.0e-12)
            push!(unique_roots, r)
        end
    end
    stable_roots = Float64[]
    for r in unique_roots
        slope = _slope_eta(r, c, T)
        residual = abs(f(r))
        if isfinite(slope) && slope > 0.0 &&
           residual <= max(1.0e-4, 1.0e-8 * P)
            push!(stable_roots, r)
        end
    end
    return stable_roots
end

function _choose_root(T, P, c, phase)
    roots = _roots(T, P, c)
    isempty(roots) && return NaN
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    best = roots[1]
    bestg = Inf
    for eta in roots
        a, z = _eos(eta, c)
        if z > 0.0
            # Composition-fixed ideal terms are identical at fixed T,P.
            g = a + z - 1.0 - log(z)
            if g < bestg
                best, bestg = eta, g
            end
        end
    end
    return best
end

function _at_density(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    nd = n + 2
    td = _seed(T, 1, nd)
    rd = _seed(rho, 2, nd)
    xd = [_seed(x[i], i + 2, nd) for i in 1:n]
    c = _cache(td, xd, m, sigma, epsilon, kij)
    eta = rd * (N_A * ANGSTROM3) * c.volume_A3
    a, z = _eos(eta, c)
    ax = a.gradient[3:end]
    mean_ax = sum(x[i] * ax[i] for i in 1:n)
    mu = [a.value + z.value - 1.0 + ax[i] - mean_ax for i in 1:n]
    lnphi = z.value > 0.0 ? mu .- log(z.value) : fill(NaN, n)
    hred = -T * a.gradient[1] + z.value - 1.0
    # Sres at the same T and molar density as the ideal reference.
    # This is the entropy convention of the supplied public reference table.
    sred_rho = -T * a.gradient[1] - a.value
    sred_pt = z.value > 0.0 ? sred_rho + log(z.value) : NaN
    pressure = rho * R * T * z.value
    prho = R * T * (z.value + rho * z.gradient[2])
    ptemp = rho * R * (z.value + T * z.gradient[1])
    return (
        rho_mol_m3 = rho,
        P_Pa = pressure,
        Z = z.value,
        eta = eta.value,
        Ares_J_mol = R * T * a.value,
        Hres_J_mol = R * T * hred,
        Sres_J_mol_K = R * sred_rho,
        Sres_PT_J_mol_K = R * sred_pt,
        Gres_PT_J_mol = z.value > 0.0 ?
            R * T * (a.value + z.value - 1.0 - log(z.value)) : NaN,
        mu_res_over_RT = mu,
        lnphi = lnphi,
        phi = exp.(lnphi),
        dP_drho_T = prho,
        dP_dT_rho = ptemp,
    )
end

function _failed_state(n, reason)
    return (
        rho_mol_m3 = NaN, rho_mass_kg_m3 = NaN, P_Pa = NaN,
        Z = NaN, eta = NaN, Ares_J_mol = NaN, Hres_J_mol = NaN,
        Sres_J_mol_K = NaN, Sres_PT_J_mol_K = NaN,
        Gres_PT_J_mol = NaN, mu_res_over_RT = fill(NaN, n),
        lnphi = fill(NaN, n), phi = fill(NaN, n),
        converged = false, reason = reason,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous non-associating PC-SAFT state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`. Stable selects the smallest homogeneous Gibbs
energy; vapor/liquid select the lowest/highest mechanically stable density.

`Sres_J_mol_K` uses an ideal reference at the same T and molar density,
matching the supplied public table. `Sres_PT_J_mol_K` uses the same T,P
ideal reference from Gross and Sadowski A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    xx, mm, ss, ee, kk = _validate(x, m, sigma_A, epsilon_K, kij)
    mw = _masses(molar_mass_g_mol, length(xx))
    phase isa Union{AbstractString,Symbol} ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _cache(T, xx, mm, ss, ee, kk)
    eta = _choose_root(T, P, c, ph)
    isfinite(eta) ||
        return _failed_state(length(xx), "no mechanically stable pressure root found")
    rho = eta / (c.volume_A3 * N_A * ANGSTROM3)
    st = _at_density(T, rho, xx, mm, ss, ee, kk)
    ok = isfinite(st.Z) && st.Z > 0.0 &&
         all(isfinite, st.lnphi) &&
         abs(st.P_Pa - P) <= max(1.0e-4, 1.0e-8 * P)
    mass = rho * sum(xx .* mw) / 1000.0
    return merge(st, (
        rho_mass_kg_m3 = mass,
        converged = ok,
        pressure_residual = (st.P_Pa - P) / P,
        phase = ph,
        reason = ok ? "" : "state verification failed",
    ))
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate pressure, total Z, and molar residual Helmholtz energy at a
specified molar density. Zero density returns the ideal dilute limit.
A negative calculated pressure is allowed for an imposed homogeneous density.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xx, mm, ss, ee, kk = _validate(x, m, sigma_A, epsilon_K, kij)
    rho == 0.0 &&
        return (P_Pa=0.0, Z=1.0, Ares_J_mol=0.0, converged=true)
    c = _cache(T, xx, mm, ss, ee, kk)
    eta = rho * N_A * ANGSTROM3 * c.volume_A3
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the close-packing bound"))
    a, z = _eos(eta, c)
    P = rho * R * T * z
    return (
        P_Pa = P, Z = z, Ares_J_mol = R * T * a,
        eta = eta, converged = isfinite(P) && isfinite(z) && isfinite(a),
    )
end

_logit(y) = log(y) - log1p(-y)
function _logistic(t)
    if t >= 0.0
        return 1.0 / (1.0 + exp(-t))
    else
        v = exp(t)
        return v / (1.0 + v)
    end
end

function _logsumexp(v)
    a = maximum(v)
    return a + log(sum(exp.(v .- a)))
end

function _bubble_failure(x, reason)
    return (
        P_Pa = NaN, y_vapor = copy(x),
        rho_liquid_mol_m3 = NaN, rho_vapor_mol_m3 = NaN,
        converged = false, reason = reason,
    )
end

# Bubble equations use separate liquid and vapor density branches.
function _bubble_residual(u, T, x, m, sigma, epsilon, kij, cx)
    lp, ly = u
    isfinite(lp) && isfinite(ly) && -50.0 < lp < 50.0 ||
        return nothing
    P = exp(lp)
    y1 = _logistic(ly)
    1.0e-13 < y1 < 1.0 - 1.0e-13 || return nothing
    y = [y1, 1.0 - y1]
    cy = _cache(T, y, m, sigma, epsilon, kij)
    el = _choose_root(T, P, cx, "liquid")
    ev = _choose_root(T, P, cy, "vapor")
    isfinite(el) && isfinite(ev) || return nothing
    rl = el / (cx.volume_A3 * N_A * ANGSTROM3)
    rv = ev / (cy.volume_A3 * N_A * ANGSTROM3)
    # Exclude the homogeneous solution manifold explicitly.
    rl > rv * (1.0 + 1.0e-5) || return nothing
    sl = _at_density(T, rl, x, m, sigma, epsilon, kij)
    sv = _at_density(T, rv, y, m, sigma, epsilon, kij)
    all(isfinite, sl.lnphi) && all(isfinite, sv.lnphi) || return nothing
    f = [log(x[i]) + sl.lnphi[i] - log(y[i]) - sv.lnphi[i]
         for i in 1:2]
    all(isfinite, f) || return nothing
    return (; f, P, y, rl, rv, sl, sv)
end

function _bubble_newton(u0, T, x, m, sigma, epsilon, kij, cx)
    u = copy(u0)
    for iteration in 1:55
        base = _bubble_residual(u, T, x, m, sigma, epsilon, kij, cx)
        base === nothing && return nothing
        normf = maximum(abs.(base.f))
        if normf < 2.0e-9
            return merge(base, (; iterations=iteration))
        end
        jac = zeros(2, 2)
        valid = true
        for j in 1:2
            h = 2.0e-5
            up = copy(u)
            um = copy(u)
            up[j] += h
            um[j] -= h
            plus = _bubble_residual(up, T, x, m, sigma, epsilon, kij, cx)
            minus = _bubble_residual(um, T, x, m, sigma, epsilon, kij, cx)
            if plus !== nothing && minus !== nothing
                jac[:, j] = (plus.f - minus.f) / (2.0 * h)
            elseif plus !== nothing
                jac[:, j] = (plus.f - base.f) / h
            elseif minus !== nothing
                jac[:, j] = (base.f - minus.f) / h
            else
                valid = false
                break
            end
        end
        valid || return nothing
        det = jac[1, 1] * jac[2, 2] - jac[1, 2] * jac[2, 1]
        isfinite(det) && abs(det) > 1.0e-14 || return nothing
        f1, f2 = base.f
        step = [
            (-f1 * jac[2, 2] + f2 * jac[1, 2]) / det,
            (-f2 * jac[1, 1] + f1 * jac[2, 1]) / det,
        ]
        all(isfinite, step) || return nothing
        scale = max(1.0, abs(step[1]) / 1.5, abs(step[2]) / 3.0)
        step ./= scale
        accepted = false
        damping = 1.0
        for _ in 1:20
            trial_u = u + damping * step
            trial = _bubble_residual(trial_u, T, x, m, sigma, epsilon, kij, cx)
            if trial !== nothing &&
               maximum(abs.(trial.f)) < normf * (1.0 - 1.0e-4 * damping)
                u = trial_u
                accepted = true
                break
            end
            damping *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _pure_endpoint(T, x, m, sigma, epsilon, kij, cx, Pguess)
    for factor in (1.0, 0.5, 0.2, 2.0, 0.05)
        lp = log(Pguess * factor)
        for iteration in 1:60
            P = exp(lp)
            roots = _roots(T, P, cx)
            length(roots) >= 2 || break
            el, ev = last(roots), first(roots)
            rl = el / (cx.volume_A3 * N_A * ANGSTROM3)
            rv = ev / (cx.volume_A3 * N_A * ANGSTROM3)
            rl > rv * (1.0 + 1.0e-5) || break
            sl = _at_density(T, rl, x, m, sigma, epsilon, kij)
            sv = _at_density(T, rv, x, m, sigma, epsilon, kij)
            active = findfirst(t -> t > 0.0, x)
            f = sl.lnphi[active] - sv.lnphi[active]
            isfinite(f) || break
            if abs(f) < 2.0e-9
                return (
                    P_Pa=P, y_vapor=copy(x),
                    rho_liquid_mol_m3=rl, rho_vapor_mol_m3=rv,
                    converged=true, iterations=iteration,
                    fugacity_residual=[f],
                    pressure_residual_liquid=(sl.P_Pa-P)/P,
                    pressure_residual_vapor=(sv.P_Pa-P)/P,
                    reason="",
                )
            end
            derivative = sl.Z - sv.Z
            abs(derivative) > 1.0e-12 || break
            step = clamp(-f / derivative, -1.5, 1.5)
            accepted = false
            damping = 1.0
            for _ in 1:20
                pp = exp(lp + damping * step)
                rr = _roots(T, pp, cx)
                if length(rr) >= 2
                    al, zl = _eos(last(rr), cx)
                    av, zv = _eos(first(rr), cx)
                    if zl > 0.0 && zv > 0.0
                        ff = al + zl - 1.0 - log(zl) -
                             (av + zv - 1.0 - log(zv))
                        if abs(ff) < abs(f)
                            lp += damping * step
                            accepted = true
                            break
                        end
                    end
                end
                damping *= 0.5
            end
            accepted || break
        end
    end
    return _bubble_failure(x, "pure endpoint saturation solve did not converge")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal liquid/vapor fugacity equality. Returns pressure,
normalized vapor composition, distinct molar phase densities, and convergence
diagnostics. Binary composition endpoints are treated as pure saturation.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, mm, ss, ee, kk = _validate(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    cx = _cache(T, x, mm, ss, ee, kk)

    # A low-pressure liquid supplies a parameter-based fugacity estimate.
    # There are no compound identities or public-case lookups in this solve.
    pscale = R * T / (N_A * ANGSTROM3 * cx.s3)
    P0 = max(1.0e-3, pscale * 1.0e-6)
    roots0 = _roots(T, P0, cx)
    length(roots0) >= 2 ||
        return _bubble_failure(x, "no low-pressure liquid branch for initialization")
    rl0 = last(roots0) / (cx.volume_A3 * N_A * ANGSTROM3)
    sl0 = _at_density(T, rl0, x, mm, ss, ee, kk)
    all(isfinite, sl0.lnphi) ||
        return _bubble_failure(x, "nonfinite initialization fugacity")
    active = findall(t -> t > 0.0, x)
    logf = [log(x[i]) + sl0.lnphi[i] + log(P0) for i in active]
    logp = _logsumexp(logf)
    isfinite(logp) && -45.0 < logp < 45.0 ||
        return _bubble_failure(x, "initial pressure estimate is out of range")
    Pguess = exp(logp)
    if length(active) == 1
        return _pure_endpoint(T, x, mm, ss, ee, kk, cx, Pguess)
    end
    yguess = clamp(exp(logf[1] - logp), 1.0e-9, 1.0 - 1.0e-9)

    for factor in (0.5, 1.0, 0.2, 2.0, 0.05, 5.0)
        sol = _bubble_newton(
            [log(Pguess * factor), _logit(yguess)],
            T, x, mm, ss, ee, kk, cx,
        )
        if sol !== nothing
            presl = abs(sol.sl.P_Pa / sol.P - 1.0)
            presv = abs(sol.sv.P_Pa / sol.P - 1.0)
            good = sol.P > 0.0 && sol.rl > sol.rv > 0.0 &&
                   presl < 1.0e-8 && presv < 1.0e-8 &&
                   maximum(abs.(sol.f)) < 2.0e-9
            if good
                return (
                    P_Pa = sol.P,
                    y_vapor = sol.y / sum(sol.y),
                    rho_liquid_mol_m3 = sol.rl,
                    rho_vapor_mol_m3 = sol.rv,
                    converged = true,
                    iterations = sol.iterations,
                    fugacity_residual = sol.f,
                    pressure_residual_liquid = presl,
                    pressure_residual_vapor = presv,
                    reason = "",
                )
            end
        end
    end
    return _bubble_failure(x, "distinct-phase bubble solve did not converge")
end

end