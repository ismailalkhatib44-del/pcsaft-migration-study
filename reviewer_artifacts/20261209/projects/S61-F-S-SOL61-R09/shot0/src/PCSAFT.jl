module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, NA

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_FACTOR = NA * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_LIMIT = ETA_MAX * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1. Tuple index k corresponds to i=k-1.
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

# Small forward-mode differential scalar. All thermodynamic derivatives
# are derivatives of the implemented residual Helmholtz function.
struct Jet <: Number
    v::Float64
    d::Vector{Float64}
end

function seed(v::Real, n::Int, k::Int)
    d = zeros(Float64, n)
    d[k] = 1.0
    return Jet(Float64(v), d)
end

value(a::Jet) = a.v
value(a::Real) = Float64(a)

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d .+ b.d)
Base.:+(a::Jet, b::Real) = Jet(a.v + b, a.d)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, .-a.d)
Base.:-(a::Jet, b::Jet) = Jet(a.v - b.v, a.d .- b.d)
Base.:-(a::Jet, b::Real) = Jet(a.v - b, a.d)
Base.:-(a::Real, b::Jet) = Jet(a - b.v, .-b.d)
Base.:*(a::Jet, b::Jet) = Jet(a.v * b.v, b.v .* a.d .+ a.v .* b.d)
Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.d .* b)
Base.:*(a::Real, b::Jet) = b * a
Base.:/(a::Jet, b::Jet) =
    Jet(a.v / b.v, (a.d .- (a.v / b.v) .* b.d) ./ b.v)
Base.:/(a::Jet, b::Real) = Jet(a.v / b, a.d ./ b)
Base.:/(a::Real, b::Jet) =
    Jet(a / b.v, (-a / b.v) .* (b.d ./ b.v))

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0, zeros(Float64, length(a.d)))
    return Jet(a.v^n, (n * a.v^(n - 1)) .* a.d)
end

function Base.exp(a::Jet)
    v = exp(a.v)
    return Jet(v, v .* a.d)
end

Base.log(a::Jet) = Jet(log(a.v), a.d ./ a.v)
Base.log1p(a::Jet) = Jet(log1p(a.v), a.d ./ (1.0 + a.v))

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    eij::Matrix{Float64}
    sigma3ij::Matrix{Float64}
end

function positive_scalar(v, label)
    v isa Real || throw(ArgumentError("$label must be a real number"))
    f = Float64(v)
    isfinite(f) && f > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return f
end

function real_vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    local a
    try
        a = Float64.(collect(v))
    catch
        throw(ArgumentError("$label must contain real numbers"))
    end
    all(isfinite, a) || throw(ArgumentError("$label must be finite"))
    return a
end

function make_model(m, sigma, epsilon, kij)
    mm = real_vector(m, "m")
    ss = real_vector(sigma, "sigma_A")
    ee = real_vector(epsilon, "epsilon_K")
    n = length(mm)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component parameter vectors must have equal lengths"))
    all(v -> v > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    local kk
    try
        kk = Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numbers"))
    end
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * (kk[i, j] + kk[j, i])
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    eij = [sqrt(ee[i]) * sqrt(ee[j]) * (1.0 - kk[i, j])
           for i in 1:n, j in 1:n]
    sij3 = [(0.5 * (ss[i] + ss[j]))^3 for i in 1:n, j in 1:n]
    all(isfinite, eij) && all(isfinite, sij3) ||
        throw(ArgumentError("component parameters exceed floating-point range"))
    return Model(mm, ss, ee, kk, eij, sij3)
end

function composition(x, n)
    xx = real_vector(x, "x")
    length(xx) == n || throw(ArgumentError("x has the wrong length"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    s = sum(xx)
    isfinite(s) && s > 0.0 && isapprox(s, 1.0; atol=1.0e-8, rtol=1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xx ./ s
end

function masses(v, n)
    a = real_vector(v, "molar_mass_g_mol")
    length(a) == n || throw(ArgumentError("molar masses have the wrong length"))
    all(t -> t > 0.0, a) ||
        throw(ArgumentError("molar masses must be positive"))
    return a
end

# This preparation also accepts differential T and independent x variables.
# Independent composition derivatives are deliberately not normalized.
function prepare(T, x, model::Model)
    n = length(model.m)
    d = [model.sigma[i] * (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
         for i in 1:n]
    s = ntuple(4) do k
        acc = 0.0
        for i in 1:n
            acc += x[i] * model.m[i] * d[i]^(k - 1)
        end
        acc
    end
    mb = s[1]
    f1 = (mb - 1.0) / mb
    f2 = f1 * (mb - 2.0) / mb
    aa = ntuple(k -> A0[k] + f1 * A1[k] + f2 * A2[k], 7)
    bb = ntuple(k -> B0[k] + f1 * B1[k] + f2 * B2[k], 7)
    D1 = 0.0
    D2 = 0.0
    for i in 1:n, j in 1:n
        w = x[i] * x[j] * model.m[i] * model.m[j] * model.sigma3ij[i, j]
        e = model.eij[i, j] / T
        D1 += w * e
        D2 += w * e^2
    end
    c = (pi / 6.0) * NUMBER_FACTOR * s[4]
    r1 = s[2] * s[3] / (s[1] * s[4])
    r2 = s[3]^3 / (s[1] * s[4]^2)
    v = [0.5 * d[i] * s[3] / s[4] for i in 1:n]
    return (T=T, x=x, m=model.m, d=d, s3=s[4], mbar=mb,
            c=c, r1=r1, r2=r2, v=v, a=aa, b=bb, D1=D1, D2=D2)
end

function usable(pr)
    return all(isfinite, (value(pr.c), value(pr.s3), value(pr.r1),
                          value(pr.r2), value(pr.D1), value(pr.D2))) &&
           value(pr.c) > 0.0 && value(pr.s3) > 0.0
end

function integrals(eta, pr)
    I1 = pr.a[7]
    I2 = pr.b[7]
    J1 = 7.0 * pr.a[7]
    J2 = 7.0 * pr.b[7]
    for k in 6:-1:1
        I1 = I1 * eta + pr.a[k]
        I2 = I2 * eta + pr.b[k]
        J1 = J1 * eta + k * pr.a[k]
        J2 = J2 * eta + k * pr.b[k]
    end
    # Jq = derivative of eta*Iq with respect to eta.
    return I1, I2, J1, J2
end

function compressibility_terms(eta, mb)
    u = 1.0 - eta
    w = u * (2.0 - eta)
    f = (8.0 * eta - 2.0 * eta^2) / u^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) / w^2
    C1 = 1.0 / (1.0 + mb * f + (1.0 - mb) * g)
    C2 = -C1^2 * (
        mb * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
        (1.0 - mb) * (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) / w^3
    )
    return C1, C2
end

# Reduced residual Helmholtz energy, Ares/(nRT).
# The BMCSL expression is rewritten using density-independent moment ratios;
# it therefore has a regular, cancellation-free vacuum limit.
function energy(eta, pr)
    u = 1.0 - eta
    ahs = 3.0 * pr.r1 * eta / u + pr.r2 * eta / u^2 +
          (pr.r2 - 1.0) * log1p(-eta)
    chain = 0.0
    for i in eachindex(pr.m)
        v = pr.v[i]
        g = 1.0 / u + 3.0 * v * eta / u^2 + 2.0 * v^2 * eta^2 / u^3
        chain += pr.x[i] * (pr.m[i] - 1.0) * log(g)
    end
    ahc = pr.mbar * ahs - chain
    I1, I2, _, _ = integrals(eta, pr)
    C1, _ = compressibility_terms(eta, pr.mbar)
    number_density = 6.0 * eta / (pi * pr.s3)
    adisp = -2.0 * pi * number_density * I1 * pr.D1 -
            pi * number_density * pr.mbar * C1 * I2 * pr.D2
    return ahc + adisp
end

# Analytical density derivative, Appendix A.25-A.31.
# Used for efficient root finding; returned state derivatives are independently
# obtained by differentiating energy().
function compressibility(eta, pr)
    u = 1.0 - eta
    zhs = eta / u + 3.0 * pr.r1 * eta / u^2 +
          pr.r2 * eta^2 * (3.0 - eta) / u^3
    chain = 0.0
    for i in eachindex(pr.m)
        v = pr.v[i]
        g = 1.0 / u + 3.0 * v * eta / u^2 + 2.0 * v^2 * eta^2 / u^3
        rg = eta / u^2 + 3.0 * v * eta / u^2 +
             6.0 * v * eta^2 / u^3 + 4.0 * v^2 * eta^2 / u^3 +
             6.0 * v^2 * eta^3 / u^4
        chain += pr.x[i] * (pr.m[i] - 1.0) * rg / g
    end
    zhc = pr.mbar * zhs - chain
    _, I2, J1, J2 = integrals(eta, pr)
    C1, C2 = compressibility_terms(eta, pr.mbar)
    number_density = 6.0 * eta / (pi * pr.s3)
    zdisp = -2.0 * pi * number_density * J1 * pr.D1 -
            pi * number_density * pr.mbar *
            (C1 * J2 + C2 * eta * I2) * pr.D2
    return 1.0 + zhc + zdisp
end

pressure_eta(eta, pr) = (eta / pr.c) * R * pr.T * compressibility(eta, pr)

function pressure_slope(eta::Float64, pr)
    a = pressure_eta(seed(eta, 1, 1), pr)
    return a.d[1]
end

opposite(a, b) = (a < 0.0 && b > 0.0) || (a > 0.0 && b < 0.0)

function bisect(f, lo::Float64, hi::Float64)
    flo = f(lo)
    fhi = f(hi)
    isfinite(flo) && isfinite(fhi) || return NaN
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    opposite(flo, fhi) || return NaN
    for _ in 1:100
        mid = lo + 0.5 * (hi - lo)
        (mid == lo || mid == hi) && return mid
        fm = f(mid)
        isfinite(fm) || return NaN
        fm == 0.0 && return mid
        if opposite(flo, fm)
            hi = mid
        else
            lo = mid
            flo = fm
        end
    end
    return lo + 0.5 * (hi - lo)
end

# Sample both dilute and dense regions. Locate sampled extrema with an exact
# pressure derivative and insert them, resolving roots close to a spinodal.
function density_curve(pr, pressure_hint::Float64)
    etaideal = pressure_hint * pr.c / (R * pr.T)
    emin = clamp(min(1.0e-10, etaideal * 1.0e-4), 1.0e-280, 1.0e-10)
    grid = vcat([0.0],
                exp.(range(log(emin), log(0.12); length=180)),
                collect(range(1.0e-4, ETA_LIMIT; length=620)))
    sort!(grid)
    unique!(grid)
    pp = [pressure_eta(e, pr) for e in grid]
    extrema = Float64[]
    for k in 2:(length(grid) - 1)
        dl = pp[k] - pp[k - 1]
        dr = pp[k + 1] - pp[k]
        if isfinite(dl) && isfinite(dr) && opposite(dl, dr)
            lo, hi = grid[k - 1], grid[k + 1]
            sl, sh = pressure_slope(lo, pr), pressure_slope(hi, pr)
            if isfinite(sl) && isfinite(sh) && opposite(sl, sh)
                e = bisect(t -> pressure_slope(t, pr), lo, hi)
                isfinite(e) && push!(extrema, e)
            end
        end
    end
    append!(grid, extrema)
    sort!(grid)
    unique!(grid)
    return (eta=grid, pressures=[pressure_eta(e, pr) for e in grid],
            spinodals=sort!(unique!(extrema)))
end

function density_roots(pr, P::Float64; curve=nothing)
    curve === nothing && (curve = density_curve(pr, P))
    # These extra points retain accuracy at pressures far below the hint used
    # to construct a reusable curve.
    etaideal = P * pr.c / (R * pr.T)
    extra = Float64[]
    for factor in (0.001, 1.0, 100.0)
        e = etaideal * factor
        isfinite(e) && 0.0 < e < ETA_LIMIT && push!(extra, e)
    end
    grid = copy(curve.eta)
    append!(grid, extra)
    sort!(grid)
    unique!(grid)
    ff = [pressure_eta(e, pr) - P for e in grid]
    candidates = Float64[]
    for k in 1:(length(grid) - 1)
        fl, fh = ff[k], ff[k + 1]
        isfinite(fl) && isfinite(fh) || continue
        fl == 0.0 && grid[k] > 0.0 && push!(candidates, grid[k])
        if opposite(fl, fh)
            e = bisect(t -> pressure_eta(t, pr) - P, grid[k], grid[k + 1])
            isfinite(e) && push!(candidates, e)
        end
    end
    ff[end] == 0.0 && push!(candidates, grid[end])
    sort!(candidates)
    roots = Float64[]
    for e in candidates
        slope = pressure_slope(e, pr)
        residual = abs(pressure_eta(e, pr) - P)
        if 0.0 < e < ETA_LIMIT && isfinite(slope) && slope > 0.0 &&
           residual <= max(1.0e-6, 1.0e-8 * P)
            if isempty(roots) ||
               abs(e - roots[end]) > 1.0e-8 * max(e, roots[end], 1.0e-300)
                push!(roots, e)
            end
        end
    end
    return roots
end

function failed_state(n, reason)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN, P_Pa=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_TP_J_mol=NaN,
            lnphi=fill(NaN, n), converged=false, reason=reason)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Fixed-density non-associating PC-SAFT. Density is mol/m³, pressure Pa,
temperature K, segment diameter Å, and epsilon/k K. Vacuum density is allowed.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive_scalar(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    model = make_model(m, sigma_A, epsilon_K, kij)
    xx = composition(x, length(model.m))
    pr = prepare(T, xx, model)
    usable(pr) ||
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false,
                reason="parameters exceed numerical range")
    eta = rho * pr.c
    eta < ETA_LIMIT ||
        throw(DomainError(eta, "density reaches or exceeds the segment packing limit"))
    Z = compressibility(eta, pr)
    A = R * T * energy(eta, pr)
    P = rho * R * T * Z
    ok = all(isfinite, (P, Z, A))
    return (P_Pa=P, Z=Z, Ares_J_mol=A, converged=ok,
            reason=ok ? "" : "nonfinite equation-of-state result")
end

function state_properties(T, rho, xx, model, mass)
    n = length(xx)
    nv = n + 2
    Td = seed(T, nv, 1)
    rd = seed(rho, nv, 2)
    xd = [seed(xx[i], nv, i + 2) for i in 1:n]
    pr = prepare(Td, xd, model)
    a = energy(rd * pr.c, pr)
    Z = 1.0 + rho * a.d[2]
    isfinite(Z) && Z > 0.0 ||
        return failed_state(n, "nonpositive or nonfinite compressibility")
    ax = a.d[3:end]
    weighted = sum(xx .* ax)
    mu = [a.v + Z - 1.0 + ax[i] - weighted for i in 1:n]
    lnphi = mu .- log(Z)
    A = R * T * a.v
    H = R * T * (-T * a.d[1] + Z - 1.0)
    # Public reference convention: ideal gas at the same T and density.
    S = R * (-a.v - T * a.d[1])
    STP = S + R * log(Z)
    GTP = R * T * (a.v + Z - 1.0 - log(Z))
    P = rho * R * T * Z
    ok = all(isfinite, (rho, Z, A, H, S, STP, GTP, P)) &&
         all(isfinite, lnphi)
    ok || return failed_state(n, "nonfinite thermodynamic derivative")
    return (rho_mol_m3=rho, rho_kg_m3=rho * sum(xx .* mass) * 1.0e-3,
            Z=Z, P_Pa=P, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=S, Sres_TP_J_mol_K=STP, Gres_TP_J_mol=GTP,
            lnphi=lnphi, converged=true, reason="")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Return a homogeneous state on the requested density branch.
`phase` is "vapor", "liquid", or "stable". Stable minimizes homogeneous
molar Gibbs energy among mechanically stable density roots at the supplied x.
Sres_J_mol_K follows the supplied public table's fixed-density convention;
Sres_TP_J_mol_K additionally supplies the fixed-pressure residual entropy.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = positive_scalar(T_K, "T_K")
    P = positive_scalar(P_Pa, "P_Pa")
    model = make_model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    xx = composition(x, n)
    mass = masses(molar_mass_g_mol, n)
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    pr = prepare(T, xx, model)
    usable(pr) || return failed_state(n, "parameters exceed numerical range")
    roots = density_roots(pr, P)
    isempty(roots) &&
        return failed_state(n, "no mechanically stable density root was resolved")
    local e
    if ph == "vapor"
        e = first(roots)
    elseif ph == "liquid"
        e = last(roots)
    else
        gg = [energy(t, pr) + compressibility(t, pr) - 1.0 -
              log(P * pr.c / (t * R * T)) for t in roots]
        all(isfinite, gg) || return failed_state(n, "nonfinite root Gibbs energy")
        e = roots[argmin(gg)]
    end
    rho = e / pr.c
    result = state_properties(T, rho, xx, model, mass)
    if result.converged &&
       abs(result.P_Pa - P) > max(1.0e-5, 2.0e-8 * P)
        return failed_state(n, "density root failed the pressure residual check")
    end
    return result
end

# Residual chemical potentials at fixed density, without -log(Z).
# This form remains real during Newton steps through negative-pressure regions.
function potentials(T, rho, x, model)
    n = length(x)
    nv = n + 1
    rd = seed(rho, nv, 1)
    xd = [seed(x[i], nv, i + 1) for i in 1:n]
    pr = prepare(T, xd, model)
    usable(pr) || return nothing
    eta = rd * pr.c
    0.0 < eta.v < ETA_LIMIT || return nothing
    a = energy(eta, pr)
    Z = 1.0 + rho * a.d[1]
    ax = a.d[2:end]
    weighted = sum(x .* ax)
    mu = [a.v + Z - 1.0 + ax[i] - weighted for i in 1:n]
    all(isfinite, mu) && isfinite(Z) || return nothing
    return (a=a.v, Z=Z, mu=mu, P=rho * R * T * Z)
end

function failed_bubble(reason)
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, reason=reason)
end

function saturation_difference(pr, curve, P)
    rr = density_roots(pr, P; curve=curve)
    length(rr) >= 2 || return nothing
    el, ev = last(rr), first(rr)
    rl, rv = el / pr.c, ev / pr.c
    rl > rv * (1.0 + 1.0e-5) || return nothing
    # Use target pressure in log(Z), which is more accurate near P=0.
    zl = P / (rl * R * pr.T)
    zv = P / (rv * R * pr.T)
    gl = energy(el, pr) + zl - 1.0 - log(zl)
    gv = energy(ev, pr) + zv - 1.0 - log(zv)
    f = gl - gv
    isfinite(f) || return nothing
    return (f=f, rhol=rl, rhov=rv)
end

# Parameterized pure saturation, used for endpoints and initial estimates.
function pure_saturation(T, model, i)
    pm = make_model([model.m[i]], [model.sigma[i]], [model.epsilon[i]],
                    zeros(1, 1))
    pr = prepare(T, [1.0], pm)
    usable(pr) || return nothing
    hint = 0.02 * R * T / pr.c
    isfinite(hint) && hint > 0.0 || return nothing
    curve = density_curve(pr, hint)
    length(curve.spinodals) >= 2 || return nothing
    sp = [pressure_eta(e, pr) for e in curve.spinodals]
    all(isfinite, sp) || return nothing
    pmax, pmin = maximum(sp), minimum(sp)
    pmax > 0.0 || return nothing
    lo = pmin > 0.0 ? pmin * (1.0 + 1.0e-9) : pmax * 1.0e-80
    hi = pmax * (1.0 - 1.0e-9)
    0.0 < lo < hi || return nothing
    previous = nothing
    for lp in range(log(lo), log(hi); length=130)
        p = exp(lp)
        v = saturation_difference(pr, curve, p)
        v === nothing && continue
        if abs(v.f) < 1.0e-10
            return (P=p, rhol=v.rhol, rhov=v.rhov)
        end
        if previous !== nothing && opposite(previous.f, v.f)
            f = function(t)
                q = saturation_difference(pr, curve, exp(t))
                q === nothing ? NaN : q.f
            end
            root = bisect(f, previous.lp, Float64(lp))
            isfinite(root) || return nothing
            p = exp(root)
            q = saturation_difference(pr, curve, p)
            q !== nothing && abs(q.f) < 1.0e-8 ||
                return nothing
            return (P=p, rhol=q.rhol, rhov=q.rhov)
        end
        previous = (lp=Float64(lp), f=v.f)
    end
    return nothing
end

function logistic_composition(z)
    if z >= 0.0
        t = exp(-z)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(z)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

function bubble_residual(u, T, x, model, pscale)
    all(isfinite, u) || return nothing
    u[1] > u[2] + 1.0e-5 || return nothing
    -700.0 < u[1] < 700.0 && -700.0 < u[2] < 700.0 ||
        return nothing
    rl, rv = exp(u[1]), exp(u[2])
    y = logistic_composition(u[3])
    all(t -> t > 0.0 && isfinite(t), y) || return nothing
    l = potentials(T, rl, x, model)
    l === nothing && return nothing
    v = potentials(T, rv, y, model)
    v === nothing && return nothing
    r = [(l.P - v.P) / pscale,
         u[1] - u[2] + log(x[1]) - log(y[1]) + l.mu[1] - v.mu[1],
         u[1] - u[2] + log(x[2]) - log(y[2]) + l.mu[2] - v.mu[2]]
    all(isfinite, r) || return nothing
    return (r=r, l=l, v=v, y=y, rhol=rl, rhov=rv)
end

function certify_bubble(q, T, x, model)
    P = 0.5 * (q.l.P + q.v.P)
    isfinite(P) && P > 0.0 || return nothing
    abs(q.l.P - q.v.P) <= max(1.0e-7, 1.0e-7 * P) || return nothing
    q.l.Z > 0.0 && q.v.Z > 0.0 || return nothing
    q.rhol > q.rhov * (1.0 + 1.0e-4) || return nothing
    prl = prepare(T, x, model)
    prv = prepare(T, q.y, model)
    el, ev = q.rhol * prl.c, q.rhov * prv.c
    pressure_slope(el, prl) > 0.0 && pressure_slope(ev, prv) > 0.0 ||
        return nothing
    # Require outer branches, excluding an LLE solution mislabeled as VLE.
    rl = density_roots(prl, P)
    rv = density_roots(prv, P)
    isempty(rl) || isempty(rv) ? (return nothing) : nothing
    abs(last(rl) / prl.c - q.rhol) <= 2.0e-6 * q.rhol || return nothing
    abs(first(rv) / prv.c - q.rhov) <= 2.0e-6 * q.rhov || return nothing
    lnphil = q.l.mu .- log(q.l.Z)
    lnphiv = q.v.mu .- log(q.v.Z)
    fugacity_error = maximum(abs.(log.(x) .+ lnphil .-
                                  log.(q.y) .- lnphiv))
    fugacity_error < 2.0e-7 || return nothing
    return (P_Pa=P, y_vapor=q.y ./ sum(q.y),
            rho_liquid_mol_m3=q.rhol, rho_vapor_mol_m3=q.rhov,
            converged=true, reason="", fugacity_residual=fugacity_error,
            pressure_relative_residual=abs(q.l.P - q.v.P) / P)
end

function bubble_newton(T, x, model, rl0, rv0, y0, pscale)
    rl0 > rv0 * (1.0 + 1.0e-4) || return nothing
    z0 = log(y0[1]) - log(y0[2])
    u = [log(rl0), log(rv0), z0]
    q = bubble_residual(u, T, x, model, pscale)
    q === nothing && return nothing
    for _ in 1:90
        residual_norm = maximum(abs.(q.r))
        if residual_norm < 1.0e-10
            certified = certify_bubble(q, T, x, model)
            certified !== nothing && return certified
        end
        J = zeros(3, 3)
        h = 1.0e-5
        for j in 1:3
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            qp = bubble_residual(up, T, x, model, pscale)
            qm = bubble_residual(um, T, x, model, pscale)
            if qp !== nothing && qm !== nothing
                J[:, j] = (qp.r - qm.r) / (2.0 * h)
            elseif qp !== nothing
                J[:, j] = (qp.r - q.r) / h
            elseif qm !== nothing
                J[:, j] = (q.r - qm.r) / h
            else
                return nothing
            end
        end
        local step
        try
            step = -(J \ q.r)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        limiter = max(1.0, abs(step[1]), abs(step[2]), abs(step[3]) / 2.0)
        step ./= limiter
        accepted = false
        alpha = 1.0
        for _ in 1:28
            unew = u .+ alpha .* step
            qnew = bubble_residual(unew, T, x, model, pscale)
            if qnew !== nothing &&
               maximum(abs.(qnew.r)) < residual_norm * (1.0 - 1.0e-4 * alpha)
                u, q = unew, qnew
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary VLE bubble point with normalized vapor composition.
Only certified, distinct liquid/vapor solutions return converged=true.
Pure endpoints are treated as pure saturation calculations.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = positive_scalar(T_K, "T_K")
    model = make_model(m, sigma_A, epsilon_K, kij)
    length(model.m) == 2 || throw(ArgumentError("bubble_point requires two components"))
    x = composition(x_liquid, 2)
    masses(molar_mass_g_mol, 2)
    sats = [pure_saturation(T, model, i) for i in 1:2]
    if x[1] == 0.0 || x[2] == 0.0
        i = x[1] > 0.0 ? 1 : 2
        s = sats[i]
        s === nothing && return failed_bubble("no pure saturation solution was resolved")
        pr = prepare(T, x, model)
        pl = pressure_eta(s.rhol * pr.c, pr)
        pv = pressure_eta(s.rhov * pr.c, pr)
        if !(s.rhol > s.rhov * (1.0 + 1.0e-4) &&
             abs(pl - pv) <= max(1.0e-7, 1.0e-7 * s.P) &&
             abs(pl - s.P) <= max(1.0e-7, 1.0e-7 * s.P))
            return failed_bubble("pure saturation failed its pressure check")
        end
        return (P_Pa=s.P, y_vapor=copy(x),
                rho_liquid_mol_m3=s.rhol, rho_vapor_mol_m3=s.rhov,
                converged=true, reason="")
    end

    # Saturation pressures are initialization only. When a pure component is
    # supercritical, use a smooth parameter-based scale, never a name lookup.
    estimates = Float64[]
    for i in 1:2
        if sats[i] !== nothing
            push!(estimates, sats[i].P)
        else
            purex = i == 1 ? [1.0, 0.0] : [0.0, 1.0]
            pri = prepare(T, purex, model)
            usable(pri) || return failed_bubble("parameters exceed numerical range")
            tscale = model.epsilon[i] * (0.5 * model.m[i] + 0.8)
            exponent = clamp(5.0 * (1.0 - tscale / T), -50.0, 50.0)
            p = 0.02 * R * T / pri.c * exp(exponent)
            isfinite(p) && p > 0.0 ||
                return failed_bubble("initial pressure exceeds numerical range")
            push!(estimates, p)
        end
    end
    Pguess = sum(x .* estimates)
    isfinite(Pguess) && Pguess > 0.0 ||
        return failed_bubble("no finite pressure initialization")
    yg = (x .* estimates) ./ Pguess
    yg1 = clamp(yg[1], 1.0e-12, 1.0 - 1.0e-12)
    yseeds = unique([yg1, 0.02, 0.15, 0.5, 0.85, 0.98,
                    clamp(x[1] - 0.25, 0.001, 0.999),
                    clamp(x[1] + 0.25, 0.001, 0.999), x[1]])
    prl = prepare(T, x, model)
    usable(prl) || return failed_bubble("parameters exceed numerical range")
    lcurve = density_curve(prl, Pguess)

    for pfactor in (1.0, 0.25, 4.0)
        P0 = Pguess * pfactor
        isfinite(P0) && P0 > 0.0 || continue
        lr = density_roots(prl, P0; curve=lcurve)
        etal = Float64[]
        !isempty(lr) && last(lr) > 0.12 && push!(etal, last(lr))
        append!(etal, [0.42, 0.55, 0.28])
        unique!(etal)
        for y1 in yseeds
            y0 = [y1, 1.0 - y1]
            prv = prepare(T, y0, model)
            usable(prv) || continue
            vr = density_roots(prv, P0)
            rv0 = P0 / (R * T)
            if !isempty(vr) && first(vr) < 0.18
                rv0 = first(vr) / prv.c
            else
                rv0 = clamp(rv0 * prv.c, 1.0e-14, 0.06) / prv.c
            end
            for el in etal
                result = bubble_newton(T, x, model, el / prl.c, rv0, y0, P0)
                result !== nothing && return result
            end
        end
    end
    return failed_bubble("no distinct, mechanically stable VLE solution was certified")
end

end