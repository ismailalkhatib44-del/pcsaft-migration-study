module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

# Non-associating PC-SAFT: Gross and Sadowski (2001), Appendix A.
# The supplied Titan implementation informed the migration and corrections.
const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM_M = 1.0e-10
const NUMBER_FACTOR = N_A * 1.0e-30
const PI6 = pi / 6.0
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)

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

# A private first-order forward-differentiation scalar.
# Tangents are never normalized or otherwise constrained.
struct Jet
    value::Float64
    partial::Vector{Float64}
end

Base.:+(a::Jet, b::Jet) = Jet(a.value + b.value, a.partial .+ b.partial)
Base.:+(a::Jet, b::Real) = Jet(a.value + b, copy(a.partial))
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.value, .-a.partial)
Base.:-(a::Jet, b::Jet) = Jet(a.value - b.value, a.partial .- b.partial)
Base.:-(a::Jet, b::Real) = Jet(a.value - b, copy(a.partial))
Base.:-(a::Real, b::Jet) = (-b) + a
Base.:*(a::Jet, b::Jet) =
    Jet(a.value * b.value, b.value .* a.partial .+ a.value .* b.partial)
Base.:*(a::Jet, b::Real) = Jet(a.value * b, a.partial .* b)
Base.:*(a::Real, b::Jet) = b * a

function Base.:/(a::Jet, b::Jet)
    v = a.value / b.value
    Jet(v, (a.partial .- v .* b.partial) ./ b.value)
end
Base.:/(a::Jet, b::Real) = Jet(a.value / b, a.partial ./ b)
function Base.:/(a::Real, b::Jet)
    v = a / b.value
    Jet(v, (-v / b.value) .* b.partial)
end

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0, zeros(length(a.partial)))
    n == 1 && return Jet(a.value, copy(a.partial))
    Jet(a.value^n, (n * a.value^(n - 1)) .* a.partial)
end
Base.log(a::Jet) = Jet(log(a.value), a.partial ./ a.value)
Base.log1p(a::Jet) = Jet(log1p(a.value), a.partial ./ (1.0 + a.value))
function Base.exp(a::Jet)
    v = exp(a.value)
    Jet(v, v .* a.partial)
end

struct CalculationFailure <: Exception
    message::String
end
Base.showerror(io::IO, e::CalculationFailure) = print(io, e.message)

function _positive_scalar(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    f = Float64(v)
    isfinite(f) && f > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    f
end

function _vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    all(z -> z isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    w = Float64.(collect(v))
    all(isfinite, w) || throw(ArgumentError("$name must contain finite values"))
    w
end

function _inputs(T, x, m, sigma, energy, kij; mass=nothing)
    tt = _positive_scalar(T, "T_K")
    xx = _vector(x, "x")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(energy, "epsilon_K")
    for (v, name) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        length(v) == n || throw(ArgumentError("$name must have length $n"))
        all(z -> z > 0.0, v) ||
            throw(ArgumentError("$name must contain positive values"))
    end

    all(z -> z >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    isfinite(sx) && abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(z -> z isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * (kk[i, j] + kk[j, i])
            kk[i, j] = v
            kk[j, i] = v
        end
    end

    masses = nothing
    if mass !== nothing
        masses = _vector(mass, "molar_mass_g_mol")
        length(masses) == n ||
            throw(ArgumentError("molar_mass_g_mol must have length $n"))
        all(z -> z > 0.0, masses) ||
            throw(ArgumentError("molar masses must be positive"))
    end
    (T=tt, x=xx, m=mm, sigma=ss, energy=ee, kij=kk, mass=masses)
end

# Temperature and composition dependent quantities, shared by all density calls.
function _prepare(T, x, m, sigma, energy, kij)
    n = length(x)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * (energy[i] / T)))
         for i in 1:n]
    s0 = x[1] * 0.0
    s1 = s0
    s2 = s0
    s3 = s0
    for i in 1:n
        w = x[i] * m[i]
        s0 += w
        s1 += w * d[i]
        s2 += w * d[i]^2
        s3 += w * d[i]^3
    end
    f1 = (s0 - 1.0) / s0
    f2 = f1 * (s0 - 2.0) / s0
    aa = ntuple(i -> A_COEFF[i][1] + f1 * A_COEFF[i][2] +
                       f2 * A_COEFF[i][3], 7)
    bb = ntuple(i -> B_COEFF[i][1] + f1 * B_COEFF[i][2] +
                       f2 * B_COEFF[i][3], 7)
    e1 = s0 * 0.0
    e2 = s0 * 0.0
    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = (sqrt(energy[i]) * sqrt(energy[j])) * (1.0 - kij[i, j]) / T
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        e1 += w * eij
        e2 += w * eij^2
    end
    (T=T, x=x, m=m, d=d, s0=s0, s1=s1, s2=s2, s3=s3,
     aa=aa, bb=bb, e1=e1, e2=e2)
end

function _polynomial(c, eta)
    p = c[7]
    dp = p * 0.0
    for i in 6:-1:1
        dp = dp * eta + p
        p = p * eta + c[i]
    end
    p, dp
end

# rn is molecular number density in angstrom^-3.
# Moment ratios remove every explicit division by density.
function _terms(rn, q)
    eta = PI6 * rn * q.s3
    u = 1.0 - eta
    z2 = PI6 * rn * q.s2
    alpha = 3.0 * (q.s1 / q.s0) * (q.s2 / q.s3)
    beta = (q.s2 / q.s3)^2 * (q.s2 / q.s0)

    ahs = alpha * eta / u + beta * eta / u^2 +
          (beta - 1.0) * log1p(-eta)
    zhs = eta / u + alpha * eta / u^2 +
          beta * eta^2 * (3.0 - eta) / u^3
    ahc = q.s0 * ahs
    zhc = q.s0 * zhs

    for i in eachindex(q.x)
        h = 0.5 * q.d[i]
        gm = eta / u + 3.0 * h * z2 / u^2 +
             2.0 * h^2 * z2^2 / u^3
        g = 1.0 + gm
        rdg = eta / u^2 +
              h * (3.0 * z2 / u^2 + 6.0 * z2 * eta / u^3) +
              h^2 * (4.0 * z2^2 / u^3 + 6.0 * z2^2 * eta / u^4)
        w = q.x[i] * (q.m[i] - 1.0)
        ahc -= w * log1p(gm)
        zhc -= w * rdg / g
    end

    c1 = 1.0 / (1.0 +
         q.s0 * (8.0 * eta - 2.0 * eta^2) / u^4 +
         (1.0 - q.s0) *
         (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (u^2 * (2.0 - eta)^2))
    c2 = -c1^2 * (
         q.s0 * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
         (1.0 - q.s0) *
         (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
         (u^3 * (2.0 - eta)^3))
    i1, di1 = _polynomial(q.aa, eta)
    i2, di2 = _polynomial(q.bb, eta)
    adisp = -2.0 * pi * rn * i1 * q.e1 -
            pi * rn * q.s0 * c1 * i2 * q.e2
    zdisp = -2.0 * pi * rn * (i1 + eta * di1) * q.e1 -
            pi * rn * q.s0 *
            (c1 * (i2 + eta * di2) + c2 * eta * i2) * q.e2
    (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta)
end

function _properties(T, rho, x, m, sigma, energy, kij)
    n = length(x)
    nd = n + 2
    rn = rho * NUMBER_FACTOR
    dr = zeros(nd)
    dr[1] = rn                    # derivative with respect to log density
    dt = zeros(nd)
    dt[2] = 1.0
    xj = Jet[]
    for i in 1:n
        dx = zeros(nd)
        dx[i + 2] = 1.0           # unconstrained composition derivative
        push!(xj, Jet(x[i], dx))
    end
    q = _prepare(Jet(T, dt), xj, m, sigma, energy, kij)
    t = _terms(Jet(rn, dr), q)
    av = t.a.value
    z = t.Z.value
    isfinite(z) && z > 0.0 ||
        throw(CalculationFailure("nonpositive or nonfinite compressibility"))
    at = t.a.partial[2]
    ax = t.a.partial[3:end]
    mu = av .+ (z - 1.0) .+ ax .- dot(x, ax)
    lnphi = mu .- log(z)
    ares = R * T * av
    hres = R * T * (-T * at + z - 1.0)
    svt = -R * (av + T * at)
    spt = svt + R * log(z)
    all(isfinite, (av, z, ares, hres, svt, spt)) &&
        all(isfinite, lnphi) && all(isfinite, mu) ||
        throw(CalculationFailure("nonfinite thermodynamic properties"))
    (Z=z, Ares_J_mol=ares, Hres_J_mol=hres, Sres_J_mol_K=svt,
     Sres_PT_J_mol_K=spt, lnphi=lnphi, mu_res_over_RT=mu,
     ares_reduced=av, eta=t.eta.value, P_Pa=R * T * rho * z)
end

function _pressure_eta(eta, q)
    rn = eta / (PI6 * q.s3)
    t = _terms(rn, q)
    t.Z * R * q.T * (rn / NUMBER_FACTOR)
end

function _pressure_slope(eta, q)
    rn = Jet(eta / (PI6 * q.s3), [1.0 / (PI6 * q.s3)])
    t = _terms(rn, q)
    p = t.Z * R * q.T * (rn / NUMBER_FACTOR)
    p.value, p.partial[1]
end

function _bisect_zero(f, lo, hi; xtol=1.0e-14, maxiter=100)
    fl = f(lo)
    fh = f(hi)
    isfinite(fl) && isfinite(fh) ||
        throw(CalculationFailure("nonfinite bracket values"))
    fl == 0.0 && return lo
    fh == 0.0 && return hi
    signbit(fl) != signbit(fh) ||
        throw(CalculationFailure("root is not bracketed"))
    for _ in 1:maxiter
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        isfinite(fm) ||
            throw(CalculationFailure("nonfinite root refinement"))
        if fm == 0.0 || hi - lo <= xtol
            return mid
        end
        if signbit(fm) == signbit(fl)
            lo = mid
            fl = fm
        else
            hi = mid
        end
    end
    0.5 * (lo + hi)
end

function _extremum(f, lo, hi, minimize)
    gr = (sqrt(5.0) - 1.0) / 2.0
    s = minimize ? 1.0 : -1.0
    c = hi - gr * (hi - lo)
    d = lo + gr * (hi - lo)
    fc = s * f(c)
    fd = s * f(d)
    for _ in 1:48
        if fc < fd
            hi = d
            d = c
            fd = fc
            c = hi - gr * (hi - lo)
            fc = s * f(c)
        else
            lo = c
            c = d
            fc = fd
            d = lo + gr * (hi - lo)
            fd = s * f(d)
        end
    end
    v = 0.5 * (lo + hi)
    v, f(v)
end

function _unique_sorted(v)
    w = sort(Float64.(v))
    out = Float64[]
    for z in w
        if isempty(out) ||
           abs(z - out[end]) > 1.0e-12 * max(abs(z), abs(out[end]), 1.0e-6)
            push!(out, z)
        end
    end
    out
end

struct RootMap{Q}
    q::Q
    knots::Vector{Float64}
    pressures::Vector{Float64}
end

# Partition the admissible density interval at pressure extrema.
# Local extremum refinement also checks narrow derivative sign changes that
# can be missed by a fixed grid near a critical point.
function _rootmap(q)
    all(isfinite, (q.T, q.s0, q.s1, q.s2, q.s3, q.e1, q.e2)) ||
        throw(CalculationFailure("parameters exceed the numerical range"))
    scale = R * q.T / (PI6 * q.s3 * NUMBER_FACTOR)
    isfinite(scale) && scale > 0.0 ||
        throw(CalculationFailure("invalid density-to-pressure scale"))
    grid = _unique_sorted(vcat(
        [0.0],
        10.0 .^ collect(range(-14.0, log10(0.025); length=56)),
        collect(range(0.025, ETA_MAX; length=200))))
    slope(eta) = _pressure_slope(eta, q)[2] / scale
    ds = [slope(v) for v in grid]
    all(isfinite, ds) ||
        throw(CalculationFailure("nonfinite pressure derivatives"))
    spins = Float64[]
    for i in 1:(length(grid) - 1)
        ds[i] == 0.0 && push!(spins, grid[i])
        if signbit(ds[i]) != signbit(ds[i + 1])
            push!(spins, _bisect_zero(slope, grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        if 0.0 < ds[i] < 0.5 &&
           ds[i] < ds[i - 1] && ds[i] < ds[i + 1] &&
           ds[i - 1] > 0.0 && ds[i + 1] > 0.0
            v, dv = _extremum(slope, grid[i - 1], grid[i + 1], true)
            if dv < 0.0
                push!(spins, _bisect_zero(slope, grid[i - 1], v))
                push!(spins, _bisect_zero(slope, v, grid[i + 1]))
            end
        elseif -0.5 < ds[i] < 0.0 &&
               ds[i] > ds[i - 1] && ds[i] > ds[i + 1] &&
               ds[i - 1] < 0.0 && ds[i + 1] < 0.0
            v, dv = _extremum(slope, grid[i - 1], grid[i + 1], false)
            if dv > 0.0
                push!(spins, _bisect_zero(slope, grid[i - 1], v))
                push!(spins, _bisect_zero(slope, v, grid[i + 1]))
            end
        end
    end
    knots = _unique_sorted(vcat([0.0], spins, [ETA_MAX]))
    pressures = [_pressure_eta(v, q) for v in knots]
    all(isfinite, pressures) ||
        throw(CalculationFailure("nonfinite pressure curve"))
    RootMap(q, knots, pressures)
end

function _pressure_tolerance(P, eta, q)
    rho = eta / (PI6 * q.s3 * NUMBER_FACTOR)
    1.0e-10 * P + 256.0 * eps(Float64) * max(P, R * q.T * rho)
end

function _refine_pressure(P, q, lo, hi)
    fl = _pressure_eta(lo, q) - P
    fh = _pressure_eta(hi, q) - P
    fl == 0.0 && return lo
    fh == 0.0 && return hi
    signbit(fl) != signbit(fh) || return NaN
    ideal_eta = P * PI6 * q.s3 * NUMBER_FACTOR / (R * q.T)
    eta = lo < ideal_eta < hi ? ideal_eta : 0.5 * (lo + hi)
    for _ in 1:120
        pc, dp = _pressure_slope(eta, q)
        isfinite(pc) && isfinite(dp) || return NaN
        f = pc - P
        abs(f) <= _pressure_tolerance(P, eta, q) && return eta
        if signbit(f) == signbit(fl)
            lo = eta
            fl = f
        else
            hi = eta
        end
        candidate = dp == 0.0 ? NaN : eta - f / dp
        eta = isfinite(candidate) && lo < candidate < hi ?
              candidate : 0.5 * (lo + hi)
        if eta == lo || eta == hi
            pc = _pressure_eta(eta, q)
            return abs(pc - P) <= _pressure_tolerance(P, eta, q) ? eta : NaN
        end
    end
    NaN
end

function _roots(P, map::RootMap)
    q = map.q
    etas = Float64[]
    for i in 1:(length(map.knots) - 1)
        lo = map.knots[i]
        hi = map.knots[i + 1]
        fl = map.pressures[i] - P
        fh = map.pressures[i + 1] - P
        fl == 0.0 && push!(etas, lo)
        fh == 0.0 && push!(etas, hi)
        if signbit(fl) != signbit(fh)
            eta = _refine_pressure(P, q, lo, hi)
            isfinite(eta) && push!(etas, eta)
        end
    end
    results = NamedTuple[]
    for eta in _unique_sorted(etas)
        0.0 < eta < ETA_MAX || continue
        pc, dp = _pressure_slope(eta, q)
        dp > 0.0 && isfinite(pc) || continue
        abs(pc - P) <= _pressure_tolerance(P, eta, q) || continue
        rn = eta / (PI6 * q.s3)
        t = _terms(rn, q)
        isfinite(t.Z) && t.Z > 0.0 && isfinite(t.a) || continue
        rho = rn / NUMBER_FACTOR
        g = t.a + t.Z - 1.0 - log(t.Z)
        push!(results, (eta=eta, rho=rho, Z=t.Z, a=t.a, g=g,
                        P_Pa=pc, pressure_residual=abs(pc - P) / P))
    end
    sort!(results; by=v -> v.eta)
    results
end

function _select_root(map, roots, phase)
    isempty(roots) &&
        throw(CalculationFailure("no mechanically stable pressure root found"))
    if phase == "stable"
        return roots[argmin([r.g for r in roots])]
    end
    candidates = roots
    if length(map.knots) >= 4
        if phase == "vapor"
            candidates = [r for r in roots if r.eta < map.knots[2]]
        else
            candidates = [r for r in roots if r.eta > map.knots[end - 1]]
        end
    end
    isempty(candidates) &&
        throw(CalculationFailure("the requested $phase branch is unavailable"))
    phase == "vapor" ? first(candidates) : last(candidates)
end

function _state_failure(n, phase, message)
    (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
     Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
     Sres_PT_J_mol_K=NaN, lnphi=fill(NaN, n),
     mu_res_over_RT=fill(NaN, n), P_Pa=NaN, eta=NaN,
     ares_reduced=NaN, converged=false, phase=phase,
     pressure_relative_residual=NaN, root_count=0, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT at fixed molar density. Density is in mol/m^3.
The exact zero-density limit is supported. A finite negative calculated
pressure is returned as an EOS value; no fugacity is assigned to that state.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    v = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    if rho == 0.0
        return (P_Pa=0.0, Z=1.0, Ares_J_mol=0.0, eta=0.0,
                converged=true, message="zero-density limit")
    end
    q = _prepare(v.T, v.x, v.m, v.sigma, v.energy, v.kij)
    eta = PI6 * rho * NUMBER_FACTOR * q.s3
    isfinite(eta) && eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the admissible range"))
    t = _terms(rho * NUMBER_FACTOR, q)
    p = t.Z * R * v.T * rho
    a = R * v.T * t.a
    if !all(isfinite, (p, t.Z, a))
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, eta=eta,
                converged=false, message="nonfinite EOS evaluation")
    end
    (P_Pa=p, Z=t.Z, Ares_J_mol=a, eta=eta,
     converged=true, message="evaluated")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Homogeneous PC-SAFT state, with phase "stable", "vapor", or "liquid".
Sres_J_mol_K uses the fixed-density ideal-gas reference of the supplied
public table. Sres_PT_J_mol_K additionally includes R*log(Z).
Temperature derivatives hold molecular density, composition, and kij fixed.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    v = _inputs(T_K, x, m, sigma_A, epsilon_K, kij;
                mass=molar_mass_g_mol)
    P = _positive_scalar(P_Pa, "P_Pa")
    phase isa AbstractString &&
        phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = String(phase)
    try
        q = _prepare(v.T, v.x, v.m, v.sigma, v.energy, v.kij)
        map = _rootmap(q)
        roots = _roots(P, map)
        root = _select_root(map, roots, ph)
        s = _properties(v.T, root.rho, v.x, v.m, v.sigma, v.energy, v.kij)
        return (rho_mol_m3=root.rho,
                rho_kg_m3=root.rho * dot(v.x, v.mass) / 1000.0,
                Z=s.Z, Ares_J_mol=s.Ares_J_mol,
                Hres_J_mol=s.Hres_J_mol, Sres_J_mol_K=s.Sres_J_mol_K,
                Sres_PT_J_mol_K=s.Sres_PT_J_mol_K,
                lnphi=s.lnphi, mu_res_over_RT=s.mu_res_over_RT,
                P_Pa=s.P_Pa, eta=s.eta, ares_reduced=s.ares_reduced,
                converged=true, phase=ph,
                pressure_relative_residual=abs(s.P_Pa - P) / P,
                root_count=length(roots), message="converged")
    catch e
        e isa CalculationFailure || rethrow()
        return _state_failure(length(v.x), ph, e.message)
    end
end

function _bubble_failure(message)
    (P_Pa=NaN, y_vapor=fill(NaN, 2),
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false, max_log_fugacity_residual=NaN,
     pressure_relative_residual=NaN, iterations=0, message=message)
end

# Pure-fluid saturation is used only for binary composition endpoints.
function _pure_saturation(T, m, sigma, energy)
    q = _prepare(T, [1.0], [m], [sigma], [energy], zeros(1, 1))
    map = _rootmap(q)
    length(map.knots) >= 4 ||
        throw(CalculationFailure("no separate pure liquid and vapor branches"))
    pmax = map.pressures[2]
    pmin = map.pressures[end - 1]
    pmax > max(pmin, 0.0) ||
        throw(CalculationFailure("no positive pure saturation interval"))
    lower = max(max(pmin, 0.0) * (1.0 + 1.0e-8), pmax * 1.0e-12)
    upper = pmax * (1.0 - 1.0e-8)
    0.0 < lower < upper ||
        throw(CalculationFailure("pure saturation interval is unresolved"))

    function trial(lp)
        P = exp(lp)
        rs = _roots(P, map)
        l = _select_root(map, rs, "liquid")
        g = _select_root(map, rs, "vapor")
        l.rho > g.rho * (1.0 + 1.0e-7) ||
            throw(CalculationFailure("pure phase densities have collapsed"))
        (P=P, liquid=l, vapor=g, f=l.g - g.g)
    end

    previous = nothing
    bracket = nothing
    for lp in range(log(lower), log(upper); length=64)
        b = try
            trial(lp)
        catch e
            e isa CalculationFailure || rethrow()
            nothing
        end
        b === nothing && continue
        abs(b.f) <= 1.0e-9 && return merge(b, (iterations=0,))
        if previous !== nothing && signbit(b.f) != signbit(previous.b.f)
            bracket = (lo=previous.lp, hi=lp, flo=previous.b.f)
            break
        end
        previous = (lp=lp, b=b)
    end
    bracket === nothing &&
        throw(CalculationFailure("pure saturation fugacities are not bracketed"))
    lo = bracket.lo
    hi = bracket.hi
    flo = bracket.flo
    for iteration in 1:100
        mid = 0.5 * (lo + hi)
        b = trial(mid)
        abs(b.f) <= 1.0e-9 && return merge(b, (iterations=iteration,))
        if signbit(b.f) == signbit(flo)
            lo = mid
            flo = b.f
        else
            hi = mid
        end
        if hi - lo < 1.0e-12
            abs(b.f) <= 1.0e-7 &&
                return merge(b, (iterations=iteration,))
            break
        end
    end
    throw(CalculationFailure("pure saturation did not converge"))
end

function _binary_composition(v)
    isfinite(v) && abs(v) <= 745.0 ||
        throw(CalculationFailure("vapor composition transform is out of range"))
    w = exp(-abs(v))
    den = 1.0 + w
    y = v >= 0.0 ? [1.0 / den, w / den] : [w / den, 1.0 / den]
    all(z -> z > 0.0, y) ||
        throw(CalculationFailure("vapor composition underflow"))
    y
end

function _bubble_evaluate(lp, z, v, liquid_map)
    isfinite(lp) ||
        throw(CalculationFailure("nonfinite bubble pressure transform"))
    P = exp(lp)
    isfinite(P) && P > 0.0 ||
        throw(CalculationFailure("bubble pressure is out of range"))
    y = _binary_composition(z)
    lr = _select_root(liquid_map, _roots(P, liquid_map), "liquid")
    qv = _prepare(v.T, y, v.m, v.sigma, v.energy, v.kij)
    vapor_map = _rootmap(qv)
    vr = _select_root(vapor_map, _roots(P, vapor_map), "vapor")
    lr.rho > vr.rho * (1.0 + 1.0e-7) ||
        throw(CalculationFailure("liquid and vapor roots have collapsed"))
    sl = _properties(v.T, lr.rho, v.x, v.m, v.sigma, v.energy, v.kij)
    sv = _properties(v.T, vr.rho, y, v.m, v.sigma, v.energy, v.kij)
    F = log.(v.x) .+ sl.lnphi .- log.(y) .- sv.lnphi
    all(isfinite, F) ||
        throw(CalculationFailure("nonfinite bubble fugacity residuals"))
    (P=P, y=y, liquid=lr, vapor=vr, lnphi_l=sl.lnphi,
     lnphi_v=sv.lnphi, F=F, residual=maximum(abs.(F)))
end

function _bubble_trial(lp, z, v, map)
    try
        _bubble_evaluate(lp, z, v, map)
    catch e
        e isa CalculationFailure || rethrow()
        nothing
    end
end

function _bubble_jacobian(lp, z, current, v, map)
    h = 1.0e-4
    J = zeros(2, 2)
    for j in 1:2
        bp = j == 1 ? _bubble_trial(lp + h, z, v, map) :
                       _bubble_trial(lp, z + h, v, map)
        bm = j == 1 ? _bubble_trial(lp - h, z, v, map) :
                       _bubble_trial(lp, z - h, v, map)
        if bp !== nothing && bm !== nothing
            J[:, j] .= (bp.F .- bm.F) ./ (2.0 * h)
        elseif bp !== nothing
            J[:, j] .= (bp.F .- current.F) ./ h
        elseif bm !== nothing
            J[:, j] .= (current.F .- bm.F) ./ h
        else
            return nothing
        end
    end
    all(isfinite, J) ? J : nothing
end

function _backtrack(lp, z, direction, current, v, map)
    scale = max(1.0, abs(direction[1]) / 1.5, abs(direction[2]) / 3.0)
    direction = direction ./ scale
    a = 1.0
    for _ in 1:18
        nl = lp + a * direction[1]
        nz = z + a * direction[2]
        b = _bubble_trial(nl, nz, v, map)
        if b !== nothing &&
           (b.residual < current.residual * (1.0 - 1.0e-4 * a) ||
            b.residual <= 3.0e-9)
            return (lp=nl, z=nz, b=b)
        end
        a *= 0.5
    end
    nothing
end

function _logsum2(a, b)
    top = max(a, b)
    top + log(exp(a - top) + exp(b - top))
end

function _binary_seed(lp, z, v, map)
    current = _bubble_trial(lp, z, v, map)
    current === nothing && return nothing
    for iteration in 1:60
        if current.residual <= 3.0e-9
            return merge(current, (iterations=iteration,))
        end
        J = _bubble_jacobian(lp, z, current, v, map)
        direction = [NaN, NaN]
        if J !== nothing
            column_scale = norm(J[:, 1]) * norm(J[:, 2])
            if abs(det(J)) > 1.0e-12 * max(column_scale, 1.0e-30)
                direction = try
                    -(J \ current.F)
                catch e
                    e isa SingularException || rethrow()
                    [NaN, NaN]
                end
            end
        end
        update = all(isfinite, direction) ?
                 _backtrack(lp, z, direction, current, v, map) : nothing
        if update === nothing
            w = log.(v.x) .+ current.lnphi_l .- current.lnphi_v
            ls = _logsum2(w[1], w[2])
            direction = [clamp(ls, -1.5, 1.5),
                         clamp(w[1] - w[2] - z, -3.0, 3.0)]
            update = _backtrack(lp, z, direction, current, v, map)
        end
        update === nothing && return nothing
        lp = update.lp
        z = update.z
        current = update.b
    end
    nothing
end

function _add_seed!(seeds, lp, z)
    isfinite(lp) && isfinite(z) && abs(z) <= 745.0 || return
    for s in seeds
        abs(s[1] - lp) < 1.0e-8 && abs(s[2] - z) < 1.0e-8 && return
    end
    push!(seeds, (Float64(lp), Float64(z)))
end

function _bubble_seeds(v, map)
    scale = R * v.T / (PI6 * map.q.s3 * NUMBER_FACTOR)
    ps = [scale * 0.0005, scale * 0.005, scale * 0.02, scale * 0.1]
    if length(map.knots) >= 4
        pmax = map.pressures[2]
        pmin = map.pressures[end - 1]
        if pmax > 0.0
            append!(ps, pmax .* [0.03, 0.1, 0.3, 0.7, 0.95, 1.05, 2.0])
            if 0.0 < pmin < pmax
                push!(ps, 0.5 * (pmin + pmax))
            end
        end
    end
    seeds = Tuple{Float64,Float64}[]
    zx = log(v.x[1]) - log(v.x[2])
    for P in ps
        isfinite(P) && P > 0.0 || continue
        liquid = try
            _select_root(map, _roots(P, map), "liquid")
        catch e
            e isa CalculationFailure || rethrow()
            nothing
        end
        liquid === nothing && continue
        sl = _properties(v.T, liquid.rho, v.x, v.m, v.sigma, v.energy, v.kij)
        lf = log.(v.x) .+ sl.lnphi .+ log(P)
        lp = _logsum2(lf[1], lf[2])
        zy = lf[1] - lf[2]
        _add_seed!(seeds, lp, zy)
        _add_seed!(seeds, log(P), zy)
    end
    # Additional composition starts do not depend on species identities.
    for P in ps
        isfinite(P) && P > 0.0 || continue
        _add_seed!(seeds, log(P), zx)
        _add_seed!(seeds, log(P), clamp(zx - 4.0, -744.0, 744.0))
        _add_seed!(seeds, log(P), clamp(zx + 4.0, -744.0, 744.0))
    end
    seeds
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary liquid-vapor bubble point. Outputs pressure in Pa,
normalized vapor mole fractions, and both molar densities in mol/m^3.
Pure liquid-composition endpoints invoke pure-fluid saturation.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    v = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                mass=molar_mass_g_mol)
    length(v.x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    try
        active = findall(z -> z > 0.0, v.x)
        if length(active) == 1
            i = active[1]
            b = _pure_saturation(v.T, v.m[i], v.sigma[i], v.energy[i])
            return (P_Pa=b.P, y_vapor=copy(v.x),
                    rho_liquid_mol_m3=b.liquid.rho,
                    rho_vapor_mol_m3=b.vapor.rho, converged=true,
                    max_log_fugacity_residual=abs(b.f),
                    pressure_relative_residual=max(
                        b.liquid.pressure_residual, b.vapor.pressure_residual),
                    iterations=b.iterations, message="pure endpoint converged")
        end
        q = _prepare(v.T, v.x, v.m, v.sigma, v.energy, v.kij)
        map = _rootmap(q)
        seeds = _bubble_seeds(v, map)
        for (lp, z) in seeds
            b = _binary_seed(lp, z, v, map)
            b === nothing && continue
            y = b.y ./ sum(b.y)
            return (P_Pa=b.P, y_vapor=y,
                    rho_liquid_mol_m3=b.liquid.rho,
                    rho_vapor_mol_m3=b.vapor.rho, converged=true,
                    max_log_fugacity_residual=b.residual,
                    pressure_relative_residual=max(
                        b.liquid.pressure_residual, b.vapor.pressure_residual),
                    iterations=b.iterations, message="converged")
        end
        return _bubble_failure(
            "no distinct liquid-vapor solution converged from the available starts")
    catch e
        e isa CalculationFailure || rethrow()
        return _bubble_failure(e.message)
    end
end

end