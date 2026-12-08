module PCSAFTTitan

export evaluate_state, evaluate_pressure, bubble_point, CalculationError

# Externally: K, Pa, mol/m^3, kg/m^3, J/mol, J/(mol K).
# Internally: molecular number density in molecules/angstrom^3.
const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_PER_MOLAR = AVOGADRO * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-9)

struct CalculationError <: Exception
    message::String
end
Base.showerror(io::IO, e::CalculationError) = print(io, e.message)

# Table 1, Gross and Sadowski (2001).
# Each row corresponds to a polynomial degree from zero through six.
# Columns: a0, a1, a2, b0, b1, b2.
const UNIVERSAL = (
    (0.9105631445, -0.3084016918, -0.0906148351,
     0.7240946941, -0.5755498075, 0.0976883116),
    (0.6361281449, 0.1860531159, 0.4527842806,
     2.2382791861, 0.6995095521, -0.2557574982),
    (2.6861347891, -2.5030047259, 0.5962700728,
     -4.0025849485, 3.8925673390, -9.1558561530),
    (-26.547362491, 21.419793629, -1.7241829131,
     -21.003576815, -17.215471648, 20.642075974),
    (97.759208784, -65.255885330, -4.1302112531,
     26.855641363, 192.67226447, -38.804430052),
    (-159.59154087, 83.318680481, 13.776631870,
     206.55133841, -161.82646165, 93.626774077),
    (91.297774084, -33.746922930, -8.6728470368,
     -355.60235612, -165.20769346, -29.666905585)
)

# Small, private forward-mode derivative type. No external AD dependency.
# Derivatives are propagated through the Helmholtz expression itself.
struct _Dual{N}
    value::Float64
    partials::NTuple{N,Float64}
end

_value(a::Real) = Float64(a)
_value(a::_Dual) = a.value

function _seed(v::Real, index::Int, ::Val{N}) where {N}
    _Dual{N}(Float64(v), ntuple(i -> i == index ? 1.0 : 0.0, Val(N)))
end

Base.:+(a::_Dual{N}, b::_Dual{N}) where {N} =
    _Dual{N}(a.value + b.value,
             ntuple(i -> a.partials[i] + b.partials[i], Val(N)))
Base.:+(a::_Dual{N}, b::Real) where {N} =
    _Dual{N}(a.value + Float64(b), a.partials)
Base.:+(a::Real, b::_Dual) = b + a

Base.:-(a::_Dual{N}) where {N} =
    _Dual{N}(-a.value, ntuple(i -> -a.partials[i], Val(N)))
Base.:-(a::_Dual, b::_Dual) = a + (-b)
Base.:-(a::_Dual, b::Real) = a + (-b)
Base.:-(a::Real, b::_Dual) = a + (-b)

Base.:*(a::_Dual{N}, b::_Dual{N}) where {N} =
    _Dual{N}(a.value * b.value,
             ntuple(i -> a.partials[i] * b.value +
                         a.value * b.partials[i], Val(N)))
Base.:*(a::_Dual{N}, b::Real) where {N} =
    _Dual{N}(a.value * Float64(b),
             ntuple(i -> a.partials[i] * Float64(b), Val(N)))
Base.:*(a::Real, b::_Dual) = b * a

Base.:/(a::_Dual{N}, b::_Dual{N}) where {N} =
    _Dual{N}(a.value / b.value,
             ntuple(i -> (a.partials[i] -
                          (a.value / b.value) * b.partials[i]) / b.value,
                    Val(N)))
Base.:/(a::_Dual{N}, b::Real) where {N} =
    _Dual{N}(a.value / Float64(b),
             ntuple(i -> a.partials[i] / Float64(b), Val(N)))
Base.:/(a::Real, b::_Dual{N}) where {N} =
    _Dual{N}(Float64(a) / b.value,
             ntuple(i -> -(Float64(a) / b.value) *
                         b.partials[i] / b.value, Val(N)))

function Base.:^(a::_Dual{N}, p::Integer) where {N}
    p == 0 && return _Dual{N}(1.0, ntuple(i -> 0.0, Val(N)))
    v = a.value^p
    d = p * a.value^(p - 1)
    _Dual{N}(v, ntuple(i -> d * a.partials[i], Val(N)))
end

function Base.exp(a::_Dual{N}) where {N}
    v = exp(a.value)
    _Dual{N}(v, ntuple(i -> v * a.partials[i], Val(N)))
end

Base.log(a::_Dual{N}) where {N} =
    _Dual{N}(log(a.value),
             ntuple(i -> a.partials[i] / a.value, Val(N)))
Base.log1p(a::_Dual{N}) where {N} =
    _Dual{N}(log1p(a.value),
             ntuple(i -> a.partials[i] / (1.0 + a.value), Val(N)))

function _scalar(v, label; positive=true, nonnegative=false)
    z = try
        Float64(v)
    catch
        throw(ArgumentError("$label must be a real scalar"))
    end
    isfinite(z) || throw(ArgumentError("$label must be finite"))
    if positive
        z > 0.0 || throw(ArgumentError("$label must be positive"))
    elseif nonnegative
        z >= 0.0 || throw(ArgumentError("$label must be nonnegative"))
    end
    z
end

function _vector(v, label)
    a = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$label must be a vector of real numbers"))
    end
    ndims(a) == 1 ||
        throw(ArgumentError("$label must be one-dimensional"))
    all(isfinite, a) ||
        throw(ArgumentError("$label must contain only finite numbers"))
    a
end

function _inputs(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    all(length(v) == n for v in (mm, ss, ee)) ||
        throw(DimensionMismatch("component vectors must have the same length"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xx)
    total > 0.0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= total
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v >= 0.0, ee) ||
        throw(ArgumentError("segment energies must be nonnegative"))
    kk = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must be a real matrix"))
    end
    size(kk) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain only finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-10) ||
                throw(ArgumentError("kij must be symmetric"))
            z = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = z
            kk[j, i] = z
        end
    end
    (; x=xx, m=mm, sigma=ss, epsilon=ee, kij=kk)
end

function _masses(v, n)
    a = _vector(v, "molar_mass_g_mol")
    length(a) == n ||
        throw(DimensionMismatch("molar masses must match the component vectors"))
    all(z -> z > 0.0, a) ||
        throw(ArgumentError("molar masses must be positive"))
    a
end

function _phase(phase)
    p = try
        lowercase(String(phase))
    catch
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    end
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p
end

# Density-independent quantities. This routine also accepts dual T and x.
# It intentionally does not normalize x: composition derivatives in A.33
# are unconstrained derivatives at fixed T and molecular number density.
function _prepare(T, x, m, sigma, epsilon, kij)
    n = length(x)
    z = 0.0 * (T + x[1])
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in 1:n]
    mbar = z
    for i in 1:n
        mbar += x[i] * m[i]
    end
    q = ntuple(j -> begin
        v = z
        for i in 1:n
            v += x[i] * m[i] * d[i]^(j - 1)
        end
        (pi / 6.0) * v
    end, 4)
    u = (mbar - 1.0) / mbar
    v = u * (mbar - 2.0) / mbar
    a = [row[1] + u * row[2] + v * row[3] for row in UNIVERSAL]
    b = [row[4] + u * row[5] + v * row[6] for row in UNIVERSAL]
    s1 = z
    s2 = z
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2.0
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j]) / T
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        s1 += w * eij
        s2 += w * eij^2
    end
    chain = [x[i] * (m[i] - 1.0) for i in 1:n]
    (; d, mbar, q, a, b, s1, s2, chain)
end

# rho is molecular number density in molecules/angstrom^3.
# The hard-sphere Helmholtz expression is rearranged using q_n = zeta_n/rho.
# This removes divisions by density and permits the exact zero-density limit.
function _at_density(c, rho)
    q0, q1, q2, q3 = c.q
    eta = rho * q3
    z2 = rho * q2
    u = 1.0 - eta
    z = 0.0 * (rho + c.mbar)

    ahs = 3.0 * rho * q1 * q2 / (q0 * u) +
          rho * q2^3 / (q0 * q3 * u^2) +
          (q2^3 / (q0 * q3^2) - 1.0) * log1p(-eta)
    zhs = eta / u +
          3.0 * rho * q1 * q2 / (q0 * u^2) +
          rho^2 * q2^3 * (3.0 - eta) / (q0 * u^3)

    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.d)
        h = c.d[i] / 2.0
        gm1 = eta / u + h * 3.0 * z2 / u^2 +
              h^2 * 2.0 * z2^2 / u^3
        g = 1.0 + gm1
        rhodg = eta / u^2 +
                h * (3.0 * z2 / u^2 + 6.0 * z2 * eta / u^3) +
                h^2 * (4.0 * z2^2 / u^3 +
                       6.0 * z2^2 * eta / u^4)
        ahc -= c.chain[i] * log1p(gm1)
        zhc -= c.chain[i] * rhodg / g
    end

    f = (8.0 * eta - 2.0 * eta^2) / u^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
         2.0 * eta^4) / (u^2 * (2.0 - eta)^2)
    c1 = 1.0 / (1.0 + c.mbar * f + (1.0 - c.mbar) * g)
    c2 = -c1^2 *
         (c.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
          (1.0 - c.mbar) *
          (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (u^3 * (2.0 - eta)^3))

    i1 = z
    i2 = z
    j1 = z
    j2 = z
    for j in 7:-1:1
        i1 = i1 * eta + c.a[j]
        i2 = i2 * eta + c.b[j]
        j1 = j1 * eta + j * c.a[j]
        j2 = j2 * eta + j * c.b[j]
    end
    adisp = -2.0 * pi * rho * i1 * c.s1 -
            pi * rho * c.mbar * c1 * i2 * c.s2
    zdisp = -2.0 * pi * rho * j1 * c.s1 -
            pi * rho * c.mbar * (c1 * j2 + c2 * eta * i2) * c.s2
    (; a=ahc + adisp, Z=1.0 + zhc + zdisp, eta,
       ahc, adisp, Zhc=zhc, Zdisp=zdisp)
end

function _peta(c, T, eta)
    v = _at_density(c, eta / c.q[4])
    P = R * T * (eta / (c.q[4] * NUMBER_PER_MOLAR)) * v.Z
    P
end

function _peta_slope(c, T, eta)
    e = _Dual{1}(eta, (1.0,))
    v = _at_density(c, e / c.q[4])
    p = R * T / (c.q[4] * NUMBER_PER_MOLAR) * e * v.Z
    p.value, p.partials[1]
end

function _bracket_root(f, lo, hi; ftol=0.0, maxiter=160)
    fl = f(lo)
    fh = f(hi)
    isfinite(fl) && isfinite(fh) ||
        throw(CalculationError("nonfinite bracket endpoint"))
    abs(fl) <= ftol && return lo
    abs(fh) <= ftol && return hi
    signbit(fl) != signbit(fh) ||
        throw(CalculationError("root is not bracketed"))
    best = abs(fl) < abs(fh) ? lo : hi
    bestf = min(abs(fl), abs(fh))
    for iteration in 1:maxiter
        mid = lo + (hi - lo) / 2.0
        (mid == lo || mid == hi) && return best
        fm = f(mid)
        isfinite(fm) ||
            throw(CalculationError("nonfinite value during root refinement"))
        if abs(fm) < bestf
            best, bestf = mid, abs(fm)
        end
        abs(fm) <= ftol && return mid
        if signbit(fm) == signbit(fl)
            lo, fl = mid, fm
        else
            hi, fh = mid, fm
        end
    end
    best
end

# Locate extrema first, so a narrow pressure-root pair is not overlooked
# merely because pressure has the same sign at two neighboring scan points.
function _boundaries(c, T)
    grid = sort!(unique(vcat(
        [0.0],
        exp.(range(log(1.0e-14), log(1.0e-3); length=61)),
        collect(range(1.0e-3, ETA_MAX; length=501))
    )))
    points = Float64[0.0]
    prev = grid[1]
    _, dp_prev = _peta_slope(c, T, prev)
    isfinite(dp_prev) ||
        throw(CalculationError("nonfinite pressure derivative"))
    for eta in grid[2:end]
        _, dp = _peta_slope(c, T, eta)
        isfinite(dp) ||
            throw(CalculationError("nonfinite pressure derivative"))
        if dp == 0.0
            push!(points, eta)
        elseif dp_prev != 0.0 && signbit(dp) != signbit(dp_prev)
            root = _bracket_root(
                e -> _peta_slope(c, T, e)[2], prev, eta)
            push!(points, root)
        end
        prev, dp_prev = eta, dp
    end
    push!(points, ETA_MAX)
    sort!(points)
    filtered = Float64[]
    for p in points
        if isempty(filtered) || abs(p - filtered[end]) > 1.0e-12
            push!(filtered, p)
        end
    end
    filtered
end

# Safeguarded Newton iteration on an increasing pressure interval.
function _pressure_root(c, T, P, lo, hi)
    pl = _peta(c, T, lo)
    ph = _peta(c, T, hi)
    pl == P && return lo
    ph == P && return hi
    scale = R * T / (c.q[4] * NUMBER_PER_MOLAR)
    eta = lo == 0.0 ? min(P / scale, hi / 2.0) : (lo + hi) / 2.0
    best = eta
    best_error = Inf
    for iteration in 1:140
        pc, dp = _peta_slope(c, T, eta)
        f = pc - P
        if abs(f) < best_error
            best, best_error = eta, abs(f)
        end
        abs(f) <= P * 2.0e-12 && return eta
        if f < 0.0
            lo = eta
        else
            hi = eta
        end
        candidate = eta - f / dp
        if !isfinite(candidate) || !(lo < candidate < hi) ||
           candidate == eta
            candidate = lo + (hi - lo) / 2.0
        end
        (candidate == lo || candidate == hi) && return best
        eta = candidate
    end
    best
end

# Return only mechanically stable roots, sorted by molecular density.
function _density_roots(c, T, P; boundaries=nothing)
    points = boundaries === nothing ? _boundaries(c, T) : boundaries
    roots = NamedTuple[]
    for j in 1:(length(points) - 1)
        lo, hi = points[j], points[j + 1]
        pl, ph = _peta(c, T, lo), _peta(c, T, hi)
        isfinite(pl) && isfinite(ph) ||
            throw(CalculationError("nonfinite pressure on density interval"))
        ph > pl || continue
        pl <= P <= ph || continue
        eta = _pressure_root(c, T, P, lo, hi)
        eta > 0.0 || continue
        v = _at_density(c, eta / c.q[4])
        pc, dp = _peta_slope(c, T, eta)
        scale = R * T / (c.q[4] * NUMBER_PER_MOLAR)
        numerical_floor = 200.0 * eps(Float64) * scale * max(eta, 1.0e-14)
        tolerance = max(P * 2.0e-8, numerical_floor)
        if isfinite(v.a) && isfinite(v.Z) && v.Z > 0.0 &&
           isfinite(dp) && dp > 0.0 && abs(pc - P) <= tolerance
            if all(r -> abs(r.eta - eta) >
                        1.0e-10 * max(eta, 1.0e-8), roots)
                push!(roots, (; eta,
                    rho=eta / (c.q[4] * NUMBER_PER_MOLAR),
                    Z=v.Z, a=v.a, P_Pa=pc, slope=dp))
            end
        end
    end
    sort!(roots; by=r -> r.rho)
    roots
end

function _choose_root(roots, phase)
    isempty(roots) && return nothing
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    scores = [r.a + r.Z - 1.0 - log(r.Z) for r in roots]
    roots[argmin(scores)]
end

function _fugacity(T, rho_molar, p)
    n = length(p.x)
    xd = [_seed(p.x[i], i, Val(n)) for i in 1:n]
    c = _prepare(T, xd, p.m, p.sigma, p.epsilon, p.kij)
    v = _at_density(c, rho_molar * NUMBER_PER_MOLAR)
    a = v.a
    Z = v.Z.value
    Z > 0.0 || throw(CalculationError("fugacity requires positive Z"))
    weighted = sum(p.x[i] * a.partials[i] for i in 1:n)
    mu = [a.value + Z - 1.0 + a.partials[i] - weighted for i in 1:n]
    lnphi = [z - log(Z) for z in mu]
    all(isfinite, lnphi) ||
        throw(CalculationError("nonfinite fugacity coefficient"))
    (; lnphi, mu)
end

function _thermodynamics(T, root, p)
    n = length(p.x)
    td = _seed(T, 1, Val(n + 1))
    xd = [_seed(p.x[i], i + 1, Val(n + 1)) for i in 1:n]
    c = _prepare(td, xd, p.m, p.sigma, p.epsilon, p.kij)
    v = _at_density(c, root.rho * NUMBER_PER_MOLAR)
    a = v.a
    Z = root.Z
    at = a.partials[1]
    weighted = sum(p.x[i] * a.partials[i + 1] for i in 1:n)
    mu = [a.value + Z - 1.0 + a.partials[i + 1] - weighted
          for i in 1:n]
    lnphi = [z - log(Z) for z in mu]
    A = R * T * a.value
    U = -R * T^2 * at
    H = R * T * (-T * at + Z - 1.0)

    # Public reference entropy uses the same-T, same-density ideal gas.
    S = R * (-T * at - a.value)
    # Appendix A.48 uses the same-T, same-pressure ideal gas instead.
    Spt = S + R * log(Z)
    Gpt = R * T * (a.value + Z - 1.0 - log(Z))
    if !all(isfinite, (A, U, H, S, Spt, Gpt)) ||
       !all(isfinite, lnphi)
        throw(CalculationError("nonfinite thermodynamic result"))
    end
    (; A, U, H, S, Spt, Gpt, lnphi, mu)
end

function _failed_state(T, P, n, phase)
    (; T_K=T, P_Pa=P, rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
       Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
       Sres_PT_J_mol_K=NaN, Ures_J_mol=NaN, Gres_PT_J_mol=NaN,
       lnphi=fill(NaN, n), mures_over_RT=fill(NaN, n),
       eta=NaN, phase, converged=false,
       status="no mechanically stable pressure root in the packing domain")
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Density may be zero.
A successful evaluation does not imply mechanical or phase stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _scalar(T_K, "T_K")
    rho = _scalar(rho_mol_m3, "rho_mol_m3";
                  positive=false, nonnegative=true)
    p = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _prepare(T, p.x, p.m, p.sigma, p.epsilon, p.kij)
    number_density = rho * NUMBER_PER_MOLAR
    eta = number_density * c.q[4]
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the supported physical domain"))
    v = _at_density(c, number_density)
    P = rho * R * T * v.Z
    A = R * T * v.a
    ok = all(isfinite, (P, v.Z, A))
    (; P_Pa=P, Z=v.Z, Ares_J_mol=A, eta,
       converged=ok, status=ok ? "evaluated" : "nonfinite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the homogeneous pressure equation. `phase` is "vapor", "liquid", or
"stable". Vapor/liquid select the lowest/highest mechanically stable density.
Stable selects the smallest molar Gibbs energy among homogeneous roots at x.

Sres_J_mol_K follows the supplied public table's same-density reference.
Sres_PT_J_mol_K additionally provides the Appendix A.48 pressure reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _scalar(T_K, "T_K")
    P = _scalar(P_Pa, "P_Pa")
    p = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(p.x))
    ph = _phase(phase)
    c = _prepare(T, p.x, p.m, p.sigma, p.epsilon, p.kij)
    roots = _density_roots(c, T, P)
    root = _choose_root(roots, ph)
    root === nothing && return _failed_state(T, P, length(p.x), ph)
    t = _thermodynamics(T, root, p)
    mass = sum(p.x[i] * masses[i] for i in eachindex(p.x)) / 1000.0
    (; T_K=T, P_Pa=root.P_Pa, rho_mol_m3=root.rho,
       rho_kg_m3=root.rho * mass, Z=root.Z,
       Ares_J_mol=t.A, Hres_J_mol=t.H, Sres_J_mol_K=t.S,
       Sres_PT_J_mol_K=t.Spt, Ures_J_mol=t.U,
       Gres_PT_J_mol=t.Gpt, lnphi=t.lnphi, mures_over_RT=t.mu,
       eta=root.eta, phase=ph, homogeneous_root_count=length(roots),
       converged=true, status="converged")
end

# Pure saturation supplies physically informed binary initial guesses.
# It is obtained from the EOS, not from a named-fluid correlation.
function _pure_saturation(T, m, sigma, epsilon)
    p = (; x=[1.0], m=[m], sigma=[sigma], epsilon=[epsilon],
         kij=zeros(1, 1))
    c = _prepare(T, p.x, p.m, p.sigma, p.epsilon, p.kij)
    bounds = _boundaries(c, T)
    length(bounds) >= 4 || return nothing
    extrema = [_peta(c, T, e) for e in bounds[2:end-1]]
    pmax = maximum(extrema)
    pmin = minimum(extrema)
    pmax > 0.0 || return nothing
    lo = max(pmax * 1.0e-12, pmin > 0.0 ? pmin * (1.0 + 1.0e-7) : 0.0)
    hi = pmax * (1.0 - 1.0e-7)
    0.0 < lo < hi || return nothing

    function residual(logp)
        P = exp(logp)
        roots = _density_roots(c, T, P; boundaries=bounds)
        length(roots) >= 2 || return NaN
        L, V = last(roots), first(roots)
        L.a - V.a + L.Z - V.Z - log(L.Z / V.Z)
    end

    fl, fh = residual(log(lo)), residual(log(hi))
    isfinite(fl) && isfinite(fh) || return nothing
    signbit(fl) != signbit(fh) || return nothing
    logp = _bracket_root(residual, log(lo), log(hi); ftol=2.0e-11)
    P = exp(logp)
    abs(residual(logp)) <= 2.0e-7 || return nothing
    roots = _density_roots(c, T, P; boundaries=bounds)
    length(roots) >= 2 || return nothing
    (; P_Pa=P, L=last(roots), V=first(roots))
end

function _logsum2(a, b)
    h = max(a, b)
    h + log(exp(a - h) + exp(b - h))
end

# Compute both logistic fractions separately to preserve trace components.
function _vapor_composition(v)
    e = exp(-abs(v))
    if v >= 0.0
        [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _bubble_eval(T, u, v, p, cL, boundsL)
    isfinite(u) && isfinite(v) && -700.0 < u < 700.0 &&
        abs(v) < 700.0 || return nothing
    P = exp(u)
    y = _vapor_composition(v)
    rootsL = _density_roots(cL, T, P; boundaries=boundsL)
    isempty(rootsL) && return nothing
    L = last(rootsL)
    pv = (; x=y, m=p.m, sigma=p.sigma, epsilon=p.epsilon, kij=p.kij)
    cV = _prepare(T, y, p.m, p.sigma, p.epsilon, p.kij)
    rootsV = _density_roots(cV, T, P)
    isempty(rootsV) && return nothing
    V = first(rootsV)

    # Exclude the ubiquitous trivial solution: the same homogeneous phase
    # returned with two nominal phase labels. Use packing rather than molar
    # density, since the latter may invert in very asymmetric mixtures.
    gap = L.eta - V.eta
    gap > max(1.0e-8, 1.0e-6 * max(L.eta, V.eta)) || return nothing
    fL = _fugacity(T, L.rho, p)
    fV = _fugacity(T, V.rho, pv)
    r = [log(p.x[i]) + fL.lnphi[i] -
         log(y[i]) - fV.lnphi[i] for i in 1:2]
    all(isfinite, r) || return nothing
    (; r, P, y, L, V)
end

_norm2(r) = max(abs(r[1]), abs(r[2]))

function _difference_column(base, plus, minus, h)
    if plus !== nothing && minus !== nothing
        (plus.r .- minus.r) ./ (2.0 * h)
    elseif plus !== nothing
        (plus.r .- base.r) ./ h
    elseif minus !== nothing
        (base.r .- minus.r) ./ h
    else
        nothing
    end
end

function _solve_bubble(T, u, v, p, cL, boundsL)
    current = _bubble_eval(T, u, v, p, cL, boundsL)
    current === nothing && return nothing
    h = 2.0e-4
    for iteration in 1:65
        merit = _norm2(current.r)
        if merit <= 2.0e-8
            pressure_error = max(abs(current.L.P_Pa - current.P),
                                 abs(current.V.P_Pa - current.P)) / current.P
            pressure_error <= 2.0e-6 || return nothing
            return (; current.P, current.y, current.L, current.V,
                     residual=merit, iterations=iteration,
                     pressure_error)
        end
        plus_u = _bubble_eval(T, u + h, v, p, cL, boundsL)
        minus_u = _bubble_eval(T, u - h, v, p, cL, boundsL)
        plus_v = _bubble_eval(T, u, v + h, p, cL, boundsL)
        minus_v = _bubble_eval(T, u, v - h, p, cL, boundsL)
        cu = _difference_column(current, plus_u, minus_u, h)
        cv = _difference_column(current, plus_v, minus_v, h)
        (cu === nothing || cv === nothing) && return nothing
        det = cu[1] * cv[2] - cv[1] * cu[2]
        isfinite(det) && abs(det) > 1.0e-14 || return nothing
        r1, r2 = current.r
        du = (-r1 * cv[2] + cv[1] * r2) / det
        dv = (cu[2] * r1 - cu[1] * r2) / det
        isfinite(du) && isfinite(dv) || return nothing
        limiter = max(1.0, abs(du) / 1.5, abs(dv) / 3.0)
        du /= limiter
        dv /= limiter

        accepted = false
        alpha = 1.0
        for backtrack in 1:20
            unew, vnew = u + alpha * du, v + alpha * dv
            trial = _bubble_eval(T, unew, vnew, p, cL, boundsL)
            if trial !== nothing &&
               _norm2(trial.r) < merit * (1.0 - 1.0e-4 * alpha)
                u, v, current = unew, vnew, trial
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    nothing
end

function _failed_bubble()
    (; P_Pa=NaN, y_vapor=fill(NaN, 2),
       rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
       converged=false,
       status="no separated vapor-liquid bubble solution converged")
end

function _bubble_result(result)
    y = result.y ./ sum(result.y)
    (; P_Pa=result.P, y_vapor=y,
       rho_liquid_mol_m3=result.L.rho,
       rho_vapor_mol_m3=result.V.rho,
       eta_liquid=result.L.eta, eta_vapor=result.V.eta,
       fugacity_log_residual=result.residual,
       pressure_relative_error=result.pressure_error,
       iterations=result.iterations, converged=true, status="converged")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point, solving equality of both component
fugacities. Pure endpoints are handled by EOS saturation calculations.
Failure, including absence of a separated solution, returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _scalar(T_K, "T_K")
    p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(p.x) == 2 ||
        throw(ArgumentError("bubble_point requires two component slots"))
    _masses(molar_mass_g_mol, 2)

    if p.x[1] == 0.0 || p.x[2] == 0.0
        i = p.x[1] == 0.0 ? 2 : 1
        sat = _pure_saturation(T, p.m[i], p.sigma[i], p.epsilon[i])
        sat === nothing && return _failed_bubble()
        pressure_error = max(abs(sat.L.P_Pa - sat.P_Pa),
                             abs(sat.V.P_Pa - sat.P_Pa)) / sat.P_Pa
        pressure_error <= 2.0e-6 || return _failed_bubble()
        return (; P_Pa=sat.P_Pa, y_vapor=copy(p.x),
            rho_liquid_mol_m3=sat.L.rho,
            rho_vapor_mol_m3=sat.V.rho,
            eta_liquid=sat.L.eta, eta_vapor=sat.V.eta,
            converged=true, status="pure endpoint saturation")
    end

    cL = _prepare(T, p.x, p.m, p.sigma, p.epsilon, p.kij)
    boundsL = _boundaries(cL, T)
    starts = Tuple{Float64,Float64}[]
    saturation_guesses = Float64[]
    for i in 1:2
        sat = _pure_saturation(T, p.m[i], p.sigma[i], p.epsilon[i])
        ci = _prepare(T, [1.0], [p.m[i]], [p.sigma[i]],
                      [p.epsilon[i]], zeros(1, 1))
        scale_i = R * T / (ci.q[4] * NUMBER_PER_MOLAR)
        push!(saturation_guesses,
              sat === nothing ? 0.05 * scale_i : sat.P_Pa)
    end

    w1 = log(p.x[1]) + log(saturation_guesses[1])
    w2 = log(p.x[2]) + log(saturation_guesses[2])
    u0 = _logsum2(w1, w2)
    v0 = w1 - w2
    push!(starts, (u0, v0))

    # A low-pressure liquid fugacity supplies an independent guess.
    scale = R * T / (cL.q[4] * NUMBER_PER_MOLAR)
    reference_pressure = scale * 1.0e-6
    for e in boundsL[2:end-1]
        pe = _peta(cL, T, e)
        if pe > 0.0
            reference_pressure = max(reference_pressure, pe * (1.0 + 1.0e-5))
        end
    end
    roots = _density_roots(cL, T, reference_pressure; boundaries=boundsL)
    if !isempty(roots) && last(roots).eta > 0.05
        lf = _fugacity(T, last(roots).rho, p)
        a1 = log(p.x[1]) + log(reference_pressure) + lf.lnphi[1]
        a2 = log(p.x[2]) + log(reference_pressure) + lf.lnphi[2]
        u1, v1 = _logsum2(a1, a2), a1 - a2
        if isfinite(u1) && isfinite(v1)
            push!(starts, (u1, v1))
            for factor in (0.5, 2.0)
                push!(starts, (u1 + log(factor), v1))
            end
        end
    end

    for factor in (0.5, 2.0, 0.2, 5.0, 0.05)
        push!(starts, (u0 + log(factor), v0))
    end
    for y1 in (0.02, 0.15, 0.5, 0.85, 0.98)
        push!(starts, (u0, log(y1 / (1.0 - y1))))
    end
    for e in boundsL[2:end-1]
        pe = _peta(cL, T, e)
        if pe > 0.0
            push!(starts, (log(pe * 1.01), v0))
            push!(starts, (log(pe * 0.99), v0))
        end
    end

    for (u, v) in starts
        result = _solve_bubble(T, u, v, p, cL, boundsL)
        result === nothing || return _bubble_result(result)
    end
    _failed_bubble()
end

end