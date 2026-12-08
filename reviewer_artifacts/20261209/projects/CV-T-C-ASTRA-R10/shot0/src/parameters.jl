# Gross and Sadowski (2001), Table 1. Index 1 represents polynomial order 0.
const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084,
)
const A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930,
)
const A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368,
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612,
)
const B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346,
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585,
)

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    return v
end

function _vector(value, name)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(collect(value))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return result
end

function _parameters(x, m, sigma_A, epsilon_K, kij)
    xv = _vector(x, "x")
    mv = _vector(m, "m")
    sv = _vector(sigma_A, "sigma_A")
    ev = _vector(epsilon_K, "epsilon_K")
    n = length(xv)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("component vectors must have equal lengths"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    isfinite(sx) && abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-10"))
    xv ./= sx
    all(v -> v > 0.0, mv) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, sv) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v >= 0.0, ev) ||
        throw(ArgumentError("segment energies must be nonnegative"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must be real"))
    kv = Matrix{Float64}(kij)
    all(isfinite, kv) ||
        throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            value = 0.5 * (kv[i, j] + kv[j, i])
            kv[i, j] = value
            kv[j, i] = value
        end
    end
    return xv, (m=mv, sigma=sv, epsilon=ev, kij=kv)
end

function _masses(molar_mass_g_mol, n)
    masses = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(masses) == n ||
        throw(DimensionMismatch("molar masses must match the component count"))
    all(v -> v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    return masses
end

function _phase(phase)
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = lowercase(strip(phase))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return p
end

function _pure_parameters(p, i)
    return (
        m=[p.m[i]],
        sigma=[p.sigma[i]],
        epsilon=[p.epsilon[i]],
        kij=zeros(1, 1),
    )
end