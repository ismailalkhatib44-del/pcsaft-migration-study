# Full precision from the supplied PERTPAR routine. Rows correspond to powers 0:6.
const ACOEF = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)

# The integer factors in the original source are part of the coefficients.
const BCOEF = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2.0 * 1.11913959304690, 2.0 * 0.34975477607218, -2.0 * 0.12787874908050),
    (-3.0 * 1.33419498282114, 3.0 * 1.29752244631769, -3.0 * 3.05195205099107),
    (-4.0 * 5.25089420371162, -4.0 * 4.30386791194303, 4.0 * 5.16051899359931),
    (5.0 * 5.37112827253230, 5.0 * 38.5344528930499, -5.0 * 7.76088601041257),
    (6.0 * 34.4252230677698, -6.0 * 26.9710769414608, 6.0 * 15.6044623461691),
    (-7.0 * 50.8003365888685, -7.0 * 23.6010990650801, -7.0 * 4.23812936930675),
)

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

struct Prepared{S}
    T::S
    x::Vector{S}
    m::Vector{Float64}
    mbar::S
    d::Vector{S}
    c::NTuple{4,S}
    a::NTuple{7,S}
    b::NTuple{7,S}
    order1::S
    order2::S
end

function _floatvec(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    result = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$name must contain real numbers convertible to Float64"))
    end
    all(isfinite, result) || throw(ArgumentError("$name must contain finite values"))
    result
end

function _positive(value, name)
    result = try
        Float64(value)
    catch
        throw(ArgumentError("$name must be a real number"))
    end
    isfinite(result) && result > 0.0 ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    result
end

function _validated(x, m, sigma_A, epsilon_K, kij)
    mv = _floatvec(m, "m")
    sv = _floatvec(sigma_A, "sigma_A")
    ev = _floatvec(epsilon_K, "epsilon_K")
    xv = _floatvec(x, "x")
    n = length(mv)
    n in (1, 2) || throw(ArgumentError("Only one or two components are supported"))
    length(sv) == n && length(ev) == n && length(xv) == n ||
        throw(ArgumentError("All component vectors must have the same length"))
    all(v -> v > 0.0, mv) || throw(ArgumentError("Every m must be strictly positive"))
    all(v -> v > 0.0, sv) || throw(ArgumentError("Every sigma_A must be strictly positive"))
    all(v -> v > 0.0, ev) || throw(ArgumentError("Every epsilon_K must be strictly positive"))
    all(v -> v >= 0.0, xv) || throw(ArgumentError("Mole fractions must be nonnegative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("Mole fractions must sum to one within 1e-8"))
    xv ./= sx

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must have dimensions ($n, $n)"))
    kv = try
        Float64.(Matrix(kij))
    catch
        throw(ArgumentError("kij must contain real numbers"))
    end
    all(isfinite, kv) || throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            tol = 1.0e-12 * max(1.0, abs(kv[i, j]), abs(kv[j, i]))
            abs(kv[i, j] - kv[j, i]) <= tol ||
                throw(ArgumentError("kij must be symmetric"))
            q = 0.5 * kv[i, j] + 0.5 * kv[j, i]
            kv[i, j] = q
            kv[j, i] = q
        end
    end
    Model(mv, sv, ev, kv), xv
end

function _masses(molar_mass_g_mol, n)
    mass = _floatvec(molar_mass_g_mol, "molar_mass_g_mol")
    length(mass) == n || throw(ArgumentError("Molar-mass vector has incorrect length"))
    all(v -> v > 0.0, mass) ||
        throw(ArgumentError("Molar masses must be strictly positive"))
    mass
end

function _prepare(model::Model, T::S, x::Vector{S}) where {S}
    n = length(model.m)
    mb = zero(T)
    for i in 1:n
        mb = mb + x[i] * model.m[i]
    end
    d = [model.sigma[i] * (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
         for i in 1:n]
    c = ntuple(4) do k
        acc = zero(T)
        for i in 1:n
            acc = acc + x[i] * model.m[i] * d[i]^(k - 1)
        end
        (Float64(pi) / 6.0) * acc
    end
    q1 = 1.0 - 1.0 / mb
    q2 = q1 * (1.0 - 2.0 / mb)
    a = ntuple(i -> ACOEF[i][1] + q1 * ACOEF[i][2] + q2 * ACOEF[i][3], 7)
    b = ntuple(i -> BCOEF[i][1] + q1 * BCOEF[i][2] + q2 * BCOEF[i][3], 7)
    o1 = zero(T)
    o2 = zero(T)
    for i in 1:n, j in 1:n
        sij = 0.5 * model.sigma[i] + 0.5 * model.sigma[j]
        eij = (1.0 - model.kij[i, j]) *
              sqrt(model.epsilon[i]) * sqrt(model.epsilon[j])
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sij^3
        beta = eij / T
        o1 = o1 + weight * beta
        o2 = o2 + weight * beta^2
    end
    Prepared(T, x, model.m, mb, d, c, a, b, o1, o2)
end

function _prepared_ok(p::Prepared{Float64})
    isfinite(p.T) && isfinite(p.mbar) && p.mbar > 0.0 &&
    all(isfinite, p.c) && all(v -> v > 0.0, p.c) &&
    all(isfinite, p.d) && all(isfinite, p.a) && all(isfinite, p.b) &&
    isfinite(p.order1) && isfinite(p.order2) &&
    isfinite(NUMBER_PER_MOLAR * p.c[4]) && NUMBER_PER_MOLAR * p.c[4] > 0.0
end

_volume_factor(p::Prepared{Float64}) = NUMBER_PER_MOLAR * p.c[4]

function _poly(coefficients, eta)
    acc = coefficients[7]
    for i in 6:-1:1
        acc = acc * eta + coefficients[i]
    end
    acc
end

# Reduced residual Helmholtz energy, Ares/(nRT).
# Rearranged BMCSL expression contains no division by number density.
function _helmholtz(p::Prepared, rho_mol)
    r = NUMBER_PER_MOLAR * rho_mol
    c0, c1, c2, c3 = p.c
    eta = r * c3
    e = _value(eta)
    isfinite(e) && 0.0 <= e < PACKING_LIMIT ||
        throw(DomainError(e, "Packing fraction must be below the close-packing limit"))
    u = 1.0 - eta
    q = c2^3 / (c0 * c3^2)
    ahs = 3.0 * c1 * c2 / (c0 * c3) * eta / u +
          q * eta / u^2 + (q - 1.0) * log1p(-eta)
    ahc = p.mbar * ahs
    for i in eachindex(p.x)
        w = 0.5 * p.d[i] * r * c2
        gminus1 = eta / u + 3.0 * w / u^2 + 2.0 * w^2 / u^3
        ahc = ahc + p.x[i] * (1.0 - p.m[i]) * log1p(gminus1)
    end
    I1 = _poly(p.a, eta)
    I2 = _poly(p.b, eta)
    den = 1.0 + p.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
          (1.0 - p.mbar) *
          (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
          (u * (2.0 - eta))^2
    C1 = 1.0 / den
    adisp = -2.0 * Float64(pi) * r * I1 * p.order1 -
            Float64(pi) * r * p.mbar * C1 * I2 * p.order2
    ahc + adisp
end

# With fixed T and x, seed eta rather than SI density for numerical scaling.
function _pressure_kernel(p::Prepared{Float64}, eta::Float64)
    vol = _volume_factor(p)
    a = _helmholtz(p, _jet(eta, 1, Val(1)) / vol)
    Z = 1.0 + eta * a.g[1]
    rho = eta / vol
    scale = R * p.T / vol
    stability = 1.0 + 2.0 * eta * a.g[1] + eta^2 * a.h
    (
        eta = eta,
        rho = rho,
        P = rho * R * p.T * Z,
        Z = Z,
        Ared = a.v,
        slope = scale * stability,
        stability = stability,
    )
end

function _finite_kernel(k)
    isfinite(k.eta) && isfinite(k.rho) && isfinite(k.P) &&
    isfinite(k.Z) && isfinite(k.Ared) && isfinite(k.slope) &&
    isfinite(k.stability)
end

function _safe_kernel(p, eta)
    k = try
        _pressure_kernel(p, Float64(eta))
    catch err
        if err isa DomainError || err isa OverflowError || err isa DivideError
            return nothing
        end
        rethrow()
    end
    _finite_kernel(k) ? k : nothing
end

function _pressure_failure(message)
    (
        P_Pa = NaN, Z = NaN, Ares_J_mol = NaN,
        dP_drho_Pa_m3_mol = NaN, mechanically_stable = false,
        converged = false, message = message,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate nonassociating PC-SAFT at fixed molar density. Density may be zero.
Returns pressure in Pa, total Z, residual Helmholtz energy in J/mol, and
`converged`. Mechanical stability is reported separately.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    model, xv = _validated(x, m, sigma_A, epsilon_K, kij)
    rho = try
        Float64(rho_mol_m3)
    catch
        throw(ArgumentError("rho_mol_m3 must be a real number"))
    end
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    p = _prepare(model, T, xv)
    _prepared_ok(p) || return _pressure_failure("Nonfinite prepared EOS parameters")
    eta = rho * _volume_factor(p)
    isfinite(eta) && eta < PACKING_LIMIT ||
        throw(DomainError(eta, "Density exceeds the physical packing domain"))
    k = _safe_kernel(p, eta)
    k === nothing && return _pressure_failure("EOS evaluation was not finite")
    (
        P_Pa = k.P, Z = k.Z, Ares_J_mol = R * T * k.Ared,
        dP_drho_Pa_m3_mol = k.slope * _volume_factor(p),
        mechanically_stable = k.stability >= 0.0,
        converged = true, message = "Evaluated at fixed molar density",
    )
end

function _state_failure(n, message)
    (
        rho_mol_m3 = NaN, rho_mass_kg_m3 = NaN, P_Pa = NaN, Z = NaN,
        Ares_J_mol = NaN, Hres_J_mol = NaN, Sres_J_mol_K = NaN,
        Sres_P_J_mol_K = NaN, Gres_J_mol = NaN,
        lnphi = fill(NaN, n), dP_drho_Pa_m3_mol = NaN,
        converged = false, message = message,
    )
end

# Direction 1: rho; direction 2: T; directions 3:4: independent mole fractions.
# The fractions are NOT renormalized during differentiation.
function _properties(model::Model, T::Float64, x::Vector{Float64}, rho::Float64,
                     mass = nothing)
    tj = _jet(T, 2, Val(4))
    xj = [_jet(x[i], i + 2, Val(4)) for i in eachindex(x)]
    p = _prepare(model, tj, xj)
    a = _helmholtz(p, _jet(rho, 1, Val(4)))
    isfinite(a) || return nothing
    Z = 1.0 + rho * a.g[1]
    isfinite(Z) && Z > 0.0 || return nothing
    weighted = 0.0
    for i in eachindex(x)
        weighted += x[i] * a.g[i + 2]
    end
    lnphi = [a.v + Z - 1.0 + a.g[i + 2] - weighted - log(Z)
             for i in eachindex(x)]
    all(isfinite, lnphi) || return nothing
    A = R * T * a.v
    H = R * T * (-T * a.g[2] + Z - 1.0)
    Sdensity = R * (-T * a.g[2] - a.v)
    Spressure = Sdensity + R * log(Z)
    G = R * T * (a.v + Z - 1.0 - log(Z))
    slope = R * T * (1.0 + 2.0 * rho * a.g[1] + rho^2 * a.h)
    all(isfinite, (A, H, Sdensity, Spressure, G, slope)) || return nothing
    rhomass = if mass === nothing
        NaN
    else
        rho * sum(x[i] * mass[i] for i in eachindex(x)) * 1.0e-3
    end
    (
        rho_mol_m3 = rho, rho_mass_kg_m3 = rhomass,
        P_Pa = rho * R * T * Z, Z = Z,
        Ares_J_mol = A, Hres_J_mol = H,
        Sres_J_mol_K = Sdensity, Sres_P_J_mol_K = Spressure,
        Gres_J_mol = G, lnphi = lnphi,
        dP_drho_Pa_m3_mol = slope,
        converged = true, message = "Converged homogeneous density root",
    )
end