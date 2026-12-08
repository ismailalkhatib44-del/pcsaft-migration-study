# Gross and Sadowski (2001), Table 1, at the precision of PERTPAR.
# Each row contains the three chain-length coefficients for one power.
const AP = (
    (   0.91056314451539, -0.30840169182720, -0.09061483509767),
    (   0.63612814494991,  0.18605311591713,  0.45278428063920),
    (   2.68613478913903, -2.50300472586548,  0.59627007280101),
    ( -26.5473624914884,  21.4197936296668,  -1.72418291311787),
    (  97.7592087835073, -65.2558853303492,  -4.13021125311661),
    (-159.591540865600,   83.3186804808856,  13.7766318697211),
    (  91.2977740839123, -33.7469229297323,  -8.67284703679646)
)

# PERTPAR stores each row of this table divided by its one-based index.
# The index multiplier is applied once when preparing the isotherm.
const BP_RAW = (
    (  0.72409469413165, -0.57554980753450,  0.09768831158356),
    (  1.11913959304690,  0.34975477607218, -0.12787874908050),
    ( -1.33419498282114,  1.29752244631769, -3.05195205099107),
    ( -5.25089420371162, -4.30386791194303,  5.16051899359931),
    (  5.37112827253230, 38.5344528930499,  -7.76088601041257),
    ( 34.4252230677698, -26.9710769414608,  15.6044623461691),
    (-50.8003365888685, -23.6010990650801,  -4.23812936930675)
)

struct Fluid{N}
    m::NTuple{N,Float64}
    sigma::NTuple{N,Float64}
    epsilon::NTuple{N,Float64}
    k12::Float64
end

function _finite_number(value, label)
    value isa Real && !(value isa Bool) ||
        throw(ArgumentError("$label must be a real number"))
    v = Float64(value)
    isfinite(v) || throw(ArgumentError("$label must be finite"))
    return v
end

function _positive(value, label)
    v = _finite_number(value, label)
    v > 0.0 || throw(ArgumentError("$label must be positive"))
    return v
end

function _vector_shape(v, n, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector or tuple"))
    length(v) == n ||
        throw(DimensionMismatch("$label must have $n entries"))
end

function _positive_vector(v, n, label)
    _vector_shape(v, n, label)
    return ntuple(i -> _positive(v[i], "$label[$i]"), n)
end

function _inputs(x, m, sigma, epsilon, kij)
    (x isa AbstractVector || x isa Tuple) ||
        throw(ArgumentError("composition must be a vector or tuple"))
    n = length(x)
    n in (1, 2) ||
        throw(DimensionMismatch("one or two components are required"))
    values = ntuple(i -> _finite_number(x[i], "mole fraction $i"), n)
    all(v -> 0.0 <= v <= 1.0, values) ||
        throw(ArgumentError("mole fractions must lie in [0,1]"))
    total = sum(values)
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    composition = ntuple(i -> values[i] / total, n)

    segments = _positive_vector(m, n, "segment numbers")
    diameters = _positive_vector(sigma, n, "segment diameters")
    energies = _positive_vector(epsilon, n, "segment energies")

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an $n by $n matrix"))
    for i in 1:n
        _finite_number(kij[i, i], "kij diagonal") == 0.0 ||
            throw(ArgumentError("kij must have a zero diagonal"))
    end
    k12 = 0.0
    if n == 2
        a = _finite_number(kij[1, 2], "kij[1,2]")
        b = _finite_number(kij[2, 1], "kij[2,1]")
        isapprox(a, b; atol=1.0e-14, rtol=1.0e-13) ||
            throw(ArgumentError("kij must be symmetric"))
        k12 = 0.5 * a + 0.5 * b
    end
    return Fluid(segments, diameters, energies, k12), composition
end

function _check_eta(eta)
    isfinite(eta) && 0.0 < eta <= ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be positive and at most pi/(3*sqrt(2))"))
    return nothing
end

@inline function _coefficient(row, f1, f2)
    return row[1] + f1 * row[2] + f2 * row[3]
end

@inline function _poly(coefficients, eta)
    result = coefficients[7]
    for i in 6:-1:1
        result = coefficients[i] + eta * result
    end
    return result
end

# Compute the temperature- and composition-dependent factors once.
# The same expressions accept scalar values or differentials.
function _prepare(f::Fluid{N}, T, x) where {N}
    d = ntuple(i -> f.sigma[i] *
               (1.0 - 0.12 * exp((-3.0 * f.epsilon[i]) / T)), N)

    seed = 0.0 * T + 0.0 * x[1]
    M = seed
    U = seed
    V = seed
    W = seed
    for i in 1:N
        xm = x[i] * f.m[i]
        M = M + xm
        U = U + xm * d[i]
        V = V + xm * _sq(d[i])
        W = W + xm * _cube(d[i])
    end

    # A.12-A.15. The double sum includes both unlike pair orders.
    order1 = seed
    order2 = seed
    for i in 1:N
        for j in 1:N
            sij = 0.5 * (f.sigma[i] + f.sigma[j])
            eij = i == j ? f.epsilon[i] :
                  (1.0 - f.k12) * sqrt(f.epsilon[i] * f.epsilon[j])
            u = eij / T
            pair = x[i] * x[j] * f.m[i] * f.m[j] * _cube(sij)
            order1 = order1 + pair * u
            order2 = order2 + pair * u * u
        end
    end

    f1 = 1.0 - inv(M)
    f2 = f1 * (1.0 - 2.0 / M)
    ac = ntuple(i -> _coefficient(AP[i], f1, f2), 7)
    bc = ntuple(i -> i * _coefficient(BP_RAW[i], f1, f2), 7)

    # eta = rho_mol_m3 * vol. U,V,W are the unscaled diameter moments.
    vol = (pi / 6.0 * NUMBER_CONVERSION) * W
    chain = ntuple(i -> x[i] * (1.0 - f.m[i]), N)
    contact = ntuple(i -> 0.5 * d[i] * V / W, N)

    return (vol=vol, M=M,
            hs1=3.0 * U * V / W,
            hs2=_cube(V) / _sq(W),
            chain=chain, contact=contact,
            ac=ac, bc=bc,
            disp1=-12.0 * order1 / W,
            disp2=-6.0 * M * order2 / W)
end

# A.11 uses the inverse compressibility expression, as corrected
# in the original Fortran documentation.
@inline function _c1(M, eta, om)
    first = eta * (8.0 - 2.0 * eta) / _sq(_sq(om))
    second = eta * (20.0 + eta * (-27.0 + eta * (12.0 - 2.0 * eta))) /
             _sq(om * (2.0 - eta))
    return inv(1.0 + M * first + (1.0 - M) * second)
end

# Reduced residual Helmholtz energy Ares/(N*k*T), A.3-A.19.
#
# Factoring the diagonal contact function as
# g_ii = (1+h_i)*(1+2*h_i)/(1-eta)
# removes divisions by eta and allows log1p throughout the dilute limit.
# Combining the contact logarithms with A.6 gives hs2-1 as the
# coefficient of log(1-eta) for normalized compositions.
@inline function _alpha(c, eta)
    om = 1.0 - eta
    q = eta / om
    reference = c.hs1 * q + c.hs2 * q / om +
                (c.hs2 - 1.0) * log1p(-eta)
    for i in eachindex(c.chain)
        h = c.contact[i] * q
        reference = reference +
                    c.chain[i] * (log1p(h) + log1p(2.0 * h))
    end
    I1 = _poly(c.ac, eta)
    I2 = _poly(c.bc, eta)
    dispersion = eta * (c.disp1 * I1 +
                         c.disp2 * _c1(c.M, eta, om) * I2)
    return reference + dispersion
end

@inline _density_energy(c, eta) = _alpha(c, Jet(eta, eta, 0.0))

function _composition_model(f::Fluid{1}, T, x)
    return _prepare(f, T, (Jet(x[1], 0.0, 0.0),))
end

function _composition_model(f::Fluid{2}, T, x)
    return _prepare(f, T, (Jet(x[1], 0.0, 1.0),
                           Jet(x[2], 0.0, -1.0)))
end

# q is da/dx1 along the normalized binary composition simplex.
# U is dZ/dx1 at fixed density. D is (dP/drho)/(RT).
@inline function _response(c, rho)
    eta = Jet(rho, rho, 0.0) * c.vol
    a = _alpha(c, eta)
    return (a=a.v, Z=1.0 + a.r, D=1.0 + 2.0 * a.r + a.rr,
            q=a.x, U=a.rx, B=a.xx)
end

# For a binary, the independent composition derivative equals the
# difference of the two unconstrained derivatives in A.33.
function _lnphi(response, x, Z)
    base = response.a + (Z - 1.0) - log(Z)
    if length(x) == 1
        return [base]
    end
    return [base + x[2] * response.q,
            base - x[1] * response.q]
end