# Gross and Sadowski (2001), Table 1.
# Each tuple is ordered by increasing power of the packing fraction.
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

struct Fluid{N}
    m::NTuple{N,Float64}
    sigma::NTuple{N,Float64}
    epsilon::NTuple{N,Float64}
    k::Float64
end

function _number(v, label)
    v isa Real || throw(ArgumentError("$label must be a real number"))
    a = Float64(v)
    isfinite(a) || throw(ArgumentError("$label must be finite"))
    return a
end

function _positive(v, label)
    a = _number(v, label)
    a > 0.0 || throw(ArgumentError("$label must be positive"))
    return a
end

function _checkvector(v, n, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    length(v) == n || throw(DimensionMismatch("$label must have length $n"))
end

function _positive_vector(v, n, label)
    _checkvector(v, n, label)
    return ntuple(i -> _positive(v[i], label), n)
end

function _composition(x)
    (x isa AbstractVector || x isa Tuple) ||
        throw(ArgumentError("composition must be a vector"))
    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    xx = ntuple(i -> _number(x[i], "mole fraction"), n)
    all(v -> 0.0 <= v <= 1.0, xx) ||
        throw(ArgumentError("mole fractions must lie in [0,1]"))
    total = sum(xx)
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return ntuple(i -> xx[i] / total, n)
end

function _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    xx = _composition(x)
    n = length(xx)
    mm = _positive_vector(m, n, "m")
    ss = _positive_vector(sigma_A, n, "sigma_A")
    ee = _positive_vector(epsilon_K, n, "epsilon_K")
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a square matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n,$n)"))
    for i in 1:n
        abs(_number(kij[i,i], "kij diagonal")) <= 1.0e-14 ||
            throw(ArgumentError("kij must have a zero diagonal"))
    end
    k = 0.0
    if n == 2
        k12 = _number(kij[1,2], "kij")
        k21 = _number(kij[2,1], "kij")
        isapprox(k12, k21; atol=1.0e-12, rtol=1.0e-12) ||
            throw(ArgumentError("kij must be symmetric"))
        k = 0.5 * (k12 + k21)
    end
    return T, xx, Fluid(mm, ss, ee, k)
end

# Build the temperature- and composition-dependent quantities once for
# a density search. Complex arguments support directional derivatives.
function _mix(f::Fluid{N}, T, x) where {N}
    d = ntuple(i -> f.sigma[i] *
                    (1.0 - 0.12 * exp(-3.0 * f.epsilon[i] / T)), Val(N))
    w = ntuple(i -> x[i] * f.m[i], Val(N))
    mb = sum(w)
    M1 = zero(d[1] * w[1])
    M2 = zero(M1)
    M3 = zero(M1)
    E1 = zero(M1)
    E2 = zero(M1)
    for i in 1:N
        M1 += w[i] * d[i]
        M2 += w[i] * d[i]^2
        M3 += w[i] * d[i]^3
        for j in 1:N
            sij = 0.5 * (f.sigma[i] + f.sigma[j])
            eij = i == j ? f.epsilon[i] :
                sqrt(f.epsilon[i] * f.epsilon[j]) * (1.0 - f.k)
            t = eij / T
            pair = w[i] * w[j] * sij^3
            E1 += pair * t
            E2 += pair * t^2
        end
    end

    # Density-independent moment ratios avoid divisions by density
    # in the dilute limit of Appendix A.6.
    q = M1 * M2 / (mb * M3)
    w3 = M2^3 / (mb * M3^2)
    u = ntuple(i -> 0.5 * d[i] * M2 / M3, Val(N))
    bonds = ntuple(i -> x[i] * (f.m[i] - 1.0), Val(N))
    c = (mb - 1.0) / mb
    h = c * (mb - 2.0) / mb
    a = ntuple(i -> A0[i] + c * A1[i] + h * A2[i], Val(7))
    b = ntuple(i -> B0[i] + c * B1[i] + h * B2[i], Val(7))

    # eta = scale * molar density. In A.10, pi*rho_number = 6*eta/M3.
    scale = (pi / 6.0) * NUMBER_FACTOR * M3
    D1 = -12.0 * E1 / M3
    D2 = -6.0 * mb * E2 / M3
    return (; x, d, mb, M3, q, w3, u, bonds, a, b, scale, D1, D2)
end

# I and d(eta*I)/deta by simultaneous Horner evaluation.
@inline function _series(c, e)
    I = c[7]
    J = 7.0 * c[7]
    for i in 6:-1:1
        I = I * e + c[i]
        J = J * e + i * c[i]
    end
    return I, J
end

# Appendix A.11 and A.31.
@inline function _compressibility(m, e)
    t = 1.0 - e
    u = t * (2.0 - e)
    F = (8.0 * e - 2.0 * e^2) / t^4
    G = e * (20.0 + e * (-27.0 + e * (12.0 - 2.0 * e))) / u^2
    C1 = inv(1.0 + m * F + (1.0 - m) * G)
    Fp = (8.0 + 20.0 * e - 4.0 * e^2) / t^5
    Gp = (40.0 - 48.0 * e + 12.0 * e^2 + 2.0 * e^3) / u^3
    C2 = -C1^2 * (m * Fp + (1.0 - m) * Gp)
    return C1, C2
end

# Reduced residual molar Helmholtz energy, Ares/(RT).
function _alpha(s, e)
    t = 1.0 - e
    L = log1p(-e)
    hs = 3.0 * s.q * e / t + s.w3 * e / t^2 + (s.w3 - 1.0) * L
    hc = s.mb * hs
    for i in eachindex(s.u)
        v = s.u[i] * e / t
        # g_ii = (1+v)*(1+2v)/(1-eta), from A.7.
        logg = log1p(v) + log1p(2.0 * v) - L
        hc -= s.bonds[i] * logg
    end
    I1, _ = _series(s.a, e)
    I2, _ = _series(s.b, e)
    C1, _ = _compressibility(s.mb, e)
    return hc + e * (s.D1 * I1 + s.D2 * C1 * I2)
end

# Analytical density derivative, including the ideal-gas contribution.
function _z(s, e)
    t = 1.0 - e
    hs = e / t + 3.0 * s.q * e / t^2 +
         s.w3 * e^2 * (3.0 - e) / t^3
    hc = s.mb * hs
    for i in eachindex(s.u)
        v = s.u[i] * e / t
        dlogg = e / t + (v / t) *
                (inv(1.0 + v) + 2.0 / (1.0 + 2.0 * v))
        hc -= s.bonds[i] * dlogg
    end
    _, J1 = _series(s.a, e)
    I2, J2 = _series(s.b, e)
    C1, C2 = _compressibility(s.mb, e)
    disp = e * (s.D1 * J1 + s.D2 * (C1 * J2 + C2 * e * I2))
    return 1.0 + hc + disp
end

# K = (dP/drho)/(RT), at fixed T and composition.
@inline function _zk(s, e::Float64)
    zc = _z(s, complex(e, STEP))
    z = real(zc)
    return z, z + e * imag(zc) / STEP
end

function _alpha_T(f, T, x, rho)
    sc = _mix(f, complex(T, STEP), x)
    return imag(_alpha(sc, sc.scale * rho)) / STEP
end

# For a binary, the independent composition coordinate is x1, x2=1-x1.
# Differentiate at constant molar density, including eta's dependence on x.
function _axzx(f::Fluid{2}, T, x, rho)
    xc = (complex(x[1], STEP), complex(x[2], -STEP))
    sc = _mix(f, T, xc)
    ec = sc.scale * rho
    return imag(_alpha(sc, ec)) / STEP, imag(_z(sc, ec)) / STEP
end

function _lnphi(f::Fluid{1}, T, x, rho, a, z)
    return [a + (z - 1.0) - log(z)]
end

function _lnphi(f::Fluid{2}, T, x, rho, a, z)
    ax, _ = _axzx(f, T, x, rho)
    g = a + (z - 1.0) - log(z)
    return [g + x[2] * ax, g - x[1] * ax]
end

function _checkmix(s)
    isfinite(s.scale) && s.scale > 0.0 &&
        isfinite(s.D1) && isfinite(s.D2) ||
        throw(DomainError(s.scale, "unrepresentable mixture parameters"))
    return s
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous equation of state at fixed molar density.
The result includes the full compressibility factor and residual Helmholtz
energy. Algebraic pressures are retained in mechanically unstable regions.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, f = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _number(rho_mol_m3, "molar density")
    rho >= 0.0 || throw(ArgumentError("molar density cannot be negative"))
    s = _checkmix(_mix(f, T, xx))
    e = s.scale * rho
    e <= ETA_MAX ||
        throw(DomainError(e, "packing fraction exceeds closest packing"))
    z = _z(s, e)
    a = _alpha(s, e)
    p = rho * R * T * z
    A = R * T * a
    ok = isfinite(z) && isfinite(p) && isfinite(A)
    return (P_Pa=p, Z=z, Ares_J_mol=A, converged=ok)
end