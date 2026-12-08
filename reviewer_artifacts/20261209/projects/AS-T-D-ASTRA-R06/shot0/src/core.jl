# Non-associating PC-SAFT, Gross and Sadowski (2001), Appendix A.
# The implementation is parameterized; reference cases are confined to tests.

struct _CalculationError <: Exception
    message::String
end

Base.showerror(io::IO, err::_CalculationError) = print(io, err.message)

struct _Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(values, label)
    (values isa AbstractVector || values isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    result = Float64.(collect(values))
    all(isfinite, result) ||
        throw(ArgumentError("$label must contain finite numbers"))
    return result
end

function _positive(value, label)
    v = Float64(value)
    (isfinite(v) && v > 0.0) ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _parameters(m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    (length(ss) == n && length(ee) == n) ||
        throw(ArgumentError("component parameter vector lengths differ"))
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("all segment numbers must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("all segment diameters must be positive"))
    all(v -> v > 0.0, ee) ||
        throw(ArgumentError("all segment energies must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            average = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = average
            kk[j, i] = average
        end
    end
    return _Parameters(mm, ss, ee, kk)
end

function _composition(x, n)
    xx = _vector(x, "x")
    length(xx) == n ||
        throw(ArgumentError("composition length differs from component count"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xx)
    (total > 0.0 && abs(total - 1.0) <= 1.0e-10) ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xx ./ total
end

function _masses(mass, n)
    masses = _vector(mass, "molar_mass_g_mol")
    length(masses) == n ||
        throw(ArgumentError("molar mass vector length differs from component count"))
    all(v -> v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    return masses
end

# A first-order jet with derivatives for T, molar density, x1, and x2.
# This deliberately small differentiation type requires no external package.
const _ZERO_DERIVATIVES = (0.0, 0.0, 0.0, 0.0)

struct _Jet
    v::Float64
    d::NTuple{4, Float64}
end

_seed(v, slot) = _Jet(Float64(v), ntuple(i -> i == slot ? 1.0 : 0.0, 4))

Base.:+(a::_Jet, b::_Jet) =
    _Jet(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], 4))
Base.:+(a::_Jet, b::Real) = _Jet(a.v + Float64(b), a.d)
Base.:+(a::Real, b::_Jet) = b + a

Base.:-(a::_Jet) = _Jet(-a.v, ntuple(i -> -a.d[i], 4))
Base.:-(a::_Jet, b::_Jet) =
    _Jet(a.v - b.v, ntuple(i -> a.d[i] - b.d[i], 4))
Base.:-(a::_Jet, b::Real) = _Jet(a.v - Float64(b), a.d)
Base.:-(a::Real, b::_Jet) = _Jet(Float64(a), _ZERO_DERIVATIVES) - b

Base.:*(a::_Jet, b::_Jet) =
    _Jet(a.v * b.v, ntuple(i -> a.d[i] * b.v + a.v * b.d[i], 4))
Base.:*(a::_Jet, b::Real) =
    _Jet(a.v * Float64(b), ntuple(i -> a.d[i] * Float64(b), 4))
Base.:*(a::Real, b::_Jet) = b * a

function Base.:/(a::_Jet, b::_Jet)
    value = a.v / b.v
    return _Jet(value, ntuple(i -> (a.d[i] - value * b.d[i]) / b.v, 4))
end
Base.:/(a::_Jet, b::Real) =
    _Jet(a.v / Float64(b), ntuple(i -> a.d[i] / Float64(b), 4))
Base.:/(a::Real, b::_Jet) =
    _Jet(Float64(a), _ZERO_DERIVATIVES) / b

function Base.:^(a::_Jet, n::Integer)
    n == 0 && return _Jet(1.0, _ZERO_DERIVATIVES)
    n == 1 && return a
    value = a.v^n
    factor = n * a.v^(n - 1)
    return _Jet(value, ntuple(i -> factor * a.d[i], 4))
end

function Base.exp(a::_Jet)
    value = exp(a.v)
    return _Jet(value, ntuple(i -> value * a.d[i], 4))
end

Base.log(a::_Jet) =
    _Jet(log(a.v), ntuple(i -> a.d[i] / a.v, 4))
Base.log1p(a::_Jet) =
    _Jet(log1p(a.v), ntuple(i -> a.d[i] / (1.0 + a.v), 4))

const _A0 = (
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084
)
const _A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930
)
const _A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368
)
const _B0 = (
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612
)
const _B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346
)
const _B2 = (
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585
)

# T and x can be either ordinary scalars or jets. Unconstrained composition
# differentiation takes place only inside this kernel, after public validation.
function _thermal(T, x, model::_Parameters)
    nc = length(model.m)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:nc]

    s0 = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    for i in 1:nc
        weight = x[i] * model.m[i]
        s0 = s0 + weight
        s1 = s1 + weight * d[i]
        s2 = s2 + weight * d[i]^2
        s3 = s3 + weight * d[i]^3
    end

    f1 = (s0 - 1.0) / s0
    f2 = f1 * (s0 - 2.0) / s0
    aa = ntuple(i -> _A0[i] + f1 * _A1[i] + f2 * _A2[i], 7)
    bb = ntuple(i -> _B0[i] + f1 * _B1[i] + f2 * _B2[i], 7)

    e1 = 0.0
    e2 = 0.0
    for i in 1:nc, j in 1:nc
        sigmaij = 0.5 * (model.sigma[i] + model.sigma[j])
        epsilonij = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
                    (1.0 - model.kij[i, j])
        reduced_energy = epsilonij / T
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sigmaij^3
        e1 = e1 + weight * reduced_energy
        e2 = e2 + weight * reduced_energy^2
    end

    return (x=x, m=model.m, d=d, s0=s0, s1=s1, s2=s2, s3=s3,
            aa=aa, bb=bb, e1=e1, e2=e2)
end

# Number density is molecules per cubic angstrom.
function _at_number(number_density, th)
    q = (pi / 6.0) * number_density
    eta = q * th.s3
    u = 1.0 - eta
    zeta2 = q * th.s2

    # A.6 rewritten in terms of composition moments: well-defined at rho=0.
    ahs = 3.0 * q * th.s1 * th.s2 / (th.s0 * u) +
          q * th.s2^3 / (th.s0 * th.s3 * u^2) +
          (th.s2^3 / (th.s0 * th.s3^2) - 1.0) * log1p(-eta)

    zhs = eta / u +
          3.0 * q * th.s1 * th.s2 / (th.s0 * u^2) +
          q^2 * th.s2^3 * (3.0 - eta) / (th.s0 * u^3)

    chain_energy = 0.0
    chain_pressure = 0.0
    for i in eachindex(th.m)
        half_d = 0.5 * th.d[i]
        gm1 = eta / u +
              half_d * 3.0 * zeta2 / u^2 +
              half_d^2 * 2.0 * zeta2^2 / u^3
        g = 1.0 + gm1
        rho_dg = eta / u^2 +
                 half_d * (3.0 * zeta2 / u^2 +
                           6.0 * zeta2 * eta / u^3) +
                 half_d^2 * (4.0 * zeta2^2 / u^3 +
                             6.0 * zeta2^2 * eta / u^4)
        weight = th.x[i] * (th.m[i] - 1.0)
        chain_energy = chain_energy + weight * log1p(gm1)
        chain_pressure = chain_pressure + weight * rho_dg / g
    end
    ahc = th.s0 * ahs - chain_energy
    zhc = th.s0 * zhs - chain_pressure

    c1 = 1.0 / (
        1.0 + th.s0 * (8.0 * eta - 2.0 * eta^2) / u^4 +
        (1.0 - th.s0) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u^2 * (2.0 - eta)^2)
    )
    c2 = -c1^2 * (
        th.s0 * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
        (1.0 - th.s0) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (u^3 * (2.0 - eta)^3)
    )

    i1 = 0.0
    i2 = 0.0
    j1 = 0.0
    j2 = 0.0
    power = 1.0
    for k in 1:7
        i1 = i1 + th.aa[k] * power
        i2 = i2 + th.bb[k] * power
        j1 = j1 + k * th.aa[k] * power
        j2 = j2 + k * th.bb[k] * power
        power = power * eta
    end

    adisp = -pi * number_density *
            (2.0 * i1 * th.e1 + th.s0 * c1 * i2 * th.e2)
    zdisp = -pi * number_density *
            (2.0 * j1 * th.e1 +
             th.s0 * (c1 * j2 + c2 * eta * i2) * th.e2)

    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta)
end

_packing_scale(th) = 6.0 / (pi * th.s3 * NUMBER_FACTOR)

function _properties(T, rho, x, model)
    n = length(x)
    tt = _seed(T, 1)
    rr = _seed(rho, 2)
    xx = [_seed(x[i], i + 2) for i in 1:n]
    th = _thermal(tt, xx, model)
    result = _at_number(rr * NUMBER_FACTOR, th)
    a = result.a
    z = result.Z
    (isfinite(a.v) && isfinite(z.v) &&
     all(isfinite, a.d) && all(isfinite, z.d)) ||
        throw(_CalculationError("nonfinite thermodynamic evaluation"))
    z.v > 0.0 ||
        throw(_CalculationError("fugacity requires positive pressure and Z"))

    derivatives = [a.d[i + 2] for i in 1:n]
    weighted = sum(x[i] * derivatives[i] for i in 1:n)
    mu = [a.v + z.v - 1.0 + derivatives[i] - weighted for i in 1:n]
    lnphi = mu .- log(z.v)
    pressure = rho * R * T * z.v
    A = R * T * a.v
    H = R * T * (-T * a.d[1] + z.v - 1.0)
    S_density = -R * (a.v + T * a.d[1])
    S_pressure = S_density + R * log(z.v)
    G = R * T * (a.v + z.v - 1.0 - log(z.v))
    dpdrho = R * T * (z.v + rho * z.d[2])

    (all(isfinite, lnphi) &&
     all(isfinite, (pressure, A, H, S_density, S_pressure, G, dpdrho))) ||
        throw(_CalculationError("nonfinite derived property"))

    return (
        rho_mol_m3=rho,
        P_Pa=pressure,
        Z=z.v,
        Ares_J_mol=A,
        Hres_J_mol=H,
        Sres_J_mol_K=S_density,
        Sres_PT_J_mol_K=S_pressure,
        Gres_J_mol=G,
        lnphi=lnphi,
        mu_res_over_RT=mu,
        eta=result.eta.v,
        dPdrho_molar=dpdrho
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous PC-SAFT pressure at fixed molar density. Temperature is
in K, density in mol/m³, sigma in angstrom, and epsilon/k in K. Density zero
is supported as the ideal-gas limit. Negative EOS pressures are permitted
at prescribed density; no fugacity is calculated by this interface.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    model = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(model.m))
    th = _thermal(T, xx, model)
    eta = rho / _packing_scale(th)
    (isfinite(eta) && 0.0 <= eta <= ETA_MAX) ||
        throw(ArgumentError("density lies outside the allowed packing-fraction domain"))

    result = _at_number(rho * NUMBER_FACTOR, th)
    P = rho * R * T * result.Z
    A = R * T * result.a
    if !all(isfinite, (P, result.Z, A))
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false,
                message="nonfinite pressure evaluation")
    end
    return (P_Pa=P, Z=result.Z, Ares_J_mol=A, converged=true)
end