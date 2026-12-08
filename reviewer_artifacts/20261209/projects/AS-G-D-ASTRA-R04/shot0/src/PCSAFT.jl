module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_FACTOR = N_A * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)

# A scalar carrying its first and second directional derivatives.
# Derivatives are actual derivatives, not Taylor coefficients.
struct _Jet <: Number
    v::Float64
    d::Float64
    dd::Float64
end

_Jet(v::Real) = _Jet(Float64(v), 0.0, 0.0)
Base.zero(::Type{_Jet}) = _Jet(0.0)
Base.zero(::_Jet) = _Jet(0.0)
Base.one(::Type{_Jet}) = _Jet(1.0)
Base.one(::_Jet) = _Jet(1.0)

Base.:+(a::_Jet, b::_Jet) = _Jet(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:-(a::_Jet, b::_Jet) = _Jet(a.v - b.v, a.d - b.d, a.dd - b.dd)
Base.:-(a::_Jet) = _Jet(-a.v, -a.d, -a.dd)
Base.:*(a::_Jet, b::_Jet) = _Jet(
    a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd,
)

function Base.inv(a::_Jet)
    q = inv(a.v)
    return _Jet(q, -a.d * q^2, 2.0 * a.d^2 * q^3 - a.dd * q^2)
end

Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:+(a::_Jet, b::Real) = a + _Jet(b)
Base.:+(a::Real, b::_Jet) = _Jet(a) + b
Base.:-(a::_Jet, b::Real) = a - _Jet(b)
Base.:-(a::Real, b::_Jet) = _Jet(a) - b
Base.:*(a::_Jet, b::Real) = a * _Jet(b)
Base.:*(a::Real, b::_Jet) = _Jet(a) * b
Base.:/(a::_Jet, b::Real) = a / _Jet(b)
Base.:/(a::Real, b::_Jet) = _Jet(a) / b

function Base.:^(a::_Jet, n::Integer)
    n == 0 && return _Jet(1.0)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    return _Jet(
        a.v^n,
        n * a.v^(n - 1) * a.d,
        n * a.v^(n - 1) * a.dd + n * (n - 1) * a.v^(n - 2) * a.d^2,
    )
end

function Base.exp(a::_Jet)
    q = exp(a.v)
    return _Jet(q, q * a.d, q * (a.dd + a.d^2))
end

function Base.log1p(a::_Jet)
    q = 1.0 + a.v
    return _Jet(log1p(a.v), a.d / q, a.dd / q - (a.d / q)^2)
end

function Base.log(a::_Jet)
    return _Jet(log(a.v), a.d / a.v, a.dd / a.v - (a.d / a.v)^2)
end

_value(a::Real) = Float64(a)
_value(a::_Jet) = a.v

# Gross's full-precision constants. Rows correspond to powers eta^0:eta^6.
const _A = [
     0.91056314451539   -0.30840169182720   -0.09061483509767;
     0.63612814494991    0.18605311591713    0.45278428063920;
     2.68613478913903   -2.50300472586548    0.59627007280101;
   -26.5473624914884    21.4197936296668    -1.72418291311787;
    97.7592087835073   -65.2558853303492    -4.13021125311661;
  -159.591540865600     83.3186804808856    13.7766318697211;
    91.2977740839123   -33.7469229297323    -8.67284703679646
]

# The original Fortran stores rows 2:7 before multiplication by 2:7.
# Apply those multipliers exactly once to obtain the coefficients of I2.
const _B = [
     0.72409469413165       -0.57554980753450       0.09768831158356;
     2.0*1.11913959304690    2.0*0.34975477607218  -2.0*0.12787874908050;
    -3.0*1.33419498282114    3.0*1.29752244631769  -3.0*3.05195205099107;
    -4.0*5.25089420371162   -4.0*4.30386791194303   4.0*5.16051899359931;
     5.0*5.37112827253230    5.0*38.5344528930499  -5.0*7.76088601041257;
     6.0*34.4252230677698   -6.0*26.9710769414608   6.0*15.6044623461691;
    -7.0*50.8003365888685   -7.0*23.6010990650801  -7.0*4.23812936930675
]

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    sigma3::Matrix{Float64}
    energy::Matrix{Float64}
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(z -> z isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$name must be finite"))
    return a
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be real"))
    q = Float64(v)
    (isfinite(q) && q > 0.0) ||
        throw(ArgumentError("$name must be finite and positive"))
    return q
end

function _model(m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    (length(ss) == n && length(ee) == n) ||
        throw(ArgumentError("component parameter dimensions disagree"))
    (all(z -> z > 0.0, mm) && all(z -> z > 0.0, ss) &&
     all(z -> z > 0.0, ee)) ||
        throw(ArgumentError("m, sigma_A, and epsilon_K must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must have size ($n, $n)"))
    all(z -> z isa Real, kij) || throw(ArgumentError("kij must be real"))
    kk = Float64.(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; rtol=1.0e-12, atol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    s3 = zeros(n, n)
    u = zeros(n, n)
    for i in 1:n, j in 1:n
        s3[i, j] = (0.5 * ss[i] + 0.5 * ss[j])^3
        u[i, j] = (1.0 - kk[i, j]) * sqrt(ee[i]) * sqrt(ee[j])
    end
    (all(isfinite, s3) && all(isfinite, u)) ||
        throw(ArgumentError("parameters exceed the supported Float64 range"))
    return _Model(mm, ss, ee, kk, s3, u)
end

function _composition(x, n)
    xx = _vector(x, "x")
    length(xx) == n || throw(ArgumentError("composition dimension disagrees"))
    all(z -> z >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    s = sum(xx)
    (isfinite(s) && s > 0.0 && abs(s - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xx ./ s
end

function _masses(mass, n)
    mm = _vector(mass, "molar_mass_g_mol")
    (length(mm) == n && all(z -> z > 0.0, mm)) ||
        throw(ArgumentError("molar masses must be positive, with one per component"))
    return mm
end

# This routine deliberately does not normalize x. Its extension to independent
# mole fractions is differentiated according to Appendix A.33-A.45.
function _prepare(T, x, model::_Model)
    n = length(model.m)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]
    mbar = zero(T * x[1])
    c1 = zero(mbar)
    c2 = zero(mbar)
    c3 = zero(mbar)
    for i in 1:n
        w = x[i] * model.m[i]
        mbar += w
        c1 += w * d[i]
        c2 += w * d[i]^2
        c3 += w * d[i]^3
    end
    c0 = (pi / 6.0) * mbar
    c1 *= pi / 6.0
    c2 *= pi / 6.0
    c3 *= pi / 6.0
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    a = [_A[k, 1] + f1 * _A[k, 2] + f2 * _A[k, 3] for k in 1:7]
    b = [_B[k, 1] + f1 * _B[k, 2] + f2 * _B[k, 3] for k in 1:7]
    order1 = zero(mbar)
    order2 = zero(mbar)
    for i in 1:n, j in 1:n
        w = x[i] * x[j] * model.m[i] * model.m[j] * model.sigma3[i, j]
        e = model.energy[i, j] / T
        order1 += w * e
        order2 += w * e^2
    end
    return (
        T=T, x=x, model=model, d=d, mbar=mbar,
        c0=c0, c1=c1, c2=c2, c3=c3, a=a, b=b,
        order1=order1, order2=order2,
    )
end

function _valid_context(c)
    moments = (_value(c.c0), _value(c.c1), _value(c.c2), _value(c.c3))
    return all(z -> isfinite(z) && z > 0.0, moments) &&
           all(z -> isfinite(_value(z)), c.a) &&
           all(z -> isfinite(_value(z)), c.b) &&
           isfinite(_value(c.order1)) && isfinite(_value(c.order2))
end

function _poly(a, eta)
    v = a[7]
    for k in 6:-1:1
        v = v * eta + a[k]
    end
    return v
end

# Reduced residual Helmholtz energy a = Ares/(N k T).
# rho is molecular number density in angstrom^-3.
function _helm(c, rho)
    eta = rho * c.c3
    q = 1.0 - eta
    r1 = (c.c1 / c.c0) * (c.c2 / c.c3)
    r2 = (c.c2 / c.c0) * (c.c2 / c.c3)^2

    # Algebraically equivalent to A.6, but finite at rho = 0.
    ahs = 3.0 * r1 * eta / q + r2 * eta / q^2 +
          (r2 - 1.0) * log1p(-eta)

    chain = zero(eta)
    z2 = rho * c.c2
    for i in eachindex(c.x)
        dz = c.d[i] * z2
        gminus1 = eta / q + 1.5 * dz / q^2 + 0.5 * dz^2 / q^3
        chain += c.x[i] * (c.model.m[i] - 1.0) * log1p(gminus1)
    end

    I1 = _poly(c.a, eta)
    I2 = _poly(c.b, eta)
    aa = eta * (8.0 - 2.0 * eta) / q^4
    bb = eta * (20.0 + eta * (-27.0 + eta * (12.0 - 2.0 * eta))) /
         (q * (2.0 - eta))^2
    C1 = inv(1.0 + c.mbar * aa + (1.0 - c.mbar) * bb)
    adisp = -pi * rho * (2.0 * I1 * c.order1 +
                         c.mbar * C1 * I2 * c.order2)
    return c.mbar * ahs - chain + adisp
end

function _mechanical(c, eta::Float64)
    a = _helm(c, _Jet(eta, 1.0, 0.0) / c.c3)
    zr = eta * a.d
    Z = 1.0 + zr
    rho_A = eta / c.c3
    rho = rho_A / NUMBER_FACTOR
    ideal = rho * R * c.T
    P = ideal * Z
    q = 1.0 + 2.0 * eta * a.d + eta^2 * a.dd
    dP = R * c.T / (NUMBER_FACTOR * c.c3) * q
    ok = all(isfinite, (P, Z, a.v, dP, rho, ideal, q))
    return (
        P=P, Z=Z, zres=zr, a=a.v, dP=dP, q=q,
        rho_A=rho_A, rho=rho, eta=eta, ideal=ideal, ok=ok,
    )
end

# Permit a floating-point cancellation floor, but never a relative pressure
# residual larger than 1e-7. Extremely small liquid pressures can therefore
# fail explicitly rather than be reported as accurate.
function _ptol(e, P)
    floor = 128.0 * eps(Float64) * max(abs(e.ideal), P)
    return min(max(5.0e-11 * P, floor), 1.0e-7 * P)
end

struct _Branch
    lo::Float64
    hi::Float64
    plo::Float64
    phi::Float64
end

function _bisect(f, lo::Float64, hi::Float64)
    fl = f(lo)
    fh = f(hi)
    (isfinite(fl) && isfinite(fh)) || return nothing
    fl == 0.0 && return lo
    fh == 0.0 && return hi
    signbit(fl) == signbit(fh) && return nothing
    for _ in 1:110
        mid = lo + 0.5 * (hi - lo)
        fm = f(mid)
        isfinite(fm) || return nothing
        if fm == 0.0 ||
           hi - lo <= 2.0e-13 * max(abs(lo), abs(hi), 1.0e-12)
            return mid
        end
        if signbit(fm) == signbit(fl)
            lo = mid
            fl = fm
        else
            hi = mid
            fh = fm
        end
    end
    return lo + 0.5 * (hi - lo)
end

function _golden_min(f, lo, hi)
    r = 0.6180339887498949
    c = hi - r * (hi - lo)
    d = lo + r * (hi - lo)
    fc = f(c)
    fd = f(d)
    for _ in 1:60
        (isfinite(fc) && isfinite(fd)) || return nothing
        if fc < fd
            hi = d
            d = c
            fd = fc
            c = hi - r * (hi - lo)
            fc = f(c)
        else
            lo = c
            c = d
            fc = fd
            d = lo + r * (hi - lo)
            fd = f(d)
        end
    end
    return fc < fd ? c : d
end

function _sorted_unique(values)
    sort!(values)
    out = Float64[]
    for v in values
        if isempty(out) ||
           abs(v - out[end]) > 5.0e-12 * max(abs(v), abs(out[end]), 1.0e-8)
            push!(out, v)
        end
    end
    return out
end

# Split the isotherm at stationary pressures before solving P(eta)=Ptarget.
# Refining sampled extrema of dP/deta helps resolve narrow critical loops.
function _branches(c)
    grid = Float64[0.0, ETA_MAX]
    append!(grid, [10.0^z for z in range(-14.0, log10(0.05); length=80)])
    append!(grid, collect(range(0.0, ETA_MAX; length=241)))
    sort!(unique!(grid))
    deriv = [_mechanical(c, z).q for z in grid]
    all(isfinite, deriv) || return _Branch[]
    f(z) = _mechanical(c, z).q
    spins = Float64[]

    for i in 1:(length(grid) - 1)
        deriv[i] == 0.0 && push!(spins, grid[i])
        if signbit(deriv[i]) != signbit(deriv[i + 1])
            z = _bisect(f, grid[i], grid[i + 1])
            z === nothing || push!(spins, z)
        end
    end

    for i in 2:(length(grid) - 1)
        l, v, r = deriv[i - 1], deriv[i], deriv[i + 1]
        direction = 0.0
        if 0.0 < v < l && v < r
            direction = 1.0
        elseif l < v < 0.0 && r < v
            direction = -1.0
        end
        direction == 0.0 && continue
        z = _golden_min(t -> direction * f(t), grid[i - 1], grid[i + 1])
        z === nothing && continue
        if direction * f(z) < 0.0
            zl = _bisect(f, grid[i - 1], z)
            zr = _bisect(f, z, grid[i + 1])
            zl === nothing || push!(spins, zl)
            zr === nothing || push!(spins, zr)
        end
    end

    points = _sorted_unique(vcat([0.0], spins, [ETA_MAX]))
    branches = _Branch[]
    for i in 1:(length(points) - 1)
        lo, hi = points[i], points[i + 1]
        hi > lo || continue
        f(lo + 0.5 * (hi - lo)) > 0.0 || continue
        el = _mechanical(c, lo)
        eh = _mechanical(c, hi)
        if el.ok && eh.ok && eh.P > el.P
            push!(branches, _Branch(lo, hi, el.P, eh.P))
        end
    end
    return branches
end

function _branch_root(c, P, b::_Branch)
    b.plo <= P <= b.phi || return nothing
    lo, hi = b.lo, b.hi
    if lo == 0.0
        eta = clamp(P * NUMBER_FACTOR * c.c3 / (R * c.T), lo, hi)
    else
        fraction = clamp((P - b.plo) / (b.phi - b.plo), 0.05, 0.95)
        eta = lo + fraction * (hi - lo)
    end

    for _ in 1:130
        e = _mechanical(c, eta)
        e.ok || return nothing
        residual = e.P - P
        if abs(residual) <= _ptol(e, P) && e.q > 0.0 && e.Z > 0.0
            return eta
        end
        if residual > 0.0
            hi = eta
        else
            lo = eta
        end
        hi > lo || break
        candidate = e.q > 0.0 ? eta - residual / e.dP : NaN
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = lo + 0.5 * (hi - lo)
        end
        if candidate == eta
            candidate = lo + 0.5 * (hi - lo)
        end
        eta = candidate
        hi - lo <= 8.0 * eps(Float64) * max(abs(eta), 1.0e-14) && break
    end

    for z in (eta, lo + 0.5 * (hi - lo), lo, hi)
        e = _mechanical(c, z)
        if e.ok && e.q > 0.0 && e.Z > 0.0 &&
           abs(e.P - P) <= _ptol(e, P)
            return z
        end
    end
    return nothing
end

function _roots(c, P, branches)
    roots = Float64[]
    for b in branches
        z = _branch_root(c, P, b)
        z === nothing || push!(roots, z)
    end
    return _sorted_unique(roots)
end

function _fugacity(c, eta)
    e = _mechanical(c, eta)
    (e.ok && e.Z > 0.0) || return nothing
    n = length(c.x)
    logZ = log1p(e.zres)
    g = e.a + e.zres - logZ
    if n == 1
        return (lnphi=[g], mech=e, g=g)
    end
    derivatives = zeros(n)
    for k in 1:n
        xx = [_Jet(c.x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        ax = _helm(_prepare(c.T, xx, c.model), e.rho_A)
        derivatives[k] = ax.d
    end
    mean_derivative = sum(c.x .* derivatives)
    lnphi = [g + derivatives[k] - mean_derivative for k in 1:n]
    all(isfinite, lnphi) || return nothing
    return (lnphi=lnphi, mech=e, g=g)
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
        lnphi=fill(NaN, n), eta=NaN, pressure_relative_residual=NaN,
        converged=false, message=message,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT at an explicit molar density. Units are K, mol/m^3,
angstrom, and K for the respective inputs. Returns pressure in Pa, total Z,
and residual Helmholtz energy in J/mol. Zero density is supported.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    model = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(model.m))
    c = _prepare(T, xx, model)
    if !_valid_context(c)
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false,
                message="Nonfinite prepared thermodynamic parameters")
    end
    eta = rho * NUMBER_FACTOR * c.c3
    (isfinite(eta) && 0.0 <= eta <= ETA_MAX) ||
        throw(DomainError(eta, "packing fraction exceeds the supported fluid domain"))
    e = _mechanical(c, eta)
    if !e.ok
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false,
                message="Nonfinite equation-of-state result")
    end
    return (
        P_Pa=e.P, Z=e.Z, Ares_J_mol=R * T * e.a,
        converged=true, eta=eta, message="",
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Homogeneous state at a specified positive pressure. `phase` is "stable",
"vapor", or "liquid". The required entropy field uses the equal-T,density
reference of the supplied public table. `Sres_TP_J_mol_K` uses the equal-T,P
reference of Appendix A.48. All caloric outputs are molar SI quantities.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    xx = _composition(x, n)
    masses = _masses(molar_mass_g_mol, n)
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _prepare(T, xx, model)
    _valid_context(c) || return _state_failure(n, "Nonfinite prepared parameters")
    branches = _branches(c)
    roots = _roots(c, P, branches)
    isempty(roots) &&
        return _state_failure(n, "No converged mechanically stable density root")

    eta = if phase_name == "vapor"
        first(roots)
    elseif phase_name == "liquid"
        last(roots)
    else
        gs = [begin
            e = _mechanical(c, z)
            e.a + e.zres - log1p(e.zres)
        end for z in roots]
        roots[argmin(gs)]
    end

    fug = _fugacity(c, eta)
    fug === nothing && return _state_failure(n, "Fugacity evaluation failed")
    e = fug.mech
    at = _helm(_prepare(_Jet(T, 1.0, 0.0), xx, model), e.rho_A).d
    Ares = R * T * e.a
    Hres = R * T * (-T * at + e.zres)
    Sres = R * (-T * at - e.a)
    Sres_TP = Sres + R * log1p(e.zres)
    Gres = R * T * fug.g
    all(isfinite, (Ares, Hres, Sres, Sres_TP, Gres)) ||
        return _state_failure(n, "Caloric derivative evaluation failed")
    return (
        rho_mol_m3=e.rho,
        rho_mass_kg_m3=e.rho * sum(xx .* masses) * 1.0e-3,
        Z=e.Z, Ares_J_mol=Ares, Hres_J_mol=Hres,
        Sres_J_mol_K=Sres, Sres_TP_J_mol_K=Sres_TP,
        Gres_J_mol=Gres, lnphi=fug.lnphi, eta=eta,
        pressure_relative_residual=(e.P - P) / P,
        converged=true, message="",
    )
end

function _single_model(model, i)
    return _Model(
        [model.m[i]], [model.sigma[i]], [model.epsilon[i]], zeros(1, 1),
        reshape([model.sigma3[i, i]], 1, 1),
        reshape([model.energy[i, i]], 1, 1),
    )
end

# Pure saturation is calculated from this EOS, never from a correlation or
# component-name lookup. It also supplies binary bubble initial estimates.
function _pure_saturation(T, model)
    c = _prepare(T, [1.0], model)
    _valid_context(c) || return nothing
    bs = _branches(c)
    length(bs) >= 2 || return nothing
    bv, bl = first(bs), last(bs)
    bv.lo == 0.0 || return nothing
    lower = max(0.0, bv.plo, bl.plo)
    upper = min(bv.phi, bl.phi)
    (isfinite(upper) && upper > lower && upper > 0.0) || return nothing
    loghi = log(upper) - 1.0e-8
    loglo = lower > 0.0 ? log(lower) + 1.0e-8 : max(-650.0, loghi - 160.0)
    loglo < loghi || return nothing

    function at(u)
        P = exp(u)
        ev = _branch_root(c, P, bv)
        el = _branch_root(c, P, bl)
        (ev === nothing || el === nothing) && return nothing
        v = _mechanical(c, ev)
        l = _mechanical(c, el)
        (v.ok && l.ok && v.Z > 0.0 && l.Z > 0.0) || return nothing
        residual = (l.a + l.zres - log1p(l.zres)) -
                   (v.a + v.zres - log1p(v.zres))
        isfinite(residual) || return nothing
        return (
            r=residual, P=P, etal=el, etav=ev,
            rhol=l.rho, rhov=v.rho,
        )
    end

    previous = nothing
    previous_u = loghi
    for u in range(loghi, loglo; length=121)
        current = at(u)
        current === nothing && continue
        if abs(current.r) < 1.0e-9 &&
           current.rhol > current.rhov * (1.0 + 1.0e-6)
            return current
        end
        if previous !== nothing && signbit(current.r) != signbit(previous.r)
            f(t) = begin
                state = at(t)
                state === nothing ? NaN : state.r
            end
            root = _bisect(f, Float64(u), previous_u)
            if root !== nothing
                state = at(root)
                if state !== nothing && abs(state.r) < 5.0e-7 &&
                   state.rhol > state.rhov * (1.0 + 1.0e-6)
                    return state
                end
            end
        end
        previous = current
        previous_u = u
    end
    return nothing
end

_logistic(v) = v >= 0.0 ? inv(1.0 + exp(-v)) : exp(v) / (1.0 + exp(v))

function _bubble_newton(evaluate, u, v)
    current = evaluate(u, v)
    current === nothing && return nothing
    for _ in 1:48
        maximum(abs, current.r) < 2.0e-8 && return current
        h = 1.0e-4
        J = zeros(2, 2)
        for j in 1:2
            plus = j == 1 ? evaluate(u + h, v) : evaluate(u, v + h)
            minus = j == 1 ? evaluate(u - h, v) : evaluate(u, v - h)
            if plus !== nothing && minus !== nothing
                J[:, j] .= (plus.r .- minus.r) ./ (2.0 * h)
            elseif plus !== nothing
                J[:, j] .= (plus.r .- current.r) ./ h
            elseif minus !== nothing
                J[:, j] .= (current.r .- minus.r) ./ h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        merit = sum(abs2, current.r)
        accepted = false
        for regularization in (0.0, 1.0e-6, 1.0e-3, 0.1)
            step = try
                if regularization == 0.0
                    -(J \ current.r)
                else
                    -((transpose(J) * J + regularization * I) \
                      (transpose(J) * current.r))
                end
            catch err
                err isa SingularException || rethrow()
                continue
            end
            all(isfinite, step) || continue
            scale = max(1.0, abs(step[1]) / 1.5, abs(step[2]) / 2.5)
            step ./= scale
            for backtrack in 0:12
                alpha = 0.5^backtrack
                unew = u + alpha * step[1]
                vnew = v + alpha * step[2]
                trial = evaluate(unew, vnew)
                trial === nothing && continue
                if sum(abs2, trial.r) < merit * (1.0 - 1.0e-4 * alpha) ||
                   maximum(abs, trial.r) < 2.0e-8
                    u, v = unew, vnew
                    current = trial
                    accepted = true
                    break
                end
            end
            accepted && break
        end
        accepted || return nothing
    end
    return maximum(abs, current.r) < 2.0e-8 ? current : nothing
end

function _bubble_failure(message)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        fugacity_residual=NaN, pressure_relative_residual=NaN,
        converged=false, message=message,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble calculation using equality of component fugacities.
Pure-composition endpoints reduce to the saturation problem of the active
component. Failure to find distinct coexisting phases returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    length(model.m) == 2 ||
        throw(ArgumentError("bubble_point requires a binary parameter set"))
    x = _composition(x_liquid, 2)
    _masses(molar_mass_g_mol, 2)

    if x[1] == 0.0 || x[2] == 0.0
        active = x[1] == 0.0 ? 2 : 1
        sat = _pure_saturation(T, _single_model(model, active))
        sat === nothing &&
            return _bubble_failure("No resolved pure-component saturation state")
        cp = _prepare(T, [1.0], _single_model(model, active))
        el = _mechanical(cp, sat.etal)
        ev = _mechanical(cp, sat.etav)
        return (
            P_Pa=sat.P, y_vapor=copy(x),
            rho_liquid_mol_m3=sat.rhol, rho_vapor_mol_m3=sat.rhov,
            fugacity_residual=abs(sat.r),
            pressure_relative_residual=max(abs(el.P - sat.P), abs(ev.P - sat.P)) / sat.P,
            converged=true, message="",
        )
    end

    liquid = _prepare(T, x, model)
    _valid_context(liquid) ||
        return _bubble_failure("Nonfinite liquid parameters")
    liquid_branches = _branches(liquid)
    isempty(liquid_branches) ||
        nothing
    isempty(liquid_branches) &&
        return _bubble_failure("No mechanically stable liquid branch")
    bl = last(liquid_branches)
    logx = log.(x)

    # This cache is local to one calculation. Changing pressure at fixed vapor
    # composition does not require locating spinodals again.
    cache = Dict{Float64,Any}()
    function vapor_data(y1)
        haskey(cache, y1) && return cache[y1]
        length(cache) > 256 && empty!(cache)
        cv = _prepare(T, [y1, 1.0 - y1], model)
        value = _valid_context(cv) ? (ctx=cv, branches=_branches(cv)) : nothing
        cache[y1] = value
        return value
    end

    function evaluate(u, v)
        (isfinite(u) && isfinite(v) && -650.0 < u < 700.0 && abs(v) <= 36.0) ||
            return nothing
        P = exp(u)
        y1 = _logistic(v)
        0.0 < y1 < 1.0 || return nothing
        data = vapor_data(y1)
        (data !== nothing && !isempty(data.branches)) || return nothing
        bv = first(data.branches)
        # A vapor must lie on the branch connected to zero density.
        bv.lo == 0.0 || return nothing
        el = _branch_root(liquid, P, bl)
        ev = _branch_root(data.ctx, P, bv)
        (el === nothing || ev === nothing) && return nothing
        fl = _fugacity(liquid, el)
        fv = _fugacity(data.ctx, ev)
        (fl === nothing || fv === nothing) && return nothing
        fl.mech.rho > fv.mech.rho * (1.0 + 1.0e-8) || return nothing
        y = [y1, 1.0 - y1]
        residual = logx .+ fl.lnphi .- log.(y) .- fv.lnphi
        all(isfinite, residual) || return nothing
        return (
            r=residual, P=P, y=y, etaL=el, etaV=ev,
            l=fl.mech, v=fv.mech,
        )
    end

    estimates = zeros(2)
    for i in 1:2
        pure_model = _single_model(model, i)
        sat = _pure_saturation(T, pure_model)
        if sat === nothing
            cp = _prepare(T, [1.0], pure_model)
            _valid_context(cp) ||
                return _bubble_failure("Nonfinite pure-component starting estimate")
            # Dimensional pressure scale, used only as an initial guess for
            # components without a resolved pure saturation pressure.
            estimates[i] = 0.05 * R * T / (NUMBER_FACTOR * cp.c3)
        else
            estimates[i] = sat.P
        end
    end
    p0 = sum(x .* estimates)
    (isfinite(p0) && p0 > 0.0) ||
        return _bubble_failure("Could not construct a finite starting pressure")
    y0 = x[1] * estimates[1] / p0
    ys = unique([clamp(y, 1.0e-12, 1.0 - 1.0e-12) for y in
                 (y0, x[1], 0.5, 0.1, 0.9, 0.01, 0.99, 0.001, 0.999)])

    attempts = 0
    for multiplier in (1.0, 0.2, 5.0, 0.03, 20.0)
        for y1 in ys
            data = vapor_data(y1)
            (data !== nothing && !isempty(data.branches)) || continue
            bv = first(data.branches)
            bv.lo == 0.0 || continue
            lower = max(0.0, bl.plo, bv.plo)
            upper = min(bl.phi, bv.phi)
            (isfinite(upper) && upper > lower && upper > 0.0) || continue
            plo = lower > 0.0 ?
                  lower + 1.0e-8 * (upper - lower) :
                  max(nextfloat(0.0), min(1.0e-30, upper * 1.0e-15))
            phi = upper - 1.0e-8 * (upper - lower)
            phi > plo || continue
            pseed = clamp(p0 * multiplier, plo, phi)
            vseed = log(y1) - log1p(-y1)
            candidate = _bubble_newton(evaluate, log(pseed), vseed)
            attempts += 1
            if candidate !== nothing
                l, v, P = candidate.l, candidate.v, candidate.P
                separated = l.rho > v.rho * (1.0 + 1.0e-6)
                closed = abs(l.P - P) <= 4.0 * _ptol(l, P) &&
                         abs(v.P - P) <= 4.0 * _ptol(v, P)
                if separated && closed && maximum(abs, candidate.r) < 5.0e-7
                    return (
                        P_Pa=P, y_vapor=copy(candidate.y),
                        rho_liquid_mol_m3=l.rho, rho_vapor_mol_m3=v.rho,
                        fugacity_residual=maximum(abs, candidate.r),
                        pressure_relative_residual=max(abs(l.P - P), abs(v.P - P)) / P,
                        converged=true, message="",
                    )
                end
            end
            attempts >= 45 &&
                return _bubble_failure("Bubble iteration did not resolve distinct coexisting phases")
        end
    end
    return _bubble_failure("No converged binary vapor-liquid bubble state was found")
end

end