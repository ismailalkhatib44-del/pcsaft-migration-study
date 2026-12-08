module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, NA

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))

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

struct NumericalFailure <: Exception
    message::String
end
Base.showerror(io::IO, e::NumericalFailure) = print(io, e.message)

# A scalar second-order forward differentiation number.
# d and dd are derivatives, not Taylor coefficients.
struct Jet <: Number
    v::Float64
    d::Float64
    dd::Float64
end

Base.:+(a::Jet, b::Jet) = Jet(a.v+b.v, a.d+b.d, a.dd+b.dd)
Base.:+(a::Jet, b::Real) = Jet(a.v+b, a.d, a.dd)
Base.:+(a::Real, b::Jet) = b+a
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.dd)
Base.:-(a::Jet, b::Jet) = a+(-b)
Base.:-(a::Jet, b::Real) = a+(-b)
Base.:-(a::Real, b::Jet) = a+(-b)
Base.:*(a::Jet, b::Jet) =
    Jet(a.v*b.v, a.d*b.v+a.v*b.d,
        a.dd*b.v+2.0*a.d*b.d+a.v*b.dd)
Base.:*(a::Jet, b::Real) = Jet(a.v*b, a.d*b, a.dd*b)
Base.:*(a::Real, b::Jet) = b*a
Base.inv(a::Jet) =
    Jet(1.0/a.v, -a.d/a.v^2, 2.0*a.d^2/a.v^3-a.dd/a.v^2)
Base.:/(a::Jet, b::Jet) = a*inv(b)
Base.:/(a::Jet, b::Real) = a*(1.0/b)
Base.:/(a::Real, b::Jet) = a*inv(b)

function Base.:^(a::Jet, n::Integer)
    n < 0 && return inv(a)^(-n)
    result = Jet(1.0, 0.0, 0.0)
    factor = a
    power = n
    while power > 0
        if isodd(power)
            result = result*factor
        end
        power = power >> 1
        if power > 0
            factor = factor*factor
        end
    end
    return result
end

function Base.exp(a::Jet)
    e = exp(a.v)
    return Jet(e, e*a.d, e*(a.dd+a.d^2))
end
Base.log(a::Jet) =
    Jet(log(a.v), a.d/a.v, a.dd/a.v-a.d^2/a.v^2)
Base.log1p(a::Jet) =
    Jet(log1p(a.v), a.d/(1.0+a.v),
        a.dd/(1.0+a.v)-a.d^2/(1.0+a.v)^2)

_value(a::Jet) = a.v
_value(a::Real) = Float64(a)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    z = Float64(value)
    isfinite(z) && z > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return z
end

function _vector(value, name)
    value isa AbstractVector || value isa Tuple ||
        throw(ArgumentError("$name must be a vector"))
    result = try
        Float64.(collect(value))
    catch
        throw(ArgumentError("$name must contain real numerical values"))
    end
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite values"))
    return result
end

function _composition(x, n)
    z = _vector(x, "composition")
    length(z) == n || throw(ArgumentError("composition dimension mismatch"))
    all(t -> t >= 0.0, z) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(z)
    total > 0.0 && abs(total-1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return z ./ total
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive(T, "temperature in K")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component parameter dimensions disagree"))
    all(t -> t > 0.0, mm) && all(t -> t > 0.0, ss) &&
        all(t -> t > 0.0, ee) ||
        throw(ArgumentError("m, sigma_A, and epsilon_K must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions n by n"))
    kk = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numerical values"))
    end
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kk[i,i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i,i] = 0.0
        for j in 1:i-1
            abs(kk[i,j]-kk[j,i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i,j]+kk[j,i])/2.0
            kk[i,j] = v
            kk[j,i] = v
        end
    end
    return temperature, _composition(x, n), Parameters(mm, ss, ee, kk)
end

function _masses(mw, n)
    w = _vector(mw, "molar mass")
    length(w) == n ||
        throw(ArgumentError("molar mass dimension mismatch"))
    all(t -> t > 0.0, w) ||
        throw(ArgumentError("molar masses must be positive"))
    return w
end

# Dimensionless residual molar Helmholtz energy, Ares/(R*T).
# Composition is deliberately NOT normalized inside this function:
# independent composition derivatives require its unconstrained extension.
function _ares(T, rho, x, p::Parameters)
    n = length(p.m)
    d = [p.sigma[i]*(1.0-0.12*exp(-3.0*p.epsilon[i]/T)) for i in 1:n]
    M0 = 0.0
    M1 = 0.0
    M2 = 0.0
    M3 = 0.0
    for i in 1:n
        w = x[i]*p.m[i]
        M0 = M0+w
        M1 = M1+w*d[i]
        M2 = M2+w*d[i]^2
        M3 = M3+w*d[i]^3
    end
    number_density = rho*NUMBER_DENSITY_FACTOR
    z2 = (pi/6.0)*number_density*M2
    eta = (pi/6.0)*number_density*M3
    ev = _value(eta)
    isfinite(ev) && 0.0 <= ev < ETA_MAX ||
        throw(DomainError(ev, "packing fraction must lie below closest packing"))
    u = 1.0-eta

    # Algebraic reformulation of A.6 removes all divisions by density.
    # It preserves both the exact zero-density limit and its derivatives.
    q = M2^3/(M0*M3^2)
    r = M1*M2/(M0*M3)
    ahs = 3.0*r*eta/u+q*eta/u^2+(q-1.0)*log1p(-eta)
    ahc = M0*ahs
    for i in 1:n
        gm1 = eta/u+1.5*d[i]*z2/u^2+0.5*d[i]^2*z2^2/u^3
        ahc = ahc-x[i]*(p.m[i]-1.0)*log1p(gm1)
    end

    f1 = (M0-1.0)/M0
    f2 = f1*(M0-2.0)/M0
    I1 = A0[7]+f1*A1[7]+f2*A2[7]
    I2 = B0[7]+f1*B1[7]+f2*B2[7]
    for j in 6:-1:1
        I1 = I1*eta+A0[j]+f1*A1[j]+f2*A2[j]
        I2 = I2*eta+B0[j]+f1*B1[j]+f2*B2[j]
    end
    C1 = 1.0/(1.0+M0*(8.0*eta-2.0*eta^2)/u^4+
        (1.0-M0)*(20.0*eta-27.0*eta^2+12.0*eta^3-2.0*eta^4)/
        (u*(2.0-eta))^2)
    S1 = 0.0
    S2 = 0.0
    for i in 1:n, j in 1:n
        sij = (p.sigma[i]+p.sigma[j])/2.0
        eij = sqrt(p.epsilon[i])*sqrt(p.epsilon[j])*(1.0-p.kij[i,j])/T
        w = x[i]*x[j]*p.m[i]*p.m[j]*sij^3
        S1 = S1+w*eij
        S2 = S2+w*eij^2
    end
    adisp = -2.0*pi*number_density*I1*S1-
        pi*number_density*M0*C1*I2*S2
    return ahc+adisp
end

function _packing_factor(T, x, p)
    s = 0.0
    for i in eachindex(x)
        d = p.sigma[i]*(1.0-0.12*exp(-3.0*p.epsilon[i]/T))
        s += x[i]*p.m[i]*d^3
    end
    factor = (pi/6.0)*NUMBER_DENSITY_FACTOR*s
    isfinite(factor) && factor > 0.0 ||
        throw(DomainError(factor, "invalid molecular volume"))
    return factor
end

function _pinfo(T, rho, x, p)
    # rho(t)=rho*(1+t); hence d=a_rho*rho, dd=a_rhorho*rho^2.
    a = _ares(T, Jet(rho, rho, 0.0), x, p)
    Z = 1.0+a.d
    pressure = rho*R*T*Z
    dp = R*T*(1.0+2.0*a.d+a.dd)
    all(isfinite, (a.v, Z, pressure, dp)) ||
        throw(NumericalFailure("nonfinite equation-of-state evaluation"))
    return (P=pressure, Z=Z, a=a.v, dp=dp)
end

function _raw(T, rho, x, p)
    v = _pinfo(T, rho, x, p)
    n = length(x)
    if n == 1
        mu = [v.a+v.Z-1.0]
    else
        grad = zeros(n)
        for k in 1:n
            xx = [Jet(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
            grad[k] = _ares(T, rho, xx, p).d
        end
        correction = sum(x .* grad)
        mu = [v.a+v.Z-1.0+grad[k]-correction for k in 1:n]
    end
    all(isfinite, mu) ||
        throw(NumericalFailure("nonfinite residual chemical potential"))
    return (P=v.P, Z=v.Z, a=v.a, dp=v.dp, mu=mu)
end

function _bisect_zero(f, a, b)
    fa = f(a)
    fb = f(b)
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) ||
        throw(NumericalFailure("root is not bracketed"))
    for iteration in 1:80
        c = (a+b)/2.0
        fc = f(c)
        if fc == 0.0 || b-a <= 2.0e-14*max(abs(c), 1.0e-4)
            return c
        end
        if signbit(fc) == signbit(fa)
            a = c
            fa = fc
        else
            b = c
        end
    end
    return (a+b)/2.0
end

function _minimum_location(f, a, b)
    golden = (sqrt(5.0)-1.0)/2.0
    c = b-golden*(b-a)
    d = a+golden*(b-a)
    fc, fd = f(c), f(d)
    for iteration in 1:42
        if fc < fd
            b, d, fd = d, c, fc
            c = b-golden*(b-a)
            fc = f(c)
        else
            a, c, fc = c, d, fd
            d = a+golden*(b-a)
            fd = f(d)
        end
    end
    return fc < fd ? c : d
end

struct Isotherm
    factor::Float64
    bounds::Vector{Float64}
    pressures::Vector{Float64}
    stable::Vector{Bool}
end

# Resolve monotonic pressure intervals before inverting pressure.
# A local-minimum refinement also detects narrow near-critical loops that
# can fall between adjacent grid points.
function _isotherm(T, x, p)
    factor = _packing_factor(T, x, p)
    upper = ETA_MAX*(1.0-1.0e-8)
    grid = [0.0; exp.(range(log(1.0e-12), log(0.04), length=96));
            collect(range(0.04, upper, length=769))[2:end]]
    slope(e) = _pinfo(T, e/factor, x, p).dp/(R*T)
    slopes = [slope(e) for e in grid]
    extrema = Float64[]
    for i in 1:length(grid)-1
        if slopes[i] == 0.0
            push!(extrema, grid[i])
        elseif signbit(slopes[i]) != signbit(slopes[i+1])
            push!(extrema, _bisect_zero(slope, grid[i], grid[i+1]))
        end
    end
    for i in 2:length(grid)-1
        if slopes[i] >= 0.0 && slopes[i] < slopes[i-1] &&
                slopes[i] < slopes[i+1]
            e = _minimum_location(slope, grid[i-1], grid[i+1])
            if slope(e) < 0.0
                push!(extrema, _bisect_zero(slope, grid[i-1], e))
                push!(extrema, _bisect_zero(slope, e, grid[i+1]))
            end
        end
    end
    sort!(extrema)
    bounds = [0.0]
    for e in extrema
        if e > bounds[end]+1.0e-12 && e < upper-1.0e-12
            push!(bounds, e)
        end
    end
    push!(bounds, upper)
    pressures = [_pinfo(T, e/factor, x, p).P for e in bounds]
    stable = [slope((bounds[i]+bounds[i+1])/2.0) > 0.0
              for i in 1:length(bounds)-1]
    return Isotherm(factor, bounds, pressures, stable)
end

function _pressure_root(T, P, x, p, iso, a, b)
    fa = _pinfo(T, a/iso.factor, x, p).P-P
    fb = _pinfo(T, b/iso.factor, x, p).P-P
    fa == 0.0 && return a/iso.factor
    fb == 0.0 && return b/iso.factor
    signbit(fa) != signbit(fb) ||
        throw(NumericalFailure("pressure root is not bracketed"))
    ideal = P/(R*T)*iso.factor
    e = a < ideal < b ? ideal : (a+b)/2.0
    tolerance = 1.0e-10*max(P, 1.0)
    for iteration in 1:120
        v = _pinfo(T, e/iso.factor, x, p)
        f = v.P-P
        abs(f) <= tolerance && return e/iso.factor
        if signbit(f) == signbit(fa)
            a = e
            fa = f
        else
            b = e
        end
        if b-a <= 3.0e-14*max(abs(e), 1.0e-10)
            return ((a+b)/2.0)/iso.factor
        end
        next = e-f*iso.factor/v.dp
        e = isfinite(next) && a < next < b ? next : (a+b)/2.0
    end
    throw(NumericalFailure("pressure inversion did not converge"))
end

function _density_roots(T, P, x, p, iso)
    roots = Float64[]
    for i in eachindex(iso.stable)
        iso.stable[i] || continue
        pa, pb = iso.pressures[i], iso.pressures[i+1]
        if min(pa,pb) <= P <= max(pa,pb)
            rho = _pressure_root(T, P, x, p, iso,
                                 iso.bounds[i], iso.bounds[i+1])
            if rho > 0.0
                v = _pinfo(T, rho, x, p)
                if v.dp > 0.0 &&
                        abs(v.P-P) <= max(2.0e-7, 2.0e-8*P)
                    push!(roots, rho)
                end
            end
        end
    end
    sort!(roots)
    unique_roots = Float64[]
    for rho in roots
        if isempty(unique_roots) ||
                abs(rho-unique_roots[end]) > 1.0e-9*max(rho, 1.0)
            push!(unique_roots, rho)
        end
    end
    return unique_roots
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density.
Zero density is allowed and has Z=1 and Ares=0. A prescribed density may
be mechanically unstable; its pressure is still an equation-of-state value.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("molar density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    v = _pinfo(T, rho, xx, p)
    return (P_Pa=v.P, Z=v.Z, Ares_J_mol=R*T*v.a, converged=true,
            dP_drho=v.dp, mechanically_stable=v.dp > 0.0)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density stable root for "vapor", the highest-density
stable root for "liquid", or the lowest homogeneous Gibbs energy for "stable".

Sres_J_mol_K uses the same-temperature, same-density ideal-gas reference,
matching the supplied public table. Sres_TP_J_mol_K is also returned.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure in Pa")
    mw = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    choice = lowercase(String(phase))
    choice in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    iso = _isotherm(T, xx, p)
    roots = _density_roots(T, P, xx, p, iso)
    isempty(roots) &&
        throw(NumericalFailure("no mechanically stable density root found"))
    if choice == "vapor"
        rho = first(roots)
    elseif choice == "liquid"
        rho = last(roots)
    else
        gibbs = Float64[]
        for candidate in roots
            v = _pinfo(T, candidate, xx, p)
            push!(gibbs, v.a+v.Z-1.0-log(v.Z))
        end
        rho = roots[argmin(gibbs)]
    end
    v = _raw(T, rho, xx, p)
    v.Z > 0.0 ||
        throw(NumericalFailure("selected density has nonpositive Z"))
    aT = _ares(Jet(T, 1.0, 0.0), rho, xx, p).d
    A = R*T*v.a
    U = -R*T^2*aT
    H = U+R*T*(v.Z-1.0)
    Srho = -R*(v.a+T*aT)
    STP = Srho+R*log(v.Z)
    lnphi = v.mu .- log(v.Z)
    return (rho_mol_m3=rho, rho_mass_kg_m3=rho*sum(xx .* mw)/1000.0,
            Z=v.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=Srho,
            Ures_J_mol=U, Sres_TP_J_mol_K=STP,
            Gres_J_mol=R*T*(v.a+v.Z-1.0-log(v.Z)),
            lnphi=lnphi, phi=exp.(lnphi), converged=true,
            P_calculated_Pa=v.P, pressure_residual=(v.P-P)/P,
            dP_drho=v.dp, density_roots_mol_m3=roots, phase=choice)
end

_single(p, i) = Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1,1))

function _saturation_value(logP, T, p, iso)
    P = exp(logP)
    roots = _density_roots(T, P, [1.0], p, iso)
    length(roots) >= 2 || return nothing
    rv, rl = first(roots), last(roots)
    rl > rv*(1.0+1.0e-5) || return nothing
    av = _ares(T, rv, [1.0], p)
    al = _ares(T, rl, [1.0], p)
    # Difference of residual Gibbs energies at the common pressure.
    # This form avoids log(Z) at very small liquid Z.
    difference = al-av+P/(R*T)*(1.0/rl-1.0/rv)+log(rl/rv)
    return (f=difference, P=P, rl=rl, rv=rv)
end

function _pure_saturation(T, p)
    iso = _isotherm(T, [1.0], p)
    intervals = findall(identity, iso.stable)
    length(intervals) >= 2 || return nothing
    iv, il = first(intervals), last(intervals)
    low = max(0.0, iso.pressures[iv], iso.pressures[il])
    high = min(iso.pressures[iv+1], iso.pressures[il+1])
    high > low && high > 0.0 || return nothing
    span = high-low
    upper = high-1.0e-9*span
    lower = low > 0.0 ? low+1.0e-9*span : max(high*1.0e-20, 1.0e-16)
    upper > lower || return nothing
    a, b = log(lower), log(upper)
    va = _saturation_value(a, T, p, iso)
    vb = _saturation_value(b, T, p, iso)
    if va === nothing || vb === nothing || signbit(va.f) == signbit(vb.f)
        previous = nothing
        previous_log = a
        found = false
        for lp in range(a, b, length=100)
            value = _saturation_value(lp, T, p, iso)
            value === nothing && continue
            if previous !== nothing && signbit(previous.f) != signbit(value.f)
                a, b = previous_log, lp
                va, vb = previous, value
                found = true
                break
            end
            previous, previous_log = value, lp
        end
        found || return nothing
    end
    for iteration in 1:90
        c = (a+b)/2.0
        vc = _saturation_value(c, T, p, iso)
        vc === nothing && return nothing
        if abs(vc.f) < 2.0e-10 || b-a < 2.0e-11
            return vc
        end
        if signbit(vc.f) == signbit(va.f)
            a, va = c, vc
        else
            b, vb = c, vc
        end
    end
    return nothing
end

function _try_saturation(T, p)
    try
        return _pure_saturation(T, p)
    catch e
        if e isa NumericalFailure || e isa DomainError || e isa OverflowError
            return nothing
        end
        rethrow()
    end
end

function _logistic(t)
    if t >= 0.0
        return 1.0/(1.0+exp(-t))
    end
    e = exp(t)
    return e/(1.0+e)
end

_vapor_composition(t) = [_logistic(t), _logistic(-t)]

function _bubble_eval(T, x, p, u, scale)
    all(isfinite, u) || return nothing
    abs(u[1]) < 650.0 && abs(u[2]) < 650.0 && abs(u[3]) < 650.0 ||
        return nothing
    rl, rv = exp(u[1]), exp(u[2])
    y = _vapor_composition(u[3])
    if _packing_factor(T, x, p)*rl >= ETA_MAX*(1.0-1.0e-9) ||
            _packing_factor(T, y, p)*rv >= ETA_MAX*(1.0-1.0e-9)
        return nothing
    end
    try
        l = _raw(T, rl, x, p)
        v = _raw(T, rv, y, p)
        f = [(l.P-v.P)/scale,
             log(x[1])-log(y[1])+u[1]-u[2]+l.mu[1]-v.mu[1],
             log(x[2])-log(y[2])+u[1]-u[2]+l.mu[2]-v.mu[2]]
        all(isfinite, f) || return nothing
        return (f=f, rl=rl, rv=rv, y=y, l=l, v=v)
    catch e
        if e isa DomainError || e isa NumericalFailure || e isa OverflowError
            return nothing
        end
        rethrow()
    end
end

function _bubble_newton(T, x, p, initial)
    u = copy(initial)
    initial_data = _bubble_eval(T, x, p, u, 1.0)
    initial_data === nothing && return nothing
    scale = max(abs(initial_data.v.P), 1000.0)
    for iteration in 1:75
        data = _bubble_eval(T, x, p, u, scale)
        data === nothing && return nothing
        merit = norm(data.f, Inf)
        if merit < 3.0e-9
            positive = data.l.P > 0.0 && data.v.P > 0.0
            separated = data.rl > data.rv*(1.0+1.0e-4)
            stable = data.l.dp > 0.0 && data.v.dp > 0.0
            pres = abs(data.l.P-data.v.P)/max(abs(data.l.P), abs(data.v.P), 1.0)
            if positive && separated && stable && pres < 1.0e-8
                return data
            end
            return nothing
        end
        jac = zeros(3,3)
        step = 1.0e-5
        for j in 1:3
            up, um = copy(u), copy(u)
            up[j] += step
            um[j] -= step
            plus = _bubble_eval(T, x, p, up, scale)
            minus = _bubble_eval(T, x, p, um, scale)
            if plus !== nothing && minus !== nothing
                jac[:,j] = (plus.f-minus.f)/(2.0*step)
            elseif plus !== nothing
                jac[:,j] = (plus.f-data.f)/step
            elseif minus !== nothing
                jac[:,j] = (data.f-minus.f)/step
            else
                return nothing
            end
        end
        delta = try
            -(jac \ data.f)
        catch e
            if e isa SingularException || e isa LAPACKException
                return nothing
            end
            rethrow()
        end
        all(isfinite, delta) || return nothing
        damping = min(1.0, 1.0/max(abs(delta[1]), abs(delta[2]), 1.0e-30),
                      3.0/max(abs(delta[3]), 1.0e-30))
        accepted = false
        for line_iteration in 1:24
            candidate = u+damping*delta
            if candidate[1]-candidate[2] > log1p(1.0e-4)
                trial = _bubble_eval(T, x, p, candidate, scale)
                if trial !== nothing &&
                        norm(trial.f, Inf) < merit*(1.0-1.0e-4*damping)
                    u = candidate
                    accepted = true
                    break
                end
            end
            damping *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_result(data)
    P = (data.l.P+data.v.P)/2.0
    y = data.y ./ sum(data.y)
    return (P_Pa=P, y_vapor=y, rho_liquid_mol_m3=data.rl,
            rho_vapor_mol_m3=data.rv, converged=true,
            pressure_residual_liquid=(data.l.P-P)/P,
            pressure_residual_vapor=(data.v.P-P)/P,
            log_fugacity_residual=data.f[2:3])
end

function _continuation(T, target, p, base_index, sat)
    base = zeros(2)
    base[base_index] = 1.0
    oldx, oldy = copy(base), copy(base)
    rl, rv = sat.rl, sat.rv
    progress = 0.0
    distance = maximum(abs.(target-base))
    increment = min(0.1, 0.015/max(distance, 1.0e-12))
    largest_increment = min(0.2, 0.05/max(distance, 1.0e-12))
    final_data = nothing
    attempts = 0
    while progress < 1.0 && attempts < 500
        attempts += 1
        next_progress = min(1.0, progress+increment)
        newx = next_progress == 1.0 ? copy(target) :
            (1.0-next_progress).*base+next_progress.*target
        l = _raw(T, rl, oldx, p)
        v = _raw(T, rv, oldy, p)
        logratio = log(newx[1])-log(newx[2])+
            l.mu[1]-v.mu[1]-l.mu[2]+v.mu[2]
        newrl = rl*_packing_factor(T, oldx, p)/_packing_factor(T, newx, p)
        initial = [log(newrl), log(rv), clamp(logratio, -600.0, 600.0)]
        result = _bubble_newton(T, newx, p, initial)
        if result === nothing
            increment *= 0.5
            increment < 1.0e-6 && return nothing
        else
            progress = next_progress
            oldx, oldy = newx, result.y
            rl, rv = result.rl, result.rv
            final_data = result
            increment = min(largest_increment, increment*1.4)
        end
    end
    return progress == 1.0 ? final_data : nothing
end

# Used when a pure-component continuation seed is unavailable or its path
# terminates. These are generic packing-fraction starts, not fitted data.
function _direct_bubble(T, x, p)
    fac = _packing_factor(T, x, p)
    for eta in (0.40, 0.50, 0.30, 0.58, 0.22)
        rl = eta/fac
        liquid = _raw(T, rl, x, p)
        logw1 = log(x[1])+liquid.mu[1]
        logw2 = log(x[2])+liquid.mu[2]
        top = max(logw1, logw2)
        logrv = log(rl)+top+log(exp(logw1-top)+exp(logw2-top))
        ratio = clamp(logw1-logw2, -40.0, 40.0)
        for shift in (0.0, 2.0, -2.0)
            t = ratio+shift
            y = _vapor_composition(t)
            cap = min(0.6*rl, 0.18/_packing_factor(T, y, p))
            rv0 = exp(clamp(logrv, log(1.0e-12), log(cap)))
            for multiplier in (1.0, 0.2, 3.0)
                rv = min(multiplier*rv0, cap)
                result = _bubble_newton(T, x, p, [log(rl), log(rv), t])
                result !== nothing && return result
            end
        end
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Binary isothermal vapor-liquid bubble calculation. It solves equal pressure
and both component chemical potentials, with separate positive phase
densities. Pure endpoints are supported. Failure returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    if x[1] == 0.0 || x[2] == 0.0
        i = x[1] == 0.0 ? 2 : 1
        sat = _try_saturation(T, _single(p, i))
        if sat !== nothing
            return (P_Pa=sat.P, y_vapor=copy(x),
                    rho_liquid_mol_m3=sat.rl, rho_vapor_mol_m3=sat.rv,
                    converged=true, log_fugacity_residual=[sat.f])
        end
    else
        seeds = Tuple{Int,Float64,Any}[]
        for i in 1:2
            sat = _try_saturation(T, _single(p, i))
            if sat !== nothing
                push!(seeds, (i, sat.P, sat))
            end
        end
        sort!(seeds, by=s -> s[2])
        for (i, pressure, sat) in seeds
            result = _continuation(T, x, p, i, sat)
            result !== nothing && return _bubble_result(result)
        end
        result = _direct_bubble(T, x, p)
        result !== nothing && return _bubble_result(result)
    end
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN, converged=false,
            message="No distinct mechanically stable vapor-liquid bubble solution converged at this temperature and composition.")
end

end