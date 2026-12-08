module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1e-30
const ETA_MAX = 0.999999

# Rows correspond to powers eta^0 through eta^6.
const AC = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368)
)
const BC = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585)
)

# A scalar second-order forward derivative. The third field is the actual
# second derivative, not the quadratic Taylor coefficient.
struct Jet <: Number
    v::Float64
    d::Float64
    dd::Float64
end

Jet(v::Real) = Jet(Float64(v), 0.0, 0.0)
Base.zero(::Jet) = Jet(0.0)
Base.zero(::Type{Jet}) = Jet(0.0)
Base.one(::Jet) = Jet(1.0)
Base.one(::Type{Jet}) = Jet(1.0)
Base.:+(a::Jet, b::Jet) = Jet(a.v+b.v, a.d+b.d, a.dd+b.dd)
Base.:+(a::Jet, b::Real) = Jet(a.v+b, a.d, a.dd)
Base.:+(a::Real, b::Jet) = b+a
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.dd)
Base.:-(a::Jet, b::Jet) = a+(-b)
Base.:-(a::Jet, b::Real) = a+(-b)
Base.:-(a::Real, b::Jet) = a+(-b)
Base.:*(a::Jet, b::Jet) = Jet(
    a.v*b.v,
    a.d*b.v+a.v*b.d,
    a.dd*b.v+2*a.d*b.d+a.v*b.dd
)
Base.:*(a::Jet, b::Real) = Jet(a.v*b, a.d*b, a.dd*b)
Base.:*(a::Real, b::Jet) = b*a
Base.inv(a::Jet) = Jet(
    inv(a.v), -a.d/a.v^2, 2*a.d^2/a.v^3-a.dd/a.v^2
)
Base.:/(a::Jet, b::Jet) = a*inv(b)
Base.:/(a::Jet, b::Real) = Jet(a.v/b, a.d/b, a.dd/b)
Base.:/(a::Real, b::Jet) = a*inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    n == 1 && return a
    n < 0 && return inv(a)^(-n)
    Jet(a.v^n, n*a.v^(n-1)*a.d,
        n*a.v^(n-1)*a.dd+n*(n-1)*a.v^(n-2)*a.d^2)
end

function Base.exp(a::Jet)
    ev = exp(a.v)
    Jet(ev, ev*a.d, ev*(a.dd+a.d^2))
end

Base.log(a::Jet) = Jet(log(a.v), a.d/a.v,
                       a.dd/a.v-(a.d/a.v)^2)
Base.log1p(a::Jet) = Jet(log1p(a.v), a.d/(1+a.v),
                         a.dd/(1+a.v)-(a.d/(1+a.v))^2)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    eij::Matrix{Float64}
    sigma3::Matrix{Float64}
end

function positive(value, name)
    value isa Real || throw(ArgumentError("$name must be a real scalar"))
    v = Float64(value)
    isfinite(v) && v > 0 ||
        throw(ArgumentError("$name must be finite and positive"))
    v
end

function vector_input(v, name)
    v isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    w = Float64.(collect(v))
    all(isfinite, w) ||
        throw(ArgumentError("$name must contain finite numbers"))
    w
end

function prepare(x, m, sigma, epsilon, kij)
    xx = vector_input(x, "x")
    mm = vector_input(m, "m")
    ss = vector_input(sigma, "sigma_A")
    ee = vector_input(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(mm) == length(ss) == length(ee) == n ||
        throw(DimensionMismatch("component vectors must have equal lengths"))
    all(t -> t >= 0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0 && abs(sx-1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(t -> t > 0, mm) && all(t -> t > 0, ss) &&
        all(t -> t > 0, ee) ||
        throw(ArgumentError("m, sigma_A and epsilon_K must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(t -> t isa Real && isfinite(t), kij) ||
        throw(ArgumentError("kij must contain finite real numbers"))
    kk = Matrix{Float64}(kij)
    maximum(abs, kk-transpose(kk)) <= 1e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(kk[i,i]) <= 1e-12, 1:n) ||
        throw(ArgumentError("kij must have a zero diagonal"))
    kk = (kk+transpose(kk))/2
    for i in 1:n
        kk[i,i] = 0.0
    end
    eij = [sqrt(ee[i]*ee[j])*(1-kk[i,j]) for i in 1:n, j in 1:n]
    s3 = [((ss[i]+ss[j])/2)^3 for i in 1:n, j in 1:n]
    xx, Parameters(mm, ss, ee, eij, s3)
end

function check_masses(masses, n)
    mass = vector_input(masses, "molar_mass_g_mol")
    length(mass) == n ||
        throw(DimensionMismatch("molar masses must match the components"))
    all(t -> t > 0, mass) ||
        throw(ArgumentError("molar masses must be positive"))
    mass
end

# Dimensionless residual molar Helmholtz energy a = Ares/(R*T).
# r is mol/m^3. Internal lengths are angstrom and molecular density is A^-3.
# x is intentionally not normalized here: independent composition
# derivatives at fixed total number density are needed for chemical potentials.
function helmholtz(T, r, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i]*(1-0.12*exp(-3*p.epsilon[i]/T)) for i in 1:n]
    s = [sum(x[i]*p.m[i]*d[i]^k for i in 1:n) for k in 0:3]
    mbar = s[1]
    molecular_density = r*NUMBER_DENSITY_FACTOR
    q = (pi/6)*molecular_density
    eta = q*s[4]
    u = 1-eta
    z2 = q*s[3]

    # Algebraically equivalent BMCSL expression, without division by density.
    # It remains regular at zero density.
    ahs = 3*q*s[2]*s[3]/(s[1]*u) +
          q*s[3]^3/(s[1]*s[4]*u^2) +
          (s[3]^3/(s[1]*s[4]^2)-1)*log1p(-eta)

    ahc = mbar*ahs
    for i in 1:n
        gminus1 = eta/u + 1.5*d[i]*z2/u^2 + 0.5*d[i]^2*z2^2/u^3
        ahc -= x[i]*(p.m[i]-1)*log1p(gminus1)
    end

    f1 = (mbar-1)/mbar
    f2 = f1*(mbar-2)/mbar
    i1 = zero(eta+mbar)
    i2 = zero(eta+mbar)
    for k in 7:-1:1
        i1 = i1*eta + AC[k][1] + f1*AC[k][2] + f2*AC[k][3]
        i2 = i2*eta + BC[k][1] + f1*BC[k][2] + f2*BC[k][3]
    end
    c1 = 1/(1 + mbar*(8*eta-2*eta^2)/u^4 +
             (1-mbar)*(20*eta-27*eta^2+12*eta^3-2*eta^4)/
             (u^2*(2-eta)^2))

    w1 = zero(T+x[1])
    w2 = zero(T+x[1])
    for i in 1:n, j in 1:n
        w = x[i]*x[j]*p.m[i]*p.m[j]*p.sigma3[i,j]
        e = p.eij[i,j]/T
        w1 += w*e
        w2 += w*e^2
    end
    adisp = -2*pi*molecular_density*i1*w1 -
             pi*molecular_density*mbar*c1*i2*w2
    ahc+adisp
end

function packing_coefficient(T, x, p)
    (pi/6)*NUMBER_DENSITY_FACTOR *
        sum(x[i]*p.m[i]*
            (p.sigma[i]*(1-0.12*exp(-3*p.epsilon[i]/T)))^3
            for i in eachindex(x))
end

function check_density(T, r, x, p)
    r isa Real || throw(ArgumentError("density must be a real scalar"))
    rr = Float64(r)
    isfinite(rr) && rr >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    eta = rr*packing_coefficient(T, x, p)
    0 <= eta < 1 ||
        throw(DomainError(eta, "packing fraction must be in [0,1)"))
    rr
end

function density_properties(T, r, x, p)
    a = helmholtz(T, Jet(r, 1.0, 0.0), x, p)
    Z = 1+r*a.d
    P = r*R*T*Z
    dpdr = R*T*(1+2*r*a.d+r^2*a.dd)
    (a=a.v, Z=Z, P=P, dpdr=dpdr)
end

function chemical_properties(T, r, x, p)
    b = density_properties(T, r, x, p)
    ax = zeros(length(x))
    for i in eachindex(x)
        xd = [Jet(x[j], i == j ? 1.0 : 0.0, 0.0) for j in eachindex(x)]
        ax[i] = helmholtz(T, r, xd, p).d
    end
    mu = b.a+b.Z-1 .+ ax .- dot(x, ax)
    (a=b.a, Z=b.Z, P=b.P, dpdr=b.dpdr, mu=mu)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at fixed molar density. Zero density gives the
ideal-gas limit. Negative calculated pressures and mechanically unstable
densities are allowed; `converged` means that the EOS evaluation is finite.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive(T_K, "temperature")
    xx, p = prepare(x, m, sigma_A, epsilon_K, kij)
    r = check_density(T, rho_mol_m3, xx, p)
    b = density_properties(T, r, xx, p)
    good = all(isfinite, (b.P, b.Z, b.a, b.dpdr))
    (P_Pa=b.P, Z=b.Z, Ares_J_mol=R*T*b.a,
     converged=good, mechanically_stable=b.dpdr > 0,
     dP_drho_T=b.dpdr)
end

# Pressure and its eta derivative, using exact forward derivatives.
function curve(T, eta, x, p, c)
    a = helmholtz(T, Jet(eta/c, 1/c, 0.0), x, p)
    scale = R*T/c
    pressure = scale*eta*(1+eta*a.d)
    slope = scale*(1+2*eta*a.d+eta^2*a.dd)
    pressure, slope
end

function bisect_scalar(f, lo, hi)
    fl = f(lo)
    fh = f(hi)
    fl == 0 && return lo
    fh == 0 && return hi
    signbit(fl) != signbit(fh) ||
        throw(ArgumentError("root is not bracketed"))
    for iteration in 1:120
        mid = (lo+hi)/2
        fm = f(mid)
        isfinite(fm) || error("nonfinite value in root search")
        if fm == 0 || mid == lo || mid == hi
            return mid
        end
        if signbit(fm) == signbit(fl)
            lo, fl = mid, fm
        else
            hi, fh = mid, fm
        end
        if hi-lo <= 2e-13*max(abs(mid), 1e-15)
            return (lo+hi)/2
        end
    end
    (lo+hi)/2
end

function pressure_root(T, P, x, p, c, lo, hi)
    fl = curve(T, lo, x, p, c)[1]-P
    fh = curve(T, hi, x, p, c)[1]-P
    fl == 0 && return lo
    fh == 0 && return hi
    eta = P*c/(R*T)
    if !(lo < eta < hi)
        eta = (lo+hi)/2
    end
    best = eta
    besterror = Inf
    for iteration in 1:120
        pp, slope = curve(T, eta, x, p, c)
        f = pp-P
        if abs(f) < besterror
            best, besterror = eta, abs(f)
        end
        abs(f) <= 5e-12*max(abs(P), 1e-100) && return eta
        if signbit(f) == signbit(fl)
            lo, fl = eta, f
        else
            hi, fh = eta, f
        end
        hi-lo <= 8*eps(Float64)*max(abs(lo), abs(hi), 1e-300) &&
            return best
        trial = eta-f/slope
        if !isfinite(trial) || !(lo < trial < hi) || trial == eta
            trial = (lo+hi)/2
        end
        eta = trial
    end
    best
end

# Locate spinodals first, then bracket pressure roots on monotone intervals.
# A mixed logarithmic/linear mesh resolves dilute and dense branches.
function density_roots(T, P, x, p)
    c = packing_coefficient(T, x, p)
    grid = vcat(
        [0.0],
        exp.(range(log(1e-12), log(0.02), length=80)),
        collect(range(0.021, 0.75, length=400)),
        collect(range(0.755, 0.98, length=60)),
        [0.99, 0.995, 0.999, 0.9999, 0.99999, ETA_MAX]
    )
    turns = [0.0]
    left = grid[1]
    dl = curve(T, left, x, p, c)[2]
    for right in grid[2:end]
        dr = curve(T, right, x, p, c)[2]
        isfinite(dl) && isfinite(dr) ||
            error("nonfinite pressure derivative during density search")
        if dr == 0
            push!(turns, right)
        elseif dl != 0 && signbit(dl) != signbit(dr)
            e = bisect_scalar(t -> curve(T, t, x, p, c)[2], left, right)
            push!(turns, e)
        end
        left, dl = right, dr
    end
    push!(turns, ETA_MAX)
    sort!(turns)
    roots = Float64[]
    for j in 1:length(turns)-1
        lo, hi = turns[j], turns[j+1]
        fl = curve(T, lo, x, p, c)[1]-P
        fh = curve(T, hi, x, p, c)[1]-P
        if fl == 0 || fh == 0 || signbit(fl) != signbit(fh)
            eta = pressure_root(T, P, x, p, c, lo, hi)
            slope = curve(T, eta, x, p, c)[2]
            if eta > 0 && slope > 0 && isfinite(slope)
                r = eta/c
                if isempty(roots) || abs(r-roots[end]) > 1e-8*max(r, roots[end])
                    push!(roots, r)
                end
            end
        end
    end
    sort!(roots)
end

function state_failure(n, message)
    (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
     Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
     lnphi=fill(NaN, n), converged=false, message=message)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a homogeneous pressure root. `phase` is "vapor", "liquid", or "stable".
The first two choose the lowest/highest mechanically stable density.
"stable" minimizes Gibbs energy among those roots at the supplied composition.
It does not perform a mixture flash.

Ares and Sres use an ideal gas at the same temperature and density.
Hres is the residual molar enthalpy. lnphi uses the same-temperature,
same-pressure ideal-gas fugacity reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = positive(T_K, "temperature")
    P = positive(P_Pa, "pressure")
    xx, p = prepare(x, m, sigma_A, epsilon_K, kij)
    masses = check_masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = density_roots(T, P, xx, p)
    isempty(roots) &&
        return state_failure(length(xx), "no mechanically stable density root found")
    index = 1
    if ph == "liquid"
        index = length(roots)
    elseif ph == "stable"
        g = [begin
            b = density_properties(T, rr, xx, p)
            b.Z > 0 ? b.a+b.Z-1-log(b.Z) : Inf
        end for rr in roots]
        index = argmin(g)
    end
    r = roots[index]
    b = chemical_properties(T, r, xx, p)
    b.Z > 0 ||
        return state_failure(length(xx), "selected root has nonpositive Z")
    at = helmholtz(Jet(T, 1.0, 0.0), r, xx, p)
    A = R*T*b.a
    H = R*T*(-T*at.d+b.Z-1)
    S = -R*(b.a+T*at.d)
    lnphi = b.mu .- log(b.Z)
    good = all(isfinite, (r, b.Z, A, H, S)) && all(isfinite, lnphi) &&
           abs(b.P-P) <= max(1e-7, 2e-8*P)
    (rho_mol_m3=r, rho_mass_kg_m3=r*dot(xx, masses)/1000,
     Z=b.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
     lnphi=lnphi, converged=good, P_Pa=b.P,
     Sres_TP_J_mol_K=S+R*log(b.Z),
     mu_res_RT=b.mu, mechanically_stable=b.dpdr > 0,
     density_roots_mol_m3=roots,
     message=good ? "converged" : "pressure closure or finiteness check failed")
end

logistic(t) = t >= 0 ? 1/(1+exp(-t)) : exp(t)/(1+exp(t))

function bubble_residual(u, T, x, p, active)
    all(isfinite, u) || return nothing
    abs(u[1]) < 690 && abs(u[2]) < 690 || return nothing
    rl, rv = exp(u[1]), exp(u[2])
    rl > rv*1.0001 || return nothing
    if length(active) == 2
        abs(u[3]) < 690 || return nothing
        y1, y2 = logistic(u[3]), logistic(-u[3])
        y = [y1/(y1+y2), y2/(y1+y2)]
    else
        y = copy(x)
    end
    el = rl*packing_coefficient(T, x, p)
    ev = rv*packing_coefficient(T, y, p)
    0 < el < 0.95 && 0 < ev < 0.95 || return nothing
    l = chemical_properties(T, rl, x, p)
    v = chemical_properties(T, rv, y, p)
    f = Float64[(l.P-v.P)/(R*T*sqrt(rl*rv))]
    for i in active
        push!(f, u[1]-u[2]+log(x[i])-log(y[i])+l.mu[i]-v.mu[i])
    end
    all(isfinite, f) || return nothing
    (f=f, rl=rl, rv=rv, y=y, l=l, v=v)
end

function bubble_converged(b)
    b === nothing && return false
    b.l.P > 0 && b.v.P > 0 || return false
    b.l.dpdr > 0 && b.v.dpdr > 0 || return false
    b.rl > 1.001*b.rv || return false
    maximum(abs, b.f[2:end]) < 2e-9 &&
        abs(b.l.P-b.v.P) <= 5e-9*max(b.l.P, b.v.P, 1.0)
end

function solve_bubble_seed(u0, T, x, p, active)
    u = copy(u0)
    n = length(u)
    for iteration in 1:110
        b = bubble_residual(u, T, x, p, active)
        b === nothing && return nothing
        bubble_converged(b) && return b
        J = zeros(n, n)
        h = 2e-5
        for j in 1:n
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            bp = bubble_residual(up, T, x, p, active)
            bm = bubble_residual(um, T, x, p, active)
            if bp !== nothing && bm !== nothing
                J[:,j] = (bp.f-bm.f)/(2*h)
            elseif bp !== nothing
                J[:,j] = (bp.f-b.f)/h
            elseif bm !== nothing
                J[:,j] = (b.f-bm.f)/h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        merit = dot(b.f, b.f)
        accepted = false
        # Newton first; regularized least squares is a fallback for ill
        # conditioned starts. Every accepted step must reduce the residual.
        for damping in (0.0, 1e-8, 1e-5, 1e-2)
            step = try
                if damping == 0
                    -(J\b.f)
                else
                    -((transpose(J)*J+damping*I)\(transpose(J)*b.f))
                end
            catch err
                if err isa SingularException || err isa LAPACKException
                    continue
                end
                rethrow()
            end
            all(isfinite, step) || continue
            cap = max(abs(step[1]), abs(step[2]), 1.0)
            if n == 3
                cap = max(cap, abs(step[3])/3)
            end
            step ./= cap
            alpha = 1.0
            for search in 1:25
                trial = u+alpha*step
                bt = bubble_residual(trial, T, x, p, active)
                if bt !== nothing &&
                   dot(bt.f, bt.f) < merit*(1-1e-4*alpha)
                    u = trial
                    accepted = true
                    break
                end
                alpha /= 2
            end
            accepted && break
        end
        accepted || return nothing
    end
    b = bubble_residual(u, T, x, p, active)
    bubble_converged(b) ? b : nothing
end

function bubble_failure(message)
    (P_Pa=NaN, y_vapor=fill(NaN, 2),
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false, message=message)
end

function canonical_bubble(b, T, x, p)
    bubble_converged(b) || return false
    P = (b.l.P+b.v.P)/2
    rootsl = density_roots(T, P, x, p)
    rootsv = density_roots(T, P, b.y, p)
    isempty(rootsl) && return false
    isempty(rootsv) && return false
    abs(rootsl[end]/b.rl-1) < 2e-5 &&
        abs(rootsv[1]/b.rv-1) < 2e-5
end

function bubble_result(b)
    P = (b.l.P+b.v.P)/2
    (P_Pa=P, y_vapor=b.y,
     rho_liquid_mol_m3=b.rl, rho_vapor_mol_m3=b.rv,
     converged=true, lnphi_liquid=b.l.mu .- log(b.l.Z),
     lnphi_vapor=b.v.mu .- log(b.v.Z),
     pressure_relative_error=abs(b.l.P-b.v.P)/P,
     chemical_potential_error=maximum(abs, b.f[2:end]),
     message="converged")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Binary isothermal bubble point from equal pressure and component fugacities.
Pure endpoints are supported. A bounded multistart solve rejects the trivial
equal-density solution and checks both mechanical stability and density branches.
Returns converged=false if a distinct vapor/liquid solution is not found.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = positive(T_K, "temperature")
    x, p = prepare(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two component parameter entries"))
    check_masses(molar_mass_g_mol, 2)
    active = findall(t -> t > 0, x)
    c = packing_coefficient(T, x, p)
    liquid_seeds = Float64[]
    # The dense zero-pressure root is an effective subcritical initial state.
    zero_roots = density_roots(T, 0.0, x, p)
    if !isempty(zero_roots)
        push!(liquid_seeds, zero_roots[end])
    end
    append!(liquid_seeds, [e/c for e in (0.45, 0.35, 0.25, 0.15, 0.55, 0.08)])
    seeds = Vector{Vector{Float64}}()
    for rl in liquid_seeds
        l = chemical_properties(T, rl, x, p)
        logweights = [log(x[i])+l.mu[i] for i in active]
        all(isfinite, logweights) || continue
        top = maximum(logweights)
        logsum = top+log(sum(exp(w-top) for w in logweights))
        logrvest = clamp(log(rl)+logsum, log(rl)-45, log(rl*0.6))
        logit = length(active) == 2 ?
            clamp(logweights[1]-logweights[2], -650.0, 650.0) : 0.0
        function addseed(logrv, yy)
            if length(active) == 2
                push!(seeds, [log(rl), logrv, yy])
            else
                push!(seeds, [log(rl), logrv])
            end
        end
        addseed(logrvest, logit)
        for ratio in (0.001, 0.01, 0.08, 0.3, 0.65)
            addseed(log(rl*ratio), logit)
        end
        if length(active) == 2
            for yy in (-3.0, 0.0, 3.0)
                addseed(log(rl*0.03), yy)
            end
        end
    end

    for seed in seeds
        b = solve_bubble_seed(seed, T, x, p, active)
        if b !== nothing && canonical_bubble(b, T, x, p)
            return bubble_result(b)
        end
    end
    bubble_failure("no distinct, mechanically stable bubble point found; the state may be supercritical or the nonlinear solve may have failed")
end

end