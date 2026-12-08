module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, CalculationError, R

"""
Molar gas constant, J/(mol K), as specified by the submission contract.
"""
const R = 8.31446261815324
const NA = 6.02214076e23
const NA_A3 = NA * 1.0e-30
const COMPLEX_STEP = 1.0e-20
const ETA_MAX = 1.0 - 1.0e-8

"""
An equation-of-state calculation could not be completed or certified.
Invalid user inputs instead raise ArgumentError.
"""
struct CalculationError <: Exception
    message::String
end
Base.showerror(io::IO, e::CalculationError) = print(io, e.message)

# Gross and Sadowski (2001), Table 1. Indices here run from 1 to 7
# and represent polynomial powers 0 through 6.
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

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    epsilonij::Matrix{Float64}
    sigmaij3::Matrix{Float64}
end

# All temperature- and composition-dependent quantities are local to a call.
# Complex contexts are also used to differentiate the same Helmholtz function.
struct Context{S}
    T::S
    x::Vector{S}
    m::Vector{Float64}
    d::Vector{S}
    mbar::S
    moment12::S
    moment222::S
    zeta2_over_eta::S
    etafactor::S
    dispersion1::S
    dispersion2::S
    ac::Vector{S}
    bc::Vector{S}
end

function _vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    all(t -> t isa Real && isfinite(t), v) ||
        throw(ArgumentError("$label must contain finite real numbers"))
    out = Float64.(collect(v))
    all(isfinite, out) ||
        throw(ArgumentError("$label is outside the Float64 range"))
    return out
end

function _positive(v, label)
    (v isa Real && isfinite(v) && v > 0) ||
        throw(ArgumentError("$label must be finite and strictly positive"))
    q = Float64(v)
    (isfinite(q) && q > 0) ||
        throw(ArgumentError("$label is outside the positive Float64 range"))
    return q
end

function _nonnegative(v, label)
    (v isa Real && isfinite(v) && v >= 0) ||
        throw(ArgumentError("$label must be finite and nonnegative"))
    q = Float64(v)
    isfinite(q) || throw(ArgumentError("$label is outside the Float64 range"))
    return q
end

function _composition(x, n)
    q = _vector(x, "x")
    length(q) == n || throw(ArgumentError("x and parameter dimensions differ"))
    all(t -> t >= 0, q) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(q)
    (total > 0 && abs(total - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one (tolerance 1e-8)"))
    return q ./ total
end

function _masses(mass, n)
    q = _vector(mass, "molar_mass_g_mol")
    length(q) == n ||
        throw(ArgumentError("molar masses and parameter dimensions differ"))
    all(t -> t > 0, q) ||
        throw(ArgumentError("molar masses must be strictly positive"))
    return q
end

function _model(m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    1 <= n <= 2 ||
        throw(ArgumentError("this implementation accepts one or two components"))
    (length(ss) == n && length(ee) == n) ||
        throw(ArgumentError("component parameter dimensions differ"))
    all(t -> t > 0, mm) || throw(ArgumentError("m must be positive"))
    all(t -> t > 0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(t -> t > 0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    (kij isa AbstractMatrix && size(kij) == (n, n)) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    all(t -> t isa Real && isfinite(t), kij) ||
        throw(ArgumentError("kij must contain finite real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij is outside the Float64 range"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            average = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = average
            kk[j, i] = average
        end
    end
    eij = [sqrt(ee[i]) * sqrt(ee[j]) * (1 - kk[i, j])
           for i in 1:n, j in 1:n]
    sij3 = [((ss[i] + ss[j]) / 2)^3 for i in 1:n, j in 1:n]
    (all(isfinite, eij) && all(isfinite, sij3)) ||
        throw(ArgumentError("mixed parameters exceed the Float64 range"))
    return Model(mm, ss, ee, kk, eij, sij3)
end

function _context(model::Model, T, x)
    S = promote_type(Float64, typeof(T), eltype(x))
    tt = S(T)
    xx = S.(x)
    n = length(xx)
    d = [model.sigma[i] * (1 - 0.12 * exp(-3 * model.epsilon[i] / tt))
         for i in 1:n]
    moments = [sum(xx[i] * model.m[i] * d[i]^k for i in 1:n)
               for k in 0:3]
    mbar = moments[1]
    ratio1 = (mbar - 1) / mbar
    ratio2 = ratio1 * (mbar - 2) / mbar
    ac = [A0[j] + ratio1 * A1[j] + ratio2 * A2[j] for j in 1:7]
    bc = [B0[j] + ratio1 * B1[j] + ratio2 * B2[j] for j in 1:7]
    s1 = zero(tt)
    s2 = zero(tt)
    for i in 1:n, j in 1:n
        weight = xx[i] * xx[j] * model.m[i] * model.m[j] * model.sigmaij3[i, j]
        reduced_energy = model.epsilonij[i, j] / tt
        s1 += weight * reduced_energy
        s2 += weight * reduced_energy^2
    end
    moment12 = moments[2] * moments[3] / (moments[1] * moments[4])
    moment222 = moments[3]^3 / (moments[1] * moments[4]^2)
    etafactor = (pi / 6) * NA_A3 * moments[4]
    return Context(tt, xx, model.m, d, mbar, moment12, moment222,
                   moments[3] / moments[4], etafactor, s1, s2, ac, bc)
end

# Dimensionless residual molar Helmholtz energy a = Ares/(R*T)
# and total compressibility factor Z.
#
# The moment-ratio form removes all divisions by density and gives the exact
# zero-density limit. The contact logarithms use log1p for dilute states.
function _az(c::Context, eta)
    u = 1 - eta
    z2 = eta * c.zeta2_over_eta
    ahs = 3 * c.moment12 * eta / u +
          c.moment222 * eta / u^2 +
          (c.moment222 - 1) * log1p(-eta)
    zhs = eta / u +
          3 * c.moment12 * eta / u^2 +
          c.moment222 * eta^2 * (3 - eta) / u^3

    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.x)
        halfd = c.d[i] / 2
        gm1 = eta / u + 3 * halfd * z2 / u^2 +
              2 * halfd^2 * z2^2 / u^3
        rho_dg = eta / u^2 +
                 halfd * (3 * z2 / u^2 + 6 * z2 * eta / u^3) +
                 halfd^2 * (4 * z2^2 / u^3 + 6 * z2^2 * eta / u^4)
        weight = c.x[i] * (c.m[i] - 1)
        ahc -= weight * log1p(gm1)
        zhc -= weight * rho_dg / (1 + gm1)
    end

    # Horner evaluation of I1, I2, and their eta derivatives.
    i1 = c.ac[7]
    i2 = c.bc[7]
    di1 = zero(i1)
    di2 = zero(i2)
    for j in 6:-1:1
        di1 = di1 * eta + i1
        di2 = di2 * eta + i2
        i1 = i1 * eta + c.ac[j]
        i2 = i2 * eta + c.bc[j]
    end

    c1 = inv(1 +
             c.mbar * (8 * eta - 2 * eta^2) / u^4 +
             (1 - c.mbar) *
             (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
             (u^2 * (2 - eta)^2))
    c2 = -c1^2 *
         (c.mbar * (-4 * eta^2 + 20 * eta + 8) / u^5 +
          (1 - c.mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
          (u^3 * (2 - eta)^3))

    number_density_A3 = (eta / c.etafactor) * NA_A3
    adisp = -2 * pi * number_density_A3 * i1 * c.dispersion1 -
            pi * number_density_A3 * c.mbar * c1 * i2 * c.dispersion2
    zdisp = -2 * pi * number_density_A3 *
            (i1 + eta * di1) * c.dispersion1 -
            pi * number_density_A3 * c.mbar *
            (c1 * (i2 + eta * di2) + c2 * eta * i2) * c.dispersion2
    return ahc + adisp, 1 + zhc + zdisp
end

_pressure_eta(c::Context, eta) = R * c.T * (eta / c.etafactor) * _az(c, eta)[2]
_reduced_pressure(c::Context, eta) = eta * _az(c, eta)[2]

# Derivative of eta*Z. Its sign is the mechanical stability criterion.
function _slope(c::Context{Float64}, eta::Float64)
    return imag(_reduced_pressure(c, complex(eta, COMPLEX_STEP))) / COMPLEX_STEP
end

function _check_context(c::Context{Float64})
    (isfinite(c.etafactor) && c.etafactor > 0 &&
     isfinite(c.mbar) && c.mbar > 0 &&
     isfinite(c.dispersion1) && isfinite(c.dispersion2) &&
     all(isfinite, c.ac) && all(isfinite, c.bc)) ||
        throw(CalculationError("nonfinite equation-of-state coefficients"))
    return c
end

# Bisection terminates at representable endpoints, without an absolute
# tolerance that would discard dilute roots.
function _bisect(f, lower::Float64, upper::Float64)
    a, b = lower, upper
    fa, fb = f(a), f(b)
    (isfinite(fa) && isfinite(fb)) ||
        throw(CalculationError("nonfinite root bracket"))
    fa == 0 && return a
    fb == 0 && return b
    signbit(fa) != signbit(fb) ||
        throw(CalculationError("root is not bracketed"))
    for unused in 1:160
        mid = a + (b - a) / 2
        (mid == a || mid == b) && return abs(fa) < abs(fb) ? a : b
        fm = f(mid)
        isfinite(fm) || throw(CalculationError("nonfinite root residual"))
        fm == 0 && return mid
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
    end
    return abs(fa) < abs(fb) ? a : b
end

function _golden_minimum(f, a::Float64, b::Float64)
    ratio = (sqrt(5.0) - 1) / 2
    left = b - ratio * (b - a)
    right = a + ratio * (b - a)
    fl, fr = f(left), f(right)
    for unused in 1:75
        if fl < fr
            b, right, fr = right, left, fl
            left = b - ratio * (b - a)
            fl = f(left)
        else
            a, left, fl = left, right, fr
            right = a + ratio * (b - a)
            fr = f(right)
        end
    end
    return fl < fr ? (left, fl) : (right, fr)
end

struct DensityBranches
    context::Context{Float64}
    edges::Vector{Float64}
    intervals::Vector{Tuple{Float64,Float64}}
end

# Locate spinodals first, so even pressure roots very close to an extremum
# can be bracketed. Local minimization of sampled slopes additionally detects
# narrow negative-slope pockets near the critical region.
function _branches(c::Context{Float64})
    _check_context(c)
    grid = vcat([0.0],
                exp.(collect(range(log(1.0e-12), log(0.01), length=90))),
                collect(range(0.01, 0.98, length=401)),
                [0.99, 0.999, 0.9999, 0.99999, 0.999999, ETA_MAX])
    sort!(grid)
    unique!(grid)
    slopes = [_slope(c, e) for e in grid]
    all(isfinite, slopes) ||
        throw(CalculationError("nonfinite pressure derivative during density search"))
    roots = Float64[]
    derivative = e -> _slope(c, e)
    for j in 1:(length(grid) - 1)
        if slopes[j] == 0
            push!(roots, grid[j])
        elseif signbit(slopes[j]) != signbit(slopes[j + 1])
            push!(roots, _bisect(derivative, grid[j], grid[j + 1]))
        end
    end
    for j in 2:(length(grid) - 1)
        slopes[j] == 0 && continue
        sense = slopes[j] > 0 ? 1.0 : -1.0
        if sense * slopes[j] < sense * slopes[j - 1] &&
           sense * slopes[j] < sense * slopes[j + 1]
            signed_derivative = e -> sense * _slope(c, e)
            location, value = _golden_minimum(signed_derivative, grid[j - 1], grid[j + 1])
            if value < 0 &&
               sense * slopes[j - 1] > 0 &&
               sense * slopes[j + 1] > 0
                push!(roots, _bisect(derivative, grid[j - 1], location))
                push!(roots, _bisect(derivative, location, grid[j + 1]))
            end
        end
    end
    sort!(roots)
    edges = [0.0]
    for e in roots
        if e > 0 && e < ETA_MAX && e - edges[end] > 2.0e-13
            push!(edges, e)
        end
    end
    push!(edges, ETA_MAX)
    intervals = Tuple{Float64,Float64}[]
    for j in 1:(length(edges) - 1)
        a, b = edges[j], edges[j + 1]
        if _slope(c, a + (b - a) / 2) > 0
            push!(intervals, (a, b))
        end
    end
    isempty(intervals) &&
        throw(CalculationError("no mechanically stable density interval found"))
    return DensityBranches(c, edges, intervals)
end

function _density_roots(branches::DensityBranches, P::Float64)
    c = branches.context
    roots = Float64[]
    pressure_scale = R * c.T / c.etafactor
    residual = eta -> _pressure_eta(c, eta) - P
    for interval in branches.intervals
        lo, hi = interval
        flo, fhi = residual(lo), residual(hi)
        if isfinite(flo) && isfinite(fhi) && flo <= 0 && fhi >= 0
            # Tighten the dilute bracket using the ideal-gas estimate.
            if lo == 0
                estimate = 2 * (P / pressure_scale)
                if isfinite(estimate) && 0 < estimate < hi &&
                   residual(estimate) >= 0
                    hi = estimate
                end
            end
            eta = _bisect(residual, lo, hi)
            if eta > 0 && _slope(c, eta) > 0
                err = abs(residual(eta))
                tolerance = 1.0e-8 * max(P, 1.0) + 1.0e-11 * pressure_scale
                if err <= tolerance
                    if isempty(roots) || abs(eta - roots[end]) > 2.0e-13 * max(eta, 1.0e-8)
                        push!(roots, eta)
                    end
                end
            end
        end
    end
    isempty(roots) &&
        throw(CalculationError("no positive mechanically stable density root at the requested pressure"))
    return roots
end

# Residual chemical potentials relative to an ideal gas at identical T,
# total molar density and composition. Composition derivatives are taken
# without renormalizing the individual perturbation, at FIXED molar density.
function _chemical(model::Model, T::Float64, x::Vector{Float64},
                   c::Context{Float64}, eta::Float64)
    a, Z = _az(c, eta)
    rho = eta / c.etafactor
    n = length(x)
    gradient = zeros(n)
    if n > 1
        for i in 1:n
            xc = complex.(x)
            xc[i] += complex(0.0, COMPLEX_STEP)
            cc = _context(model, T, xc)
            gradient[i] = imag(_az(cc, rho * cc.etafactor)[1]) / COMPLEX_STEP
        end
    end
    weighted_gradient = sum(x .* gradient)
    mu = [a + Z - 1 + gradient[i] - weighted_gradient for i in 1:n]
    (isfinite(a) && isfinite(Z) && all(isfinite, mu)) ||
        throw(CalculationError("nonfinite residual chemical potential"))
    return a, Z, mu
end

# Equilibrium calculations reference the requested common pressure. This form
# avoids taking log of a cancellation-dominated liquid Z at very low pressure.
function _lnphi_at_pressure(model::Model, T::Float64, x::Vector{Float64},
                            c::Context{Float64}, eta::Float64, P::Float64)
    a, Z, mu = _chemical(model, T, x, c, eta)
    rho = eta / c.etafactor
    logZ = log(P) - log(rho) - log(R * T)
    return mu .- logZ
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. The density may be
zero, in which case the ideal dilute limit is returned. Positive-density
states must have packing fraction below one. Negative computed pressures
and mechanically unstable densities are allowed in this direct interface.

Returns P_Pa, Z, Ares_J_mol, eta, and converged.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _nonnegative(rho_mol_m3, "rho_mol_m3")
    model = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(model.m))
    c = _check_context(_context(model, T, xx))
    eta = rho * c.etafactor
    (isfinite(eta) && 0 <= eta < 1) ||
        throw(ArgumentError("density gives a packing fraction outside [0,1)"))
    a, Z = _az(c, eta)
    P = rho * R * T * Z
    A = R * T * a
    all(isfinite, (P, Z, A)) ||
        throw(CalculationError("nonfinite fixed-density result"))
    return (P_Pa=P, Z=Z, Ares_J_mol=A, eta=eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

`phase` is "vapor", "liquid", or "stable". Vapor and liquid select the lowest
and highest mechanically stable density roots. Stable selects the minimum
homogeneous molar Gibbs energy among those roots.

Ares and Sres refer to the ideal gas at the same T and molar density.
Hres is the usual residual enthalpy. Thus, with a=Ares/(R*T),

    Z = 1 + rho * (da/drho)_T,x
    Hres = R*T*(Z - 1 - T*(da/dT)_rho,x)
    Sres = -R*(a + T*(da/dT)_rho,x)

The entropy departure at equal T and P is additionally returned as
Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase in ("vapor", "liquid", "stable") ||
        throw(ArgumentError("phase must be \"vapor\", \"liquid\", or \"stable\""))
    model = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(model.m))
    masses = _masses(molar_mass_g_mol, length(model.m))
    c = _check_context(_context(model, T, xx))
    branches = _branches(c)
    roots = _density_roots(branches, P)
    eta = roots[1]
    if phase == "liquid"
        eta = roots[end]
    elseif phase == "stable"
        gibbs = Float64[]
        for e in roots
            ar, zr = _az(c, e)
            push!(gibbs, zr > 0 ? ar + zr - 1 - log(zr) : Inf)
        end
        index = argmin(gibbs)
        isfinite(gibbs[index]) ||
            throw(CalculationError("no positive-compressibility root"))
        eta = roots[index]
    end
    rho = eta / c.etafactor
    a, Z, mu = _chemical(model, T, xx, c, eta)
    Z > 0 || throw(CalculationError("selected root has nonpositive compressibility"))
    lnphi = mu .- log(Z)
    ct = _context(model, complex(T, COMPLEX_STEP), xx)
    aT = imag(_az(ct, rho * ct.etafactor)[1]) / COMPLEX_STEP
    A = R * T * a
    H = R * T * (Z - 1 - T * aT)
    S = -R * (a + T * aT)
    Pcalc = rho * R * T * Z
    all(isfinite, (rho, Z, A, H, S, Pcalc)) ||
        throw(CalculationError("nonfinite homogeneous state"))
    all(isfinite, lnphi) ||
        throw(CalculationError("nonfinite fugacity coefficient"))
    return (rho_mol_m3=rho,
            rho_kg_m3=rho * sum(xx .* masses) / 1000,
            Z=Z,
            Ares_J_mol=A,
            Hres_J_mol=H,
            Sres_J_mol_K=S,
            Sres_TP_J_mol_K=S + R * log(Z),
            Gres_TP_J_mol=R * T * sum(xx .* lnphi),
            lnphi=lnphi,
            mu_res_RT=mu,
            P_Pa=Pcalc,
            pressure_residual_Pa=Pcalc - P,
            eta=eta,
            mechanically_stable=true,
            density_root_count=length(roots),
            converged=true)
end

include("equilibrium.jl")

end