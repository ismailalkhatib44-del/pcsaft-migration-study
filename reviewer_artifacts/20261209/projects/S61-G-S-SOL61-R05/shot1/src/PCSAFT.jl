module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R_GAS, AVOGADRO

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const BOLTZMANN = R_GAS / AVOGADRO
const NUMBER_TO_MOLAR = 1.0e30 / AVOGADRO
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_LIMIT = ETA_MAX - 1.0e-10

# Full-precision constants from the supplied Gross Fortran implementation.
# Rows correspond to powers eta^0 through eta^6.
const A_COEFF = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)

const B_COEFF = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2.0 * 1.11913959304690, 2.0 * 0.34975477607218,
     -2.0 * 0.12787874908050),
    (-3.0 * 1.33419498282114, 3.0 * 1.29752244631769,
     -3.0 * 3.05195205099107),
    (-4.0 * 5.25089420371162, -4.0 * 4.30386791194303,
     4.0 * 5.16051899359931),
    (5.0 * 5.37112827253230, 5.0 * 38.5344528930499,
     -5.0 * 7.76088601041257),
    (6.0 * 34.4252230677698, -6.0 * 26.9710769414608,
     6.0 * 15.6044623461691),
    (-7.0 * 50.8003365888685, -7.0 * 23.6010990650801,
     -7.0 * 4.23812936930675),
)

# Internal forward differentiation. g contains first derivatives with
# respect to all independent variables; h is the second derivative with
# respect to variable 1, used for density derivatives and root stability.
# No finite differences are used for homogeneous thermodynamic properties.
struct Jet{N} <: Number
    v::Float64
    g::NTuple{N,Float64}
    h::Float64
end

function variable(v::Real, k::Integer, ::Val{N}) where {N}
    Jet{N}(Float64(v), ntuple(i -> i == k ? 1.0 : 0.0, N), 0.0)
end

Base.zero(::Jet{N}) where {N} =
    Jet{N}(0.0, ntuple(_ -> 0.0, N), 0.0)
Base.one(::Jet{N}) where {N} =
    Jet{N}(1.0, ntuple(_ -> 0.0, N), 0.0)

function Base.:+(a::Jet{N}, b::Jet{N}) where {N}
    Jet{N}(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], N), a.h + b.h)
end

function Base.:+(a::Jet{N}, b::Real) where {N}
    Jet{N}(a.v + Float64(b), a.g, a.h)
end
Base.:+(a::Real, b::Jet) = b + a

function Base.:-(a::Jet{N}) where {N}
    Jet{N}(-a.v, ntuple(i -> -a.g[i], N), -a.h)
end
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = a + (-b)

function Base.:*(a::Jet{N}, b::Jet{N}) where {N}
    Jet{N}(
        a.v * b.v,
        ntuple(i -> a.g[i] * b.v + a.v * b.g[i], N),
        a.h * b.v + 2.0 * a.g[1] * b.g[1] + a.v * b.h,
    )
end

function Base.:*(a::Jet{N}, b::Real) where {N}
    c = Float64(b)
    Jet{N}(a.v * c, ntuple(i -> a.g[i] * c, N), a.h * c)
end
Base.:*(a::Real, b::Jet) = b * a

function unary(a::Jet{N}, v::Float64, d::Float64, dd::Float64) where {N}
    Jet{N}(v, ntuple(i -> d * a.g[i], N),
           d * a.h + dd * a.g[1]^2)
end

function Base.inv(a::Jet)
    v = inv(a.v)
    unary(a, v, -v^2, 2.0 * v^3)
end
Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return one(a)
    n == 1 && return a
    unary(a, a.v^n, n * a.v^(n - 1),
          n * (n - 1) * a.v^(n - 2))
end

function Base.exp(a::Jet)
    v = exp(a.v)
    unary(a, v, v, v)
end

function Base.log(a::Jet)
    v = inv(a.v)
    unary(a, log(a.v), v, -v^2)
end

function Base.log1p(a::Jet)
    v = inv(1.0 + a.v)
    unary(a, log1p(a.v), v, -v^2)
end

function positive_scalar(v, name)
    v isa Real || throw(ArgumentError("$name must be a real scalar"))
    q = Float64(v)
    isfinite(q) && q > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    q
end

function checked_inputs(T, x, m, sigma, epsilon, kij)
    t = positive_scalar(T, "temperature")
    n = length(m)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(x) == n && length(sigma) == n && length(epsilon) == n ||
        throw(DimensionMismatch("all component vectors must have equal length"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-component square matrix"))

    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))
    kk = Matrix{Float64}(kij)

    all(isfinite, xx) && all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    sx = sum(xx)
    isfinite(sx) && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    for (values, name) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        all(v -> isfinite(v) && v > 0.0, values) ||
            throw(ArgumentError("$name values must be finite and positive"))
    end
    all(isfinite, kk) ||
        throw(ArgumentError("kij entries must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * (kk[i, j] + kk[j, i])
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    t, xx, (m=mm, sigma=ss, epsilon=ee, kij=kk)
end

function checked_masses(masses, n)
    length(masses) == n ||
        throw(DimensionMismatch("molar mass vector has the wrong length"))
    values = Float64.(collect(masses))
    all(v -> isfinite(v) && v > 0.0, values) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    values
end

# Prepare quantities independent of density. T and x may be numeric or
# differentiated scalars. Composition derivatives deliberately treat each
# mole fraction as independent, as in Appendix A.33-A.34.
function prepare(T, x, par)
    n = length(x)
    d = [par.sigma[i] * (1.0 - 0.12 * exp(-3.0 * par.epsilon[i] / T))
         for i in 1:n]
    mbar = zero(T)
    c0 = zero(T)
    c1 = zero(T)
    c2 = zero(T)
    c3 = zero(T)
    for i in 1:n
        xm = x[i] * par.m[i]
        mbar += xm
        c0 += xm
        c1 += xm * d[i]
        c2 += xm * d[i]^2
        c3 += xm * d[i]^3
    end
    c0 *= pi / 6.0
    c1 *= pi / 6.0
    c2 *= pi / 6.0
    c3 *= pi / 6.0

    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    a = ntuple(i -> A_COEFF[i][1] + f1 * A_COEFF[i][2] +
                     f2 * A_COEFF[i][3], 7)
    b = ntuple(i -> B_COEFF[i][1] + f1 * B_COEFF[i][2] +
                     f2 * B_COEFF[i][3], 7)

    S1 = zero(T)
    S2 = zero(T)
    for i in 1:n, j in 1:n
        sij = 0.5 * (par.sigma[i] + par.sigma[j])
        eij = sqrt(par.epsilon[i]) * sqrt(par.epsilon[j]) *
              (1.0 - par.kij[i, j])
        weight = x[i] * x[j] * par.m[i] * par.m[j] * sij^3
        u = eij / T
        S1 += weight * u
        S2 += weight * u^2
    end
    (x=x, m=par.m, d=d, mbar=mbar, c0=c0, c1=c1, c2=c2, c3=c3,
     a=a, b=b, S1=S1, S2=S2)
end

function polynomial(coeff, eta)
    value = coeff[end]
    for i in (length(coeff) - 1):-1:1
        value = value * eta + coeff[i]
    end
    value
end

# Reduced residual Helmholtz energy Ares/(n R T).
# The hard-sphere formula has been rearranged using density-independent
# moments c_n. This eliminates divisions by density and gives an exact,
# differentiable zero-density limit.
function helmholtz(eta, p)
    rho = eta / p.c3
    w = 1.0 - eta
    ahs = 3.0 * rho * p.c1 * p.c2 / (p.c0 * w) +
          rho * p.c2^3 / (p.c0 * p.c3 * w^2) +
          (p.c2^3 / (p.c0 * p.c3^2) - 1.0) * log1p(-eta)

    chain = zero(eta)
    z2 = rho * p.c2
    for i in eachindex(p.x)
        # Only diagonal contact values enter the chain free energy.
        q = 0.5 * p.d[i]
        g = 1.0 / w + 3.0 * q * z2 / w^2 +
            2.0 * (q * z2)^2 / w^3
        chain -= p.x[i] * (p.m[i] - 1.0) * log(g)
    end

    # Corrected inverse in Gross equation A.11.
    C1 = inv(1.0 + p.mbar * (8.0 * eta - 2.0 * eta^2) / w^4 +
             (1.0 - p.mbar) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (w * (2.0 - eta))^2)
    I1 = polynomial(p.a, eta)
    I2 = polynomial(p.b, eta)
    disp = -2.0 * pi * rho * I1 * p.S1 -
           pi * rho * p.mbar * C1 * I2 * p.S2
    p.mbar * ahs + chain + disp
end

function pressure_eta(T, p, eta::Float64)
    f = helmholtz(variable(eta, 1, Val(1)), p)
    Z = 1.0 + eta * f.g[1]
    scale = R_GAS * T * NUMBER_TO_MOLAR / p.c3
    P = scale * eta * Z
    dP = scale * (1.0 + 2.0 * eta * f.g[1] + eta^2 * f.h)
    (P=P, Z=Z, a=f.v, dP=dP)
end

function bisect_zero(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ArgumentError("internal root bracket does not enclose a zero"))
    for _ in 1:110
        mid = lo + 0.5 * (hi - lo)
        fm = f(mid)
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
        hi - lo <= 2.0e-13 * max(abs(mid), 1.0e-16) && break
    end
    lo + 0.5 * (hi - lo)
end

# Locate spinodals first, then solve pressure on monotonic intervals.
# This also detects roots close to a spinodal that a pressure-only grid
# can miss. The logarithmic part covers dilute and long-chain regimes.
function extrema(T, p)
    grid = vcat(
        0.0,
        10.0 .^ collect(range(-16.0, log10(0.02); length=180)),
        collect(range(0.02, ETA_LIMIT; length=500)),
    )
    result = Float64[]
    prev_eta = grid[1]
    prev_d = pressure_eta(T, p, prev_eta).dP
    for eta in grid[2:end]
        d = pressure_eta(T, p, eta).dP
        if isfinite(d) && isfinite(prev_d) && eta > prev_eta
            if d == 0.0
                push!(result, eta)
            elseif prev_d != 0.0 && signbit(d) != signbit(prev_d)
                root = bisect_zero(q -> pressure_eta(T, p, q).dP,
                                   prev_eta, eta)
                push!(result, root)
            end
        end
        prev_eta = eta
        prev_d = d
    end
    sort!(result)
    unique_roots = Float64[]
    for eta in result
        if isempty(unique_roots) ||
           abs(eta - unique_roots[end]) >
           1.0e-10 * max(abs(eta), 1.0e-16)
            push!(unique_roots, eta)
        end
    end
    unique_roots
end

function pressure_root(T, p, P, lo, hi)
    scale = R_GAS * T * NUMBER_TO_MOLAR / p.c3
    eta = P / scale
    if !(lo < eta < hi)
        eta = lo + 0.5 * (hi - lo)
    end
    flo = pressure_eta(T, p, lo).P - P
    tol = max(2.0e-11 * P, 8.0 * eps(P))
    for _ in 1:110
        q = pressure_eta(T, p, eta)
        f = q.P - P
        abs(f) <= tol && return eta
        if signbit(f) == signbit(flo)
            lo = eta
            flo = f
        else
            hi = eta
        end
        candidate = eta - f / q.dP
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = lo + 0.5 * (hi - lo)
        end
        candidate == eta && break
        eta = candidate
    end
    eta
end

function density_roots(T, p, P, turning=extrema(T, p))
    bounds = vcat(0.0, turning, ETA_LIMIT)
    roots = Float64[]
    tol = max(1.0e-8 * P, 64.0 * eps(P))
    for j in 1:(length(bounds) - 1)
        lo, hi = bounds[j], bounds[j + 1]
        fl = pressure_eta(T, p, lo).P - P
        fh = pressure_eta(T, p, hi).P - P
        isfinite(fl) && isfinite(fh) || continue
        candidates = Float64[]
        abs(fl) <= tol && lo > 0.0 && push!(candidates, lo)
        abs(fh) <= tol && push!(candidates, hi)
        if fl != 0.0 && fh != 0.0 && signbit(fl) != signbit(fh)
            push!(candidates, pressure_root(T, p, P, lo, hi))
        end
        for eta in candidates
            q = pressure_eta(T, p, eta)
            if 0.0 < eta < ETA_MAX && isfinite(q.P) &&
               isfinite(q.dP) && q.dP > 0.0 &&
               abs(q.P - P) <= tol
                push!(roots, eta)
            end
        end
    end
    sort!(roots)
    result = Float64[]
    for eta in roots
        if isempty(result) ||
           abs(eta - result[end]) > 1.0e-9 * max(eta, 1.0e-16)
            push!(result, eta)
        end
    end
    result
end

# Differentiate at fixed molecular number density, not fixed eta.
# Variable order: molecular density, T, independent mole fractions.
function thermodynamics(T, rho_number, x, par, masses)
    n = length(x)
    N = n + 2
    r = variable(rho_number, 1, Val(N))
    t = variable(T, 2, Val(N))
    xx = [variable(x[i], i + 2, Val(N)) for i in 1:n]
    p = prepare(t, xx, par)
    eta = r * p.c3
    f = helmholtz(eta, p)
    Z = 1.0 + rho_number * f.g[1]
    isfinite(Z) && Z > 0.0 || return nothing

    rho_mol = rho_number * NUMBER_TO_MOLAR
    P = R_GAS * T * rho_mol * Z
    RT = R_GAS * T
    A = RT * f.v
    H = RT * (-T * f.g[2] + Z - 1.0)
    # The supplied public entropy uses the ideal gas at the same T and
    # density: Sres = -(d Ares/d T) at fixed density and composition.
    # Appendix A.47 converts it to the same-T-and-P entropy by +R*ln(Z).
    S = R_GAS * (-T * f.g[2] - f.v)
    S_PT = S + R_GAS * log(Z)
    G = RT * (f.v + Z - 1.0 - log(Z))
    weighted = sum(x[i] * f.g[i + 2] for i in 1:n)
    lnphi = [f.v + Z - 1.0 - log(Z) + f.g[i + 2] - weighted
             for i in 1:n]
    slope = RT * (1.0 + 2.0 * rho_number * f.g[1] +
                  rho_number^2 * f.h)
    mass_density = rho_mol * sum(x .* masses) / 1000.0
    good = all(isfinite, (rho_mol, mass_density, P, Z, A, H, S, S_PT, G, slope)) &&
           all(isfinite, lnphi)
    (
        rho_mol_m3=rho_mol,
        rho_mass_kg_m3=mass_density,
        P_Pa=P,
        Z=Z,
        Ares_J_mol=A,
        Hres_J_mol=H,
        Sres_J_mol_K=S,
        Sres_PT_J_mol_K=S_PT,
        Gres_J_mol=G,
        lnphi=lnphi,
        packing_fraction=eta.v,
        dP_drho_mol=slope,
        converged=good,
    )
end

function state_failure(P, n, reason)
    (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        P_Pa=P,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        Sres_PT_J_mol_K=NaN,
        Gres_J_mol=NaN,
        lnphi=fill(NaN, n),
        packing_fraction=NaN,
        dP_drho_mol=NaN,
        converged=false,
        reason=reason,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous state at specified molar density. Temperature is K,
density is mol/m³, diameters are Å, and epsilon_K means epsilon/k in K.
Zero density returns the ideal-gas limit. Negative density and packing
fractions at or above close packing are rejected.
"""
function evaluate_pressure(T, rho_mol, x, m, sigma, epsilon, kij)
    t, xx, par = checked_inputs(T, x, m, sigma, epsilon, kij)
    rho_mol isa Real ||
        throw(ArgumentError("density must be a real scalar"))
    rho = Float64(rho_mol)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    p = prepare(t, xx, par)
    eta = rho / NUMBER_TO_MOLAR * p.c3
    isfinite(eta) && eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below close packing"))
    q = pressure_eta(t, p, eta)
    A = R_GAS * t * q.a
    (
        P_Pa=q.P,
        Z=q.Z,
        Ares_J_mol=A,
        packing_fraction=eta,
        converged=all(isfinite, (q.P, q.Z, A, q.dP)),
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Return density, compressibility, molar residual energies and entropy, and
component lnphi. Sres_J_mol_K uses the ideal gas at the same T and density,
matching the supplied public reference. Sres_PT_J_mol_K uses the ideal gas
at the same T and P, with Sres_PT = Sres + R*ln(Z), as in Appendix A.47.
Hres and Gres follow Appendix A.46 and A.50.

phase is "vapor", "liquid", or "stable". Vapor/liquid select the lowest/highest
mechanically stable density root. Stable selects minimum molar Gibbs energy
among those homogeneous roots at the supplied composition.
"""
function evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, phase)
    t, xx, par = checked_inputs(T, x, m, sigma, epsilon, kij)
    pressure = positive_scalar(P, "pressure")
    mass = checked_masses(masses, length(xx))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    p = prepare(t, xx, par)
    roots = density_roots(t, p, pressure)
    isempty(roots) &&
        return state_failure(pressure, length(xx),
                             "No mechanically stable pressure root below close packing")
    eta = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        gibbs = [begin
            q = pressure_eta(t, p, r)
            q.a + q.Z - 1.0 - log(q.Z)
        end for r in roots]
        roots[argmin(gibbs)]
    end
    result = thermodynamics(t, eta / p.c3, xx, par, mass)
    result === nothing &&
        return state_failure(pressure, length(xx), "Nonpositive compressibility")
    if !result.converged ||
       abs(result.P_Pa - pressure) > 1.0e-8 * pressure + 64.0 * eps(pressure)
        return state_failure(pressure, length(xx),
                             "Thermodynamic evaluation or pressure verification failed")
    end
    result
end

function pure_parameters(par, i)
    (m=[par.m[i]], sigma=[par.sigma[i]], epsilon=[par.epsilon[i]],
     kij=zeros(1, 1))
end

function saturation_difference(T, p, P, turning)
    roots = density_roots(T, p, P, turning)
    length(roots) >= 2 || return NaN
    vapor = pressure_eta(T, p, first(roots))
    liquid = pressure_eta(T, p, last(roots))
    gv = vapor.a + vapor.Z - 1.0 - log(vapor.Z)
    gl = liquid.a + liquid.Z - 1.0 - log(liquid.Z)
    gl - gv
end

# Pure saturation is also used for binary initialization and endpoint
# compositions. It uses equality of Gibbs energies on distinct stable roots.
function pure_saturation(T, par)
    p = prepare(T, [1.0], par)
    turning = extrema(T, p)
    length(turning) >= 2 || return nothing
    for j in 1:(length(turning) - 1)
        e1, e2 = turning[j], turning[j + 1]
        pressure_eta(T, p, 0.5 * (e1 + e2)).dP < 0.0 || continue
        pmax = pressure_eta(T, p, e1).P
        pmin = pressure_eta(T, p, e2).P
        isfinite(pmax) && isfinite(pmin) && pmax > max(pmin, 0.0) || continue
        low = max(pmin + 1.0e-8 * pmax, 1.0e-12 * pmax)
        high = pmax * (1.0 - 1.0e-8)
        low < high || continue
        prev_u = NaN
        prev_f = NaN
        for u in range(log(low), log(high); length=75)
            f = saturation_difference(T, p, exp(u), turning)
            if !isfinite(f)
                prev_u = NaN
                prev_f = NaN
                continue
            end
            if isfinite(prev_f) && signbit(f) != signbit(prev_f)
                lo, hi = prev_u, Float64(u)
                flo = prev_f
                root_u = lo + 0.5 * (hi - lo)
                for _ in 1:85
                    root_u = lo + 0.5 * (hi - lo)
                    fm = saturation_difference(T, p, exp(root_u), turning)
                    isfinite(fm) || break
                    abs(fm) < 2.0e-11 && break
                    if signbit(fm) == signbit(flo)
                        lo = root_u
                        flo = fm
                    else
                        hi = root_u
                    end
                end
                pressure = exp(root_u)
                roots = density_roots(T, p, pressure, turning)
                if length(roots) >= 2 &&
                   abs(saturation_difference(T, p, pressure, turning)) < 1.0e-8
                    return (
                        P=pressure,
                        rhoL=last(roots) / p.c3 * NUMBER_TO_MOLAR,
                        rhoV=first(roots) / p.c3 * NUMBER_TO_MOLAR,
                    )
                end
            end
            prev_u = Float64(u)
            prev_f = f
        end
    end
    nothing
end

function bubble_failure(x, reason)
    (
        P_Pa=NaN,
        y_vapor=copy(x),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        reason=reason,
    )
end

# Retain both logistic fractions explicitly to avoid losing a trace
# component through subtraction from a rounded value of one.
function vapor_composition(q)
    if q >= 0.0
        y2 = 1.0 / (1.0 + exp(q))
        [1.0 - y2, y2]
    else
        y1 = 1.0 / (1.0 + exp(-q))
        [y1, 1.0 - y1]
    end
end

function bubble_residual(u, ctx)
    all(isfinite, u) || return nothing
    abs(u[3]) <= 700.0 || return nothing
    etaL, etaV = exp(u[1]), exp(u[2])
    0.0 < etaL < ETA_LIMIT && 0.0 < etaV < ETA_LIMIT || return nothing
    y = vapor_composition(u[3])
    all(v -> v > 0.0, y) || return nothing
    pv = prepare(ctx.T, y, ctx.par)
    rhoL = etaL / ctx.pl.c3
    rhoV = etaV / pv.c3
    rhoL > rhoV * (1.0 + 1.0e-6) || return nothing

    liquid = thermodynamics(ctx.T, rhoL, ctx.x, ctx.par, ctx.mass)
    vapor = thermodynamics(ctx.T, rhoV, y, ctx.par, ctx.mass)
    liquid === nothing && return nothing
    vapor === nothing && return nothing
    liquid.converged && vapor.converged || return nothing
    liquid.P_Pa > 0.0 && vapor.P_Pa > 0.0 || return nothing
    r = [
        log(liquid.P_Pa) - log(vapor.P_Pa),
        log(ctx.x[1]) + liquid.lnphi[1] - log(y[1]) - vapor.lnphi[1],
        log(ctx.x[2]) + liquid.lnphi[2] - log(y[2]) - vapor.lnphi[2],
    ]
    all(isfinite, r) || return nothing
    (r=r, liquid=liquid, vapor=vapor, y=y)
end

function newton_bubble(initial, ctx)
    u = copy(initial)
    for _ in 1:70
        data = bubble_residual(u, ctx)
        data === nothing && return nothing
        error = maximum(abs.(data.r))
        if error < 5.0e-10
            l, v = data.liquid, data.vapor
            if l.dP_drho_mol > 0.0 && v.dP_drho_mol > 0.0 &&
               l.rho_mol_m3 > 1.001 * v.rho_mol_m3
                return (
                    P_Pa=0.5 * (l.P_Pa + v.P_Pa),
                    y_vapor=data.y ./ sum(data.y),
                    rho_liquid_mol_m3=l.rho_mol_m3,
                    rho_vapor_mol_m3=v.rho_mol_m3,
                    lnphi_liquid=l.lnphi,
                    lnphi_vapor=v.lnphi,
                    equilibrium_residual=error,
                    converged=true,
                )
            end
            return nothing
        end

        J = zeros(3, 3)
        h = 1.0e-6
        for j in 1:3
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            dp, dm = bubble_residual(up, ctx), bubble_residual(um, ctx)
            if dp !== nothing && dm !== nothing
                J[:, j] = (dp.r - dm.r) / (2.0 * h)
            elseif dp !== nothing
                J[:, j] = (dp.r - data.r) / h
            elseif dm !== nothing
                J[:, j] = (data.r - dm.r) / h
            else
                return nothing
            end
        end
        step = try
            J \ data.r
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        magnitude = maximum(abs.(step))
        magnitude > 2.0 && (step .*= 2.0 / magnitude)

        merit = sum(abs2, data.r)
        accepted = false
        alpha = 1.0
        for _ in 1:30
            candidate = u - alpha * step
            trial = bubble_residual(candidate, ctx)
            if trial !== nothing &&
               sum(abs2, trial.r) < merit * (1.0 - 1.0e-4 * alpha)
                u = candidate
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve isothermal binary vapor-liquid coexistence using explicit parameters.
Outputs are SI pressure and molar densities and normalized vapor composition.
Pure fluids and binary endpoint compositions use the pure saturation solver.

A successful result requires pressure and component fugacity equality,
positive mechanical stability of both phases, and distinct phase densities.
A missing or unresolved bubble point returns converged=false.
"""
function bubble_point(T, x, m, sigma, epsilon, masses, kij)
    t, xx, par = checked_inputs(T, x, m, sigma, epsilon, kij)
    mass = checked_masses(masses, length(xx))
    n = length(xx)

    if n == 1 || any(iszero, xx)
        i = argmax(xx)
        sat = pure_saturation(t, pure_parameters(par, i))
        sat === nothing &&
            return bubble_failure(xx, "No resolved pure-fluid saturation at this temperature")
        return (
            P_Pa=sat.P,
            y_vapor=copy(xx),
            rho_liquid_mol_m3=sat.rhoL,
            rho_vapor_mol_m3=sat.rhoV,
            converged=true,
        )
    end

    pl = prepare(t, xx, par)
    turning = extrema(t, pl)
    ctx = (T=t, x=xx, par=par, mass=mass, pl=pl)
    pressure_scale = R_GAS * t * NUMBER_TO_MOLAR / pl.c3
    ps = zeros(2)
    for i in 1:2
        sat = pure_saturation(t, pure_parameters(par, i))
        if sat !== nothing
            ps[i] = sat.P
        else
            # Initialization only: a smooth parameter-based boiling estimate.
            # All accepted answers are solved with the full PC-SAFT equations.
            logp = log(1.0e5) + 5.5 * par.m[i] *
                   (1.0 / (0.55 + 0.30 * par.m[i]) - par.epsilon[i] / t)
            ps[i] = exp(clamp(logp, log(pressure_scale * 1.0e-12),
                             log(pressure_scale * 0.5)))
        end
    end
    initial_pressure = sum(xx .* ps)
    y0 = clamp(xx[1] * ps[1] / initial_pressure, 1.0e-10, 1.0 - 1.0e-10)

    # Pressure-root initialization supplies stable, distinct starting phases.
    for y1 in (y0, 0.9, 0.1)
        y = [y1, 1.0 - y1]
        pv = prepare(t, y, par)
        vapor_turning = extrema(t, pv)
        for multiplier in (1.0, 0.5, 2.0, 0.2, 5.0, 0.05, 10.0)
            P = initial_pressure * multiplier
            isfinite(P) && P > 0.0 || continue
            lr = density_roots(t, pl, P, turning)
            vr = density_roots(t, pv, P, vapor_turning)
            isempty(lr) && continue
            isempty(vr) && continue
            etaL, etaV = last(lr), first(vr)
            etaL / pl.c3 > 1.02 * etaV / pv.c3 || continue
            initial = [log(etaL), log(etaV), log(y1) - log1p(-y1)]
            solution = newton_bubble(initial, ctx)
            solution !== nothing && return solution
        end
    end

    # Additional density starts avoid depending on a successful pure-fluid
    # saturation estimate when a constituent is supercritical.
    for etaL in (0.4, 0.25, 0.5), etaV in (0.001, 0.01, 0.04)
        initial = [log(etaL), log(etaV), log(y0) - log1p(-y0)]
        solution = newton_bubble(initial, ctx)
        solution !== nothing && return solution
    end

    bubble_failure(xx,
        "No distinct mechanically stable VLE solution met the equilibrium tolerance")
end

end