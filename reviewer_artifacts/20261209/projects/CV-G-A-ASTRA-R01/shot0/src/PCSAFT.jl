module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const BOLTZMANN = R / AVOGADRO
# mol/m^3 multiplied by this factor gives molecules/angstrom^3.
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = (pi / (3 * sqrt(2.0))) * (1 - 1.0e-12)
const COMPLEX_STEP = 1.0e-20

# Full-precision coefficients from the supplied Gross Fortran source.
# Each tuple contains the constant, first-chain, and second-chain terms.
const AP = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

const BP = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675)
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    result = Float64(value)
    isfinite(result) && result > 0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return result
end

function _vector(value, name)
    value isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$name must contain real values"))
    result = Float64.(collect(value))
    all(isfinite, result) || throw(ArgumentError("$name must contain finite values"))
    return result
end

function _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    mv = _vector(m, "m")
    n = length(mv)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    sv = _vector(sigma_A, "sigma_A")
    ev = _vector(epsilon_K, "epsilon_K")
    xv = _vector(x, "x")
    length(sv) == n && length(ev) == n && length(xv) == n ||
        throw(ArgumentError("all component vectors must have the same length"))
    all(v -> v > 0, mv) && all(v -> v > 0, sv) && all(v -> v > 0, ev) ||
        throw(ArgumentError("m, sigma_A, and epsilon_K must be positive"))
    all(v -> v >= 0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    isfinite(sx) && abs(sx - 1) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has incorrect dimensions"))
    all(v -> v isa Real, kij) || throw(ArgumentError("kij must be real"))
    kv = Float64.(Matrix(kij))
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kv[i, j] + kv[j, i]) / 2
            kv[i, j] = v
            kv[j, i] = v
        end
    end
    return T, xv, Parameters(mv, sv, ev, kv)
end

function _masses(values, n)
    mw = _vector(values, "molar_mass_g_mol")
    length(mw) == n || throw(ArgumentError("molar masses have incorrect length"))
    all(v -> v > 0, mw) || throw(ArgumentError("molar masses must be positive"))
    return mw
end

# This internal function deliberately does NOT normalize x.
# Composition derivatives in Appendix A hold the other mole fractions fixed.
# Its arithmetic is analytic for the complex-step derivatives used below.
function _prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T)) for i in 1:n]
    q = [(pi / 6) * sum(x[i] * p.m[i] * d[i]^k for i in 1:n) for k in 0:3]
    mb = sum(x[i] * p.m[i] for i in 1:n)
    cfirst = (mb - 1) / mb
    csecond = cfirst * (mb - 2) / mb
    a = [v[1] + cfirst * v[2] + csecond * v[3] for v in AP]
    b = [v[1] + cfirst * v[2] + csecond * v[3] for v in BP]

    s1 = zero(mb / T)
    s2 = zero(mb / T)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij = (1 - p.kij[i, j]) * sqrt(p.epsilon[i]) * sqrt(p.epsilon[j])
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 += weight * (eij / T)
        s2 += weight * (eij / T)^2
    end
    return (T=T, x=x, p=p, d=d, q=q, mbar=mb, a=a, b=b, s1=s1, s2=s2)
end

function _check_context(c)
    all(isfinite, c.q) && all(v -> v > 0, c.q) &&
        isfinite(c.s1) && isfinite(c.s2) &&
        all(isfinite, c.a) && all(isfinite, c.b) ||
        throw(ArgumentError("parameters exceed the numerical range of the model"))
    return c
end

function _polynomial_with_derivative(coefficients, eta)
    value = coefficients[end]
    derivative = zero(value + eta)
    for j in (length(coefficients) - 1):-1:1
        derivative = derivative * eta + value
        value = value * eta + coefficients[j]
    end
    return value, derivative
end

# r is molecular number density in angstrom^-3.
# a is Ares/(nRT); Z includes the ideal-gas contribution.
function _core(c, r)
    q0, q1, q2, q3 = c.q
    eta = r * q3
    u = 1 - eta
    z2 = r * q2

    # Algebraic rearrangement of A.6: no divisions by density or eta.
    # This expression also gives the exact zero-density limit.
    ahs = (3 * r * q1 * q2 / u +
           r * q2^3 / (q3 * u^2) +
           (q2^3 / q3^2 - q0) * log1p(-eta)) / q0
    zhs = eta / u + 3 * r * q1 * q2 / (q0 * u^2) +
          r^2 * q2^3 * (3 - eta) / (q0 * u^3)

    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.x)
        h = c.d[i] / 2
        gm1 = eta / u + 3 * h * z2 / u^2 + 2 * (h * z2)^2 / u^3
        g = 1 + gm1
        rdg = eta / u^2 +
              h * (3 * z2 / u^2 + 6 * z2 * eta / u^3) +
              h^2 * (4 * z2^2 / u^3 + 6 * z2^2 * eta / u^4)
        chain_weight = c.x[i] * (1 - c.p.m[i])
        ahc += chain_weight * log1p(gm1)
        zhc += chain_weight * rdg / g
    end

    i1, di1 = _polynomial_with_derivative(c.a, eta)
    i2, di2 = _polynomial_with_derivative(c.b, eta)
    # A.11 includes the reciprocal, as corrected in the supplied source.
    c1 = inv(1 + c.mbar * (8 * eta - 2 * eta^2) / u^4 +
             (1 - c.mbar) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
             (u * (2 - eta))^2)
    c2 = -c1^2 * (c.mbar * (-4 * eta^2 + 20 * eta + 8) / u^5 +
                   (1 - c.mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
                   (u * (2 - eta))^3)

    adisp = -2 * pi * r * i1 * c.s1 - pi * r * c.mbar * c1 * i2 * c.s2
    zdisp = -2 * pi * r * (i1 + eta * di1) * c.s1 -
            pi * r * c.mbar * c.s2 * (c1 * (i2 + eta * di2) + c2 * eta * i2)
    return (a=ahc + adisp, Z=1 + zhc + zdisp)
end

function _peta(c, eta)
    r = eta / c.q[4]
    return R * c.T * (r / NUMBER_DENSITY_FACTOR) * _core(c, r).Z
end

function _dpdeta(c, eta)
    return imag(_peta(c, complex(eta, COMPLEX_STEP))) / COMPLEX_STEP
end

# Analytic directional differentiation without subtractive finite differences.
# No normalized composition is used inside these derivatives.
function _chemical(c, r)
    state = _core(c, r)
    ax = zeros(length(c.x))
    for k in eachindex(c.x)
        xc = ComplexF64.(c.x)
        xc[k] += im * COMPLEX_STEP
        perturbed = _prepare(c.T, xc, c.p)
        ax[k] = imag(_core(perturbed, r).a) / COMPLEX_STEP
    end
    weighted = sum(c.x .* ax)
    mu = [state.a + state.Z - 1 + v - weighted for v in ax]
    return state, mu
end

function _temperature_derivative(c, r)
    ct = _prepare(complex(c.T, COMPLEX_STEP), c.x, c.p)
    return imag(_core(ct, r).a) / COMPLEX_STEP
end

function _bisect(f, left, right; ftol=0.0)
    fl = f(left)
    fr = f(right)
    isfinite(fl) && isfinite(fr) ||
        throw(ErrorException("nonfinite root bracket"))
    abs(fl) <= ftol && return left
    abs(fr) <= ftol && return right
    signbit(fl) != signbit(fr) ||
        throw(ErrorException("root is not bracketed"))
    for iteration in 1:180
        mid = left + (right - left) / 2
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("nonfinite function during root solve"))
        if abs(fm) <= ftol ||
           right - left <= 16 * eps(Float64) * max(abs(mid), 1.0e-30)
            return mid
        end
        if signbit(fm) == signbit(fl)
            left = mid
            fl = fm
        else
            right = mid
            fr = fm
        end
    end
    return left + (right - left) / 2
end

# Locate pressure extrema first, so near-spinodal pressure roots are
# bracketed on their separate monotone intervals.
function _density_bounds(c)
    grid = vcat([0.0],
                10.0 .^ collect(range(-14.0, log10(0.025); length=110)),
                collect(range(0.025, ETA_MAX; length=850)))
    sort!(grid)
    unique!(grid)
    extrema = Float64[]
    previous_eta = grid[1]
    previous_slope = _dpdeta(c, previous_eta)
    for eta in grid[2:end]
        slope = _dpdeta(c, eta)
        if isfinite(previous_slope) && isfinite(slope)
            if slope == 0
                push!(extrema, eta)
            elseif previous_slope != 0 && signbit(slope) != signbit(previous_slope)
                root = _bisect(e -> _dpdeta(c, e), previous_eta, eta)
                if isempty(extrema) || abs(root - extrema[end]) > 1.0e-11
                    push!(extrema, root)
                end
            end
        end
        previous_eta = eta
        previous_slope = slope
    end
    return vcat([0.0], extrema, [ETA_MAX])
end

function _density_roots(c, P, bounds=_density_bounds(c))
    roots = Float64[]
    f(e) = _peta(c, e) - P
    for j in 1:(length(bounds) - 1)
        left, right = bounds[j], bounds[j + 1]
        fl, fr = f(left), f(right)
        isfinite(fl) && isfinite(fr) || continue
        root = NaN
        if fl == 0
            root = left
        elseif fr == 0
            root = right
        elseif signbit(fl) != signbit(fr)
            root = _bisect(f, left, right; ftol=max(P, 1.0) * 1.0e-11)
        end
        if isfinite(root) && root > 0 && _dpdeta(c, root) > 0 &&
           abs(f(root)) <= max(P, 1.0) * 1.0e-8
            if isempty(roots) ||
               abs(root - roots[end]) > 1.0e-9 * max(root, 1.0e-20)
                push!(roots, root)
            end
        end
    end
    return roots
end

function _select_density(c, P, phase)
    roots = _density_roots(c, P)
    isempty(roots) &&
        throw(ErrorException("no mechanically stable density root found in the packing domain"))
    if phase == "vapor"
        eta = first(roots)
    elseif phase == "liquid"
        eta = last(roots)
    else
        energies = map(roots) do e
            s = _core(c, e / c.q[4])
            s.Z > 0 ? s.a + s.Z - 1 - log(s.Z) : Inf
        end
        eta = roots[argmin(energies)]
    end
    return eta / c.q[4]
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT EOS at fixed molar density.
Returns pressure in Pa, total Z, and residual molar Helmholtz energy in J/mol.
Zero density is allowed and returns the ideal-gas limit. Negative EOS pressures
are possible for prescribed densities inside a nonphysical or unstable region.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    c = _check_context(_prepare(T, xv, p))
    r = rho * NUMBER_DENSITY_FACTOR
    eta = r * c.q[4]
    eta < ETA_MAX || throw(DomainError(eta, "packing fraction exceeds the model domain"))
    s = _core(c, r)
    pressure = R * T * rho * s.Z
    ok = isfinite(pressure) && isfinite(s.a) && isfinite(s.Z)
    return (P_Pa=pressure, Z=s.Z, Ares_J_mol=R * T * s.a,
            eta=eta, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. Phase is "vapor", "liquid", or "stable".
Stable selects minimum Gibbs energy among mechanically stable density roots
at the specified composition, rather than performing a composition flash.

Sres_J_mol_K is the density-referenced residual entropy used by the supplied
public table. Sres_TP_J_mol_K additionally supplies the pressure-referenced
quantity in Gross and Sadowski A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    mw = _masses(molar_mass_g_mol, length(xv))
    phase isa Union{AbstractString,Symbol} ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _check_context(_prepare(T, xv, p))
    r = _select_density(c, P, phase_name)
    s, mu = _chemical(c, r)
    s.Z > 0 || throw(ErrorException("density root has nonpositive compressibility"))
    at = _temperature_derivative(c, r)
    lnz = log(s.Z)
    lnphi = mu .- lnz
    rho = r / NUMBER_DENSITY_FACTOR
    pcalc = R * T * rho * s.Z
    ares = R * T * s.a
    hres = R * T * (-T * at + s.Z - 1)
    srho = R * (-T * at - s.a)
    stp = srho + R * lnz
    gres = R * T * (s.a + s.Z - 1 - lnz)
    pres = (pcalc - P) / P
    ok = all(isfinite, (rho, s.Z, ares, hres, srho, stp, gres)) &&
         all(isfinite, lnphi) && abs(pres) < 1.0e-8
    return (rho_mol_m3=rho,
            rho_mass_kg_m3=rho * sum(xv .* mw) / 1000,
            Z=s.Z, Ares_J_mol=ares, Hres_J_mol=hres,
            Sres_J_mol_K=srho, Sres_TP_J_mol_K=stp,
            Gres_J_mol=gres, lnphi=lnphi, phi=exp.(lnphi),
            P_Pa=pcalc, eta=r * c.q[4], x=copy(xv),
            pressure_residual=pres, converged=ok)
end

_logistic(z) = z >= 0 ? inv(1 + exp(-z)) : exp(z) / (1 + exp(z))

function _bubble_failure(x, message)
    return (P_Pa=NaN, y_vapor=copy(x),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

# Solve equilibrium directly in two packing fractions and vapor composition.
# Residual chemical potentials are referenced to an ideal gas at the same
# density; consequently log(rho*x) must be included in phase equality.
function _bubble_residual(u, cL, minimum_liquid_eta)
    all(isfinite, u) || return nothing
    -700 < u[1] < log(ETA_MAX) || return nothing
    -700 < u[2] < log(ETA_MAX) || return nothing
    abs(u[3]) < 700 || return nothing
    eL, eV = exp(u[1]), exp(u[2])
    eL > minimum_liquid_eta || return nothing
    y = [_logistic(u[3]), _logistic(-u[3])]
    cV = _prepare(cL.T, y, cL.p)
    rL, rV = eL / cL.q[4], eV / cV.q[4]
    rL > rV * (1 + 1.0e-7) || return nothing
    PL, PV = _peta(cL, eL), _peta(cV, eV)
    isfinite(PL) && isfinite(PV) && PL > 0 && PV > 0 || return nothing
    _dpdeta(cL, eL) > 0 && _dpdeta(cV, eV) > 0 || return nothing
    _, muL = _chemical(cL, rL)
    _, muV = _chemical(cV, rV)
    logr = log(rL / rV)
    f = [log(PL / PV),
         logr + log(cL.x[1]) - log(y[1]) + muL[1] - muV[1],
         logr + log(cL.x[2]) - log(y[2]) + muL[2] - muV[2]]
    return all(isfinite, f) ? f : nothing
end

# Small safeguarded Newton solver. Numerical differences are confined to
# the equilibrium solver Jacobian; thermodynamic derivatives use complex steps.
function _newton(f, initial; tolerance=2.0e-11, maxiter=100)
    u = copy(initial)
    residual = f(u)
    residual === nothing && return nothing
    n = length(u)
    for iteration in 1:maxiter
        maximum(abs.(residual)) <= tolerance && return (u=u, iterations=iteration)
        jac = zeros(n, n)
        valid_jacobian = true
        for j in 1:n
            h = 1.0e-5 * max(1.0, abs(u[j]))
            fp = nothing
            fm = nothing
            for trial in 1:10
                up, um = copy(u), copy(u)
                up[j] += h
                um[j] -= h
                fp, fm = f(up), f(um)
                fp !== nothing && fm !== nothing && break
                if trial < 10
                    h *= 0.25
                end
            end
            if fp !== nothing && fm !== nothing
                jac[:, j] .= (fp .- fm) ./ (2 * h)
            elseif fp !== nothing
                jac[:, j] .= (fp .- residual) ./ h
            elseif fm !== nothing
                jac[:, j] .= (residual .- fm) ./ h
            else
                valid_jacobian = false
                break
            end
        end
        valid_jacobian && all(isfinite, jac) || return nothing

        oldnorm = sum(abs2, residual)
        accepted = false
        for damping in (0.0, 1.0e-7, 1.0e-4, 0.01, 1.0, 100.0)
            step = try
                if damping == 0
                    -(jac \ residual)
                else
                    normal = transpose(jac) * jac
                    for j in 1:n
                        normal[j, j] += damping * max(normal[j, j], 1.0)
                    end
                    -(normal \ (transpose(jac) * residual))
                end
            catch
                nothing
            end
            step === nothing && continue
            all(isfinite, step) || continue
            largest = maximum(abs.(step))
            largest > 1.2 && (step .*= 1.2 / largest)
            fraction = 1.0
            for backtrack in 1:25
                candidate = u .+ fraction .* step
                fc = f(candidate)
                if fc !== nothing &&
                   sum(abs2, fc) < oldnorm * (1 - 1.0e-4 * fraction)
                    u = candidate
                    residual = fc
                    accepted = true
                    break
                end
                fraction *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return maximum(abs.(residual)) <= tolerance ?
           (u=u, iterations=maxiter) : nothing
end

function _bubble_result(solution, cL, minimum_liquid_eta)
    u = solution.u
    f = _bubble_residual(u, cL, minimum_liquid_eta)
    f === nothing && return nothing
    y = [_logistic(u[3]), _logistic(-u[3])]
    y ./= sum(y)
    cV = _prepare(cL.T, y, cL.p)
    eL, eV = exp(u[1]), exp(u[2])
    rL, rV = eL / cL.q[4], eV / cV.q[4]
    gap = log(rL / rV)
    # Tighten verification as phases approach one another; this rejects
    # spurious numerical convergence toward the homogeneous solution.
    gap > 1.0e-4 || return nothing
    maximum(abs.(f)) <= 1.0e-8 * min(1.0, gap^2) || return nothing
    PL, PV = _peta(cL, eL), _peta(cV, eV)
    return (P_Pa=(PL + PV) / 2, y_vapor=y,
            rho_liquid_mol_m3=rL / NUMBER_DENSITY_FACTOR,
            rho_vapor_mol_m3=rV / NUMBER_DENSITY_FACTOR,
            converged=true, iterations=solution.iterations,
            pressure_residual=abs(PL - PV) / max(PL, PV),
            log_fugacity_residual=f[2:3], message="converged")
end

function _bubble_seed(cL, eL, y, density_ratio)
    0 < eL < ETA_MAX || return nothing
    PL = _peta(cL, eL)
    isfinite(PL) && PL > 0 && _dpdeta(cL, eL) > 0 || return nothing
    cV = _prepare(cL.T, y, cL.p)
    rL = eL / cL.q[4]
    rV = rL * clamp(density_ratio, 1.0e-14, 0.65)
    for trial in 1:35
        eV = rV * cV.q[4]
        if 0 < eV < ETA_MAX
            PV = _peta(cV, eV)
            if isfinite(PV) && PV > 0 && _dpdeta(cV, eV) > 0
                return [log(eL), log(eV), log(y[1]) - log(y[2])]
            end
        end
        rV *= 0.5
    end
    return nothing
end

# Endpoint bubble compositions reduce to pure saturation. The binary
# context can be retained because the absent component has zero weight.
function _pure_saturation(c)
    bounds = _density_bounds(c)
    length(bounds) >= 4 || return nothing
    ps = [_peta(c, e) for e in bounds[2:(end - 1)]]
    all(isfinite, ps) || return nothing
    upper = maximum(ps)
    lower_spin = max(0.0, minimum(ps))
    upper > lower_spin && upper > 0 || return nothing
    lower = lower_spin > 0 ?
            lower_spin + (upper - lower_spin) * 1.0e-9 :
            upper * 1.0e-14
    upper -= (upper - lower) * 1.0e-9
    0 < lower < upper || return nothing

    function difference(P)
        roots = _density_roots(c, P, bounds)
        length(roots) >= 2 || return NaN
        v = _core(c, first(roots) / c.q[4])
        l = _core(c, last(roots) / c.q[4])
        v.Z > 0 && l.Z > 0 || return NaN
        return (l.a + l.Z - 1 - log(l.Z)) -
               (v.a + v.Z - 1 - log(v.Z))
    end
    grid = vcat(exp.(collect(range(log(lower), log(upper); length=120))),
                collect(range(lower, upper; length=80)))
    sort!(grid)
    unique!(grid)
    previous_P = NaN
    previous_f = NaN
    for P in grid
        f = difference(P)
        if isfinite(f)
            if abs(f) < 1.0e-11
                roots = _density_roots(c, P, bounds)
                return (P=P, eL=last(roots), eV=first(roots))
            elseif isfinite(previous_f) && signbit(f) != signbit(previous_f)
                pressure = _bisect(difference, previous_P, P; ftol=1.0e-11)
                roots = _density_roots(c, pressure, bounds)
                return (P=pressure, eL=last(roots), eV=first(roots))
            end
            previous_P, previous_f = P, f
        end
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute an isothermal binary bubble point by simultaneous pressure and
component chemical-potential equality. No compound-name correlations or
reference-case lookup is used. Failure is returned with converged=false.
Pure fluids and binary endpoints use a pure-saturation calculation.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    cL = _check_context(_prepare(T, x, p))
    if length(x) == 1 || any(iszero, x)
        sat = _pure_saturation(cL)
        sat === nothing &&
            return _bubble_failure(x, "no distinct pure saturation phases found")
        rL, rV = sat.eL / cL.q[4], sat.eV / cL.q[4]
        rL > rV * (1 + 1.0e-4) ||
            return _bubble_failure(x, "saturation phases are numerically indistinguishable")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=rL / NUMBER_DENSITY_FACTOR,
                rho_vapor_mol_m3=rV / NUMBER_DENSITY_FACTOR,
                converged=true, message="pure saturation converged")
    end

    bounds = _density_bounds(cL)
    minimum_liquid_eta = length(bounds) >= 4 ? bounds[end - 1] : 0.0
    pressure_scale = R * T / (NUMBER_DENSITY_FACTOR * cL.q[4])
    liquid_seeds = Float64[]
    # EOS-derived seeds cover both negative and positive liquid spinodal pressure.
    for fraction in (1.0e-4, 0.003, 0.015, 0.06, 0.2)
        roots = _density_roots(cL, fraction * pressure_scale, bounds)
        if !isempty(roots) && last(roots) > minimum_liquid_eta
            push!(liquid_seeds, last(roots))
        end
    end
    append!(liquid_seeds, [0.28, 0.36, 0.44, 0.52, 0.60])
    if minimum_liquid_eta > 0
        push!(liquid_seeds, minimum_liquid_eta +
              0.15 * (ETA_MAX - minimum_liquid_eta))
    end
    filter!(e -> minimum_liquid_eta < e < ETA_MAX, liquid_seeds)
    unique!(liquid_seeds)

    residual(u) = _bubble_residual(u, cL, minimum_liquid_eta)
    # At the initial liquid density, ideal vapor chemical potentials give
    # rho_v*y_i = rho_l*x_i*exp(mu_i^res). This is only an initial estimate.
    for eL in liquid_seeds
        PL = _peta(cL, eL)
        isfinite(PL) && PL > 0 && _dpdeta(cL, eL) > 0 || continue
        _, mu = _chemical(cL, eL / cL.q[4])
        all(isfinite, mu) || continue
        weights = log.(x) .+ mu
        shift = maximum(weights)
        scaled = exp.(weights .- shift)
        y = scaled ./ sum(scaled)
        all(v -> v > 0, y) || continue
        logratio = shift + log(sum(scaled))
        ratio = exp(clamp(logratio, -600.0, 50.0))
        for factor in (1.0, 0.25, 2.0)
            seed = _bubble_seed(cL, eL, y, factor * ratio)
            seed === nothing && continue
            solution = _newton(residual, seed)
            solution === nothing && continue
            answer = _bubble_result(solution, cL, minimum_liquid_eta)
            answer === nothing || return answer
        end
    end

    # Composition-independent fallback starts preserve permutation symmetry
    # and do not assume which component is more volatile.
    for eL in liquid_seeds
        for y1 in (0.99, 0.9, 0.65, 0.35, 0.1, 0.01)
            y = [y1, 1 - y1]
            for ratio in (0.015, 0.15)
                seed = _bubble_seed(cL, eL, y, ratio)
                seed === nothing && continue
                solution = _newton(residual, seed)
                solution === nothing && continue
                answer = _bubble_result(solution, cL, minimum_liquid_eta)
                answer === nothing || return answer
            end
        end
    end
    return _bubble_failure(x, "no distinct mechanically stable bubble point converged")
end

end