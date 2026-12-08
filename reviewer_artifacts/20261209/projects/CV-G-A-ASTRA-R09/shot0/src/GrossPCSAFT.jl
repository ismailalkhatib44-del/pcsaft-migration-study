module GrossPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, NA

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_UPPER = ETA_MAX * (1.0 - 1.0e-10)
const COMPLEX_STEP = 1.0e-20

# Full precision coefficients supplied with Gross's Fortran implementation.
# Rows correspond to powers 0:6; columns to the three chain-length terms.
const AC = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)

const BC = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675),
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _vector(value, label)
    value isa AbstractVector ||
        throw(ArgumentError("$label must be a vector"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$label must contain real numbers"))
    v = Float64.(collect(value))
    all(isfinite, v) ||
        throw(ArgumentError("$label must contain finite values"))
    return v
end

function _inputs(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("component vectors must have equal lengths"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(v -> v > 0.0, mm) && all(v -> v > 0.0, ss) &&
        all(v -> v > 0.0, ee) ||
        throw(ArgumentError("m, sigma_A, and epsilon_K must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return xx, Parameters(mm, ss, ee, kk)
end

function _masses(mass, n)
    mw = _vector(mass, "molar_mass_g_mol")
    length(mw) == n ||
        throw(DimensionMismatch("molar masses must match the components"))
    all(v -> v > 0.0, mw) ||
        throw(ArgumentError("molar masses must be positive"))
    return mw
end

# This internal function deliberately does NOT normalize x. Independent
# composition derivatives in Eq. A.33 require unconstrained coordinates.
function _context(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
         for i in 1:n]
    mb = sum(x[i] * p.m[i] for i in 1:n)
    q = ntuple(k -> (pi / 6) *
        sum(x[i] * p.m[i] * d[i]^(k - 1) for i in 1:n), 4)
    f1 = (mb - 1) / mb
    f2 = f1 * (mb - 2) / mb
    aa = ntuple(i -> AC[i][1] + f1 * AC[i][2] + f2 * AC[i][3], 7)
    bb = ntuple(i -> BC[i][1] + f1 * BC[i][2] + f2 * BC[i][3], 7)
    s1 = zero(T + mb)
    s2 = zero(T + mb)
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2
        eijT = sqrt(p.epsilon[i] * p.epsilon[j]) *
            (1 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        s1 += weight * eijT
        s2 += weight * eijT^2
    end
    return (T=T, x=x, m=p.m, d=d, mb=mb, q=q,
            aa=aa, bb=bb, s1=s1, s2=s2)
end

function _poly(c, eta)
    value = c[7] + zero(eta)
    for i in 6:-1:1
        value = value * eta + c[i]
    end
    return value
end

# d(eta*I)/deta, without negative powers at zero density.
function _weighted_poly(c, eta)
    value = 7 * c[7] + zero(eta)
    for i in 6:-1:1
        value = value * eta + i * c[i]
    end
    return value
end

# rho is molecular number density in angstrom^-3.
# Algebraic moment ratios remove the apparent zero-density singularities.
function _core(c, rho)
    q0, q1, q2, q3 = c.q
    eta = q3 * rho
    u = 1 - eta
    z2 = q2 * rho
    ahs = 3 * rho * q1 * q2 / (q0 * u) +
        rho * q2^3 / (q0 * q3 * u^2) +
        (q2^3 / (q0 * q3^2) - 1) * log1p(-eta)
    zhs = eta / u +
        3 * rho * q1 * q2 / (q0 * u^2) +
        rho^2 * q2^3 * (3 - eta) / (q0 * u^3)

    achain = zero(eta + c.mb)
    zchain = zero(eta + c.mb)
    for i in eachindex(c.x)
        h = c.d[i] / 2
        hz = h * z2
        gd = eta / u + 3 * hz / u^2 + 2 * hz^2 / u^3
        g = 1 + gd
        rhodg = eta / u^2 +
            3 * hz / u^2 + 6 * hz * eta / u^3 +
            4 * hz^2 / u^3 + 6 * hz^2 * eta / u^4
        weight = c.x[i] * (1 - c.m[i])
        achain += weight * log1p(gd)
        zchain += weight * rhodg / g
    end

    I1 = _poly(c.aa, eta)
    I2 = _poly(c.bb, eta)
    D1 = _weighted_poly(c.aa, eta)
    D2 = _weighted_poly(c.bb, eta)
    # Corrected Eq. A.11: reciprocal of the entire bracket.
    C1 = inv(1 + c.mb * (8 * eta - 2 * eta^2) / u^4 +
        (1 - c.mb) * (20 * eta - 27 * eta^2 +
        12 * eta^3 - 2 * eta^4) / (u * (2 - eta))^2)
    C2 = -C1^2 * (
        c.mb * (-4 * eta^2 + 20 * eta + 8) / u^5 +
        (1 - c.mb) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (u * (2 - eta))^3)

    adisp = -2 * pi * rho * I1 * c.s1 -
        pi * rho * c.mb * C1 * I2 * c.s2
    zdisp = -2 * pi * rho * D1 * c.s1 -
        pi * rho * c.mb * c.s2 * (C1 * D2 + C2 * eta * I2)
    a = c.mb * ahs + achain + adisp
    Z = 1 + c.mb * zhs + zchain + zdisp
    return (a=a, Z=Z)
end

function _peta(c, eta)
    rho = eta / c.q[4]
    z = _core(c, rho).Z
    return R * c.T * rho * z / NUMBER_DENSITY_FACTOR
end

_dpeta(c, eta) =
    imag(_peta(c, eta + im * COMPLEX_STEP)) / COMPLEX_STEP

function _bisect(f, a, b)
    fa = f(a)
    fb = f(b)
    isfinite(fa) && isfinite(fb) ||
        throw(ErrorException("nonfinite EOS value while bracketing"))
    fa == 0 && return a
    fb == 0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ArgumentError("root is not bracketed"))
    for iteration in 1:120
        mid = a + (b - a) / 2
        (mid == a || mid == b) && return mid
        fm = f(mid)
        isfinite(fm) ||
            throw(ErrorException("nonfinite EOS value during bisection"))
        fm == 0 && return mid
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
    end
    return a + (b - a) / 2
end

# Locate stationary pressures first, then solve on monotone intervals.
# The logarithmic section resolves dilute behavior; the linear section
# resolves liquid branches. No Newton iterate can jump between branches.
const DENSITY_GRID = vcat(
    [0.0],
    exp.(collect(range(-32.0, log(0.02), length=96))),
    collect(range(0.02, ETA_UPPER, length=769)),
)

function _density_roots(c, pressure)
    cuts = Float64[0.0, ETA_UPPER]
    previous_eta = DENSITY_GRID[1]
    previous_d = _dpeta(c, previous_eta)
    isfinite(previous_d) ||
        throw(ErrorException("nonfinite pressure derivative"))
    for eta in DENSITY_GRID[2:end]
        d = _dpeta(c, eta)
        isfinite(d) || throw(ErrorException("nonfinite pressure derivative"))
        if previous_d == 0.0
            push!(cuts, previous_eta)
        elseif d == 0.0
            push!(cuts, eta)
        elseif signbit(previous_d) != signbit(d)
            push!(cuts, _bisect(e -> _dpeta(c, e), previous_eta, eta))
        end
        previous_eta, previous_d = eta, d
    end
    sort!(unique!(cuts))
    roots = Float64[]
    f(e) = _peta(c, e) - pressure
    for i in 1:(length(cuts) - 1)
        a, b = cuts[i], cuts[i + 1]
        fa, fb = f(a), f(b)
        isfinite(fa) && isfinite(fb) ||
            throw(ErrorException("nonfinite pressure during root search"))
        if fa == 0.0
            push!(roots, a)
        end
        if fb == 0.0
            push!(roots, b)
        elseif fa != 0.0 && signbit(fa) != signbit(fb)
            push!(roots, _bisect(f, a, b))
        end
    end
    sort!(roots)
    result = Float64[]
    for e in roots
        if e > 0.0 && e < ETA_MAX && _dpeta(c, e) > 0.0
            if isempty(result) ||
                    abs(e - result[end]) > 1.0e-9 * max(e, 1.0e-14)
                push!(result, e)
            end
        end
    end
    return result
end

# Residual chemical potentials divided by RT. These remain defined when
# an intermediate coexistence iterate has negative pressure.
function _chemical(c, p, eta)
    rho = eta / c.q[4]
    out = _core(c, rho)
    n = length(c.x)
    if n == 1
        mu = [out.a + out.Z - 1]
    else
        ax = zeros(n)
        for i in 1:n
            xc = ComplexF64.(c.x)
            xc[i] += im * COMPLEX_STEP
            cc = _context(c.T, xc, p)
            ax[i] = imag(_core(cc, rho).a) / COMPLEX_STEP
        end
        common = out.a + out.Z - 1 - sum(c.x .* ax)
        mu = common .+ ax
    end
    return (a=out.a, Z=out.Z, mu=mu)
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
        lnphi=fill(NaN, n), converged=false, message=message,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at specified molar density.
Returns total Z, pressure in Pa, and residual Helmholtz energy in J/mol.
Zero density is supported by its analytic ideal-gas limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _context(T, xx, p)
    rho_number = rho * NUMBER_DENSITY_FACTOR
    eta = rho_number * c.q[4]
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the model domain"))
    out = _core(c, rho_number)
    pressure = rho * R * T * out.Z
    energy = R * T * out.a
    ok = all(isfinite, (pressure, out.Z, energy))
    return (P_Pa=pressure, Z=out.Z, Ares_J_mol=energy,
            eta=eta, converged=ok,
            message=ok ? "evaluated" : "nonfinite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. Phase is "vapor", "liquid", or "stable".
The first two select the lowest/highest mechanically stable density.
"stable" minimizes Gibbs energy among homogeneous roots at the given x.

Sres_J_mol_K uses the fixed-density ideal-gas reference of the supplied
public table. Sres_TP_J_mol_K supplies the fixed-pressure reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    pressure = _positive(P_Pa, "pressure")
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    mw = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _context(T, xx, p)
    roots = _density_roots(c, pressure)
    isempty(roots) &&
        return _state_failure(length(xx), "no mechanically stable density root")
    eta = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        values = map(roots) do e
            o = _core(c, e / c.q[4])
            o.Z > 0 ? o.a + o.Z - 1 - log(o.Z) : Inf
        end
        roots[argmin(values)]
    end

    rho_number = eta / c.q[4]
    rho = rho_number / NUMBER_DENSITY_FACTOR
    out = _chemical(c, p, eta)
    out.Z > 0 ||
        return _state_failure(length(xx), "density root has nonpositive Z")
    pc = rho * R * T * out.Z
    if abs(pc - pressure) > max(1.0e-6, 1.0e-9 * pressure)
        return _state_failure(length(xx), "density residual did not converge")
    end

    # Temperature derivative at constant molecular density and composition.
    tc = _context(T + im * COMPLEX_STEP, xx, p)
    aT = imag(_core(tc, rho_number).a) / COMPLEX_STEP
    A = R * T * out.a
    H = R * T * (-T * aT + out.Z - 1)
    SV = R * (-T * aT - out.a)
    SP = SV + R * log(out.Z)
    G = R * T * (out.a + out.Z - 1 - log(out.Z))
    lnphi = out.mu .- log(out.Z)
    finite = all(isfinite, (rho, out.Z, A, H, SV, SP, G)) &&
        all(isfinite, lnphi)
    finite ||
        return _state_failure(length(xx), "nonfinite thermodynamic property")
    return (
        rho_mol_m3=rho,
        rho_kg_m3=rho * sum(xx .* mw) / 1000,
        Z=out.Z, Ares_J_mol=A, Hres_J_mol=H,
        Sres_J_mol_K=SV, Sres_TP_J_mol_K=SP, Gres_J_mol=G,
        lnphi=lnphi, eta=eta, P_Pa=pc,
        pressure_residual=(pc - pressure) / pressure,
        phase=ph, density_root_count=length(roots),
        converged=true, message="converged",
    )
end

# Stable logistic evaluation retaining small fractions in either component.
function _binary_fractions(w)
    if w >= 0
        z = exp(-w)
        return [1 / (1 + z), z / (1 + z)]
    else
        z = exp(w)
        return [z / (1 + z), 1 / (1 + z)]
    end
end

_maxabs(x) = maximum(abs, x)

# Unknowns: log(eta_liquid), log(eta_vapor), and, for a binary,
# log(y1/y2). The equations use chemical potentials at fixed density:
# log(rho*x_i) + mu_i^res/(RT). This avoids log(P) at intermediate
# iterates and does not require repeatedly switching pressure roots.
function _coexistence_residual(u, liquid, p)
    n = length(liquid.x)
    all(isfinite, u) || return nothing
    if u[1] <= -680 || u[2] <= -680 ||
            u[1] >= log(ETA_UPPER) || u[2] >= log(ETA_UPPER)
        return nothing
    end
    if n == 2 && abs(u[3]) > 650
        return nothing
    end
    el, ev = exp(u[1]), exp(u[2])
    y = n == 1 ? [1.0] : _binary_fractions(u[3])
    vapor = n == 1 ? liquid : _context(liquid.T, y, p)
    rl = el / (liquid.q[4] * NUMBER_DENSITY_FACTOR)
    rv = ev / (vapor.q[4] * NUMBER_DENSITY_FACTOR)
    isfinite(rl) && isfinite(rv) && rv > 0 ||
        return nothing
    # Exclude the continuum of identical-phase solutions.
    rl > rv * (1 + 1.0e-5) || return nothing
    cl = _chemical(liquid, p, el)
    cv = _chemical(vapor, p, ev)
    pl = rl * R * liquid.T * cl.Z
    pv = rv * R * liquid.T * cv.Z
    f = zeros(n + 1)
    f[1] = 10 * (el * cl.Z -
        ev * cv.Z * liquid.q[4] / vapor.q[4])
    lr = log(rl) - log(rv)
    for i in 1:n
        f[i + 1] = lr + log(liquid.x[i]) - log(y[i]) +
            cl.mu[i] - cv.mu[i]
    end
    all(isfinite, f) || return nothing
    return (
        f=f, eta_liquid=el, eta_vapor=ev,
        liquid=liquid, vapor=vapor, cl=cl, cv=cv,
        rho_liquid=rl, rho_vapor=rv,
        pressure_liquid=pl, pressure_vapor=pv, y=y,
    )
end

function _solve_coexistence(start, liquid, p)
    u = copy(start)
    n = length(u)
    current = _coexistence_residual(u, liquid, p)
    current === nothing && return nothing
    for iteration in 1:120
        oldnorm = _maxabs(current.f)
        oldnorm < 2.0e-10 &&
            return merge(current, (iterations=iteration,))
        J = zeros(n, n)
        for j in 1:n
            h = 1.0e-5
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            plus = _coexistence_residual(up, liquid, p)
            minus = _coexistence_residual(um, liquid, p)
            if plus !== nothing && minus !== nothing
                J[:, j] .= (plus.f .- minus.f) ./ (2 * h)
            elseif plus !== nothing
                J[:, j] .= (plus.f .- current.f) ./ h
            elseif minus !== nothing
                J[:, j] .= (current.f .- minus.f) ./ h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        accepted = false
        for damping in (0.0, 1.0e-6, 1.0e-3, 0.1, 10.0)
            step = try
                if damping == 0.0
                    -(J \ current.f)
                else
                    -((transpose(J) * J + damping * I) \
                        (transpose(J) * current.f))
                end
            catch
                nothing
            end
            step === nothing && continue
            all(isfinite, step) || continue
            largest = _maxabs(step)
            if largest > 3.0
                step .*= 3.0 / largest
            end
            for shrink in 0:19
                fraction = 2.0^(-shrink)
                trial_u = u .+ fraction .* step
                trial = _coexistence_residual(trial_u, liquid, p)
                trial === nothing && continue
                trialnorm = _maxabs(trial.f)
                if trialnorm < oldnorm * (1 - 1.0e-4 * fraction) ||
                        trialnorm < 2.0e-10
                    u = trial_u
                    current = trial
                    accepted = true
                    break
                end
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _valid_coexistence(s)
    s === nothing && return false
    pl, pv = s.pressure_liquid, s.pressure_vapor
    isfinite(pl) && isfinite(pv) && pl > 0 && pv > 0 ||
        return false
    pressure = (pl + pv) / 2
    abs(pl - pv) <= 1.0e-7 * pressure || return false
    _maxabs(s.f[2:end]) <= 1.0e-7 || return false
    s.rho_liquid > s.rho_vapor * (1 + 1.0e-4) || return false
    _dpeta(s.liquid, s.eta_liquid) > 0 || return false
    _dpeta(s.vapor, s.eta_vapor) > 0 || return false

    # Verify the intended liquid and vapor branches independently.
    lr = _density_roots(s.liquid, pressure)
    vr = _density_roots(s.vapor, pressure)
    isempty(lr) && return false
    isempty(vr) && return false
    abs(last(lr) - s.eta_liquid) <= 1.0e-5 * s.eta_liquid ||
        return false
    abs(first(vr) - s.eta_vapor) <= 1.0e-5 * s.eta_vapor ||
        return false
    return true
end

function _bubble_failure(n, message)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary bubble point with explicit component parameters.
Returns pressure, normalized vapor composition, both molar densities,
and a convergence flag. Pure fluids and binary endpoints are also accepted.
No identical-density or mechanically unstable solution is accepted.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    original_x, original_p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    mw = _masses(molar_mass_g_mol, length(original_x))
    active = findall(v -> v > 0.0, original_x)
    x = original_x[active]
    p = Parameters(
        original_p.m[active], original_p.sigma[active],
        original_p.epsilon[active], original_p.kij[active, active],
    )
    liquid = _context(T, x, p)
    n = length(x)

    # At nearly zero pressure a liquid root gives an EOS-derived
    # ideal-vapor fugacity seed; this also handles supercritical solutes.
    natural_pressure = R * T /
        (liquid.q[4] * NUMBER_DENSITY_FACTOR)
    low_roots = _density_roots(liquid, natural_pressure * 1.0e-7)
    base = !isempty(low_roots) && last(low_roots) > 0.05 ?
        last(low_roots) : 0.35
    liquid_seeds = unique([base, 0.25, 0.35, 0.45, 0.55])

    for el in liquid_seeds
        chem = _chemical(liquid, p, el)
        weights = log.(x) .+ chem.mu
        all(isfinite, weights) || continue
        top = maximum(weights)
        logsum = top + log(sum(exp.(weights .- top)))
        yi = exp.(weights .- logsum)
        yi ./= sum(yi)
        yseeds = if n == 1
            [[1.0]]
        else
            first_y = clamp(yi[1], 1.0e-12, 1 - 1.0e-12)
            toward_x = (first_y + x[1]) / 2
            enriched = first_y >= x[1] ? 0.98 : 0.02
            [[first_y, 1 - first_y],
             [toward_x, 1 - toward_x],
             [enriched, 1 - enriched]]
        end
        for y in yseeds
            vapor = _context(T, y, p)
            upper_vapor = min(0.22, 0.65 * el *
                vapor.q[4] / liquid.q[4])
            upper_vapor > 0 || continue
            for factor in (1.0, 0.4, 2.0)
                logev = log(el) + log(vapor.q[4] / liquid.q[4]) +
                    logsum + log(factor)
                logev = clamp(logev, -650.0, log(upper_vapor))
                start = n == 1 ?
                    [log(el), logev] :
                    [log(el), logev, log(y[1]) - log(y[2])]
                solution = _solve_coexistence(start, liquid, p)
                _valid_coexistence(solution) || continue
                yfull = zeros(length(original_x))
                yfull[active] .= solution.y
                yfull ./= sum(yfull)
                pressure = (solution.pressure_liquid +
                    solution.pressure_vapor) / 2
                return (
                    P_Pa=pressure, y_vapor=yfull,
                    rho_liquid_mol_m3=solution.rho_liquid,
                    rho_vapor_mol_m3=solution.rho_vapor,
                    rho_liquid_kg_m3=solution.rho_liquid *
                        sum(original_x .* mw) / 1000,
                    rho_vapor_kg_m3=solution.rho_vapor *
                        sum(yfull .* mw) / 1000,
                    pressure_residual_liquid=
                        (solution.pressure_liquid - pressure) / pressure,
                    pressure_residual_vapor=
                        (solution.pressure_vapor - pressure) / pressure,
                    log_fugacity_residual=copy(solution.f[2:end]),
                    iterations=solution.iterations,
                    converged=true, message="converged",
                )
            end
        end
    end
    return _bubble_failure(length(original_x),
        "no distinct stable liquid/vapor solution found; " *
        "the temperature may exceed the bubble envelope")
end

end