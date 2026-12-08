module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO, BOLTZMANN

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const BOLTZMANN = R / AVOGADRO
const ANGSTROM3_M3 = 1.0e-30
const NUMBER_DENSITY_FACTOR = AVOGADRO * ANGSTROM3_M3
const ETA_MAX = pi / (3 * sqrt(2.0))
const ETA_LIMIT = ETA_MAX * (1 - 1.0e-12)
const COMPLEX_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1. Tuple position is polynomial order + 1.
const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084,
)
const A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930,
)
const A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368,
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612,
)
const B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346,
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585,
)

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    result = Float64(value)
    isfinite(result) && result > 0 ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    return result
end

function _vector(value, name)
    value isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(collect(value))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain only finite numbers"))
    return result
end

function _parameters(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    all(v -> v >= 0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0 && abs(sx - 1) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-10"))
    xx ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("all component vectors must have the same length"))
    all(v -> v > 0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0, ee) ||
        throw(ArgumentError("epsilon/k must be positive"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions n by n"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain only finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return (x=xx, m=mm, sigma=ss, epsilon=ee, kij=kk)
end

function _masses(mass, n)
    result = _vector(mass, "molar_mass_g_mol")
    length(result) == n ||
        throw(ArgumentError("molar mass vector has the wrong length"))
    all(v -> v > 0, result) ||
        throw(ArgumentError("molar masses must be positive"))
    return result
end

# This kernel deliberately accepts complex T or independent complex mole
# fractions. Public input validation and normalization happen outside it.
function _context(T, x, p)
    n = length(p.m)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
         for i in 1:n]
    moments = ntuple(j -> sum(x[i] * p.m[i] * d[i]^(j - 1)
                              for i in 1:n), 4)
    mbar, M1, M2, M3 = moments
    f1 = (mbar - 1) / mbar
    f2 = f1 * (mbar - 2) / mbar
    ai = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bi = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)

    S1 = zero(mbar + T)
    S2 = zero(mbar + T)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) * (1 - p.kij[i, j])
        factor = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        reduced_energy = eij / T
        S1 += factor * reduced_energy
        S2 += factor * reduced_energy^2
    end

    packing = (pi / 6) * NUMBER_DENSITY_FACTOR * M3
    return (
        mbar=mbar,
        d=d,
        w=[x[i] * (p.m[i] - 1) for i in 1:n],
        q12=M1 * M2 / (mbar * M3),
        q3=M2^3 / (mbar * M3^2),
        z2ratio=M2 / M3,
        ai=ai, bi=bi, S1=S1, S2=S2,
        packing=packing,
        number_per_eta=6 / (pi * M3),
        pressure_scale=R * T / packing,
    )
end

function _check_context(c)
    values = (c.mbar, c.q12, c.q3, c.z2ratio, c.S1, c.S2,
              c.packing, c.number_per_eta, c.pressure_scale)
    all(isfinite, values) && c.packing > 0 && c.pressure_scale > 0 ||
        throw(DomainError(values, "parameters exceed the numerical range of the EOS"))
    return c
end

# Return I and d(eta*I)/deta using Horner evaluation.
function _polynomial(coefficients, eta)
    value = coefficients[7] + zero(eta)
    derivative = zero(value)
    for j in 6:-1:1
        derivative = derivative * eta + value
        value = value * eta + coefficients[j]
    end
    return value, value + eta * derivative
end

# Reduced molar residual Helmholtz energy and total compressibility factor.
# Moment ratios avoid removable singularities at zero density.
function _at_eta(c, eta)
    u = 1 - eta
    u2 = u * u
    u3 = u2 * u
    u4 = u3 * u
    z2 = eta * c.z2ratio

    ahs = 3 * c.q12 * eta / u +
          c.q3 * eta / u2 +
          (c.q3 - 1) * log1p(-eta)
    zhs = eta / u +
          3 * c.q12 * eta / u2 +
          c.q3 * eta^2 * (3 - eta) / u3

    chain_a = zero(eta + c.mbar)
    chain_z = zero(chain_a)
    for i in eachindex(c.d)
        q = c.d[i] / 2
        gm1 = eta / u + 3 * q * z2 / u2 + 2 * q^2 * z2^2 / u3
        density_dg = eta / u2 +
            q * (3 * z2 / u2 + 6 * z2 * eta / u3) +
            q^2 * (4 * z2^2 / u3 + 6 * z2^2 * eta / u4)
        chain_a += c.w[i] * log1p(gm1)
        chain_z += c.w[i] * density_dg / (1 + gm1)
    end
    ahc = c.mbar * ahs - chain_a
    zhc = c.mbar * zhs - chain_z

    v = 2 - eta
    C1 = inv(1 +
        c.mbar * (8 * eta - 2 * eta^2) / u4 +
        (1 - c.mbar) *
        (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) / (u2 * v^2))
    C2 = -C1^2 * (
        c.mbar * (-4 * eta^2 + 20 * eta + 8) / (u4 * u) +
        (1 - c.mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (u3 * v^3))

    I1, J1 = _polynomial(c.ai, eta)
    I2, J2 = _polynomial(c.bi, eta)
    number_density = eta * c.number_per_eta
    adisp = -2 * pi * number_density * I1 * c.S1 -
        pi * number_density * c.mbar * C1 * I2 * c.S2
    zdisp = -2 * pi * number_density * J1 * c.S1 -
        pi * number_density * c.mbar *
        (C1 * J2 + C2 * eta * I2) * c.S2

    return (a=ahc + adisp, Z=1 + zhc + zdisp, eta=eta)
end

function _at_density(T, rho, x, p)
    c = _context(T, x, p)
    return _at_eta(c, c.packing * rho)
end

_pressure(c, eta) = c.pressure_scale * eta * _at_eta(c, eta).Z

# Differentiation is analytic complex-step evaluation, not differencing
# nearly equal pressures. All functions on this path are holomorphic.
function _pressure_slope(c, eta)
    z = _at_eta(c, complex(eta, COMPLEX_STEP)).Z
    return c.pressure_scale * (real(z) + eta * imag(z) / COMPLEX_STEP)
end

struct Branch
    lo::Float64
    hi::Float64
    pl::Float64
    ph::Float64
end

struct Isotherm{C}
    context::C
    branches::Vector{Branch}
end

const ETA_GRID = sort!(unique(vcat(
    [0.0],
    exp.(range(log(1.0e-12), log(0.03); length=90)),
    collect(range(0.0001, ETA_LIMIT; length=420)),
)))

function _stationary_point(c, lo, hi, flo)
    for iteration in 1:75
        mid = (lo + hi) / 2
        fm = _pressure_slope(c, mid)
        isfinite(fm) || return NaN
        if fm == 0 || hi - lo < 2.0e-14
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2
end

# Locate spinodals, then retain increasing pressure intervals. Partitioning
# at spinodals avoids losing two density roots close to an extremal pressure.
function _isotherm(c)
    cuts = Float64[0.0]
    previous_eta = ETA_GRID[1]
    previous_slope = _pressure_slope(c, previous_eta)
    for j in 2:length(ETA_GRID)
        eta = ETA_GRID[j]
        slope = _pressure_slope(c, eta)
        isfinite(slope) ||
            throw(DomainError(eta, "nonfinite pressure derivative"))
        if slope == 0
            push!(cuts, eta)
        elseif previous_slope != 0 && signbit(slope) != signbit(previous_slope)
            stationary = _stationary_point(c, previous_eta, eta, previous_slope)
            isfinite(stationary) && push!(cuts, stationary)
        end
        previous_eta, previous_slope = eta, slope
    end
    push!(cuts, ETA_LIMIT)
    sort!(cuts)

    distinct = Float64[cuts[1]]
    for eta in cuts[2:end]
        eta - distinct[end] > 5.0e-14 && push!(distinct, eta)
    end
    branches = Branch[]
    for j in 1:(length(distinct) - 1)
        lo, hi = distinct[j], distinct[j + 1]
        if _pressure_slope(c, (lo + hi) / 2) > 0
            pl, ph = _pressure(c, lo), _pressure(c, hi)
            if isfinite(pl) && isfinite(ph) && ph > pl
                push!(branches, Branch(lo, hi, pl, ph))
            end
        end
    end
    return Isotherm(c, branches)
end

# Safeguarded Newton iteration on one mechanically stable interval.
function _density_root(c, P, b::Branch)
    b.pl <= P <= b.ph || return NaN
    lo, hi = b.lo, b.hi
    eta = P / c.pressure_scale
    if !(lo < eta < hi)
        eta = (lo + hi) / 2
    end
    best_eta = eta
    best_error = Inf
    tolerance = max(1.0e-8, 2.0e-11 * P)

    for iteration in 1:100
        residual = _pressure(c, eta) - P
        isfinite(residual) || return NaN
        err = abs(residual)
        if err < best_error
            best_error, best_eta = err, eta
        end
        if err <= tolerance && _pressure_slope(c, eta) > 0
            return eta
        end

        if residual > 0
            hi = eta
        else
            lo = eta
        end
        slope = _pressure_slope(c, eta)
        next_eta = isfinite(slope) && slope > 0 ? eta - residual / slope : NaN
        if !(lo < next_eta < hi) || abs(next_eta - eta) > 0.8 * (hi - lo)
            next_eta = (lo + hi) / 2
        end
        next_eta == eta && break
        eta = next_eta
    end

    if best_error <= max(1.0e-6, 2.0e-9 * P) &&
       _pressure_slope(c, best_eta) > 0
        return best_eta
    end
    return NaN
end

function _density_roots(iso, P)
    roots = Float64[]
    for branch in iso.branches
        eta = _density_root(iso.context, P, branch)
        if isfinite(eta)
            if isempty(roots) ||
               abs(eta - roots[end]) > 1.0e-10 * max(eta, 1.0e-4)
                push!(roots, eta)
            end
        end
    end
    return roots
end

function _lnphi(T, rho, x, p, c)
    state = _at_eta(c, rho * c.packing)
    a, Z = state.a, state.Z
    Z > 0 || throw(DomainError(Z, "fugacity requires positive pressure"))
    if length(x) == 1
        return [a + Z - 1 - log(Z)]
    end

    derivatives = zeros(length(x))
    for i in eachindex(x)
        xc = complex.(x)
        xc[i] += complex(0.0, COMPLEX_STEP)
        derivatives[i] = imag(_at_density(T, rho, xc, p).a) / COMPLEX_STEP
    end
    weighted = sum(x .* derivatives)
    return [a + Z - 1 + derivatives[i] - weighted - log(Z)
            for i in eachindex(x)]
end

function _failed_state(n, message)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_PT_J_mol_K=NaN, lnphi=fill(NaN, n),
        converged=false, message=message,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at a specified molar density. Zero density
returns the ideal-gas limit. Negative EOS pressures are retained: a supplied
density need not represent an equilibrium or mechanically stable state.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("molar density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    p = _parameters(x, m, sigma_A, epsilon_K, kij)
    c = _check_context(_context(T, p.x, p))
    eta = c.packing * rho
    0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below pi/(3*sqrt(2))"))
    state = _at_eta(c, eta)
    P = rho * R * T * state.Z
    A = R * T * state.a
    ok = all(isfinite, (P, state.Z, A))
    return (
        P_Pa=P, Z=state.Z, Ares_J_mol=A, eta=eta,
        converged=ok,
        message=ok ? "evaluated" : "nonfinite EOS result",
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase="stable")

Find a mechanically stable density root. "vapor" selects the lowest density,
"liquid" the highest, and "stable" the least Gibbs energy among these
homogeneous roots at the supplied composition.

Sres_J_mol_K uses the fixed-temperature, fixed-density ideal-gas reference
of the supplied public table. Sres_PT_J_mol_K uses the fixed-T,P reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase="stable")
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    phase isa AbstractString &&
        phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = _parameters(x, m, sigma_A, epsilon_K, kij)
    mass = _masses(molar_mass_g_mol, length(p.x))
    c = _check_context(_context(T, p.x, p))
    roots = _density_roots(_isotherm(c), P)
    isempty(roots) &&
        return _failed_state(length(p.x), "no converged stable density root in the packing domain")

    index = 1
    if phase == "liquid"
        index = length(roots)
    elseif phase == "stable"
        gibbs = [begin
            st = _at_eta(c, eta)
            st.a + st.Z - 1 - log(st.Z)
        end for eta in roots]
        index = argmin(gibbs)
    end

    eta = roots[index]
    rho = eta / c.packing
    st = _at_eta(c, eta)
    lnphi = _lnphi(T, rho, p.x, p, c)
    h = COMPLEX_STEP * max(T, 1.0)
    aT = imag(_at_density(complex(T, h), rho, p.x, p).a) / h

    A = R * T * st.a
    H = R * T * (-T * aT + st.Z - 1)
    Sv = R * (-st.a - T * aT)
    Sp = Sv + R * log(st.Z)
    actual_pressure = rho * R * T * st.Z
    pressure_error = actual_pressure - P
    ok = all(isfinite, (rho, st.Z, A, H, Sv, Sp)) &&
         all(isfinite, lnphi) &&
         abs(pressure_error) <= max(2.0e-6, 5.0e-9 * P)

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * sum(p.x .* mass) * 1.0e-3,
        Z=st.Z, Ares_J_mol=A, Hres_J_mol=H,
        Sres_J_mol_K=Sv, Sres_PT_J_mol_K=Sp,
        lnphi=lnphi, converged=ok,
        P_Pa=actual_pressure, eta=eta,
        pressure_error_Pa=pressure_error,
        root_count=length(roots), phase=String(phase),
        message=ok ? "converged" : "property or pressure closure failure",
    )
end

_softplus(z) = max(z, 0.0) + log1p(exp(-abs(z)))

function _logadd(a, b)
    largest = max(a, b)
    return largest + log(exp(a - largest) + exp(b - largest))
end

function _failed_bubble(message; attempts=0)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message, attempts=attempts,
    )
end

function _pure_coexistence_at(iso, P)
    length(iso.branches) >= 2 || return nothing
    c = iso.context
    ev = _density_root(c, P, first(iso.branches))
    el = _density_root(c, P, last(iso.branches))
    isfinite(ev) && isfinite(el) && el > ev * (1 + 1.0e-5) ||
        return nothing
    vl = _at_eta(c, el)
    vv = _at_eta(c, ev)
    vl.Z > 0 && vv.Z > 0 || return nothing
    residual = vl.a + vl.Z - 1 - log(vl.Z) -
               (vv.a + vv.Z - 1 - log(vv.Z))
    isfinite(residual) || return nothing
    return (
        P=P, el=el, ev=ev, residual=residual,
        rhol=el / c.packing, rhov=ev / c.packing,
    )
end

function _saturation(T, p)
    iso = _isotherm(_check_context(_context(T, p.x, p)))
    length(iso.branches) >= 2 || return nothing
    vapor = first(iso.branches)
    liquid = last(iso.branches)
    lower = max(0.0, vapor.pl, liquid.pl)
    upper = min(vapor.ph, liquid.ph)
    upper > lower && upper > 0 || return nothing

    width = upper - lower
    low = lower > 0 ? lower + 1.0e-8 * width :
          max(upper * 1.0e-12, iso.context.pressure_scale * 1.0e-15)
    high = upper - 1.0e-8 * width
    0 < low < high || return nothing
    previous = nothing
    previous_logp = NaN

    for lp in range(log(low), log(high); length=80)
        current = _pure_coexistence_at(iso, exp(lp))
        current === nothing && continue
        abs(current.residual) < 2.0e-9 && return current
        if previous !== nothing &&
           signbit(current.residual) != signbit(previous.residual)
            a, b = previous_logp, lp
            fa = previous.residual
            for iteration in 1:90
                middle = (a + b) / 2
                trial = _pure_coexistence_at(iso, exp(middle))
                trial === nothing && return nothing
                abs(trial.residual) < 2.0e-9 && return trial
                if signbit(trial.residual) == signbit(fa)
                    a, fa = middle, trial.residual
                else
                    b = middle
                end
            end
            return nothing
        end
        previous, previous_logp = current, lp
    end
    return nothing
end

# Variables are log(P) and log(y1/y2). The branch restrictions prevent a
# vanished vapor root from being silently replaced with a liquid root.
function _bubble_evaluation(T, p, liquid_iso, lp, q)
    isfinite(lp) && isfinite(q) && -700 < lp < 700 && abs(q) < 650 ||
        return nothing
    P = exp(lp)
    logy = [-_softplus(-q), -_softplus(q)]
    y = exp.(logy)
    y ./= sum(y)
    cL = liquid_iso.context
    isempty(liquid_iso.branches) && return nothing
    el = _density_root(cL, P, last(liquid_iso.branches))
    isfinite(el) || return nothing

    cV = _context(T, y, p)
    vapor_iso = _isotherm(cV)
    isempty(vapor_iso.branches) && return nothing
    ev = _density_root(cV, P, first(vapor_iso.branches))
    isfinite(ev) || return nothing
    rhol, rhov = el / cL.packing, ev / cV.packing
    # Exclude the homogeneous solution, which also satisfies fugacity equality.
    rhol > rhov * (1 + 1.0e-5) || return nothing

    lnL = _lnphi(T, rhol, p.x, p, cL)
    lnV = _lnphi(T, rhov, y, p, cV)
    f1 = log(p.x[1]) + lnL[1] - logy[1] - lnV[1]
    f2 = log(p.x[2]) + lnL[2] - logy[2] - lnV[2]
    isfinite(f1) && isfinite(f2) || return nothing
    return (
        P=P, y=y, F=(f1, f2), rhol=rhol, rhov=rhov,
        el=el, ev=ev, lnL=lnL, lnV=lnV,
    )
end

function _bubble_newton(T, p, liquid_iso, lp, q)
    current = _bubble_evaluation(T, p, liquid_iso, lp, q)
    current === nothing && return nothing
    for iteration in 1:55
        f1, f2 = current.F
        if max(abs(f1), abs(f2)) < 2.0e-8
            return merge(current, (iterations=iteration,))
        end
        merit = f1^2 + f2^2

        # These derivatives include re-solving the density on the same branch.
        J = zeros(2, 2)
        step = 2.0e-4
        for column in 1:2
            dlp = column == 1 ? step : 0.0
            dq = column == 2 ? step : 0.0
            plus = _bubble_evaluation(T, p, liquid_iso, lp + dlp, q + dq)
            minus = _bubble_evaluation(T, p, liquid_iso, lp - dlp, q - dq)
            if plus !== nothing && minus !== nothing
                for row in 1:2
                    J[row, column] = (plus.F[row] - minus.F[row]) / (2 * step)
                end
            elseif plus !== nothing
                for row in 1:2
                    J[row, column] = (plus.F[row] - current.F[row]) / step
                end
            elseif minus !== nothing
                for row in 1:2
                    J[row, column] = (current.F[row] - minus.F[row]) / step
                end
            else
                return nothing
            end
        end

        determinant = J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1]
        threshold = 1.0e-11 *
            max(abs(J[1, 1] * J[2, 2]), abs(J[1, 2] * J[2, 1]), 1.0e-12)
        if isfinite(determinant) && abs(determinant) > threshold
            dl = (-f1 * J[2, 2] + J[1, 2] * f2) / determinant
            dq = (J[2, 1] * f1 - J[1, 1] * f2) / determinant
        else
            # Successive-substitution direction when the Newton matrix is ill-conditioned.
            dl = (f1 + f2) / 2
            dq = f1 - f2
        end
        isfinite(dl) && isfinite(dq) || return nothing
        limiter = max(1.0, abs(dl) / 2, abs(dq) / 4)
        dl /= limiter
        dq /= limiter

        accepted = false
        damping = 1.0
        for search_iteration in 1:15
            trial = _bubble_evaluation(T, p, liquid_iso,
                                       lp + damping * dl, q + damping * dq)
            if trial !== nothing
                trial_merit = trial.F[1]^2 + trial.F[2]^2
                if trial_merit < merit * (1 - 1.0e-4 * damping)
                    lp += damping * dl
                    q += damping * dq
                    current = trial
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

function _add_seed!(seeds, lp, q)
    isfinite(lp) && isfinite(q) && -700 < lp < 700 && abs(q) < 650 ||
        return
    for old in seeds
        if abs(old[1] - lp) < 0.05 && abs(old[2] - q) < 0.05
            return
        end
    end
    push!(seeds, (Float64(lp), Float64(q)))
    return
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid fugacity equality. Returns a distinct
liquid/vapor solution or converged=false. Pure-composition endpoints are
handled by a pure-fluid saturation calculation. No critical-property
database, named-component correlations, or reference-state lookup is used.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    p = _parameters(x_liquid, m, sigma_A, epsilon_K, kij)
    length(p.x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _masses(molar_mass_g_mol, 2)

    if p.x[1] == 0 || p.x[2] == 0
        active = p.x[1] > 0 ? 1 : 2
        pure = _parameters([1.0], [p.m[active]], [p.sigma[active]],
                           [p.epsilon[active]], zeros(1, 1))
        sat = _saturation(T, pure)
        sat === nothing &&
            return _failed_bubble("no distinct pure-fluid saturation solution")
        return (
            P_Pa=sat.P, y_vapor=copy(p.x),
            rho_liquid_mol_m3=sat.rhol,
            rho_vapor_mol_m3=sat.rhov,
            converged=true, message="converged pure-composition endpoint",
            fugacity_log_residual=abs(sat.residual),
        )
    end

    cL = _check_context(_context(T, p.x, p))
    liquid_iso = _isotherm(cL)
    isempty(liquid_iso.branches) &&
        return _failed_bubble("no mechanically stable liquid interval")
    branch = last(liquid_iso.branches)

    lower = max(0.0, branch.pl)
    upper = min(branch.ph, 10 * cL.pressure_scale)
    margin = max(1.0e-7 * abs(lower), 1.0e-9 * cL.pressure_scale)
    low = max(cL.pressure_scale * 1.0e-8, lower + margin)
    high = upper - max(1.0e-8 * abs(upper), margin)
    0 < low < high ||
        return _failed_bubble("no usable pressure interval for bubble search")

    pressures = exp.(range(log(low), log(high); length=22))
    seeds = Tuple{Float64, Float64}[]
    logx = log.(p.x)

    # Liquid fugacities with an ideal-vapor first estimate supply
    # parameterized pressure and composition seeds.
    for P in pressures
        el = _density_root(cL, P, branch)
        isfinite(el) || continue
        rho = el / cL.packing
        lnL = _lnphi(T, rho, p.x, p, cL)
        weights = logx .+ lnL
        if all(isfinite, weights)
            total = _logadd(weights[1], weights[2])
            q = weights[1] - weights[2]
            _add_seed!(seeds, log(P) + total, q)
            _add_seed!(seeds, log(P), q)
        end
    end

    # Additional enrichment seeds cover either ordering of volatility and
    # mixtures whose liquid isotherm has only one increasing interval.
    qx = logx[1] - logx[2]
    for j in (5, 10, 15, 20, 22), shift in (-4.0, 4.0)
        _add_seed!(seeds, log(pressures[j]), qx + shift)
    end

    attempts = 0
    for (lp, q) in seeds
        attempts += 1
        solution = _bubble_newton(T, p, liquid_iso, lp, q)
        if solution !== nothing
            # Re-evaluate both pressure closures before marking convergence.
            liquid_pressure = evaluate_pressure(
                T, solution.rhol, p.x, p.m, p.sigma, p.epsilon, p.kij)
            vapor_pressure = evaluate_pressure(
                T, solution.rhov, solution.y, p.m, p.sigma, p.epsilon, p.kij)
            error = max(abs(liquid_pressure.P_Pa - solution.P),
                        abs(vapor_pressure.P_Pa - solution.P))
            closure = error <= max(3.0e-6, 1.0e-8 * solution.P)
            if closure && liquid_pressure.converged && vapor_pressure.converged
                return (
                    P_Pa=solution.P, y_vapor=copy(solution.y),
                    rho_liquid_mol_m3=solution.rhol,
                    rho_vapor_mol_m3=solution.rhov,
                    converged=true, message="converged",
                    fugacity_log_residual=max(abs(solution.F[1]), abs(solution.F[2])),
                    pressure_error_Pa=error,
                    iterations=solution.iterations, attempts=attempts,
                )
            end
        end
    end
    return _failed_bubble(
        "no distinct bubble solution converged; a two-phase solution may be absent",
        attempts=attempts)
end

end