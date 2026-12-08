module PCSAFTModern

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3 * sqrt(2.0))
const ETA_TOP = ETA_MAX * (1 - 1.0e-10)

# Gross's supplied source retains more digits than the printed table.
const ACOEFF = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

const BCOEFF = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675)
)

# A small second-order forward differential algebra. Derivatives are
# actual derivatives, rather than Taylor coefficients. No finite
# differences are used for homogeneous thermodynamic properties.
struct Jet
    v::Float64
    d::Float64
    dd::Float64
end

Jet(v::Real) = Jet(Float64(v), 0.0, 0.0)
Base.zero(::Type{Jet}) = Jet(0.0)
Base.zero(::Jet) = Jet(0.0)
Base.one(::Type{Jet}) = Jet(1.0)
Base.one(::Jet) = Jet(1.0)

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::Jet, b::Real) = a + Jet(b)
Base.:+(a::Real, b::Jet) = Jet(a) + b
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.dd)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a - Jet(b)
Base.:-(a::Real, b::Jet) = Jet(a) - b
Base.:*(a::Jet, b::Jet) = Jet(
    a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.dd * b.v + 2 * a.d * b.d + a.v * b.dd
)
Base.:*(a::Jet, b::Real) = a * Jet(b)
Base.:*(a::Real, b::Jet) = Jet(a) * b

function Base.inv(a::Jet)
    iv = inv(a.v)
    return Jet(iv, -a.d * iv^2, 2 * a.d^2 * iv^3 - a.dd * iv^2)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::Jet) = Jet(a) * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    n == 1 && return a
    return Jet(
        a.v^n,
        n * a.v^(n - 1) * a.d,
        n * a.v^(n - 1) * a.dd + n * (n - 1) * a.v^(n - 2) * a.d^2
    )
end

function Base.exp(a::Jet)
    ev = exp(a.v)
    return Jet(ev, ev * a.d, ev * (a.dd + a.d^2))
end

Base.log(a::Jet) = Jet(log(a.v), a.d / a.v, a.dd / a.v - (a.d / a.v)^2)

function Base.log1p(a::Jet)
    den = 1 + a.v
    return Jet(log1p(a.v), a.d / den, a.dd / den - (a.d / den)^2)
end

function _positive(v, name)
    w = Float64(v)
    isfinite(w) && w > 0 || throw(ArgumentError("$name must be finite and positive"))
    return w
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    w = Float64.(collect(v))
    all(isfinite, w) || throw(ArgumentError("$name must contain finite numbers"))
    return w
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive(T, "temperature in K")
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("all component vectors must have the same length"))
    all(v -> v >= 0, xx) || throw(ArgumentError("mole fractions cannot be negative"))
    sx = sum(xx)
    isfinite(sx) && abs(sx - 1) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-8"))
    xx ./= sx
    for (name, a) in (("m", mm), ("sigma_A", ss), ("epsilon_K", ee))
        all(v -> v > 0, a) || throw(ArgumentError("$name must be positive"))
    end
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be n by n"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            scale = max(1.0, abs(kk[i, j]), abs(kk[j, i]))
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 * scale ||
                throw(ArgumentError("kij must be symmetric"))
            k = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    return temperature, xx, mm, ss, ee, kk
end

function _masses(mass, n)
    a = _vector(mass, "molar_mass_g_mol")
    length(a) == n || throw(DimensionMismatch("molar masses must match components"))
    all(v -> v > 0, a) || throw(ArgumentError("molar masses must be positive"))
    return a
end

# x is deliberately not normalized here: chemical potentials require
# independent composition derivatives before applying the Euler correction.
function _prepare(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1 - 0.12 * exp(-3 * epsilon[i] / T)) for i in 1:n]
    mb = sum(x[i] * m[i] for i in 1:n)
    c = ntuple(j -> (pi / 6) *
        sum(x[i] * m[i] * d[i]^(j - 1) for i in 1:n), 4)
    f1 = 1 - 1 / mb
    f2 = f1 * (1 - 2 / mb)
    ac = [ACOEFF[j][1] + f1 * ACOEFF[j][2] + f2 * ACOEFF[j][3] for j in 1:7]
    bc = [BCOEFF[j][1] + f1 * BCOEFF[j][2] + f2 * BCOEFF[j][3] for j in 1:7]
    s1 = zero(mb + T)
    s2 = zero(mb + T)
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2
        eij = sqrt(epsilon[i]) * sqrt(epsilon[j]) * (1 - kij[i, j])
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        eT = eij / T
        s1 += w * eT
        s2 += w * eT^2
    end
    return (x=x, m=m, d=d, c=c, mbar=mb, a=ac, b=bc, s1=s1, s2=s2)
end

# Reduced residual Helmholtz energy Ares/(N k T).
# Factoring zeta_n = rho_number*c_n removes all zero-density divisions.
function _free(eta, data)
    c0, c1, c2, c3 = data.c
    u = 1 - eta
    b = c2^3 / (c0 * c3^2)
    ahs = 3 * c1 * c2 / (c0 * c3) * eta / u +
          b * eta / u^2 + (b - 1) * log1p(-eta)
    ahc = data.mbar * ahs
    for i in eachindex(data.x)
        q = (data.d[i] / 2) * c2 / c3
        gm1 = eta / u + 3 * q * eta / u^2 + 2 * (q * eta)^2 / u^3
        ahc -= data.x[i] * (data.m[i] - 1) * log1p(gm1)
    end
    i1 = data.a[7]
    i2 = data.b[7]
    for j in 6:-1:1
        i1 = i1 * eta + data.a[j]
        i2 = i2 * eta + data.b[j]
    end
    # A.11 requires the inverse, as documented in Gross's source.
    cdisp = inv(1 + data.mbar * (8 * eta - 2 * eta^2) / u^4 +
        (1 - data.mbar) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (u * (2 - eta))^2)
    rho_number = eta / c3
    adisp = -2 * pi * rho_number * i1 * data.s1 -
        pi * rho_number * data.mbar * cdisp * i2 * data.s2
    return ahc + adisp
end

function _point(T, eta, data)
    f = _free(Jet(eta, 1.0, 0.0), data)
    z = 1 + eta * f.d
    prefactor = R * T / (NUMBER_DENSITY_FACTOR * data.c[4])
    p = prefactor * eta * z
    dp = prefactor * (1 + 2 * eta * f.d + eta^2 * f.dd)
    return (P=p, Z=z, a=f.v, dp=dp)
end

function _spinodal(T, data, left, right, dl)
    for iteration in 1:75
        mid = (left + right) / 2
        dm = _point(T, mid, data).dp
        isfinite(dm) || return nothing
        if dm == 0 || right - left <= 2.0e-14 * max(mid, 1.0e-5)
            return mid
        end
        if signbit(dm) == signbit(dl)
            left = mid
            dl = dm
        else
            right = mid
        end
    end
    return (left + right) / 2
end

# Bracket stationary points first, then invert pressure on each increasing
# interval. This preserves distinct vapor and liquid branches.
function _isotherm(T, data)
    grid = vcat(
        [0.0],
        exp.(range(log(1.0e-14), log(0.02), length=96)),
        collect(range(0.02, ETA_TOP, length=721))
    )
    cuts = [0.0]
    lasteta = grid[1]
    lastdp = _point(T, lasteta, data).dp
    isfinite(lastdp) || return nothing
    for eta in grid[2:end]
        dp = _point(T, eta, data).dp
        isfinite(dp) || return nothing
        if dp == 0
            push!(cuts, eta)
        elseif lastdp != 0 && signbit(dp) != signbit(lastdp)
            root = _spinodal(T, data, lasteta, eta, lastdp)
            root === nothing && return nothing
            push!(cuts, root)
        end
        lasteta, lastdp = eta, dp
    end
    push!(cuts, ETA_TOP)
    sort!(cuts)
    unique!(cuts)
    pressures = [_point(T, e, data).P for e in cuts]
    all(isfinite, pressures) || return nothing
    return (cuts=cuts, pressures=pressures)
end

_pressure_tolerance(P) = max(2.0e-6, 2.0e-9 * P)

function _root_interval(T, P, data, left, right, pl, pr)
    fl, fr = pl - P, pr - P
    fl <= 0 && fr >= 0 || return nothing
    fl == 0 && return left
    fr == 0 && return right
    eta = left + (right - left) * (-fl) / (fr - fl)
    for iteration in 1:110
        pt = _point(T, eta, data)
        f = pt.P - P
        isfinite(f) && isfinite(pt.dp) || return nothing
        abs(f) <= max(1.0e-9, 1.0e-11 * P) && return eta
        if f > 0
            right = eta
        else
            left = eta
        end
        candidate = eta - f / pt.dp
        if !isfinite(candidate) || !(left < candidate < right)
            candidate = (left + right) / 2
        end
        if candidate == eta || candidate == left || candidate == right
            abs(f) <= _pressure_tolerance(P) && return eta
            return nothing
        end
        eta = candidate
    end
    abs(_point(T, eta, data).P - P) <= _pressure_tolerance(P) || return nothing
    return eta
end

function _density_roots(T, P, data, iso=nothing)
    iso === nothing && (iso = _isotherm(T, data))
    iso === nothing && return Float64[]
    roots = Float64[]
    for j in 1:(length(iso.cuts) - 1)
        left, right = iso.cuts[j], iso.cuts[j + 1]
        _point(T, (left + right) / 2, data).dp > 0 || continue
        pl, pr = iso.pressures[j], iso.pressures[j + 1]
        pl <= P <= pr || continue
        eta = _root_interval(T, P, data, left, right, pl, pr)
        eta === nothing && continue
        pt = _point(T, eta, data)
        if eta > 0 && pt.Z > 0 && pt.dp > 0 &&
           abs(pt.P - P) <= _pressure_tolerance(P)
            if isempty(roots) || abs(eta - roots[end]) > 1.0e-12 * max(eta, 1.0e-8)
                push!(roots, eta)
            end
        end
    end
    return roots
end

function _choose_root(T, data, roots, phase)
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    best = first(roots)
    gbest = Inf
    for eta in roots
        pt = _point(T, eta, data)
        g = pt.a + pt.Z - 1 - log(pt.Z)
        if g < gbest
            gbest, best = g, eta
        end
    end
    return best
end

function _basic(T, eta, data, m, sigma, epsilon, kij)
    pt = _point(T, eta, data)
    isfinite(pt.Z) && pt.Z > 0 && isfinite(pt.a) || return nothing
    rho_number = eta / data.c[4]
    n = length(data.x)
    g = pt.a + pt.Z - 1 - log(pt.Z)
    if n == 1
        lnphi = [g]
    else
        dx = zeros(n)
        for k in 1:n
            xj = [Jet(data.x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
            dj = _prepare(T, xj, m, sigma, epsilon, kij)
            dx[k] = _free(rho_number * dj.c[4], dj).d
        end
        weighted = sum(data.x[i] * dx[i] for i in 1:n)
        lnphi = [g + dx[i] - weighted for i in 1:n]
    end
    all(isfinite, lnphi) || return nothing
    return (eta=eta, rho=rho_number / NUMBER_DENSITY_FACTOR,
        P=pt.P, Z=pt.Z, a=pt.a, g=g, lnphi=lnphi, dp=pt.dp)
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, Z=NaN, Ares_J_mol=NaN,
        Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n), converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT pressure and residual Helmholtz energy at fixed
molar density. Zero density returns the exact ideal-gas limit. Negative
calculated pressure is allowed for a specified homogeneous density.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, mm, ss, ee, kk = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    data = _prepare(T, xx, mm, ss, ee, kk)
    eta = rho * NUMBER_DENSITY_FACTOR * data.c[4]
    isfinite(eta) && 0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below pi/(3sqrt(2))"))
    pt = _point(T, eta, data)
    good = all(isfinite, (pt.P, pt.Z, pt.a, pt.dp))
    return (P_Pa=pt.P, Z=pt.Z, Ares_J_mol=R * T * pt.a,
        converged=good, packing_fraction=eta,
        dP_drho_mol_m3=pt.dp * NUMBER_DENSITY_FACTOR * data.c[4],
        mechanically_stable=good && pt.dp > 0,
        message=good ? "evaluated at specified density" : "nonfinite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is "vapor", "liquid", or "stable".
Stable selects the minimum Gibbs energy among mechanically stable
density roots at the specified composition; it is not a flash calculation.

Sres_J_mol_K uses the fixed-temperature, fixed-density ideal reference
used in the supplied public table. Sres_TP_J_mol_K additionally includes
R*log(Z), as in paper equation A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, mm, ss, ee, kk = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure in Pa")
    mass = _masses(molar_mass_g_mol, length(xx))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    data = _prepare(T, xx, mm, ss, ee, kk)
    roots = _density_roots(T, P, data)
    isempty(roots) && return _state_failure(length(xx),
        "no mechanically stable pressure root found within the packing bound")
    eta = _choose_root(T, data, roots, ph)
    basic = _basic(T, eta, data, mm, ss, ee, kk)
    basic === nothing && return _state_failure(length(xx), "nonfinite fugacity result")
    rho_number = eta / data.c[4]
    td = _prepare(Jet(T, 1.0, 0.0), xx, mm, ss, ee, kk)
    aT = _free(rho_number * td.c[4], td).d
    A = R * T * basic.a
    U = -R * T^2 * aT
    H = U + R * T * (basic.Z - 1)
    S = (U - A) / T
    STP = S + R * log(basic.Z)
    G = R * T * basic.g
    all(isfinite, (A, U, H, S, STP, G)) ||
        return _state_failure(length(xx), "nonfinite caloric result")
    return (
        rho_mol_m3=basic.rho,
        rho_kg_m3=basic.rho * sum(xx .* mass) * 1.0e-3,
        P_Pa=P,
        Z=basic.Z,
        Ares_J_mol=A,
        Ures_J_mol=U,
        Hres_J_mol=H,
        Sres_J_mol_K=S,
        Sres_TP_J_mol_K=STP,
        Gres_J_mol=G,
        lnphi=basic.lnphi,
        converged=true,
        packing_fraction=eta,
        pressure_residual_Pa=basic.P - P,
        dP_drho_mol_m3=basic.dp * NUMBER_DENSITY_FACTOR * data.c[4],
        density_root_count=length(roots),
        phase_requested=ph,
        entropy_reference="ideal gas at the same T and molar density",
        message="converged"
    )
end

include("equilibrium.jl")

end