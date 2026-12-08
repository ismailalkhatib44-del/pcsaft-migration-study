module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.022e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.7405

const A0 = [
    0.9105631445, 0.6361281449, 2.6861347891,
   -26.547362491, 97.759208784, -159.59154087,
    91.297774084
]
const A1 = [
   -0.3084016918, 0.1860531159, -2.5030047259,
    21.419793629, -65.255885330, 83.318680481,
   -33.746922930
]
const A2 = [
   -0.0906148351, 0.4527842806, 0.5962700728,
   -1.7241829131, -4.1302112531, 13.776631870,
   -8.6728470368
]
const B0 = [
    0.7240946941, 2.2382791861, -4.0025849485,
   -21.003576815, 26.855641363, 206.55133841,
   -355.60235612
]
const B1 = [
   -0.5755498075, 0.6995095521, 3.8925673390,
   -17.215471648, 192.67226447, -161.82646165,
   -165.20769346
]
const B2 = [
    0.0976883116, -0.2557574982, -9.1558561530,
    20.642075974, -38.804430052, 93.626774077,
   -29.666905585
]

struct Dual
    v::Float64
    d::Float64
end

Dual(x::Real) = Dual(Float64(x), 0.0)
Dual(x::Real, dx::Real) = Dual(Float64(x), Float64(dx))

Base.convert(::Type{Dual}, x::Real) = Dual(x)
Base.promote_rule(::Type{Dual}, ::Type{<:Real}) = Dual
Base.zero(::Type{Dual}) = Dual(0.0, 0.0)
Base.one(::Type{Dual}) = Dual(1.0, 0.0)

Base.:+(a::Dual, b::Dual) = Dual(a.v + b.v, a.d + b.d)
Base.:+(a::Dual, b::Real) = Dual(a.v + b, a.d)
Base.:+(a::Real, b::Dual) = Dual(a + b.v, b.d)

Base.:-(a::Dual, b::Dual) = Dual(a.v - b.v, a.d - b.d)
Base.:-(a::Dual, b::Real) = Dual(a.v - b, a.d)
Base.:-(a::Real, b::Dual) = Dual(a - b.v, -b.d)
Base.:-(a::Dual) = Dual(-a.v, -a.d)

Base.:*(a::Dual, b::Dual) = Dual(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::Dual, b::Real) = Dual(a.v * b, a.d * b)
Base.:*(a::Real, b::Dual) = Dual(a * b.v, a * b.d)

Base.:/(a::Dual, b::Dual) = Dual(
    a.v / b.v,
    (a.d * b.v - a.v * b.d) / (b.v * b.v)
)
Base.:/(a::Dual, b::Real) = Dual(a.v / b, a.d / b)
Base.:/(a::Real, b::Dual) = Dual(
    a / b.v,
    -a * b.d / (b.v * b.v)
)

function Base.:^(a::Dual, n::Integer)
    n == 0 && return one(Dual)
    if n < 0
        return one(Dual) / (a ^ (-n))
    end
    result = one(Dual)
    base = a
    k = n
    while k > 0
        if isodd(k)
            result *= base
        end
        base *= base
        k >>= 1
    end
    return result
end

Base.exp(a::Dual) = begin
    e = exp(a.v)
    Dual(e, e * a.d)
end

Base.log(a::Dual) = Dual(log(a.v), a.d / a.v)

_value(x::Dual) = x.v
_value(x::Real) = Float64(x)
_derivative(x::Dual) = x.d
_derivative(x::Real) = 0.0

function _as_float_vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    out = Float64.(v)
    all(isfinite, out) || throw(ArgumentError("$name must contain finite values"))
    return out
end

function _validate_common(T, x, m, sigma, epsilon, kij; molar_mass=nothing)
    isfinite(T) && T > 0 || throw(ArgumentError("temperature must be positive"))
    xf = _as_float_vector(x, "composition")
    mf = _as_float_vector(m, "m")
    sf = _as_float_vector(sigma, "sigma_A")
    ef = _as_float_vector(epsilon, "epsilon_K")

    n = length(xf)
    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mf) == n || throw(ArgumentError("m has the wrong length"))
    length(sf) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ef) == n || throw(ArgumentError("epsilon_K has the wrong length"))

    all(v -> v >= 0.0, xf) || throw(ArgumentError("composition entries must be nonnegative"))
    sumx = sum(xf)
    sumx > 0.0 || throw(ArgumentError("composition must contain a positive amount"))
    abs(sumx - 1.0) <= 1.0e-7 ||
        throw(ArgumentError("composition must be sum-normalized"))
    xf ./= sumx

    all(v -> v > 0.0, mf) || throw(ArgumentError("m values must be positive"))
    all(v -> v > 0.0, sf) || throw(ArgumentError("sigma_A values must be positive"))
    all(v -> v > 0.0, ef) || throw(ArgumentError("epsilon_K values must be positive"))

    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    kf = Float64.(kij)
    all(isfinite, kf) || throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kf[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij diagonal entries must be zero"))
        for j in 1:n
            abs(kf[i, j] - kf[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    if molar_mass !== nothing
        mm = _as_float_vector(molar_mass, "molar_mass_g_mol")
        length(mm) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
        all(v -> v > 0.0, mm) ||
            throw(ArgumentError("molar masses must be positive"))
        return xf, mf, sf, ef, kf, mm
    end

    return xf, mf, sf, ef, kf
end

function _diameters(T, sigma, epsilon)
    return [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
            for i in eachindex(sigma)]
end

function _moments(rho, x, m, d)
    return [
        (pi / 6.0) * rho * sum(x[i] * m[i] * d[i]^n for i in eachindex(x))
        for n in 0:3
    ]
end

function _hard_sphere_a(z)
    z0, z1, z2, z3 = z
    one_minus = 1.0 - z3
    return (
        3.0 * z1 * z2 / one_minus +
        z2^3 / (z3 * one_minus^2) +
        (z2^3 / z3^2 - z0) * log(one_minus)
    ) / z0
end

function _hard_sphere_z(z)
    z0, z1, z2, z3 = z
    one_minus = 1.0 - z3
    return (
        z3 / one_minus +
        3.0 * z1 * z2 / (z0 * one_minus^2) +
        z2^3 * (3.0 - z3) / (z0 * one_minus^3)
    )
end

function _g_diag(d, z2, z3)
    q = 0.5 * d
    return (
        1.0 / (1.0 - z3) +
        q * 3.0 * z2 / (1.0 - z3)^2 +
        q^2 * 2.0 * z2^2 / (1.0 - z3)^3
    )
end

function _dg_diag_drho(d, z2, z3, rho)
    dz2 = z2 / rho
    dz3 = z3 / rho
    q = 0.5 * d
    return (
        dz3 / (1.0 - z3)^2 +
        q * (
            3.0 * dz2 / (1.0 - z3)^2 +
            6.0 * z2 * dz3 / (1.0 - z3)^3
        ) +
        q^2 * (
            4.0 * z2 * dz2 / (1.0 - z3)^3 +
            6.0 * z2^2 * dz3 / (1.0 - z3)^4
        )
    )
end

function _hard_chain_z(z, x, m, d, rho)
    zhs = _hard_sphere_z(z)
    chain = zero(zhs)
    for i in eachindex(x)
        g = _g_diag(d[i], z[3], z[4])
        dg = _dg_diag_drho(d[i], z[3], z[4], rho)
        chain += x[i] * (m[i] - 1.0) * rho * dg / g
    end
    return sum(x[i] * m[i] for i in eachindex(x)) * zhs - chain
end

function _hard_chain_a(z, x, m, d)
    ahs = _hard_sphere_a(z)
    mbar = sum(x[i] * m[i] for i in eachindex(x))
    chain = zero(ahs)
    for i in eachindex(x)
        chain += x[i] * (m[i] - 1.0) *
                 log(_g_diag(d[i], z[3], z[4]))
    end
    return mbar * ahs - chain
end

function _coefficient_a(i, mbar)
    return A0[i + 1] +
           (mbar - 1.0) / mbar * A1[i + 1] +
           (mbar - 1.0) / mbar * (mbar - 2.0) / mbar * A2[i + 1]
end

function _coefficient_b(i, mbar)
    return B0[i + 1] +
           (mbar - 1.0) / mbar * B1[i + 1] +
           (mbar - 1.0) / mbar * (mbar - 2.0) / mbar * B2[i + 1]
end

function _series_values(eta, mbar)
    i1 = zero(eta)
    i2 = zero(eta)
    di1 = zero(eta)
    di2 = zero(eta)
    for i in 0:6
        ai = _coefficient_a(i, mbar)
        bi = _coefficient_b(i, mbar)
        i1 += ai * eta^i
        i2 += bi * eta^i
        di1 += ai * (i + 1) * eta^i
        di2 += bi * (i + 1) * eta^i
    end
    return i1, i2, di1, di2
end

function _c1_c2(eta, mbar)
    f1 = (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4
    f2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         ((1.0 - eta) * (2.0 - eta))^2
    c1 = 1.0 / (1.0 + mbar * f1 + (1.0 - mbar) * f2)

    df1 = (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5
    df2 = (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          ((1.0 - eta) * (2.0 - eta))^3
    c2 = -c1^2 * (mbar * df1 + (1.0 - mbar) * df2)
    return c1, c2
end

function _dispersion_moments(T, x, m, sigma, epsilon, kij)
    q1 = zero(T)
    q2 = zero(T)
    n = length(x)
    for i in 1:n
        for j in 1:n
            sij = 0.5 * (sigma[i] + sigma[j])
            eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            weight = x[i] * x[j] * m[i] * m[j] * sij^3
            q1 += weight * (eij / T)
            q2 += weight * (eij / T)^2
        end
    end
    return q1, q2
end

function _core(T, rho, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    z = _moments(rho, x, m, d)
    mbar = sum(x[i] * m[i] for i in eachindex(x))

    ahc = _hard_chain_a(z, x, m, d)
    zhc = _hard_chain_z(z, x, m, d, rho)

    eta = z[4]
    i1, i2, di1, di2 = _series_values(eta, mbar)
    c1, c2 = _c1_c2(eta, mbar)
    q1, q2 = _dispersion_moments(T, x, m, sigma, epsilon, kij)

    adisp = -2.0 * pi * rho * i1 * q1 -
            pi * rho * mbar * c1 * i2 * q2

    zdisp = -2.0 * pi * rho * di1 * q1 -
            pi * rho * mbar * (c1 * di2 + c2 * eta * i2) * q2

    return (
        a = ahc + adisp,
        z = 1.0 + zhc + zdisp,
        ahc = ahc,
        adisp = adisp,
        zhc = zhc,
        zdisp = zdisp,
        d = d,
        zeta = z,
        mbar = mbar
    )
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, a, z)
    n = length(x)
    partials = zeros(n)
    for k in 1:n
        xd = Vector{Any}(undef, n)
        for j in 1:n
            xd[j] = Dual(x[j], j == k ? 1.0 : 0.0)
        end
        ck = _core(T, rho, xd, m, sigma, epsilon, kij)
        partials[k] = _derivative(ck.a)
    end

    correction = sum(x[j] * partials[j] for j in 1:n)
    out = zeros(n)
    for k in 1:n
        mu = a + (z - 1.0) + partials[k] - correction
        out[k] = mu - log(z)
    end
    return out
end

function _rho_to_angstrom_density(rho_mol_m3)
    return rho_mol_m3 * N_A / ANGSTROM3_PER_M3
end

function _angstrom_to_molar_density(rho_angstrom3)
    return rho_angstrom3 * ANGSTROM3_PER_M3 / N_A
end

function _maximum_density(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    denom = (pi / 6.0) * sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    return ETA_MAX / denom * ANGSTROM3_PER_M3 / N_A
end

function _pressure_at_density(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    rhoa = _rho_to_angstrom_density(rho_mol_m3)
    c = _core(T, rhoa, x, m, sigma, epsilon, kij)
    return _value(c.z) * rho_mol_m3 * R * T
end

function _state_at_density(T, rho_mol_m3, x, m, sigma, epsilon, kij, molar_mass)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0.0 || return nothing
    rhoa = _rho_to_angstrom_density(rho_mol_m3)
    base = _core(T, rhoa, x, m, sigma, epsilon, kij)
    a = _value(base.a)
    z = _value(base.z)
    isfinite(a) && isfinite(z) && z > 0.0 || return nothing

    td = _core(Dual(T, 1.0), rhoa, x, m, sigma, epsilon, kij)
    at = _derivative(td.a)

    lnphi = _lnphi(T, rhoa, x, m, sigma, epsilon, kij, a, z)
    all(isfinite, lnphi) || return nothing

    ares = R * T * a
    hres = R * T * ((z - 1.0) - T * at)
    sres = R * (log(z) - a - T * at)
    pressure = z * rho_mol_m3 * R * T
    gres = R * T * (a + z - 1.0 - log(z))

    return (
        rho_mol_m3 = rho_mol_m3,
        P_Pa = pressure,
        Z = z,
        ares = a,
        Ares_J_mol = ares,
        Hres_J_mol = hres,
        Sres_J_mol_K = sres,
        Gres_J_mol = gres,
        lnphi = lnphi
    )
end

function _bisect_root(T, target, lo, hi, x, m, sigma, epsilon, kij)
    flo = (lo == 0.0 ? -target :
           _pressure_at_density(T, lo, x, m, sigma, epsilon, kij) - target)
    fhi = _pressure_at_density(T, hi, x, m, sigma, epsilon, kij) - target
    flo * fhi <= 0.0 || return NaN

    for _ in 1:120
        mid = 0.5 * (lo + hi)
        fmid = _pressure_at_density(T, mid, x, m, sigma, epsilon, kij) - target
        if abs(fmid) <= 1.0e-10 * max(target, 1.0) ||
           abs(hi - lo) <= 1.0e-11 * max(mid, 1.0)
            return mid
        end
        if flo * fmid <= 0.0
            hi = mid
            fhi = fmid
        else
            lo = mid
            flo = fmid
        end
    end
    return 0.5 * (lo + hi)
end

function _density_roots(T, target, x, m, sigma, epsilon, kij)
    target > 0.0 || return Float64[]
    rhomax = _maximum_density(T, x, m, sigma, epsilon)
    isfinite(rhomax) && rhomax > 0.0 || return Float64[]

    nscan = 360
    densities = [0.0]
    for i in 1:nscan
        exponent = (i - 1) / (nscan - 1)
        push!(densities, 1.0e-18 * (rhomax / 1.0e-18)^exponent)
    end

    roots = Float64[]
    previous = densities[1]
    fprevious = -target

    for current in densities[2:end]
        fcurrent = _pressure_at_density(
            T, current, x, m, sigma, epsilon, kij
        ) - target

        if fcurrent == 0.0
            push!(roots, current)
        elseif fprevious * fcurrent < 0.0
            root = _bisect_root(
                T, target, previous, current, x, m, sigma, epsilon, kij
            )
            isfinite(root) && root > 0.0 && push!(roots, root)
        end

        previous = current
        fprevious = fcurrent
    end

    sort!(roots)
    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) > 1.0e-7 * max(root, 1.0)
            push!(unique_roots, root)
        end
    end
    return unique_roots
end

function _state_at_pressure(T, P, x, m, sigma, epsilon, kij, molar_mass, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    states = Any[]
    for rho in roots
        st = _state_at_density(
            T, rho, x, m, sigma, epsilon, kij, molar_mass
        )
        st !== nothing && push!(states, st)
    end
    isempty(states) && return nothing

    selected = if phase == "vapor"
        argmin([s.rho_mol_m3 for s in states])
    elseif phase == "liquid"
        argmax([s.rho_mol_m3 for s in states])
    else
        argmin([s.Gres_J_mol for s in states])
    end
    return states[selected]
end

function _state_failure(n)
    return (
        rho_mol_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        phi = fill(NaN, n),
        lnphi = fill(NaN, n),
        converged = false
    )
end

function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    xf, mf, sf, ef, kf = _validate_common(
        T_K, x, m, sigma_A, epsilon_K, kij
    )
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be positive"))

    if rho >= _maximum_density(T, xf, mf, sf, ef)
        return (
            P_Pa = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            converged = false
        )
    end

    rhoa = _rho_to_angstrom_density(rho)
    c = _core(T, rhoa, xf, mf, sf, ef, kf)
    a = _value(c.a)
    z = _value(c.z)
    ok = isfinite(a) && isfinite(z) && z > 0.0

    return (
        P_Pa = ok ? z * rho * R * T : NaN,
        Z = ok ? z : NaN,
        Ares_J_mol = ok ? R * T * a : NaN,
        converged = ok
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase
)
    xf, mf, sf, ef, kf, mm = _validate_common(
        T_K, x, m, sigma_A, epsilon_K, kij;
        molar_mass = molar_mass_g_mol
    )
    T = Float64(T_K)
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be positive"))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    st = _state_at_pressure(T, P, xf, mf, sf, ef, kf, mm, ph)
    st === nothing && return _state_failure(length(xf))

    phi = exp.(st.lnphi)
    return (
        rho_mol_m3 = st.rho_mol_m3,
        P_Pa = st.P_Pa,
        Z = st.Z,
        Ares_J_mol = st.Ares_J_mol,
        Hres_J_mol = st.Hres_J_mol,
        Sres_J_mol_K = st.Sres_J_mol_K,
        phi = phi,
        lnphi = st.lnphi,
        converged = true
    )
end

function _logistic(v)
    if v >= 40.0
        return 1.0 - exp(-v)
    elseif v <= -40.0
        return exp(v)
    end
    return 1.0 / (1.0 + exp(-v))
end

function _logit(y)
    return log(y / (1.0 - y))
end

function _bubble_residual(
    T, P, y1, xl, m, sigma, epsilon, molar_mass, kij
)
    y1 > 0.0 && y1 < 1.0 || return nothing
    y = [y1, 1.0 - y1]

    liquid = _state_at_pressure(
        T, P, xl, m, sigma, epsilon, kij, molar_mass, "liquid"
    )
    vapor = _state_at_pressure(
        T, P, y, m, sigma, epsilon, kij, molar_mass, "vapor"
    )
    liquid === nothing && return nothing
    vapor === nothing && return nothing

    residual = [
        log(xl[i]) + liquid.lnphi[i] -
        log(y[i]) - vapor.lnphi[i]
        for i in 1:2
    ]
    all(isfinite, residual) || return nothing

    return (
        residual = residual,
        liquid = liquid,
        vapor = vapor
    )
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
)
    xf, mf, sf, ef, kf, mm = _validate_common(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass = molar_mass_g_mol
    )
    length(xf) == 2 || throw(ArgumentError("bubble_point requires two components"))
    all(v -> v > 0.0, xf) ||
        throw(ArgumentError("bubble_point requires an interior liquid composition"))

    T = Float64(T_K)
    pressure_guesses = [1.0e3, 1.0e4, 1.0e5, 1.0e6,
                        1.0e7, 1.0e8, 1.0e9, 1.0e10]
    y_guesses = unique(vcat([xf[1]], [0.05, 0.2, 0.5, 0.8, 0.95]))

    for p0 in pressure_guesses
        for y0 in y_guesses
            u = log(p0)
            v = _logit(clamp(y0, 1.0e-8, 1.0 - 1.0e-8))
            current = _bubble_residual(
                T, exp(u), _logistic(v), xf, mf, sf, ef, mm, kf
            )
            current === nothing && continue

            for _ in 1:70
                r = current.residual
                normr = maximum(abs.(r))
                if normr < 1.0e-8
                    return (
                        P_Pa = exp(u),
                        y_vapor = [_logistic(v), 1.0 - _logistic(v)],
                        rho_liquid_mol_m3 = current.liquid.rho_mol_m3,
                        rho_vapor_mol_m3 = current.vapor.rho_mol_m3,
                        converged = true
                    )
                end

                du = 1.0e-4
                dv = 1.0e-4
                rp = _bubble_residual(
                    T, exp(u + du), _logistic(v), xf,
                    mf, sf, ef, mm, kf
                )
                rm = _bubble_residual(
                    T, exp(u - du), _logistic(v), xf,
                    mf, sf, ef, mm, kf
                )
                sp = _bubble_residual(
                    T, exp(u), _logistic(v + dv), xf,
                    mf, sf, ef, mm, kf
                )
                sm = _bubble_residual(
                    T, exp(u), _logistic(v - dv), xf,
                    mf, sf, ef, mm, kf
                )

                (rp === nothing || rm === nothing ||
                 sp === nothing || sm === nothing) && break

                j11 = (rp.residual[1] - rm.residual[1]) / (2.0 * du)
                j21 = (rp.residual[2] - rm.residual[2]) / (2.0 * du)
                j12 = (sp.residual[1] - sm.residual[1]) / (2.0 * dv)
                j22 = (sp.residual[2] - sm.residual[2]) / (2.0 * dv)

                det = j11 * j22 - j12 * j21
                isfinite(det) && abs(det) > 1.0e-14 || break

                step_u = (-r[1] * j22 + r[2] * j12) / det
                step_v = (-j11 * r[2] + j21 * r[1]) / det
                isfinite(step_u) && isfinite(step_v) || break

                accepted = false
                for damping in (1.0, 0.5, 0.25, 0.125, 0.0625,
                                0.03125, 0.015625)
                    un = u + damping * step_u
                    vn = v + damping * step_v
                    un = clamp(un, log(1.0e-6), log(1.0e14))
                    vn = clamp(vn, -35.0, 35.0)
                    candidate = _bubble_residual(
                        T, exp(un), _logistic(vn), xf,
                        mf, sf, ef, mm, kf
                    )
                    if candidate !== nothing &&
                       maximum(abs.(candidate.residual)) < normr
                        u = un
                        v = vn
                        current = candidate
                        accepted = true
                        break
                    end
                end
                accepted || break
            end
        end
    end

    return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

end