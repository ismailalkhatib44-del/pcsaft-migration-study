module GrossPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A, K_B

const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_LIMIT = ETA_MAX * (1.0 - 1.0e-9)

# Full-precision coefficients from Gross's supplied PERTPAR routine.
# The multipliers on the b rows are part of their definition, not
# additional multipliers on the polynomial at evaluation time.
const A0 = (
    0.91056314451539, 0.63612814494991, 2.68613478913903,
    -26.5473624914884, 97.7592087835073, -159.591540865600,
    91.2977740839123
)
const A1 = (
    -0.30840169182720, 0.18605311591713, -2.50300472586548,
    21.4197936296668, -65.2558853303492, 83.3186804808856,
    -33.7469229297323
)
const A2 = (
    -0.09061483509767, 0.45278428063920, 0.59627007280101,
    -1.72418291311787, -4.13021125311661, 13.7766318697211,
    -8.67284703679646
)
const B0 = (
    0.72409469413165, 2.0 * 1.11913959304690,
    3.0 * -1.33419498282114, 4.0 * -5.25089420371162,
    5.0 * 5.37112827253230, 6.0 * 34.4252230677698,
    7.0 * -50.8003365888685
)
const B1 = (
    -0.57554980753450, 2.0 * 0.34975477607218,
    3.0 * 1.29752244631769, 4.0 * -4.30386791194303,
    5.0 * 38.5344528930499, 6.0 * -26.9710769414608,
    7.0 * -23.6010990650801
)
const B2 = (
    0.09768831158356, 2.0 * -0.12787874908050,
    3.0 * -3.05195205099107, 4.0 * 5.16051899359931,
    5.0 * -7.76088601041257, 6.0 * 15.6044623461691,
    7.0 * -4.23812936930675
)

# A small forward differential type. Its independent variables are T,
# molecular number density, and the unconstrained mole fractions.
# All thermodynamic derivatives therefore come from the same Helmholtz
# expression, without numerical differencing of caloric properties.
struct _Dual
    v::Float64
    g::Vector{Float64}
end

Base.zero(a::_Dual) = _Dual(0.0, zeros(length(a.g)))
Base.:+(a::_Dual, b::_Dual) = _Dual(a.v + b.v, a.g + b.g)
Base.:+(a::_Dual, b::Real) = _Dual(a.v + Float64(b), a.g)
Base.:+(a::Real, b::_Dual) = b + a
Base.:-(a::_Dual) = _Dual(-a.v, -a.g)
Base.:-(a::_Dual, b::_Dual) = _Dual(a.v - b.v, a.g - b.g)
Base.:-(a::_Dual, b::Real) = _Dual(a.v - Float64(b), a.g)
Base.:-(a::Real, b::_Dual) = _Dual(Float64(a) - b.v, -b.g)
Base.:*(a::_Dual, b::_Dual) =
    _Dual(a.v * b.v, a.g .* b.v .+ b.g .* a.v)
Base.:*(a::_Dual, b::Real) = _Dual(a.v * Float64(b), a.g .* Float64(b))
Base.:*(a::Real, b::_Dual) = b * a
Base.:/(a::_Dual, b::_Dual) =
    _Dual(a.v / b.v, (a.g .- (a.v / b.v) .* b.g) ./ b.v)
Base.:/(a::_Dual, b::Real) = _Dual(a.v / Float64(b), a.g ./ Float64(b))
Base.:/(a::Real, b::_Dual) =
    _Dual(Float64(a) / b.v, b.g .* (-Float64(a) / (b.v * b.v)))

function Base.:^(a::_Dual, n::Integer)
    n == 0 && return _Dual(1.0, zeros(length(a.g)))
    n == 1 && return a
    return _Dual(a.v^n, a.g .* (n * a.v^(n - 1)))
end

Base.exp(a::_Dual) = _Dual(exp(a.v), a.g .* exp(a.v))
Base.log(a::_Dual) = _Dual(log(a.v), a.g ./ a.v)
Base.log1p(a::_Dual) = _Dual(log1p(a.v), a.g ./ (1.0 + a.v))

function _seed(v, j, n)
    g = zeros(n)
    g[j] = 1.0
    return _Dual(Float64(v), g)
end

function _real(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    z = Float64(v)
    isfinite(z) || throw(ArgumentError("$name must be finite"))
    return z
end

function _positive(v, name)
    z = _real(v, name)
    z > 0.0 || throw(ArgumentError("$name must be positive"))
    return z
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    return [_real(z, name) for z in v]
end

function _validate(T, x, m, sigma, epsilon, kij; masses=nothing)
    temperature = _positive(T, "T_K")
    mv = _vector(m, "m")
    n = length(mv)
    1 <= n <= 2 || throw(ArgumentError("one or two components are required"))
    xv = _vector(x, "x")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    all(length(v) == n for v in (xv, sv, ev)) ||
        throw(ArgumentError("component vectors must have identical lengths"))
    all(z > 0.0 for z in mv) || throw(ArgumentError("m must be positive"))
    all(z > 0.0 for z in sv) ||
        throw(ArgumentError("sigma_A must be positive"))
    all(z >= 0.0 for z in ev) ||
        throw(ArgumentError("epsilon_K must be nonnegative"))
    all(z >= 0.0 for z in xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    isapprox(sx, 1.0; rtol=1.0e-8, atol=1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    kv = [_real(kij[i, j], "kij") for i in 1:n, j in 1:n]
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kv[i, j], kv[j, i]; rtol=1.0e-12, atol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            kmean = (kv[i, j] + kv[j, i]) / 2.0
            kv[i, j] = kmean
            kv[j, i] = kmean
        end
    end

    mass = masses === nothing ? nothing : _vector(masses, "molar_mass_g_mol")
    if mass !== nothing
        length(mass) == n ||
            throw(ArgumentError("molar masses must match the component count"))
        all(z > 0.0 for z in mass) ||
            throw(ArgumentError("molar masses must be positive"))
    end
    return (
        T=temperature, x=xv, m=mv, sigma=sv, epsilon=ev,
        kij=kv, masses=mass
    )
end

function _terms(T, x, m, sigma, epsilon, kij)
    n = length(m)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in 1:n]
    firstweight = x[1] * m[1]
    mbar = firstweight
    c0 = firstweight
    c1 = firstweight * d[1]
    c2 = firstweight * d[1]^2
    c3 = firstweight * d[1]^3
    for i in 2:n
        w = x[i] * m[i]
        mbar = mbar + w
        c0 = c0 + w
        c1 = c1 + w * d[i]
        c2 = c2 + w * d[i]^2
        c3 = c3 + w * d[i]^3
    end
    c0 = (pi / 6.0) * c0
    c1 = (pi / 6.0) * c1
    c2 = (pi / 6.0) * c2
    c3 = (pi / 6.0) * c3

    f = 1.0 - 1.0 / mbar
    g = f * (1.0 - 2.0 / mbar)
    a = [A0[j] + f * A1[j] + g * A2[j] for j in 1:7]
    b = [B0[j] + f * B1[j] + g * B2[j] for j in 1:7]
    order1 = zero(mbar)
    order2 = zero(mbar)
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2.0
        eij = (1.0 - kij[i, j]) * sqrt(epsilon[i] * epsilon[j])
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        reducedenergy = eij / T
        order1 = order1 + weight * reducedenergy
        order2 = order2 + weight * reducedenergy^2
    end
    return (
        x=x, m=m, d=d, mbar=mbar, c0=c0, c1=c1, c2=c2, c3=c3,
        a=a, b=b, order1=order1, order2=order2
    )
end

function _poly(c, eta)
    result = c[7]
    for j in 6:-1:1
        result = result * eta + c[j]
    end
    return result
end

# Reduced residual Helmholtz energy Ares/(N k T).
# Moment ratios remove all divisions by density from the hard-sphere
# expression, giving a regular zero-density limit.
function _helmholtz(rho_number_A3, q)
    eta = rho_number_A3 * q.c3
    s = 1.0 - eta
    r12 = q.c1 * q.c2 / (q.c0 * q.c3)
    r3 = q.c2^3 / (q.c0 * q.c3^2)
    ahs = 3.0 * r12 * eta / s +
          r3 * eta / s^2 + (r3 - 1.0) * log1p(-eta)
    ahc = q.mbar * ahs
    for i in eachindex(q.m)
        h = (q.d[i] / 2.0) * q.c2 / q.c3
        gm1 = eta / s + 3.0 * h * eta / s^2 +
              2.0 * (h * eta)^2 / s^3
        ahc = ahc + q.x[i] * (1.0 - q.m[i]) * log1p(gm1)
    end
    i1 = _poly(q.a, eta)
    i2 = _poly(q.b, eta)
    c1 = 1.0 / (
        1.0 + q.mbar * (8.0 * eta - 2.0 * eta^2) / s^4 +
        (1.0 - q.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (s * (2.0 - eta))^2
    )
    adisp = -2.0 * pi * rho_number_A3 * i1 * q.order1 -
            pi * rho_number_A3 * q.mbar * c1 * i2 * q.order2
    return ahc + adisp
end

# Pressure and its analytic derivative with respect to packing fraction.
# These equations are the density derivatives of _helmholtz.
function _mechanical(eta, T, q)
    s = 1.0 - eta
    r12 = q.c1 * q.c2 / (q.c0 * q.c3)
    r3 = q.c2^3 / (q.c0 * q.c3^2)
    zhc = q.mbar * (
        eta / s + 3.0 * eta * r12 / s^2 +
        eta^2 * r3 * (3.0 - eta) / s^3
    )
    dzhc = q.mbar * (
        1.0 / s^2 + 3.0 * r12 * (1.0 + eta) / s^3 +
        6.0 * eta * r3 / s^4
    )
    for i in eachindex(q.m)
        h = (q.d[i] / 2.0) * q.c2 / q.c3
        gij = 1.0 / s + 3.0 * h * eta / s^2 +
              2.0 * h^2 * eta^2 / s^3
        gp = 1.0 / s^2 + 3.0 * h * (1.0 + eta) / s^3 +
             h^2 * eta * (4.0 + 2.0 * eta) / s^4
        gpp = 2.0 / s^3 + 6.0 * h * (2.0 + eta) / s^4 +
              4.0 * h^2 * (1.0 + 4.0 * eta + eta^2) / s^5
        w = q.x[i] * (1.0 - q.m[i])
        zhc += w * eta * gp / gij
        dzhc += w * (gp / gij + eta * gpp / gij -
                     eta * (gp / gij)^2)
    end

    i2 = _poly(q.b, eta)
    ed1 = 0.0
    ed2 = 0.0
    ed1second = 0.0
    ed2second = 0.0
    power = 1.0
    for j in 0:6
        ed1 += (j + 1) * q.a[j + 1] * power
        ed2 += (j + 1) * q.b[j + 1] * power
        power *= eta
    end
    power = 1.0
    for j in 1:6
        ed1second += j * (j + 1) * q.a[j + 1] * power
        ed2second += j * (j + 1) * q.b[j + 1] * power
        power *= eta
    end

    denominator = (
        1.0 + q.mbar * (8.0 * eta - 2.0 * eta^2) / s^4 +
        (1.0 - q.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (s * (2.0 - eta))^2
    )
    ddenominator = (
        q.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / s^5 +
        (1.0 - q.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (s * (2.0 - eta))^3
    )
    d2denominator = (
        q.mbar * (-12.0 * eta^2 + 72.0 * eta + 60.0) / s^6 +
        (1.0 - q.mbar) *
        (-6.0 * eta^4 - 48.0 * eta^3 + 288.0 * eta^2 -
         480.0 * eta + 264.0) / (s * (2.0 - eta))^4
    )
    c1 = 1.0 / denominator
    c2 = -c1^2 * ddenominator
    c3 = 2.0 * c2^2 / c1 - c1^2 * d2denominator

    k1 = -2.0 * pi * q.order1 / q.c3
    k2 = -pi * q.order2 * q.mbar / q.c3
    e = c2 * i2 * eta + c1 * ed2
    de = c3 * i2 * eta + 2.0 * c2 * ed2 + c1 * ed2second
    zd = k1 * eta * ed1 + k2 * eta * e
    dzd = k1 * (ed1 + eta * ed1second) + k2 * (e + eta * de)

    Z = 1.0 + zhc + zd
    prefactor = R * T / (NUMBER_DENSITY_FACTOR * q.c3)
    P = prefactor * eta * Z
    dp = prefactor * (Z + eta * (dzhc + dzd))
    return (P=P, Z=Z, dp=dp)
end

function _mesh_samples(T, q)
    grid = vcat(
        [0.0],
        [10.0^u for u in range(-14.0, -2.0; length=73)],
        collect(range(0.01, ETA_LIMIT; length=513))
    )
    sort!(grid)
    unique!(grid)
    return [(e, _mechanical(e, T, q)) for e in grid]
end

function _slope_zero(lo, hi, T, q)
    flo = _mechanical(lo, T, q).dp
    for iteration in 1:80
        mid = (lo + hi) / 2.0
        fm = _mechanical(mid, T, q).dp
        if fm == 0.0 || hi - lo < 2.0e-14
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2.0
end

function _spinodals(samples, T, q)
    result = Float64[]
    for j in 1:(length(samples) - 1)
        lo, a = samples[j]
        hi, b = samples[j + 1]
        if a.dp == 0.0
            push!(result, lo)
        elseif isfinite(a.dp) && isfinite(b.dp) &&
               signbit(a.dp) != signbit(b.dp)
            push!(result, _slope_zero(lo, hi, T, q))
        end
    end
    sort!(result)
    unique!(result)
    return result
end

function _pressure_tolerance(P, eta, T, q)
    ideal_scale = R * T * eta / (NUMBER_DENSITY_FACTOR * q.c3)
    return max(1.0e-10 * P, 64.0 * eps(Float64) * abs(ideal_scale))
end

function _pressure_root(lo, hi, P, T, q)
    flo = _mechanical(lo, T, q).P - P
    fhi = _mechanical(hi, T, q).P - P
    flo == 0.0 && return (eta=lo, converged=true)
    fhi == 0.0 && return (eta=hi, converged=true)
    signbit(flo) == signbit(fhi) && return nothing

    ideal_eta = P * NUMBER_DENSITY_FACTOR * q.c3 / (R * T)
    eta = lo < ideal_eta < hi ? ideal_eta : (lo + hi) / 2.0
    for iteration in 1:140
        z = _mechanical(eta, T, q)
        f = z.P - P
        if isfinite(f) && abs(f) <= _pressure_tolerance(P, eta, T, q)
            return (eta=eta, converged=true)
        end
        if !isfinite(f)
            return nothing
        end
        if signbit(f) == signbit(flo)
            lo = eta
            flo = f
        else
            hi = eta
            fhi = f
        end
        trial = eta - f / z.dp
        width = hi - lo
        if !(isfinite(trial) &&
             lo + 0.02 * width < trial < hi - 0.02 * width)
            trial = (lo + hi) / 2.0
        end
        if trial == eta
            trial = (lo + hi) / 2.0
            trial == eta && break
        end
        eta = trial
    end
    z = _mechanical(eta, T, q)
    ok = isfinite(z.P) &&
         abs(z.P - P) <= 4.0 * _pressure_tolerance(P, eta, T, q)
    return ok ? (eta=eta, converged=true) : nothing
end

# The grid locates extrema; inserting the refined extrema makes pressure
# bracketing work even when two roots lie within one original grid cell.
function _density_roots(P, T, q)
    samples = _mesh_samples(T, q)
    for e in _spinodals(samples, T, q)
        push!(samples, (e, _mechanical(e, T, q)))
    end
    sort!(samples; by=first)
    roots = Float64[]
    for j in 1:(length(samples) - 1)
        lo, a = samples[j]
        hi, b = samples[j + 1]
        flo = a.P - P
        fhi = b.P - P
        if flo == 0.0
            push!(roots, lo)
        end
        if isfinite(flo) && isfinite(fhi) &&
           signbit(flo) != signbit(fhi)
            root = _pressure_root(lo, hi, P, T, q)
            root === nothing || push!(roots, root.eta)
        end
    end
    samples[end][2].P == P && push!(roots, samples[end][1])
    sort!(roots)
    stable = Float64[]
    for eta in roots
        z = _mechanical(eta, T, q)
        if eta > 0.0 && z.Z > 0.0 && z.dp >= 0.0 &&
           abs(z.P - P) <= 4.0 * _pressure_tolerance(P, eta, T, q)
            if isempty(stable) ||
               abs(eta - stable[end]) >
               1.0e-9 * max(eta, stable[end], 1.0e-16)
                push!(stable, eta)
            end
        end
    end
    isempty(stable) && error(
        "No converged mechanically stable density root in the physical packing range"
    )
    return stable
end

function _g_reduced(eta, T, q)
    z = _mechanical(eta, T, q).Z
    z > 0.0 || throw(DomainError(z, "Gibbs energy requires positive Z"))
    a = _helmholtz(eta / q.c3, q)
    return a + z - 1.0 - log(z)
end

function _select_density(P, T, q, phase)
    roots = _density_roots(P, T, q)
    if phase == "vapor"
        eta = first(roots)
    elseif phase == "liquid"
        eta = last(roots)
    else
        values = [_g_reduced(e, T, q) for e in roots]
        eta = roots[argmin(values)]
    end
    return eta / (q.c3 * NUMBER_DENSITY_FACTOR)
end

function _properties_at_density(T, rho, x, m, sigma, epsilon, kij, masses)
    n = length(m)
    nd = n + 2
    rho_number = rho * NUMBER_DENSITY_FACTOR
    td = _seed(T, 1, nd)
    rd = _seed(rho_number, 2, nd)
    xd = [_seed(x[i], i + 2, nd) for i in 1:n]
    qd = _terms(td, xd, m, sigma, epsilon, kij)
    ad = _helmholtz(rd, qd)
    a = ad.v
    da_dT = ad.g[1]
    Z = 1.0 + rho_number * ad.g[2]
    isfinite(Z) && Z > 0.0 ||
        throw(DomainError(Z, "fugacity requires finite positive Z"))
    composition_derivatives = ad.g[3:end]
    correction = sum(x[i] * composition_derivatives[i] for i in 1:n)
    lnphi = [
        a + Z - 1.0 + composition_derivatives[i] - correction - log(Z)
        for i in 1:n
    ]
    Ures = -R * T^2 * da_dT
    Hres = Ures + R * T * (Z - 1.0)
    # The frozen public entropy rows use the same-density ideal-gas reference.
    Sres_TV = R * (-T * da_dT - a)
    Sres_PT = Sres_TV + R * log(Z)
    Gres_PT = R * T * (a + Z - 1.0 - log(Z))
    Ares = R * T * a
    Pcalc = rho * R * T * Z
    massmean = sum(x[i] * masses[i] for i in 1:n) / 1000.0
    q = _terms(T, x, m, sigma, epsilon, kij)
    eta = rho_number * q.c3
    mechanical = _mechanical(eta, T, q)
    all(isfinite, (Ares, Hres, Sres_TV, Sres_PT, Gres_PT, Pcalc)) &&
        all(isfinite, lnphi) ||
        error("Nonfinite thermodynamic result")
    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * massmean,
        Z=Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres_TV,
        Sres_TV_J_mol_K=Sres_TV,
        Sres_PT_J_mol_K=Sres_PT,
        Ures_J_mol=Ures,
        Gres_PT_J_mol=Gres_PT,
        lnphi=lnphi,
        P_Pa=Pcalc,
        eta=eta,
        dP_drho_Pa_m3_mol=mechanical.dp * q.c3 * NUMBER_DENSITY_FACTOR,
        converged=true
    )
end

function _state(T, P, x, m, sigma, epsilon, masses, kij, phase)
    q = _terms(T, x, m, sigma, epsilon, kij)
    rho = _select_density(P, T, q, phase)
    return _properties_at_density(T, rho, x, m, sigma, epsilon, kij, masses)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous non-associating PC-SAFT state. `phase` is
"stable", "vapor", or "liquid". The stable choice minimizes Gibbs energy
among mechanically stable density roots at the supplied composition.

`Sres_J_mol_K` uses the frozen public table's same-density ideal-gas
reference. `Sres_PT_J_mol_K` uses the same-pressure reference of Appendix A.
Fugacity coefficients are returned as natural logarithms in `lnphi`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    p = _validate(T_K, x, m, sigma_A, epsilon_K, kij;
                  masses=molar_mass_g_mol)
    pressure = _positive(P_Pa, "P_Pa")
    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    mode = lowercase(String(phase))
    mode in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    result = _state(p.T, pressure, p.x, p.m, p.sigma, p.epsilon,
                    p.masses, p.kij, mode)
    return merge(result, (
        phase=mode,
        requested_P_Pa=pressure,
        pressure_residual_Pa=result.P_Pa - pressure
    ))
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate pressure, Z, and residual molar Helmholtz energy at fixed molar
density. Zero density is supported. A finite evaluation may have negative
pressure or negative slope; `mechanically_stable` reports the slope sign.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    p = _validate(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _real(rho_mol_m3, "rho_mol_m3")
    rho >= 0.0 || throw(ArgumentError("rho_mol_m3 must be nonnegative"))
    q = _terms(p.T, p.x, p.m, p.sigma, p.epsilon, p.kij)
    eta = rho * NUMBER_DENSITY_FACTOR * q.c3
    isfinite(eta) && eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below closest packing"))
    z = _mechanical(eta, p.T, q)
    a = _helmholtz(rho * NUMBER_DENSITY_FACTOR, q)
    Ares = R * p.T * a
    ok = all(isfinite, (z.P, z.Z, z.dp, Ares))
    return (
        P_Pa=z.P,
        Z=z.Z,
        Ares_J_mol=Ares,
        eta=eta,
        dP_drho_Pa_m3_mol=z.dp * q.c3 * NUMBER_DENSITY_FACTOR,
        mechanically_stable=z.dp >= 0.0,
        converged=ok
    )
end

function _numerical_failure(err)
    return err isa ErrorException || err isa DomainError || err isa OverflowError
end

# Pure saturation is also used for binary endpoints and bubble initial guesses.
function _pure_saturation(T, m, sigma, epsilon)
    q = _terms(T, [1.0], [m], [sigma], [epsilon], zeros(1, 1))
    sp = _spinodals(_mesh_samples(T, q), T, q)
    length(sp) >= 2 || return nothing
    evmax = first(sp)
    elmin = last(sp)
    pmax = _mechanical(evmax, T, q).P
    pmin = _mechanical(elmin, T, q).P
    pmax > max(pmin, 0.0) || return nothing
    low = max(pmax * 1.0e-12, pmin + (pmax - pmin) * 1.0e-9)
    high = pmax * (1.0 - 1.0e-9)
    0.0 < low < high || return nothing

    function difference(P)
        v = _pressure_root(0.0, evmax, P, T, q)
        l = _pressure_root(elmin, ETA_LIMIT, P, T, q)
        (v === nothing || l === nothing) && return nothing
        l.eta > v.eta * (1.0 + 1.0e-6) || return nothing
        delta = _g_reduced(l.eta, T, q) - _g_reduced(v.eta, T, q)
        return (delta=delta, liquid=l.eta, vapor=v.eta)
    end

    dl = difference(low)
    dh = difference(high)
    (dl === nothing || dh === nothing) && return nothing
    signbit(dl.delta) != signbit(dh.delta) || return nothing
    loglo = log(low)
    loghi = log(high)
    chosen = nothing
    pressure = NaN
    for iteration in 1:100
        pressure = exp((loglo + loghi) / 2.0)
        chosen = difference(pressure)
        chosen === nothing && return nothing
        if abs(chosen.delta) < 2.0e-10
            return (
                P=pressure,
                rhoL=chosen.liquid / (q.c3 * NUMBER_DENSITY_FACTOR),
                rhoV=chosen.vapor / (q.c3 * NUMBER_DENSITY_FACTOR)
            )
        end
        if signbit(chosen.delta) == signbit(dl.delta)
            loglo = log(pressure)
            dl = chosen
        else
            loghi = log(pressure)
        end
    end
    return nothing
end

function _vapor_composition(s)
    if s >= 0.0
        e = exp(-s)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(s)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _bubble_residual(T, logP, s, x, m, sigma, epsilon, masses, kij)
    P = exp(logP)
    isfinite(P) && P > 0.0 || return nothing
    y = _vapor_composition(s)
    all(z > 0.0 for z in y) || return nothing
    L = _state(T, P, x, m, sigma, epsilon, masses, kij, "liquid")
    V = _state(T, P, y, m, sigma, epsilon, masses, kij, "vapor")
    L.rho_mol_m3 > V.rho_mol_m3 * (1.0 + 1.0e-6) || return nothing
    r = (
        log(x[1]) + L.lnphi[1] - log(y[1]) - V.lnphi[1],
        log(x[2]) + L.lnphi[2] - log(y[2]) - V.lnphi[2]
    )
    all(isfinite, r) || return nothing
    return (P=P, y=y, L=L, V=V, r=r)
end

function _try_bubble_residual(args...)
    try
        return _bubble_residual(args...)
    catch err
        _numerical_failure(err) || rethrow()
        return nothing
    end
end

_norm2(r) = max(abs(r[1]), abs(r[2]))

function _difference_column(cur, plus, minus, h)
    if plus !== nothing && minus !== nothing
        return ((plus.r[1] - minus.r[1]) / (2.0 * h),
                (plus.r[2] - minus.r[2]) / (2.0 * h))
    elseif plus !== nothing
        return ((plus.r[1] - cur.r[1]) / h,
                (plus.r[2] - cur.r[2]) / h)
    elseif minus !== nothing
        return ((cur.r[1] - minus.r[1]) / h,
                (cur.r[2] - minus.r[2]) / h)
    end
    return nothing
end

function _bubble_result(cur, iterations)
    return (
        P_Pa=cur.P,
        y_vapor=cur.y ./ sum(cur.y),
        rho_liquid_mol_m3=cur.L.rho_mol_m3,
        rho_vapor_mol_m3=cur.V.rho_mol_m3,
        lnphi_liquid=cur.L.lnphi,
        lnphi_vapor=cur.V.lnphi,
        log_fugacity_residual=collect(cur.r),
        iterations=iterations,
        converged=true,
        message="Distinct liquid and vapor roots satisfy component fugacity equality"
    )
end

# Damped Newton in log pressure and vapor-composition log odds.
function _bubble_newton(T, x, m, sigma, epsilon, masses, kij, P0, y0)
    isfinite(P0) && P0 > 0.0 || return nothing
    all(z > 0.0 for z in y0) || return nothing
    logP = log(P0)
    s = clamp(log(y0[1]) - log(y0[2]), -700.0, 700.0)
    cur = _try_bubble_residual(T, logP, s, x, m, sigma, epsilon, masses, kij)
    cur === nothing && return nothing
    h = 2.0e-4
    for iteration in 1:60
        nr = _norm2(cur.r)
        nr < 1.0e-8 && return _bubble_result(cur, iteration)
        cp = _difference_column(
            cur,
            _try_bubble_residual(T, logP + h, s, x, m, sigma, epsilon, masses, kij),
            _try_bubble_residual(T, logP - h, s, x, m, sigma, epsilon, masses, kij),
            h
        )
        cs = _difference_column(
            cur,
            _try_bubble_residual(T, logP, s + h, x, m, sigma, epsilon, masses, kij),
            _try_bubble_residual(T, logP, s - h, x, m, sigma, epsilon, masses, kij),
            h
        )
        (cp === nothing || cs === nothing) && return nothing
        determinant = cp[1] * cs[2] - cs[1] * cp[2]
        scale = max(abs(cp[1]), abs(cp[2]), abs(cs[1]), abs(cs[2]), 1.0e-12)
        isfinite(determinant) &&
            abs(determinant) > 1.0e-13 * scale^2 || return nothing
        dlogP = (-cur.r[1] * cs[2] + cs[1] * cur.r[2]) / determinant
        ds = (-cp[1] * cur.r[2] + cp[2] * cur.r[1]) / determinant
        limiter = max(abs(dlogP) / 2.0, abs(ds) / 4.0, 1.0)
        dlogP /= limiter
        ds /= limiter
        accepted = false
        damping = 1.0
        for search in 1:18
            nextP = logP + damping * dlogP
            nexts = clamp(s + damping * ds, -700.0, 700.0)
            candidate = _try_bubble_residual(
                T, nextP, nexts, x, m, sigma, epsilon, masses, kij
            )
            if candidate !== nothing &&
               _norm2(candidate.r) < nr * (1.0 - 1.0e-4 * damping)
                cur = candidate
                logP = nextP
                s = nexts
                accepted = true
                break
            end
            damping /= 2.0
        end
        accepted || return nothing
    end
    return nothing
end

function _logsum2(a, b)
    h = max(a, b)
    return h + log(exp(a - h) + exp(b - h))
end

# Nested vapor-composition iteration supplies independent initial guesses
# and a pressure-bracket fallback if the two-variable Newton method fails.
function _fixed_pressure_bubble(T, P, x, m, sigma, epsilon, masses, kij, y0)
    try
        L = _state(T, P, x, m, sigma, epsilon, masses, kij, "liquid")
        s = clamp(log(y0[1]) - log(y0[2]), -700.0, 700.0)
        for iteration in 1:75
            y = _vapor_composition(s)
            V = _state(T, P, y, m, sigma, epsilon, masses, kij, "vapor")
            a = log(x[1]) + L.lnphi[1] - V.lnphi[1]
            b = log(x[2]) + L.lnphi[2] - V.lnphi[2]
            snew = clamp(a - b, -700.0, 700.0)
            if abs(snew - s) < 2.0e-9
                L.rho_mol_m3 > V.rho_mol_m3 * (1.0 + 1.0e-6) ||
                    return nothing
                F = _logsum2(a, b)
                cur = (
                    P=P, y=y, L=L, V=V,
                    r=(a - log(y[1]), b - log(y[2]))
                )
                return (F=F, cur=cur)
            end
            s = 0.5 * s + 0.5 * snew
        end
    catch err
        _numerical_failure(err) || rethrow()
    end
    return nothing
end

function _failed_bubble(message)
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        message=message
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve an isothermal binary bubble point using component fugacity equality.
Pure-composition endpoints are treated as pure-fluid saturation.
An unsuccessful solve returns `converged=false` and NaN numerical outputs.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    p = _validate(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                  masses=molar_mass_g_mol)
    length(p.m) == 2 || throw(ArgumentError("bubble_point requires two components"))

    if p.x[1] == 0.0 || p.x[2] == 0.0
        i = p.x[1] == 0.0 ? 2 : 1
        sat = _pure_saturation(p.T, p.m[i], p.sigma[i], p.epsilon[i])
        sat === nothing && return _failed_bubble(
            "No distinct pure-fluid saturation roots found at this temperature"
        )
        return (
            P_Pa=sat.P,
            y_vapor=copy(p.x),
            rho_liquid_mol_m3=sat.rhoL,
            rho_vapor_mol_m3=sat.rhoV,
            converged=true,
            message="Pure-composition endpoint saturation"
        )
    end

    estimates = zeros(2)
    for i in 1:2
        sat = _pure_saturation(p.T, p.m[i], p.sigma[i], p.epsilon[i])
        if sat === nothing
            volume = (pi / 6.0) * p.m[i] * p.sigma[i]^3
            # Parameter-derived starting scale only; never used as an EOS result.
            estimates[i] = 0.03 * R * p.T / (NUMBER_DENSITY_FACTOR * volume)
        else
            estimates[i] = sat.P
        end
    end
    P0 = sum(p.x .* estimates)
    logweights = [log(p.x[i]) + log(estimates[i]) for i in 1:2]
    y0 = _vapor_composition(logweights[1] - logweights[2])
    args = (p.T, p.x, p.m, p.sigma, p.epsilon, p.masses, p.kij)
    for factor in (1.0, 0.3, 3.0, 0.1, 10.0)
        answer = _bubble_newton(args..., factor * P0, y0)
        answer === nothing || return answer
    end

    q = _terms(p.T, p.x, p.m, p.sigma, p.epsilon, p.kij)
    pressure_scale = R * p.T / (NUMBER_DENSITY_FACTOR * q.c3)
    lowlog = min(log(P0) - 12.0, log(pressure_scale) - 23.0)
    highlog = max(log(P0) + 5.0, log(pressure_scale) + 1.0)
    previous = nothing
    vapor_guess = copy(y0)
    for lp in range(lowlog, highlog; length=65)
        pressure = exp(lp)
        fp = _fixed_pressure_bubble(args..., pressure, vapor_guess)
        if fp === nothing
            previous = nothing
            continue
        end
        vapor_guess = fp.cur.y
        _norm2(fp.cur.r) < 1.0e-8 && return _bubble_result(fp.cur, 0)
        trialP = pressure * exp(clamp(fp.F, -2.0, 2.0))
        answer = _bubble_newton(args..., trialP, vapor_guess)
        answer === nothing || return answer

        if previous !== nothing && signbit(previous.F) != signbit(fp.F)
            loglo = previous.logP
            loghi = lp
            flo = previous.F
            guess = copy(vapor_guess)
            for iteration in 1:80
                lm = (loglo + loghi) / 2.0
                fm = _fixed_pressure_bubble(args..., exp(lm), guess)
                fm === nothing && break
                guess = fm.cur.y
                _norm2(fm.cur.r) < 1.0e-8 &&
                    return _bubble_result(fm.cur, iteration)
                if signbit(fm.F) == signbit(flo)
                    loglo = lm
                    flo = fm.F
                else
                    loghi = lm
                end
            end
        end
        previous = (logP=lp, F=fp.F)
    end
    return _failed_bubble(
        "No converged distinct-phase bubble point found; the temperature may be outside the coexistence region"
    )
end

end