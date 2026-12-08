module PCSAFTScientific

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30

const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084
)
const A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930
)
const A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612
)
const B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585
)

struct Dual <: Number
    value::Float64
    deriv::Float64
end

Base.zero(::Type{Dual}) = Dual(0.0, 0.0)
Base.zero(::Dual) = Dual(0.0, 0.0)
Base.one(::Type{Dual}) = Dual(1.0, 0.0)
Base.one(::Dual) = Dual(1.0, 0.0)
Base.:+(a::Dual, b::Dual) = Dual(a.value + b.value, a.deriv + b.deriv)
Base.:+(a::Dual, b::Real) = Dual(a.value + b, a.deriv)
Base.:+(a::Real, b::Dual) = b + a
Base.:-(a::Dual) = Dual(-a.value, -a.deriv)
Base.:-(a::Dual, b::Dual) = Dual(a.value - b.value, a.deriv - b.deriv)
Base.:-(a::Dual, b::Real) = Dual(a.value - b, a.deriv)
Base.:-(a::Real, b::Dual) = Dual(a - b.value, -b.deriv)
Base.:*(a::Dual, b::Dual) =
    Dual(a.value * b.value, a.deriv * b.value + a.value * b.deriv)
Base.:*(a::Dual, b::Real) = Dual(a.value * b, a.deriv * b)
Base.:*(a::Real, b::Dual) = b * a
Base.:/(a::Dual, b::Dual) =
    Dual(a.value / b.value,
         (a.deriv * b.value - a.value * b.deriv) / b.value^2)
Base.:/(a::Dual, b::Real) = Dual(a.value / b, a.deriv / b)
Base.:/(a::Real, b::Dual) =
    Dual(a / b.value, -a * b.deriv / b.value^2)
function Base.:^(a::Dual, n::Integer)
    n == 0 && return Dual(1.0, 0.0)
    return Dual(a.value^n, n * a.value^(n - 1) * a.deriv)
end
Base.exp(a::Dual) = begin
    e = exp(a.value)
    Dual(e, e * a.deriv)
end
Base.log(a::Dual) = Dual(log(a.value), a.deriv / a.value)
Base.sqrt(a::Dual) = begin
    s = sqrt(a.value)
    Dual(s, a.deriv / (2.0 * s))
end

_value(x::Real) = Float64(x)
_value(x::Dual) = x.value

function _weighted_power_sum(x, m, d, n)
    s = x[1] * m[1] * d[1]^n
    for i in 2:length(x)
        s += x[i] * m[i] * d[i]^n
    end
    return s
end

function _ares_raw(rho_mol_m3, T_K, x, m, sigma_A, epsilon_K, kij)
    nc = length(x)
    rho_number = rho_mol_m3 * (N_AVOGADRO / ANGSTROM3_PER_M3)

    d = [
        sigma_A[i] *
        (1.0 - 0.12 * exp(-3.0 * epsilon_K[i] / T_K))
        for i in 1:nc
    ]

    zeta0 = (pi / 6.0) * rho_number *
            _weighted_power_sum(x, m, d, 0)
    zeta1 = (pi / 6.0) * rho_number *
            _weighted_power_sum(x, m, d, 1)
    zeta2 = (pi / 6.0) * rho_number *
            _weighted_power_sum(x, m, d, 2)
    zeta3 = (pi / 6.0) * rho_number *
            _weighted_power_sum(x, m, d, 3)

    eta_value = _value(zeta3)
    if !(0.0 < eta_value < 0.999999)
        throw(DomainError(
            eta_value,
            "PC-SAFT packing fraction is outside (0,1)"
        ))
    end

    one_minus_eta = 1.0 - zeta3
    ahs = (
        3.0 * zeta1 * zeta2 / one_minus_eta +
        zeta2^3 / (zeta3 * one_minus_eta^2) +
        (zeta2^3 / zeta3^2 - zeta0) * log(one_minus_eta)
    ) / zeta0

    mbar = 0.0
    for i in 1:nc
        mbar += x[i] * m[i]
    end

    ahc = mbar * ahs
    for i in 1:nc
        half_d = 0.5 * d[i]
        gii = 1.0 / one_minus_eta +
              half_d * 3.0 * zeta2 / one_minus_eta^2 +
              half_d^2 * 2.0 * zeta2^2 / one_minus_eta^3
        ahc -= x[i] * (m[i] - 1.0) * log(gii)
    end

    f1 = (mbar - 1.0) / mbar
    f2 = (mbar - 1.0) * (mbar - 2.0) / mbar^2

    I1 = 0.0 * zeta3
    I2 = 0.0 * zeta3
    for k in 1:7
        ai = A0[k] + f1 * A1[k] + f2 * A2[k]
        bi = B0[k] + f1 * B1[k] + f2 * B2[k]
        power = k - 1
        I1 += ai * zeta3^power
        I2 += bi * zeta3^power
    end

    cden = 1.0 +
           mbar * (8.0 * zeta3 - 2.0 * zeta3^2) /
           one_minus_eta^4 +
           (1.0 - mbar) *
           (20.0 * zeta3 - 27.0 * zeta3^2 +
            12.0 * zeta3^3 - 2.0 * zeta3^4) /
           ((1.0 - zeta3) * (2.0 - zeta3))^2
    C1 = 1.0 / cden

    mix1 = 0.0 * (1.0 / T_K)
    mix2 = 0.0 * (1.0 / T_K)
    for i in 1:nc
        for j in 1:nc
            sigma_ij = 0.5 * (sigma_A[i] + sigma_A[j])
            epsilon_ij =
                sqrt(epsilon_K[i] * epsilon_K[j]) *
                (1.0 - kij[i, j])
            prefactor =
                x[i] * x[j] * m[i] * m[j] * sigma_ij^3
            reduced_epsilon = epsilon_ij / T_K
            mix1 += prefactor * reduced_epsilon
            mix2 += prefactor * reduced_epsilon^2
        end
    end

    adisp = -2.0 * pi * rho_number * I1 * mix1 -
            pi * rho_number * mbar * C1 * I2 * mix2

    return ahc + adisp
end

function _zfactor(rho, T, x, m, sigma, epsilon, kij)
    ad = _ares_raw(
        Dual(rho, 1.0), T, x, m, sigma, epsilon, kij
    )
    return 1.0 + rho * ad.deriv
end

function _pressure_only(rho, T, x, m, sigma, epsilon, kij)
    Z = _zfactor(rho, T, x, m, sigma, epsilon, kij)
    return rho * R * T * Z
end

function _composition_gradient(rho, T, x, m, sigma, epsilon, kij)
    nc = length(x)
    gradient = zeros(Float64, nc)
    h = 2.0e-5

    for k in 1:nc
        xm2 = copy(x)
        xm1 = copy(x)
        xp1 = copy(x)
        xp2 = copy(x)
        xm2[k] -= 2.0 * h
        xm1[k] -= h
        xp1[k] += h
        xp2[k] += 2.0 * h

        fm2 = _value(
            _ares_raw(rho, T, xm2, m, sigma, epsilon, kij)
        )
        fm1 = _value(
            _ares_raw(rho, T, xm1, m, sigma, epsilon, kij)
        )
        fp1 = _value(
            _ares_raw(rho, T, xp1, m, sigma, epsilon, kij)
        )
        fp2 = _value(
            _ares_raw(rho, T, xp2, m, sigma, epsilon, kij)
        )

        gradient[k] =
            (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) /
            (12.0 * h)
    end
    return gradient
end

function _thermo(rho, T, x, m, sigma, epsilon, kij)
    a = _value(_ares_raw(rho, T, x, m, sigma, epsilon, kij))
    Z = _zfactor(rho, T, x, m, sigma, epsilon, kij)
    P = rho * R * T * Z

    at = _ares_raw(
        rho, Dual(T, 1.0), x, m, sigma, epsilon, kij
    )
    da_dT = at.deriv

    Ares = R * T * a
    Hres = R * T * (-T * da_dT + Z - 1.0)
    Sres = R * (-T * da_dT - a)

    grad = _composition_gradient(
        rho, T, x, m, sigma, epsilon, kij
    )
    weighted_gradient = 0.0
    for i in eachindex(x)
        weighted_gradient += x[i] * grad[i]
    end

    lnphi = similar(grad)
    for i in eachindex(x)
        lnphi[i] =
            a + Z - 1.0 + grad[i] -
            weighted_gradient - log(Z)
    end
    phi = exp.(lnphi)

    return (
        P=P,
        Z=Z,
        a=a,
        Ares=Ares,
        Hres=Hres,
        Sres=Sres,
        lnphi=lnphi,
        phi=phi
    )
end

function _prepare(
    T_K, x, m, sigma_A, epsilon_K, kij;
    P_Pa=nothing, molar_mass=nothing
)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError(
            "temperature must be finite and positive"
        ))

    if P_Pa !== nothing
        P = Float64(P_Pa)
        isfinite(P) && P > 0.0 ||
            throw(ArgumentError(
                "pressure must be finite and positive"
            ))
    end

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    nc = length(xv)

    nc in (1, 2) ||
        throw(ArgumentError(
            "this implementation supports one or two components"
        ))
    length(mv) == nc &&
    length(sv) == nc &&
    length(ev) == nc ||
        throw(DimensionMismatch(
            "x, m, sigma_A, and epsilon_K must have equal lengths"
        ))

    all(isfinite, xv) &&
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError(
            "composition entries must be finite and nonnegative"
        ))
    total_x = sum(xv)
    isfinite(total_x) && total_x > 0.0 ||
        throw(ArgumentError(
            "composition must have a positive sum"
        ))
    xv ./= total_x

    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError(
            "all segment numbers m must be positive"
        ))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError(
            "all sigma_A values must be positive"
        ))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError(
            "all epsilon_K values must be positive"
        ))

    ndims(kij) == 2 ||
        throw(DimensionMismatch("kij must be a matrix"))
    size(kij, 1) == nc && size(kij, 2) == nc ||
        throw(DimensionMismatch(
            "kij must be an n-by-n matrix"
        ))
    kv = Float64.(kij)
    all(isfinite, kv) ||
        throw(ArgumentError("kij entries must be finite"))

    for i in 1:nc
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError(
                "kij diagonal must be zero"
            ))
        for j in 1:nc
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 ||
                throw(ArgumentError(
                    "kij must be symmetric"
                ))
            1.0 - kv[i, j] > 0.0 ||
                throw(ArgumentError(
                    "each kij must be less than one"
                ))
        end
    end

    mw = nothing
    if molar_mass !== nothing
        mw = Float64.(collect(molar_mass))
        length(mw) == nc ||
            throw(DimensionMismatch(
                "molar_mass_g_mol must have n entries"
            ))
        all(v -> isfinite(v) && v > 0.0, mw) ||
            throw(ArgumentError(
                "molar masses must be finite and positive"
            ))
    end

    return T, xv, mv, sv, ev, kv, mw
end

function _packing_coefficient(T, x, m, sigma, epsilon)
    s = 0.0
    for i in eachindex(x)
        d = sigma[i] *
            (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        s += x[i] * m[i] * d^3
    end
    return (pi / 6.0) *
           (N_AVOGADRO / ANGSTROM3_PER_M3) * s
end

function _bisect_density(
    lo, hi, flo, target, T, x, m, sigma, epsilon, kij
)
    left = lo
    right = hi
    fleft = flo

    for _ in 1:100
        mid = 0.5 * (left + right)
        fmid =
            _pressure_only(
                mid, T, x, m, sigma, epsilon, kij
            ) - target

        if abs(fmid) <= max(1.0e-7 * target, 1.0e-5)
            return mid
        end

        if (fleft <= 0.0 && fmid >= 0.0) ||
           (fleft >= 0.0 && fmid <= 0.0)
            right = mid
        else
            left = mid
            fleft = fmid
        end

        if abs(right - left) <=
           2.0e-12 * max(mid, 1.0)
            return 0.5 * (left + right)
        end
    end

    return 0.5 * (left + right)
end

function _density_roots(P, T, x, m, sigma, epsilon, kij)
    eta_per_density =
        _packing_coefficient(T, x, m, sigma, epsilon)
    rho_max = 0.739 / eta_per_density
    ideal = P / (R * T)
    rho_min = max(1.0e-9, min(1.0, ideal * 1.0e-6))

    ngrid = 260
    log_min = log(rho_min)
    log_max = log(rho_max)
    roots = Float64[]

    previous_rho = exp(log_min)
    previous_f =
        _pressure_only(
            previous_rho, T, x, m, sigma, epsilon, kij
        ) - P

    for k in 2:ngrid
        fraction = (k - 1.0) / (ngrid - 1.0)
        rho = exp(
            log_min + fraction * (log_max - log_min)
        )
        f =
            _pressure_only(
                rho, T, x, m, sigma, epsilon, kij
            ) - P

        if isfinite(previous_f) &&
           isfinite(f) &&
           ((previous_f <= 0.0 && f >= 0.0) ||
            (previous_f >= 0.0 && f <= 0.0))
            root = _bisect_density(
                previous_rho, rho, previous_f, P,
                T, x, m, sigma, epsilon, kij
            )
            if isempty(roots) ||
               abs(root - roots[end]) >
               1.0e-7 * max(root, 1.0)
                push!(roots, root)
            end
        end

        previous_rho = rho
        previous_f = f
    end

    return roots
end

function _choose_root(
    roots, phase, T, x, m, sigma, epsilon, kij
)
    isempty(roots) && return NaN
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    length(roots) == 1 && return roots[1]

    best_rho = roots[1]
    best_g = Inf

    for rho in roots
        a = _value(
            _ares_raw(rho, T, x, m, sigma, epsilon, kij)
        )
        Z = _zfactor(rho, T, x, m, sigma, epsilon, kij)
        gproxy = log(rho) + a + Z - 1.0
        if gproxy < best_g
            best_g = gproxy
            best_rho = rho
        end
    end

    return best_rho
end

function _failed_state(n)
    return (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        phi=fill(NaN, n),
        lnphi=fill(NaN, n),
        converged=false
    )
end

function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T, xv, mv, sv, ev, kv, _ =
        _prepare(T_K, x, m, sigma_A, epsilon_K, kij)

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError(
            "molar density must be finite and nonnegative"
        ))

    if rho == 0.0
        return (
            P_Pa=0.0,
            Z=1.0,
            Ares_J_mol=0.0,
            converged=true
        )
    end

    eta =
        rho * _packing_coefficient(T, xv, mv, sv, ev)
    eta < 0.7405 ||
        throw(DomainError(
            eta,
            "density exceeds the close-packing limit"
        ))

    a = _value(
        _ares_raw(rho, T, xv, mv, sv, ev, kv)
    )
    Z = _zfactor(rho, T, xv, mv, sv, ev, kv)
    P = rho * R * T * Z
    ok = isfinite(P) && isfinite(Z) && isfinite(a)

    return (
        P_Pa=P,
        Z=Z,
        Ares_J_mol=R * T * a,
        converged=ok
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T, xv, mv, sv, ev, kv, mw = _prepare(
        T_K, x, m, sigma_A, epsilon_K, kij;
        P_Pa=P_Pa,
        molar_mass=molar_mass_g_mol
    )

    P = Float64(P_Pa)
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be stable, vapor, or liquid"
        ))

    roots =
        _density_roots(P, T, xv, mv, sv, ev, kv)
    rho = _choose_root(
        roots, phase_name, T, xv, mv, sv, ev, kv
    )
    isfinite(rho) ||
        return _failed_state(length(xv))

    result = try
        _thermo(rho, T, xv, mv, sv, ev, kv)
    catch
        return _failed_state(length(xv))
    end

    mean_molar_mass_g_mol = sum(xv .* mw)
    rho_mass =
        rho * mean_molar_mass_g_mol / 1000.0
    pressure_error = abs(result.P - P) / P
    ok =
        pressure_error <= 2.0e-7 &&
        isfinite(result.Z) &&
        result.Z > 0.0 &&
        all(isfinite, result.lnphi)

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho_mass,
        Z=result.Z,
        Ares_J_mol=result.Ares,
        Hres_J_mol=result.Hres,
        Sres_J_mol_K=result.Sres,
        phi=result.phi,
        lnphi=result.lnphi,
        converged=ok
    )
end

function _phase_state(
    P, T, x, m, sigma, epsilon, kij, phase
)
    roots =
        _density_roots(P, T, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    rho =
        phase == "liquid" ? last(roots) : first(roots)

    result = try
        _thermo(rho, T, x, m, sigma, epsilon, kij)
    catch
        return nothing
    end

    return (rho=rho, lnphi=result.lnphi)
end

function _logsumexp(values)
    vmax = maximum(values)
    isfinite(vmax) || return vmax
    total = 0.0
    for value in values
        total += exp(value - vmax)
    end
    return vmax + log(total)
end

function _bubble_residual(
    P, T, x, m, sigma, epsilon, kij, yseed
)
    liquid = _phase_state(
        P, T, x, m, sigma, epsilon, kij, "liquid"
    )
    liquid === nothing && return nothing

    y = copy(yseed)
    y ./= sum(y)
    logS = NaN

    for _ in 1:70
        vapor = _phase_state(
            P, T, y, m, sigma, epsilon, kij, "vapor"
        )
        vapor === nothing && return nothing

        logterms = similar(x)
        for i in eachindex(x)
            if x[i] == 0.0
                logterms[i] = -Inf
            else
                logterms[i] =
                    log(x[i]) +
                    liquid.lnphi[i] -
                    vapor.lnphi[i]
            end
        end

        logS = _logsumexp(logterms)
        ynew = exp.(logterms .- logS)
        error = maximum(abs.(ynew .- y))

        if error < 2.0e-11
            y = ynew
            break
        end

        y .= 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)
    end

    vapor = _phase_state(
        P, T, y, m, sigma, epsilon, kij, "vapor"
    )
    vapor === nothing && return nothing

    logterms = similar(x)
    for i in eachindex(x)
        logterms[i] =
            x[i] == 0.0 ? -Inf :
            log(x[i]) +
            liquid.lnphi[i] -
            vapor.lnphi[i]
    end

    logS = _logsumexp(logterms)
    y = exp.(logterms .- logS)
    y ./= sum(y)

    vapor = _phase_state(
        P, T, y, m, sigma, epsilon, kij, "vapor"
    )
    vapor === nothing && return nothing
    liquid.rho > 1.001 * vapor.rho || return nothing

    return (
        residual=logS,
        y=y,
        rho_liquid=liquid.rho,
        rho_vapor=vapor.rho
    )
end

function _failed_bubble()
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

function _bubble_bracket(
    T, x, m, sigma, epsilon, kij, yseed
)
    log_pressures =
        range(log(100.0), log(5.0e8), length=180)
    previous = nothing

    for lp in log_pressures
        P = exp(lp)
        result = _bubble_residual(
            P, T, x, m, sigma, epsilon, kij, yseed
        )
        result === nothing && continue

        yseed = result.y
        f = result.residual

        if abs(f) < 1.0e-9
            return (
                exact=true,
                lp=lp,
                result=result
            )
        end

        if previous !== nothing
            fprev = previous.f
            if (fprev <= 0.0 && f >= 0.0) ||
               (fprev >= 0.0 && f <= 0.0)
                return (
                    exact=false,
                    lo=previous.lp,
                    hi=lp,
                    flo=fprev,
                    fhi=f,
                    ylo=previous.y,
                    yhi=result.y
                )
            end
        end

        previous = (lp=lp, f=f, y=result.y)
    end

    return nothing
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T, x, mv, sv, ev, kv, _ = _prepare(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol
    )

    length(x) == 2 ||
        throw(ArgumentError(
            "bubble_point requires exactly two components"
        ))
    all(v -> v > 0.0, x) ||
        throw(ArgumentError(
            "binary bubble compositions must be strictly positive"
        ))

    volatility = [
        x[i] * exp(-ev[i] / T)
        for i in 1:2
    ]
    yseed = volatility ./ sum(volatility)

    bracket = _bubble_bracket(
        T, x, mv, sv, ev, kv, yseed
    )
    bracket === nothing && return _failed_bubble()

    if bracket.exact
        result = bracket.result
        return (
            P_Pa=exp(bracket.lp),
            y_vapor=result.y ./ sum(result.y),
            rho_liquid_mol_m3=result.rho_liquid,
            rho_vapor_mol_m3=result.rho_vapor,
            converged=true
        )
    end

    lo = bracket.lo
    hi = bracket.hi
    flo = bracket.flo
    ylo = bracket.ylo
    yhi = bracket.yhi
    final_result = nothing
    final_lp = 0.5 * (lo + hi)

    for _ in 1:70
        mid = 0.5 * (lo + hi)
        ymid = 0.5 .* (ylo .+ yhi)
        ymid ./= sum(ymid)

        result = _bubble_residual(
            exp(mid), T, x, mv, sv, ev, kv, ymid
        )

        if result === nothing
            midlo = 0.5 * (lo + mid)
            result = _bubble_residual(
                exp(midlo), T, x, mv, sv, ev, kv, ylo
            )
            if result === nothing
                midhi = 0.5 * (mid + hi)
                result = _bubble_residual(
                    exp(midhi), T, x, mv, sv, ev, kv, yhi
                )
                result === nothing &&
                    return _failed_bubble()
                mid = midhi
            else
                mid = midlo
            end
        end

        fmid = result.residual
        final_result = result
        final_lp = mid

        if abs(fmid) < 2.0e-10 ||
           abs(hi - lo) < 2.0e-11
            break
        end

        if (flo <= 0.0 && fmid >= 0.0) ||
           (flo >= 0.0 && fmid <= 0.0)
            hi = mid
            yhi = result.y
        else
            lo = mid
            flo = fmid
            ylo = result.y
        end
    end

    final_result === nothing &&
        return _failed_bubble()

    P = exp(final_lp)
    ok =
        isfinite(P) &&
        P > 0.0 &&
        all(
            v -> isfinite(v) && v > 0.0,
            final_result.y
        ) &&
        final_result.rho_liquid >
        final_result.rho_vapor > 0.0

    return (
        P_Pa=P,
        y_vapor=final_result.y ./ sum(final_result.y),
        rho_liquid_mol_m3=final_result.rho_liquid,
        rho_vapor_mol_m3=final_result.rho_vapor,
        converged=ok
    )
end

end