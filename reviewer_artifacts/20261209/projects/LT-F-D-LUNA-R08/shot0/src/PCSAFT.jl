module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const N_AV = 6.02214076e23
const PI6 = π / 6.0
const ETA_MAX = π / (3.0 * sqrt(2.0)) - 1.0e-5

const A0 = Float64[
    0.9105631445,
    0.6361281449,
    2.6861347891,
   -26.5473624910,
    97.7592087840,
  -159.5915408700,
    91.2977740840
]

const A1 = Float64[
   -0.3084016918,
    0.1860531159,
   -2.5030047259,
    21.4197936290,
  -65.2558853300,
   83.3186804810,
  -33.7469229300
]

const A2 = Float64[
   -0.0906148351,
    0.4527842806,
    0.5962700728,
   -1.7241829131,
   -4.1302112531,
   13.7766318700,
   -8.6728470368
]

const B0 = Float64[
    0.7240946941,
    2.2382791861,
   -4.0025849485,
  -21.0035768150,
   26.8556413630,
  206.5513384100,
 -355.6023561200
]

const B1 = Float64[
   -0.5755498075,
    0.6995095521,
    3.8925673390,
  -17.2154716480,
  192.6722644700,
 -161.8264616500,
 -165.2076934600
]

const B2 = Float64[
    0.0976883116,
   -0.2557574982,
   -9.1558561530,
   20.6420759740,
  -38.8044300520,
   93.6267740770,
  -29.6669055850
]

struct Jet3
    v::Float64
    d1::Float64
    d2::Float64
    d3::Float64
end

_j(x::Real) = Jet3(Float64(x), 0.0, 0.0, 0.0)

Base.:+(a::Jet3, b::Jet3) = Jet3(
    a.v + b.v,
    a.d1 + b.d1,
    a.d2 + b.d2,
    a.d3 + b.d3
)
Base.:+(a::Jet3, b::Real) = a + _j(b)
Base.:+(a::Real, b::Jet3) = _j(a) + b

Base.:-(a::Jet3) = Jet3(-a.v, -a.d1, -a.d2, -a.d3)
Base.:-(a::Jet3, b::Jet3) = a + (-b)
Base.:-(a::Jet3, b::Real) = a - _j(b)
Base.:-(a::Real, b::Jet3) = _j(a) - b

Base.:*(a::Jet3, b::Jet3) = Jet3(
    a.v * b.v,
    a.d1 * b.v + a.v * b.d1,
    a.d2 * b.v + 2.0 * a.d1 * b.d1 + a.v * b.d2,
    a.d3 * b.v + 3.0 * a.d2 * b.d1 + 3.0 * a.d1 * b.d2 + a.v * b.d3
)
Base.:*(a::Jet3, b::Real) = a * _j(b)
Base.:*(a::Real, b::Jet3) = _j(a) * b

function Base.inv(a::Jet3)
    v = a.v
    f1 = -1.0 / v^2
    f2 = 2.0 / v^3
    f3 = -6.0 / v^4
    return Jet3(
        1.0 / v,
        f1 * a.d1,
        f1 * a.d2 + f2 * a.d1^2,
        f1 * a.d3 + 3.0 * f2 * a.d1 * a.d2 + f3 * a.d1^3
    )
end

Base.:/(a::Jet3, b::Jet3) = a * inv(b)
Base.:/(a::Jet3, b::Real) = a / _j(b)
Base.:/(a::Real, b::Jet3) = _j(a) / b

function Base.:^(a::Jet3, n::Integer)
    n == 0 && return _j(1.0)
    n < 0 && return inv(a ^ (-n))
    result = _j(1.0)
    base = a
    k = n
    while k > 0
        if isodd(k)
            result = result * base
        end
        k >>= 1
        k > 0 && (base = base * base)
    end
    return result
end

function Base.log(a::Jet3)
    v = a.v
    f1 = 1.0 / v
    f2 = -1.0 / v^2
    f3 = 2.0 / v^3
    return Jet3(
        log(v),
        f1 * a.d1,
        f1 * a.d2 + f2 * a.d1^2,
        f1 * a.d3 + 3.0 * f2 * a.d1 * a.d2 + f3 * a.d1^3
    )
end

function Base.exp(a::Jet3)
    e = exp(a.v)
    return Jet3(
        e,
        e * a.d1,
        e * (a.d2 + a.d1^2),
        e * (a.d3 + 3.0 * a.d1 * a.d2 + a.d1^3)
    )
end

function _vec(v, name)
    if v isa Number
        return [Float64(v)]
    end
    a = Float64.(collect(v))
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    return a
end

function _phase_value(phase)
    p = lowercase(String(phase))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return p
end

function _prepare(xin, min, sigin, ein, kijin; masses_in=nothing)
    x = _vec(xin, "x")
    m = _vec(min, "m")
    sigma = _vec(sigin, "sigma_A")
    eps = _vec(ein, "epsilon_K")
    n = length(x)

    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(m) == n || throw(ArgumentError("m has the wrong length"))
    length(sigma) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(eps) == n || throw(ArgumentError("epsilon_K has the wrong length"))

    sx = sum(x)
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("composition x must be normalized and sum to one"))
    all(isfinite, x) || throw(ArgumentError("x contains a non-finite value"))
    all(x .>= 0.0) || throw(ArgumentError("composition x must be nonnegative"))
    sum(x) > 0.0 || throw(ArgumentError("composition x must contain a positive amount"))

    all(isfinite, m) && all(m .> 0.0) ||
        throw(ArgumentError("m must contain finite positive values"))
    all(isfinite, sigma) && all(sigma .> 0.0) ||
        throw(ArgumentError("sigma_A must contain finite positive values"))
    all(isfinite, eps) && all(eps .> 0.0) ||
        throw(ArgumentError("epsilon_K must contain finite positive values"))

    K = if kijin isa Number
        n == 1 || throw(ArgumentError("a scalar kij is valid only for a pure component"))
        reshape([Float64(kijin)], 1, 1)
    else
        Float64.(kijin)
    end

    size(K) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij contains a non-finite value"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in i+1:n
            abs(K[i, j] - K[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    masses = nothing
    if masses_in !== nothing
        masses = _vec(masses_in, "molar_mass_g_mol")
        length(masses) == n ||
            throw(ArgumentError("molar_mass_g_mol has the wrong length"))
        all(isfinite, masses) && all(masses .> 0.0) ||
            throw(ArgumentError("molar_mass_g_mol must contain finite positive values"))
    end

    return (x=x, m=m, sigma=sigma, eps=eps, K=K, masses=masses, n=n)
end

function _check_temperature(T)
    T isa Real || throw(ArgumentError("temperature must be a real number"))
    Tf = Float64(T)
    isfinite(Tf) && Tf > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))
    return Tf
end

function _check_pressure(P)
    P isa Real || throw(ArgumentError("pressure must be a real number"))
    Pf = Float64(P)
    isfinite(Pf) && Pf > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))
    return Pf
end

function _coefficients(mbar, c0, c1, c2)
    r1 = (mbar - 1.0) / mbar
    r2 = (mbar - 2.0) / mbar
    return c0 + r1 * c1 + r1 * r2 * c2
end

function _poly(c, mbar, eta)
    c0 = [_coefficients(mbar, A0[i], A1[i], A2[i]) for i in 1:7]
    c1 = [_coefficients(mbar, B0[i], B1[i], B2[i]) for i in 1:7]

    p1 = _j(c0[7])
    p2 = _j(c1[7])
    for i in 6:-1:1
        p1 = p1 * eta + c0[i]
        p2 = p2 * eta + c1[i]
    end
    return p1, p2
end

function _kernel(T, eta::Float64, x, m, sigma, eps, K)
    isfinite(eta) && eta > 0.0 && eta < ETA_MAX ||
        throw(ArgumentError("packing fraction is outside the physical interval"))

    n = length(x)
    mbar = 0.0
    moments = zeros(Float64, 4)

    for i in 1:n
        mbar += x[i] * m[i]
        moments[1] += x[i] * m[i]
        moments[2] += x[i] * m[i] * sigma[i]
        moments[3] += x[i] * m[i] * sigma[i]^2
        moments[4] += x[i] * m[i] * sigma[i]^3
    end

    moments[4] > 0.0 || throw(ArgumentError("invalid segment moment"))

    evar = Jet3(eta, 1.0, 0.0, 0.0)
    zeta = Vector{Jet3}(undef, 4)
    for k in 1:4
        zeta[k] = evar * (moments[k] / moments[4])
    end

    z0, z1, z2, z3 = zeta
    one = _j(1.0)

    zhs = z3 / (one - z3) +
          3.0 * z1 * z2 / (z0 * (one - z3)^2) +
          (3.0 * z2^3 - z3 * z2^3) / (z0 * (one - z3)^3)

    ahs = (
        3.0 * z1 * z2 / (one - z3) +
        z2^3 / (z3 * (one - z3)^2) +
        (z2^3 / z3^2 - z0) * log(one - z3)
    ) / z0

    ahc = mbar * ahs
    for i in 1:n
        di = sigma[i]
        q = di / 2.0
        gii = one / (one - z3) +
              q * 3.0 * z2 / (one - z3)^2 +
              q^2 * 2.0 * z2^2 / (one - z3)^3
        ahc -= x[i] * (m[i] - 1.0) * log(gii)
    end

    zhc = eta * ahc.d1
    zhc_d = ahc.d1 + eta * ahc.d2
    zhc_dd = 2.0 * ahc.d2 + eta * ahc.d3

    qcompress = 1.0 + zhc + eta * zhc_d
    c1 = 1.0 / qcompress
    c1_d = -(2.0 * zhc_d + eta * zhc_dd) / qcompress^2

    I1, I2 = _poly((A0, A1, A2, B0, B1, B2), mbar, evar)

    s1 = 0.0
    s2 = 0.0
    for i in 1:n
        for j in 1:n
            sij = 0.5 * (sigma[i] + sigma[j])
            eij = sqrt(eps[i] * eps[j]) * (1.0 - K[i, j])
            eij > 0.0 || throw(ArgumentError("kij produces a nonpositive unlike energy"))
            sij3 = sij^3
            weight = x[i] * x[j] * m[i] * m[j]
            s1 += weight * (eij / T) * sij3
            s2 += weight * (eij / T)^2 * sij3
        end
    end

    rho_a = evar / (PI6 * moments[4])
    c1jet = Jet3(c1, c1_d, 0.0, 0.0)
    adisp = -2.0 * π * rho_a * (
        I1 * s1 + mbar * c1jet * I2 * s2
    )

    ares = ahc + adisp
    z = 1.0 + eta * ares.d1
    rho_a_value = rho_a.v
    rho_mol = rho_a_value * N_AV * 1.0e30
    pressure = z * rho_mol * R_GAS * T

    return (
        eta=eta,
        rho_a=rho_a_value,
        rho_mol=rho_mol,
        mbar=mbar,
        ares=ares.v,
        ares_deta=ares.d1,
        Ares=R_GAS * T * ares.v,
        Z=z,
        Zhc=zhc,
        Zdisp=z - 1.0 - zhc,
        C1=c1,
        C2=c1_d,
        pressure=pressure
    )
end

function _kernel(T, rho_mol::Float64, x, m, sigma, eps, K; by_density=true)
    rho_mol > 0.0 && isfinite(rho_mol) ||
        throw(ArgumentError("density must be finite and positive"))

    moments3 = 0.0
    for i in eachindex(x)
        moments3 += x[i] * m[i] * sigma[i]^3
    end
    moments3 > 0.0 || throw(ArgumentError("invalid segment moment"))

    rho_a = rho_mol / (N_AV * 1.0e30)
    eta = PI6 * rho_a * moments3
    return _kernel(T, eta, x, m, sigma, eps, K)
end

function _ares_at_density(T, rho_mol, x, data)
    return _kernel(T, rho_mol, x, data.m, data.sigma, data.eps, data.K).ares
end

function _temperature_derivative(T, rho_mol, x, data)
    h = min(max(1.0e-4, 1.0e-4 * T), 0.1 * T)
    f1 = _ares_at_density(T - 2.0h, rho_mol, x, data)
    f2 = _ares_at_density(T - h, rho_mol, x, data)
    f3 = _ares_at_density(T + h, rho_mol, x, data)
    f4 = _ares_at_density(T + 2.0h, rho_mol, x, data)
    return (f1 - 8.0 * f2 + 8.0 * f3 - f4) / (12.0 * h)
end

function _composition_gradient(T, rho_mol, x, data)
    n = length(x)
    grad = zeros(Float64, n)
    h = 2.0e-5

    for k in 1:n
        xp2 = copy(x)
        xp1 = copy(x)
        xm1 = copy(x)
        xm2 = copy(x)

        xp2[k] += 2.0h
        xp1[k] += h
        xm1[k] -= h
        xm2[k] -= 2.0h

        f_p2 = _ares_at_density(T, rho_mol, xp2, data)
        f_p1 = _ares_at_density(T, rho_mol, xp1, data)
        f_m1 = _ares_at_density(T, rho_mol, xm1, data)
        f_m2 = _ares_at_density(T, rho_mol, xm2, data)

        grad[k] = (-f_p2 + 8.0 * f_p1 - 8.0 * f_m1 + f_m2) / (12.0 * h)
    end

    return grad
end

function _lnphi(T, rho_mol, x, data, calc)
    grad = _composition_gradient(T, rho_mol, x, data)
    correction = sum(x .* grad)
    lnphi = similar(x)

    for i in eachindex(x)
        mu_res = calc.ares + calc.Z - 1.0 + grad[i] - correction
        lnphi[i] = mu_res - log(calc.Z)
    end
    return lnphi
end

function _density_roots(T, P, data)
    grid = collect(10.0 .^ range(log10(1.0e-12), log10(ETA_MAX), length=440))
    roots = Float64[]
    previous_eta = grid[1]
    previous_f = NaN
    best_eta = grid[1]
    best_abs = Inf

    for eta in grid
        f = try
            _kernel(T, eta, data.x, data.m, data.sigma, data.eps, data.K).pressure - P
        catch
            NaN
        end

        if isfinite(f)
            if abs(f) < best_abs
                best_abs = abs(f)
                best_eta = eta
            end

            if isfinite(previous_f)
                if f == 0.0
                    push!(roots, eta)
                elseif previous_f * f < 0.0
                    lo = previous_eta
                    hi = eta
                    flo = previous_f

                    for _ in 1:110
                        mid = 0.5 * (lo + hi)
                        fm = try
                            _kernel(T, mid, data.x, data.m, data.sigma, data.eps, data.K).pressure - P
                        catch
                            NaN
                        end
                        isfinite(fm) || break

                        if abs(fm) <= max(1.0e-8, 1.0e-11 * P)
                            lo = mid
                            hi = mid
                            break
                        elseif flo * fm <= 0.0
                            hi = mid
                        else
                            lo = mid
                            flo = fm
                        end
                    end
                    push!(roots, 0.5 * (lo + hi))
                end
            end

            previous_eta = eta
            previous_f = f
        end
    end

    if isempty(roots) && best_abs <= max(1.0e-5, 1.0e-6 * P)
        push!(roots, best_eta)
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        isempty(unique_roots) || abs(r - unique_roots[end]) > 1.0e-7 * max(r, 1.0e-8) ||
            continue
        push!(unique_roots, r)
    end

    isempty(unique_roots) &&
        throw(ArgumentError("no physical density root was found for the requested state"))

    return unique_roots
end

function _select_density(T, P, data, phase)
    roots = _density_roots(T, P, data)
    p = _phase_value(phase)

    eta = if p == "vapor"
        first(roots)
    elseif p == "liquid"
        last(roots)
    else
        best_g = Inf
        best_eta = first(roots)
        for r in roots
            c = _kernel(T, r, data.x, data.m, data.sigma, data.eps, data.K)
            c.Z > 0.0 || continue
            gres = c.ares + c.Z - 1.0 - log(c.Z)
            if gres < best_g
                best_g = gres
                best_eta = r
            end
        end
        best_eta
    end

    return _kernel(T, eta, data.x, data.m, data.sigma, data.eps, data.K)
end

function _state_failure(n)
    return (
        rho_mol_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        converged=false
    )
end

function evaluate_state(
    T_K,
    P_Pa,
    x,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
    phase
)
    T = _check_temperature(T_K)
    P = _check_pressure(P_Pa)
    data = _prepare(
        x, m, sigma_A, epsilon_K, kij;
        masses_in=molar_mass_g_mol
    )
    ph = _phase_value(phase)

    try
        calc = _select_density(T, P, data, ph)
        rho = calc.rho_mol
        dadT = _temperature_derivative(T, rho, data.x, data)
        lnphi = _lnphi(T, rho, data.x, data, calc)
        sres = R_GAS * (-T * dadT - calc.ares + log(calc.Z))
        hres = R_GAS * T * (-T * dadT + calc.Z - 1.0)
        massrho = rho * sum(data.x .* data.masses) * 1.0e-3
        phi = exp.(clamp.(lnphi, -700.0, 700.0))

        return (
            rho_mol_m3=rho,
            mass_density_kg_m3=massrho,
            Z=calc.Z,
            Ares_J_mol=calc.Ares,
            Hres_J_mol=hres,
            Sres_J_mol_K=sres,
            lnphi=lnphi,
            phi=phi,
            converged=true
        )
    catch
        return _state_failure(data.n)
    end
end

function evaluate_pressure(
    T_K,
    rho_mol_m3,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij
)
    T = _check_temperature(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("density must be finite and positive"))

    data = _prepare(x, m, sigma_A, epsilon_K, kij)

    try
        calc = _kernel(T, rho, data.x, data.m, data.sigma, data.eps, data.K)
        return (
            P_Pa=calc.pressure,
            Z=calc.Z,
            Ares_J_mol=calc.Ares,
            converged=isfinite(calc.pressure) && isfinite(calc.Z)
        )
    catch
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            converged=false
        )
    end
end

function _bubble_trial(T, P, xliq, data)
    liquid = _select_density(T, P, data, "liquid")
    rho_liq = liquid.rho_mol
    lnphi_liq = _lnphi(T, rho_liq, xliq, data, liquid)

    y = copy(xliq)
    vapor = nothing
    fsum = NaN

    for _ in 1:100
        vapor = _select_density(T, P, merge(data, (x=y,)), "vapor")
        rho_vap = vapor.rho_mol
        lnphi_vap = _lnphi(T, rho_vap, y, merge(data, (x=y,)), vapor)

        lnK = lnphi_liq .- lnphi_vap
        K = exp.(clamp.(lnK, -700.0, 700.0))
        fsum = sum(xliq .* K)
        fsum > 0.0 && isfinite(fsum) ||
            throw(ArgumentError("invalid fugacity ratio during bubble calculation"))

        ytarget = xliq .* K ./ fsum
        ynew = 0.5 .* y .+ 0.5 .* ytarget
        ynew ./= sum(ynew)

        if maximum(abs.(ynew .- y)) < 2.0e-9
            y = ynew
            break
        end
        y = ynew
    end

    vapor = _select_density(T, P, merge(data, (x=y,)), "vapor")
    lnphi_vap = _lnphi(
        T, vapor.rho_mol, y, merge(data, (x=y,)), vapor
    )
    K = exp.(clamp.(lnphi_liq .- lnphi_vap, -700.0, 700.0))
    fsum = sum(xliq .* K)

    return (
        residual=fsum - 1.0,
        y=y,
        rho_liq=rho_liq,
        rho_vap=vapor.rho_mol,
        converged=true
    )
end

function _bubble_failure()
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij
)
    T = _check_temperature(T_K)
    data = _prepare(
        x_liquid, m, sigma_A, epsilon_K, kij;
        masses_in=molar_mass_g_mol
    )
    data.n == 2 || throw(ArgumentError("bubble_point requires a binary system"))
    xliq = data.x

    try
        loggrid = collect(range(log(1.0e-3), log(1.0e10), length=86))
        previous_logp = NaN
        previous_f = NaN
        bracket = nothing

        for lp in loggrid
            P = exp(lp)
            trial = try
                _bubble_trial(T, P, xliq, data)
            catch
                nothing
            end

            trial === nothing && continue
            f = trial.residual

            if isfinite(previous_f) && previous_f * f < 0.0
                bracket = (previous_logp, lp, previous_f, f)
                break
            elseif f == 0.0
                bracket = (lp, lp, f, f)
                break
            end

            previous_logp = lp
            previous_f = f
        end

        bracket === nothing && return _bubble_failure()

        lo, hi, flo, fhi = bracket
        if lo == hi
            lpstar = lo
        else
            lpstar = 0.5 * (lo + hi)
            for _ in 1:80
                lpstar = 0.5 * (lo + hi)
                trial = _bubble_trial(T, exp(lpstar), xliq, data)
                fm = trial.residual

                if abs(fm) < 2.0e-8
                    break
                elseif flo * fm <= 0.0
                    hi = lpstar
                    fhi = fm
                else
                    lo = lpstar
                    flo = fm
                end
            end
        end

        Pstar = exp(lpstar)
        result = _bubble_trial(T, Pstar, xliq, data)
        ok = result.converged && abs(result.residual) < 2.0e-5

        return (
            P_Pa=Pstar,
            y_vapor=result.y ./ sum(result.y),
            rho_liquid_mol_m3=result.rho_liq,
            rho_vapor_mol_m3=result.rho_vap,
            converged=ok
        )
    catch
        return _bubble_failure()
    end
end

end