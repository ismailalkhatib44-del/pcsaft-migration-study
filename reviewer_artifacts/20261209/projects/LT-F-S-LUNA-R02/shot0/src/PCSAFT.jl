module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NAV = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.7404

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

_as_vector(v) = v isa Number ? [Float64(v)] : Float64.(collect(v))

function _matrix(v, n)
    if v isa Number
        n == 1 || throw(ArgumentError("kij must be an $n x $n matrix"))
        return reshape([Float64(v)], 1, 1)
    end
    a = Float64.(v)
    size(a) == (n, n) || throw(ArgumentError("kij must be an $n x $n matrix"))
    return a
end

function _validated_inputs(T, x, m, sigma, epsilon, molar_mass, kij)
    T isa Real && isfinite(T) && T > 0 ||
        throw(ArgumentError("temperature must be finite and positive"))
    xx = _as_vector(x)
    mm = _as_vector(m)
    ss = _as_vector(sigma)
    ee = _as_vector(epsilon)
    mw = _as_vector(molar_mass)
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n || throw(ArgumentError("m has the wrong length"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(mw) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(isfinite, xx) && all(>=(0.0), xx) ||
        throw(ArgumentError("composition must be finite and nonnegative"))
    sx = sum(xx)
    sx > 0 || throw(ArgumentError("composition must contain a positive amount"))
    xx ./= sx
    all(isfinite, mm) && all(>(0.0), mm) ||
        throw(ArgumentError("m must contain finite positive values"))
    all(isfinite, ss) && all(>(0.0), ss) ||
        throw(ArgumentError("sigma_A must contain finite positive values"))
    all(isfinite, ee) && all(>(0.0), ee) ||
        throw(ArgumentError("epsilon_K must contain finite positive values"))
    all(isfinite, mw) && all(>(0.0), mw) ||
        throw(ArgumentError("molar_mass_g_mol must contain finite positive values"))
    kk = _matrix(kij, n)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(kk .- transpose(kk))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(kk))) <= 1.0e-10 ||
        throw(ArgumentError("kij must have a zero diagonal"))
    return Float64(T), xx, mm, ss, ee, mw, kk
end

function _coeff(mbar, i, c0, c1, c2)
    q = (mbar - 1) / mbar
    return c0[i] + q * c1[i] + q * ((mbar - 2) / mbar) * c2[i]
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))
end

function _ahat_eta(eta, T, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    mbar = sum(x .* m)
    moments = [sum(x .* m .* d.^n) for n in 0:3]
    z0 = eta * moments[1] / moments[4]
    z1 = eta * moments[2] / moments[4]
    z2 = eta * moments[3] / moments[4]
    z3 = eta

    one_minus = 1 - z3
    ahs = (
        3 * z1 * z2 / one_minus +
        z2^3 / (z3 * one_minus^2) +
        (z2^3 / z3^2 - z0) * log(one_minus)
    ) / z0

    gh = similar(d, promote_type(eltype(d), typeof(eta)))
    for i in eachindex(d)
        di = d[i]
        gh[i] = (
            1 / one_minus +
            (di * di / (di + di)) * 3 * z2 / one_minus^2 +
            (di * di / (di + di))^2 * 2 * z2^2 / one_minus^3
        )
    end

    ahc = mbar * ahs - sum(x .* (m .- 1) .* log.(gh))

    acoef = [_coeff(mbar, i, A0, A1, A2) for i in 1:7]
    bcoef = [_coeff(mbar, i, B0, B1, B2) for i in 1:7]
    I1 = sum(acoef[i] * eta^(i - 1) for i in 1:7)
    I2 = sum(bcoef[i] * eta^(i - 1) for i in 1:7)

    C1inv = (
        1 +
        mbar * (8 * eta - 2 * eta^2) / (1 - eta)^4 +
        (1 - mbar) *
        (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        ((1 - eta) * (2 - eta))^2
    )
    C1 = 1 / C1inv

    rho_angstrom = 6 * eta / (pi * moments[4])
    pair1 = zero(promote_type(eltype(x), typeof(eta)))
    pair2 = zero(promote_type(eltype(x), typeof(eta)))

    n = length(x)
    for i in 1:n
        for j in 1:n
            sij = (sigma[i] + sigma[j]) / 2
            eij = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j])
            weight = x[i] * x[j] * m[i] * m[j] * sij^3
            pair1 += weight * (eij / T)
            pair2 += weight * (eij / T)^2
        end
    end

    adisp = -2 * pi * rho_angstrom * I1 * pair1 -
            pi * rho_angstrom * mbar * C1 * I2 * pair2

    return ahc + adisp
end

function _ahat_rho(rho, T, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    rho_angstrom = rho * NAV / ANGSTROM3_PER_M3
    moments3 = sum(x .* m .* d.^3)
    eta = pi / 6 * rho_angstrom * moments3
    return _ahat_eta(eta, T, x, m, sigma, epsilon, kij)
end

function _deta(eta, T, x, m, sigma, epsilon, kij)
    h = 1.0e-20
    return imag(_ahat_eta(complex(eta, h), T, x, m, sigma, epsilon, kij)) / h
end

function _dtemperature(rho, T, x, m, sigma, epsilon, kij)
    h = 1.0e-20
    Tc = complex(T, h)
    return imag(_ahat_rho(rho, Tc, x, m, sigma, epsilon, kij)) / h
end

function _eta_from_rho(rho, T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    rho_angstrom = rho * NAV / ANGSTROM3_PER_M3
    return pi / 6 * rho_angstrom * sum(x .* m .* d.^3)
end

function _z_from_eta(eta, T, x, m, sigma, epsilon, kij)
    return 1 + eta * _deta(eta, T, x, m, sigma, epsilon, kij)
end

function _z_from_rho(rho, T, x, m, sigma, epsilon, kij)
    eta = _eta_from_rho(rho, T, x, m, sigma, epsilon)
    return _z_from_eta(eta, T, x, m, sigma, epsilon, kij)
end

function _composition_derivatives(rho, T, x, m, sigma, epsilon, kij)
    h = 1.0e-20
    result = zeros(Float64, length(x))
    for k in eachindex(x)
        xc = complex.(x)
        xc[k] += complex(0.0, h)
        result[k] = imag(_ahat_rho(rho, T, xc, m, sigma, epsilon, kij)) / h
    end
    return result
end

function _lnphi(rho, T, x, m, sigma, epsilon, kij, a, Z)
    da = _composition_derivatives(rho, T, x, m, sigma, epsilon, kij)
    weighted = dot(x, da)
    lnphi = similar(x)
    for k in eachindex(x)
        mu = a + (Z - 1) + da[k] - weighted
        lnphi[k] = mu - log(Z)
    end
    return lnphi
end

function _state_from_rho(rho, T, x, m, sigma, epsilon, kij)
    eta = _eta_from_rho(rho, T, x, m, sigma, epsilon)
    a = _ahat_eta(eta, T, x, m, sigma, epsilon, kij)
    Z = _z_from_eta(eta, T, x, m, sigma, epsilon, kij)
    at = _dtemperature(rho, T, x, m, sigma, epsilon, kij)
    Ares = R * T * a
    Hres = R * T * (-T * at + Z - 1)
    Sres = R * (-T * at + a + log(Z))
    lnphi = _lnphi(rho, T, x, m, sigma, epsilon, kij, a, Z)
    return (
        rho_mol_m3 = rho,
        Z = Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lnphi,
        phi = exp.(lnphi),
        eta = eta,
        a = a
    )
end

function _pressure_eta(eta, T, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    moments3 = sum(x .* m .* d.^3)
    rho_angstrom = 6 * eta / (pi * moments3)
    rho = rho_angstrom * ANGSTROM3_PER_M3 / NAV
    Z = _z_from_eta(eta, T, x, m, sigma, epsilon, kij)
    return Z * R * T * rho
end

function _bisect_pressure(a, b, target, T, x, m, sigma, epsilon, kij)
    fa = _pressure_eta(a, T, x, m, sigma, epsilon, kij) - target
    fb = _pressure_eta(b, T, x, m, sigma, epsilon, kij) - target
    for _ in 1:90
        c = (a + b) / 2
        fc = _pressure_eta(c, T, x, m, sigma, epsilon, kij) - target
        if abs(fc) <= max(1.0e-7 * target, 1.0e-3)
            return c
        end
        if signbit(fa) == signbit(fc)
            a = c
            fa = fc
        else
            b = c
            fb = fc
        end
    end
    return (a + b) / 2
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    ηmin = 1.0e-10
    ngrid = 700
    grid = [
        10.0^(log10(ηmin) +
              (i - 1) * (log10(ETA_MAX) - log10(ηmin)) / (ngrid - 1))
        for i in 1:ngrid
    ]
    values = [_pressure_eta(η, T, x, m, sigma, epsilon, kij) - P for η in grid]
    roots = Float64[]

    for i in 1:(ngrid - 1)
        f1 = values[i]
        f2 = values[i + 1]
        if f1 == 0
            push!(roots, grid[i])
        elseif signbit(f1) != signbit(f2)
            push!(roots, _bisect_pressure(
                grid[i], grid[i + 1], P, T, x, m, sigma, epsilon, kij
            ))
        end
    end

    if isempty(roots)
        idx = argmin(abs.(values))
        if abs(values[idx]) <= max(1.0e-5 * P, 10.0)
            push!(roots, grid[idx])
        end
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        if isempty(unique_roots) || abs(r - unique_roots[end]) > 1.0e-6
            push!(unique_roots, r)
        end
    end
    return unique_roots
end

function _select_root(roots, phase, T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing
    ph = phase isa Symbol ? String(phase) : String(phase)
    if ph == "vapor"
        return first(roots)
    elseif ph == "liquid"
        return last(roots)
    elseif ph == "stable"
        best = first(roots)
        bestg = Inf
        for η in roots
            d = _diameters(T, sigma, epsilon)
            rho_angstrom = 6 * η / (pi * sum(x .* m .* d.^3))
            rho = rho_angstrom * ANGSTROM3_PER_M3 / NAV
            a = _ahat_eta(η, T, x, m, sigma, epsilon, kij)
            Z = _z_from_eta(η, T, x, m, sigma, epsilon, kij)
            if Z > 0
                g = log(rho) + a + Z - 1 - log(Z)
                if g < bestg
                    bestg = g
                    best = η
                end
            end
        end
        return best
    end
    throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, mm, ss, ee, mw, kk =
        _validated_inputs(T_K, x, m, sigma_A, epsilon_K, ones(length(_as_vector(m))), kij)
    rho_mol_m3 isa Real && isfinite(rho_mol_m3) && rho_mol_m3 > 0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))
    state = _state_from_rho(rho_mol_m3, T, xx, mm, ss, ee, kk)
    P = state.Z * R * T * rho_mol_m3
    return (
        P_Pa = P,
        Z = state.Z,
        Ares_J_mol = state.Ares_J_mol,
        converged = isfinite(P) && isfinite(state.Z) && state.Z > 0
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase
)
    T, xx, mm, ss, ee, mw, kk =
        _validated_inputs(T_K, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    P_Pa isa Real && isfinite(P_Pa) && P_Pa > 0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))
    ph = phase isa Symbol ? String(phase) : String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    roots = _density_roots(T, P_Pa, xx, mm, ss, ee, kk)
    selected = _select_root(roots, ph, T, P_Pa, xx, mm, ss, ee, kk)

    if selected === nothing
        n = length(xx)
        nanv = fill(NaN, n)
        return (
            rho_mol_m3 = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            Hres_J_mol = NaN,
            Sres_J_mol_K = NaN,
            lnphi = nanv,
            phi = nanv,
            converged = false
        )
    end

    d = _diameters(T, ss, ee)
    rho_angstrom = 6 * selected / (pi * sum(xx .* mm .* d.^3))
    rho = rho_angstrom * ANGSTROM3_PER_M3 / NAV
    result = _state_from_rho(rho, T, xx, mm, ss, ee, kk)
    good = isfinite(result.rho_mol_m3) &&
           isfinite(result.Z) &&
           result.Z > 0 &&
           isfinite(result.Ares_J_mol) &&
           isfinite(result.Hres_J_mol) &&
           isfinite(result.Sres_J_mol_K)

    return (
        rho_mol_m3 = result.rho_mol_m3,
        Z = result.Z,
        Ares_J_mol = result.Ares_J_mol,
        Hres_J_mol = result.Hres_J_mol,
        Sres_J_mol_K = result.Sres_J_mol_K,
        lnphi = result.lnphi,
        phi = result.phi,
        converged = good
    )
end

function _bubble_at_pressure(P, T, xl, m, sigma, epsilon, mw, kij)
    liquid_roots = _density_roots(T, P, xl, m, sigma, epsilon, kij)
    isempty(liquid_roots) && return nothing
    ηl = last(liquid_roots)
    dl = _diameters(T, sigma, epsilon)
    rhol = (6 * ηl / (pi * sum(xl .* m .* dl.^3))) *
           ANGSTROM3_PER_M3 / NAV
    sl = _state_from_rho(rhol, T, xl, m, sigma, epsilon, kij)

    y = copy(xl)
    for _ in 1:100
        vapor_roots = _density_roots(T, P, y, m, sigma, epsilon, kij)
        isempty(vapor_roots) && return nothing
        ηv = first(vapor_roots)
        dv = _diameters(T, sigma, epsilon)
        rhov = (6 * ηv / (pi * sum(y .* m .* dv.^3))) *
               ANGSTROM3_PER_M3 / NAV
        sv = _state_from_rho(rhov, T, y, m, sigma, epsilon, kij)

        w = xl .* exp.(sl.lnphi .- sv.lnphi)
        yn = w ./ sum(w)
        if maximum(abs.(yn .- y)) < 1.0e-9
            y = yn
            break
        end
        y = 0.5 .* y .+ 0.5 .* yn
    end

    vapor_roots = _density_roots(T, P, y, m, sigma, epsilon, kij)
    isempty(vapor_roots) && return nothing
    ηv = first(vapor_roots)
    dv = _diameters(T, sigma, epsilon)
    rhov = (6 * ηv / (pi * sum(y .* m .* dv.^3))) *
           ANGSTROM3_PER_M3 / NAV
    sv = _state_from_rho(rhov, T, y, m, sigma, epsilon, kij)
    w = xl .* exp.(sl.lnphi .- sv.lnphi)

    return (
        residual = log(sum(w)),
        y = w ./ sum(w),
        rho_liquid = rhol,
        rho_vapor = rhov
    )
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    T, xl, mm, ss, ee, mw, kk =
        _validated_inputs(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    length(xl) == 2 || throw(ArgumentError("bubble_point requires a binary mixture"))
    0 < xl[1] < 1 || throw(ArgumentError("bubble_point requires both liquid components"))

    logpressures = collect(range(log(100.0), log(5.0e8), length=70))
    evaluations = Vector{Any}(undef, length(logpressures))
    for i in eachindex(logpressures)
        P = exp(logpressures[i])
        evaluations[i] = _bubble_at_pressure(P, T, xl, mm, ss, ee, mw, kk)
    end

    lo = 0
    hi = 0
    for i in 1:(length(logpressures) - 1)
        a = evaluations[i]
        b = evaluations[i + 1]
        if a !== nothing && b !== nothing &&
           isfinite(a.residual) && isfinite(b.residual) &&
           signbit(a.residual) != signbit(b.residual)
            lo = i
            hi = i + 1
            break
        end
    end

    if lo == 0
        return (
            P_Pa = NaN,
            y_vapor = fill(NaN, 2),
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
    end

    flo = evaluations[lo].residual
    fhi = evaluations[hi].residual
    for _ in 1:70
        mid = (logpressures[lo] + logpressures[hi]) / 2
        pmid = exp(mid)
        emid = _bubble_at_pressure(pmid, T, xl, mm, ss, ee, mw, kk)
        emid === nothing && break
        fm = emid.residual
        if abs(fm) < 1.0e-9
            lo = hi = 0
            final = emid
            Pfinal = pmid
            break
        end
        if signbit(flo) == signbit(fm)
            lo = findfirst(==(lo), lo:hi) === nothing ? lo : lo
            logpressures[lo] = mid
            flo = fm
        else
            logpressures[hi] = mid
            fhi = fm
        end
        final = emid
        Pfinal = pmid
    end

    if !(@isdefined final)
        return (
            P_Pa = NaN,
            y_vapor = fill(NaN, 2),
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
    end

    return (
        P_Pa = Pfinal,
        y_vapor = final.y,
        rho_liquid_mol_m3 = final.rho_liquid,
        rho_vapor_mol_m3 = final.rho_vapor,
        converged = isfinite(Pfinal) && maximum(abs.(final.y)) <= 1.0
    )
end

end