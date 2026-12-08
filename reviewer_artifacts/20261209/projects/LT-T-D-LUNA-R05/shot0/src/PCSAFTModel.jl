module PCSAFTModel

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM3_M3 = 1.0e-30
const ETA_MAX = 0.7404
const PI = π

const A0 = [
    0.9105631445,
    0.6361281449,
    2.6861347891,
   -26.547362491,
    97.759208784,
  -159.59154087,
    91.297774084
]

const A1 = [
   -0.3084016918,
    0.1860531159,
   -2.5030047259,
   21.419793629,
  -65.255885330,
   83.318680481,
  -33.746922930
]

const A2 = [
   -0.0906148351,
    0.4527842806,
    0.5962700728,
   -1.7241829131,
   -4.1302112531,
   13.776631870,
   -8.6728470368
]

const B0 = [
    0.7240946941,
    2.2382791861,
   -4.0025849485,
  -21.003576815,
   26.855641363,
  206.55133841,
 -355.60235612
]

const B1 = [
   -0.5755498075,
    0.6995095521,
    3.8925673390,
  -17.215471648,
  192.67226447,
 -161.82646165,
 -165.20769346
]

const B2 = [
    0.0976883116,
   -0.2557574982,
   -9.1558561530,
   20.642075974,
  -38.804430052,
   93.626774077,
  -29.666905585
]

function _vector(v, name)
    try
        a = collect(Float64.(v))
    catch
        throw(ArgumentError("$name must be a numeric vector"))
    end
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, a) || throw(ArgumentError("$name contains a non-finite value"))
    return a
end

function _matrix(v, name)
    ndims(v) == 2 || throw(ArgumentError("$name must be a matrix"))
    try
        a = Matrix{Float64}(v)
    catch
        throw(ArgumentError("$name must be a numeric matrix"))
    end
    all(isfinite, a) || throw(ArgumentError("$name contains a non-finite value"))
    return a
end

function _validated_inputs(x, m, sigma_A, epsilon_K, kij;
                           molar_mass_g_mol=nothing)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma_A, "sigma_A")
    ee = _vector(epsilon_K, "epsilon_K")
    n = length(xx)

    n == length(mm) || throw(ArgumentError("x and m have different lengths"))
    n == length(ss) || throw(ArgumentError("x and sigma_A have different lengths"))
    n == length(ee) || throw(ArgumentError("x and epsilon_K have different lengths"))
    n <= 2 || throw(ArgumentError("only one- and two-component systems are supported"))

    abs(sum(xx) - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must be normalized to sum to one"))
    all(xx .>= 0.0) || throw(ArgumentError("mole fractions must be nonnegative"))
    sum(xx) > 0.0 || throw(ArgumentError("at least one mole fraction must be positive"))
    all(mm .> 0.0) || throw(ArgumentError("segment numbers must be positive"))
    all(ss .> 0.0) || throw(ArgumentError("segment diameters must be positive"))
    all(ee .> 0.0) || throw(ArgumentError("segment energies must be positive"))

    K = _matrix(kij, "kij")
    size(K) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in i+1:n
            isapprox(K[i, j], K[j, i]; rtol=1.0e-10, atol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    if molar_mass_g_mol !== nothing
        M = _vector(molar_mass_g_mol, "molar_mass_g_mol")
        length(M) == n ||
            throw(ArgumentError("molar_mass_g_mol has the wrong length"))
        all(M .> 0.0) ||
            throw(ArgumentError("molar masses must be positive"))
        return xx, mm, ss, ee, K, M
    end

    return xx, mm, ss, ee, K
end

function _diameters(T, sigma_A, epsilon_K)
    sigma_A .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon_K ./ T))
end

function _universal_coefficients(mbar)
    q1 = (mbar - 1.0) / mbar
    q2 = q1 * (mbar - 2.0) / mbar
    a = A0 .+ q1 .* A1 .+ q2 .* A2
    b = B0 .+ q1 .* B1 .+ q2 .* B2
    return a, b
end

function _eos_eta(T, eta, x, m, sigma_A, epsilon_K, kij)
    eta > 0.0 || throw(ArgumentError("reduced density must be positive"))
    eta < ETA_MAX || throw(ArgumentError("reduced density exceeds the physical packing limit"))

    d = _diameters(T, sigma_A, epsilon_K)
    mbar = dot(x, m)
    d3moment = dot(x .* m, d .^ 3)
    d3moment > 0.0 || throw(ArgumentError("invalid segment moment"))

    rhoN = (6.0 / PI) * eta / d3moment
    zeta0 = (PI / 6.0) * rhoN * dot(x .* m, ones(length(x)))
    zeta1 = (PI / 6.0) * rhoN * dot(x .* m, d)
    zeta2 = (PI / 6.0) * rhoN * dot(x .* m, d .^ 2)
    zeta3 = (PI / 6.0) * rhoN * dot(x .* m, d .^ 3)

    om = 1.0 - zeta3

    Zhs = zeta3 / om +
          3.0 * zeta1 * zeta2 / zeta0 / om^2 +
          (3.0 * zeta2^3 - zeta3 * zeta2^3) / zeta0 / om^3

    gii = similar(d)
    rho_dgii = similar(d)

    for i in eachindex(d)
        q = d[i] * d[i] / (2.0 * d[i])
        gii[i] = 1.0 / om +
                 q * 3.0 * zeta2 / om^2 +
                 q^2 * 2.0 * zeta2^2 / om^3

        rho_dgii[i] = zeta3 / om^2 +
                      q * (3.0 * zeta2 / om^2 + 6.0 * zeta2 * zeta3 / om^3) +
                      q^2 * (4.0 * zeta2^2 / om^3 +
                             6.0 * zeta2^2 * zeta3 / om^4)
    end

    Zhc = mbar * Zhs
    for i in eachindex(d)
        Zhc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    c1den = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4 +
            (1.0 - mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            ((1.0 - eta)^2 * (2.0 - eta)^2)
    C1 = 1.0 / c1den

    a, b = _universal_coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0

    for i in 0:6
        ep = eta^i
        I1 += a[i + 1] * ep
        I2 += b[i + 1] * ep
        d_eta_I1 += a[i + 1] * (i + 1.0) * ep
        d_eta_I2 += b[i + 1] * (i + 1.0) * ep
    end

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta)^3 * (2.0 - eta)^3)
    )

    M1 = 0.0
    M2 = 0.0
    n = length(x)

    for i in 1:n
        for j in 1:n
            sij = 0.5 * (sigma_A[i] + sigma_A[j])
            eij = sqrt(epsilon_K[i] * epsilon_K[j]) * (1.0 - kij[i, j])
            weight = x[i] * x[j] * m[i] * m[j] * sij^3
            M1 += weight * eij / T
            M2 += weight * (eij / T)^2
        end
    end

    Zdisp = -2.0 * PI * rhoN * d_eta_I1 * M1 -
            PI * rhoN * mbar * (C1 * d_eta_I2 + C2 * eta * I2) * M2

    Z = 1.0 + Zhc + Zdisp

    zeta3_safe = max(zeta3, 1.0e-300)
    ahs = (
        3.0 * zeta1 * zeta2 / om +
        zeta2^3 / zeta3_safe / om^2 +
        (zeta2^3 / zeta3_safe^2 - zeta0) * log1p(-zeta3)
    ) / zeta0

    ahc = mbar * ahs
    for i in eachindex(d)
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * PI * rhoN * I1 * M1 -
            PI * rhoN * mbar * C1 * I2 * M2

    ares = ahc + adisp
    rho_mol = rhoN * 1.0e30 / NA
    P = Z * R * T * rho_mol

    return (
        eta=eta,
        rhoN=rhoN,
        rho_mol=rho_mol,
        d=d,
        zeta3=zeta3,
        Zhs=Zhs,
        Zhc=Zhc,
        Zdisp=Zdisp,
        I1=I1,
        I2=I2,
        C1=C1,
        C2=C2,
        ares=ares,
        P=P
    )
end

function _eos_density(T, rho_mol, x, m, sigma_A, epsilon_K, kij)
    rho_mol > 0.0 || throw(ArgumentError("molar density must be positive"))
    d = _diameters(T, sigma_A, epsilon_K)
    d3moment = dot(x .* m, d .^ 3)
    rhoN = rho_mol * NA * ANGSTROM3_M3
    eta = (PI / 6.0) * rhoN * d3moment
    eta < ETA_MAX || throw(ArgumentError("density exceeds the physical packing limit"))
    return _eos_eta(T, eta, x, m, sigma_A, epsilon_K, kij)
end

function _pressure_at_eta(T, eta, x, m, sigma_A, epsilon_K, kij)
    _eos_eta(T, eta, x, m, sigma_A, epsilon_K, kij).P
end

function _bisection_root(T, target, lo, hi, x, m, sigma_A, epsilon_K, kij)
    flo = _pressure_at_eta(T, lo, x, m, sigma_A, epsilon_K, kij) - target
    fhi = _pressure_at_eta(T, hi, x, m, sigma_A, epsilon_K, kij) - target

    for _ in 1:110
        mid = 0.5 * (lo + hi)
        fm = _pressure_at_eta(T, mid, x, m, sigma_A, epsilon_K, kij) - target

        if abs(fm) / max(abs(target), 1.0) < 1.0e-11
            return mid
        end

        if flo * fm <= 0.0
            hi = mid
            fhi = fm
        else
            lo = mid
            flo = fm
        end

        if abs(hi - lo) < 1.0e-12 * max(mid, 1.0e-5)
            return 0.5 * (lo + hi)
        end
    end

    return 0.5 * (lo + hi)
end

function _find_roots(T, target, x, m, sigma_A, epsilon_K, kij)
    etas = vcat(
        [10.0^q for q in range(-16.0, -2.0; length=240)],
        collect(range(0.01, ETA_MAX - 2.0e-4; length=320))
    )

    roots = Float64[]
    prev_eta = etas[1]
    prev_f = _pressure_at_eta(T, prev_eta, x, m, sigma_A, epsilon_K, kij) - target

    if prev_f == 0.0
        push!(roots, prev_eta)
    end

    for eta in etas[2:end]
        f = _pressure_at_eta(T, eta, x, m, sigma_A, epsilon_K, kij) - target

        if f == 0.0
            push!(roots, eta)
        elseif isfinite(prev_f) && isfinite(f) && prev_f * f < 0.0
            r = _bisection_root(
                T, target, prev_eta, eta, x, m, sigma_A, epsilon_K, kij
            )
            if isempty(roots) || all(abs(r - q) > 1.0e-7 * max(r, q, 1.0e-5) for q in roots)
                push!(roots, r)
            end
        end

        prev_eta = eta
        prev_f = f
    end

    sort!(roots)
    return roots
end

function _newton_fallback(T, target, x, m, sigma_A, epsilon_K, kij, phase)
    eta = phase == "vapor" ? 1.0e-6 : 0.5

    for _ in 1:100
        p0 = _pressure_at_eta(T, eta, x, m, sigma_A, epsilon_K, kij)
        err = p0 - target
        if abs(err) / max(abs(target), 1.0) < 1.0e-9
            return eta
        end

        h = max(1.0e-8, 1.0e-4 * eta)
        lo = max(1.0e-14, eta - h)
        hi = min(ETA_MAX - 1.0e-6, eta + h)
        p1 = _pressure_at_eta(T, lo, x, m, sigma_A, epsilon_K, kij)
        p2 = _pressure_at_eta(T, hi, x, m, sigma_A, epsilon_K, kij)
        deriv = (p2 - p1) / (hi - lo)

        isfinite(deriv) && abs(deriv) > 0.0 || break
        candidate = clamp(eta - err / deriv, 1.0e-14, ETA_MAX - 1.0e-6)

        if abs(candidate - eta) < 1.0e-12 * max(eta, 1.0e-5)
            return candidate
        end

        eta = candidate
    end

    return nothing
end

function _select_root(roots, phase, T, x, m, sigma_A, epsilon_K, kij)
    isempty(roots) && return nothing

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    scores = Float64[]
    for eta in roots
        e = _eos_eta(T, eta, x, m, sigma_A, epsilon_K, kij)
        if e.Z > 0.0 && isfinite(e.Z)
            push!(scores, e.ares + e.Z - 1.0 - log(e.Z))
        else
            push!(scores, Inf)
        end
    end

    return roots[argmin(scores)]
end

function _residual_helmholtz_total(T, rho_mol, nvec, m, sigma_A, epsilon_K, kij)
    nt = sum(nvec)
    nt > 0.0 || throw(ArgumentError("invalid mole-number perturbation"))
    xx = nvec ./ nt
    e = _eos_density(T, rho_mol * nt, xx, m, sigma_A, epsilon_K, kij)
    return nt * e.ares
end

function _residual_mu_rt(T, rho_mol, x, m, sigma_A, epsilon_K, kij, base)
    n = length(x)
    mu = zeros(Float64, n)

    for k in 1:n
        h = min(1.0e-5, max(1.0e-8, 1.0e-3 * x[k] + 1.0e-8))
        nplus = copy(x)
        nplus[k] += h
        fp = _residual_helmholtz_total(
            T, rho_mol, nplus, m, sigma_A, epsilon_K, kij
        )

        if x[k] > h
            nminus = copy(x)
            nminus[k] -= h
            fm = _residual_helmholtz_total(
                T, rho_mol, nminus, m, sigma_A, epsilon_K, kij
            )
            mu[k] = (fp - fm) / (2.0 * h)
        else
            mu[k] = (fp - base.ares) / h
        end
    end

    return mu
end

function _phase_evaluation(T, P, x, m, sigma_A, epsilon_K, kij, phase)
    roots = _find_roots(T, P, x, m, sigma_A, epsilon_K, kij)
    eta = _select_root(roots, phase, T, x, m, sigma_A, epsilon_K, kij)

    if eta === nothing
        eta = _newton_fallback(T, P, x, m, sigma_A, epsilon_K, kij, phase)
        eta === nothing && return nothing
    end

    e = _eos_eta(T, eta, x, m, sigma_A, epsilon_K, kij)
    mu = _residual_mu_rt(T, e.rho_mol, x, m, sigma_A, epsilon_K, kij, e)
    lnphi = mu .- log(e.Z)

    return (e=e, mu_rt=mu, lnphi=lnphi, eta=eta)
end

function _state_failure(n, phase)
    nanv = fill(NaN, n)
    return (
        rho_mol_m3=NaN,
        rho_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=nanv,
        phi=copy(nanv),
        converged=false,
        phase=phase
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    P > 0.0 || throw(ArgumentError("pressure must be positive"))

    xx, mm, ss, ee, K, M = _validated_inputs(
        x, m, sigma_A, epsilon_K, kij;
        molar_mass_g_mol=molar_mass_g_mol
    )

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    q = _phase_evaluation(T, P, xx, mm, ss, ee, K, ph)
    q === nothing && return _state_failure(length(xx), ph)

    e = q.e
    hT = min(1.0e-3, 1.0e-4 * T)
    hT = min(hT, 0.25 * T)

    e1 = _eos_density(T - hT, e.rho_mol, xx, mm, ss, ee, K)
    e2 = _eos_density(T + hT, e.rho_mol, xx, mm, ss, ee, K)
    dadt = (e2.ares - e1.ares) / (2.0 * hT)

    hres_rt = -T * dadt + e.Z - 1.0
    sres_r = -T * dadt + e.ares + log(e.Z)

    rho_mass = e.rho_mol * dot(xx, M) / 1000.0

    good = isfinite(e.rho_mol) &&
           isfinite(e.Z) &&
           e.Z > 0.0 &&
           all(isfinite, q.lnphi) &&
           isfinite(hres_rt) &&
           isfinite(sres_r)

    if !good
        return _state_failure(length(xx), ph)
    end

    return (
        rho_mol_m3=e.rho_mol,
        rho_kg_m3=rho_mass,
        Z=e.Z,
        Ares_J_mol=R * T * e.ares,
        Hres_J_mol=R * T * hres_rt,
        Sres_J_mol_K=R * sres_r,
        lnphi=q.lnphi,
        phi=exp.(q.lnphi),
        converged=true,
        phase=ph,
        eta=e.eta
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    rho > 0.0 || throw(ArgumentError("molar density must be positive"))

    xx, mm, ss, ee, K = _validated_inputs(x, m, sigma_A, epsilon_K, kij)
    e = _eos_density(T, rho, xx, mm, ss, ee, K)

    good = isfinite(e.P) && isfinite(e.Z) && e.Z > 0.0 && isfinite(e.ares)

    return (
        P_Pa=good ? e.P : NaN,
        Z=good ? e.Z : NaN,
        Ares_J_mol=good ? R * T * e.ares : NaN,
        converged=good,
        rho_mol_m3=rho,
        eta=e.eta
    )
end

function _logistic(v)
    if v >= 0.0
        z = exp(-v)
        return 1.0 / (1.0 + z)
    else
        z = exp(v)
        return z / (1.0 + z)
    end
end

function _logit(y)
    log(y / (1.0 - y))
end

function _bubble_residual(T, P, xliq, y1, m, sigma_A, epsilon_K, kij)
    y = [y1, 1.0 - y1]
    ql = _phase_evaluation(T, P, xliq, m, sigma_A, epsilon_K, kij, "liquid")
    qv = _phase_evaluation(T, P, y, m, sigma_A, epsilon_K, kij, "vapor")

    (ql === nothing || qv === nothing) && return nothing

    F = log.(xliq) .+ ql.lnphi .- log.(y) .- qv.lnphi
    return (F=F, liquid=ql, vapor=qv)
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

function _bubble_try(T, xliq, m, sigma_A, epsilon_K, kij, pstart, ystart)
    u = log(pstart)
    v = _logit(ystart)
    last = nothing

    for _ in 1:70
        P = exp(clamp(u, log(1.0e-3), log(1.0e10)))
        y1 = clamp(_logistic(clamp(v, -35.0, 35.0)), 1.0e-14, 1.0 - 1.0e-14)

        q = _bubble_residual(T, P, xliq, y1, m, sigma_A, epsilon_K, kij)
        q === nothing && return nothing
        last = q

        if norm(q.F, Inf) < 1.0e-8
            return (
                P_Pa=P,
                y_vapor=[y1, 1.0 - y1],
                rho_liquid_mol_m3=q.liquid.e.rho_mol,
                rho_vapor_mol_m3=q.vapor.e.rho_mol,
                converged=true
            )
        end

        du = 2.0e-4
        dv = 2.0e-4

        qp = _bubble_residual(
            T, exp(clamp(u + du, log(1.0e-3), log(1.0e10))),
            xliq, y1, m, sigma_A, epsilon_K, kij
        )
        qv = _bubble_residual(
            T, P, xliq,
            clamp(_logistic(clamp(v + dv, -35.0, 35.0)), 1.0e-14, 1.0 - 1.0e-14),
            m, sigma_A, epsilon_K, kij
        )

        (qp === nothing || qv === nothing) && return nothing

        J11 = (qp.F[1] - q.F[1]) / du
        J21 = (qp.F[2] - q.F[2]) / du
        J12 = (qv.F[1] - q.F[1]) / dv
        J22 = (qv.F[2] - q.F[2]) / dv

        det = J11 * J22 - J12 * J21
        isfinite(det) && abs(det) > 1.0e-14 || return nothing

        step_u = (-q.F[1] * J22 + J12 * q.F[2]) / det
        step_v = (-J11 * q.F[2] + q.F[1] * J21) / det

        oldnorm = norm(q.F, Inf)
        accepted = false

        for damp in (1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125)
            un = clamp(u + damp * step_u, log(1.0e-3), log(1.0e10))
            vn = clamp(v + damp * step_v, -35.0, 35.0)
            pn = exp(un)
            yn = clamp(_logistic(vn), 1.0e-14, 1.0 - 1.0e-14)
            qn = _bubble_residual(
                T, pn, xliq, yn, m, sigma_A, epsilon_K, kij
            )

            if qn !== nothing && norm(qn.F, Inf) < oldnorm
                u = un
                v = vn
                accepted = true
                break
            end
        end

        accepted || return nothing
    end

    return nothing
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))

    xx, mm, ss, ee, K, _ = _validated_inputs(
        x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass_g_mol=molar_mass_g_mol
    )

    length(xx) == 2 || throw(ArgumentError("bubble_point requires two components"))
    all(xx .> 0.0) ||
        throw(ArgumentError("bubble-point liquid composition must be strictly positive"))
    all(xx .< 1.0) ||
        throw(ArgumentError("bubble-point liquid composition must be strictly between zero and one"))

    pstarts = (1.0e3, 1.0e4, 1.0e5, 1.0e6, 1.0e7, 1.0e8)
    ystarts = (xx[1], 0.5, 0.1, 0.9)

    for p0 in pstarts
        for y0 in ystarts
            y0 > 0.0 && y0 < 1.0 || continue
            result = _bubble_try(T, xx, mm, ss, ee, K, p0, y0)
            result !== nothing && result.converged && return result
        end
    end

    return _bubble_failure()
end

end