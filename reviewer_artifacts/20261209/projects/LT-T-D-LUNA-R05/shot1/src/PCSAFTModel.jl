module PCSAFTModel

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM3_M3 = 1.0e-30
const ETA_MAX = 0.7404

const A0 = [0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
            97.759208784, -159.59154087, 91.297774084]
const A1 = [-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
            -65.255885330, 83.318680481, -33.746922930]
const A2 = [-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
            -4.1302112531, 13.776631870, -8.6728470368]
const B0 = [0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
            26.855641363, 206.55133841, -355.60235612]
const B1 = [-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
            192.67226447, -161.82646165, -165.20769346]
const B2 = [0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
            -38.804430052, 93.626774077, -29.666905585]

function _vector(v, name)
    try
        a = collect(Float64.(v))
    catch
        throw(ArgumentError("$name must be a numeric vector"))
    end
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, a) || throw(ArgumentError("$name contains a non-finite value"))
    a
end

function _matrix(v, name)
    ndims(v) == 2 || throw(ArgumentError("$name must be a matrix"))
    try
        a = Matrix{Float64}(v)
    catch
        throw(ArgumentError("$name must be a numeric matrix"))
    end
    all(isfinite, a) || throw(ArgumentError("$name contains a non-finite value"))
    a
end

function _validated_inputs(x, m, sigma_A, epsilon_K, kij; molar_mass_g_mol=nothing)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma_A, "sigma_A")
    ee = _vector(epsilon_K, "epsilon_K")
    n = length(xx)

    n <= 2 || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n || throw(ArgumentError("x and m have different lengths"))
    length(ss) == n || throw(ArgumentError("x and sigma_A have different lengths"))
    length(ee) == n || throw(ArgumentError("x and epsilon_K have different lengths"))

    abs(sum(xx) - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    all(xx .>= 0.0) || throw(ArgumentError("mole fractions must be nonnegative"))
    sum(xx) > 0.0 || throw(ArgumentError("at least one mole fraction must be positive"))
    all(mm .> 0.0) || throw(ArgumentError("segment numbers must be positive"))
    all(ss .> 0.0) || throw(ArgumentError("segment diameters must be positive"))
    all(ee .> 0.0) || throw(ArgumentError("segment energies must be positive"))

    K = _matrix(kij, "kij")
    size(K) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 || throw(ArgumentError("kij diagonal must be zero"))
        for j in i+1:n
            isapprox(K[i, j], K[j, i]; rtol=1.0e-10, atol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    if molar_mass_g_mol === nothing
        return xx, mm, ss, ee, K
    end

    M = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(M) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(M .> 0.0) || throw(ArgumentError("molar masses must be positive"))
    return xx, mm, ss, ee, K, M
end

_diameters(T, sigma, epsilon) = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))

function _universal_coefficients(mbar)
    q1 = (mbar - 1.0) / mbar
    q2 = q1 * (mbar - 2.0) / mbar
    A0 .+ q1 .* A1 .+ q2 .* A2, B0 .+ q1 .* B1 .+ q2 .* B2
end

function _eos_eta(T, eta, x, m, sigma, epsilon, kij)
    0.0 < eta < ETA_MAX ||
        throw(ArgumentError("reduced density is outside the physical range"))

    d = _diameters(T, sigma, epsilon)
    mbar = dot(x, m)
    wm = x .* m
    d3 = dot(wm, d .^ 3)
    d3 > 0.0 || throw(ArgumentError("invalid segment moment"))

    rhoN = (6.0 / π) * eta / d3
    z0 = (π / 6.0) * rhoN * sum(wm)
    z1 = (π / 6.0) * rhoN * dot(wm, d)
    z2 = (π / 6.0) * rhoN * dot(wm, d .^ 2)
    z3 = (π / 6.0) * rhoN * d3
    om = 1.0 - z3

    Zhs = z3 / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 * z2^3 - z3 * z2^3) / (z0 * om^3)

    gii = similar(d)
    rho_dgii = similar(d)
    for i in eachindex(d)
        q = 0.5 * d[i]
        gii[i] = 1.0 / om + 3.0 * q * z2 / om^2 +
                 2.0 * q^2 * z2^2 / om^3
        rho_dgii[i] = z3 / om^2 +
                      q * (3.0 * z2 / om^2 + 6.0 * z2 * z3 / om^3) +
                      q^2 * (4.0 * z2^2 / om^3 + 6.0 * z2^2 * z3 / om^4)
    end

    Zhc = mbar * Zhs
    for i in eachindex(d)
        Zhc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    C1 = 1.0 / (
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((1.0 - eta)^2 * (2.0 - eta)^2)
    )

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
    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        M1 += w * eij / T
        M2 += w * (eij / T)^2
    end

    Zdisp = -2.0 * π * rhoN * d_eta_I1 * M1 -
            π * rhoN * mbar * (C1 * d_eta_I2 + C2 * eta * I2) * M2

    Z = 1.0 + Zhc + Zdisp

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / z3 / om^2 +
        (z2^3 / z3^2 - z0) * log1p(-z3)
    ) / z0

    ahc = mbar * ahs
    for i in eachindex(d)
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * π * rhoN * I1 * M1 -
            π * rhoN * mbar * C1 * I2 * M2

    ares = ahc + adisp
    rho_mol = rhoN * 1.0e30 / NA
    P = Z * R * T * rho_mol

    return (eta=eta, rhoN=rhoN, rho_mol=rho_mol, Z=Z, P=P,
            ares=ares, gii=gii, d=d, z3=z3)
end

function _eos_density(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_mol > 0.0 || throw(ArgumentError("molar density must be positive"))
    d = _diameters(T, sigma, epsilon)
    eta = (π / 6.0) * rho_mol * NA * ANGSTROM3_M3 * dot(x .* m, d .^ 3)
    _eos_eta(T, eta, x, m, sigma, epsilon, kij)
end

function _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
    _eos_eta(T, eta, x, m, sigma, epsilon, kij).P
end

function _bisection_root(T, target, lo, hi, x, m, sigma, epsilon, kij)
    flo = _pressure_at_eta(T, lo, x, m, sigma, epsilon, kij) - target
    for _ in 1:120
        mid = 0.5 * (lo + hi)
        fm = _pressure_at_eta(T, mid, x, m, sigma, epsilon, kij) - target
        if abs(fm) <= 1.0e-11 * max(abs(target), 1.0)
            return mid
        end
        if flo * fm <= 0.0
            hi = mid
        else
            lo = mid
            flo = fm
        end
        abs(hi - lo) <= 1.0e-12 * max(mid, 1.0e-5) &&
            return 0.5 * (lo + hi)
    end
    0.5 * (lo + hi)
end

function _find_roots(T, target, x, m, sigma, epsilon, kij)
    grid = vcat(10.0 .^ collect(range(-16.0, -2.0; length=240)),
                collect(range(0.01, ETA_MAX - 2.0e-4; length=360)))
    roots = Float64[]
    prev_eta = grid[1]
    prev_f = _pressure_at_eta(T, prev_eta, x, m, sigma, epsilon, kij) - target

    for eta in grid[2:end]
        f = _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij) - target
        if isfinite(prev_f) && isfinite(f) && prev_f * f < 0.0
            root = _bisection_root(T, target, prev_eta, eta, x, m, sigma, epsilon, kij)
            if isempty(roots) ||
               all(abs(root - r) > 1.0e-7 * max(root, r, 1.0e-5) for r in roots)
                push!(roots, root)
            end
        end
        prev_eta = eta
        prev_f = f
    end
    sort!(roots)
    roots
end

function _newton_fallback(T, target, x, m, sigma, epsilon, kij, phase)
    eta = phase == "vapor" ? 1.0e-6 : 0.5
    for _ in 1:120
        e = _eos_eta(T, eta, x, m, sigma, epsilon, kij)
        err = e.P - target
        abs(err) <= 1.0e-9 * max(abs(target), 1.0) && return eta

        h = max(1.0e-8, 1.0e-4 * eta)
        lo = max(1.0e-14, eta - h)
        hi = min(ETA_MAX - 1.0e-6, eta + h)
        der = (_pressure_at_eta(T, hi, x, m, sigma, epsilon, kij) -
               _pressure_at_eta(T, lo, x, m, sigma, epsilon, kij)) / (hi - lo)
        isfinite(der) && abs(der) > 0.0 || return nothing
        eta = clamp(eta - err / der, 1.0e-14, ETA_MAX - 1.0e-6)
    end
    nothing
end

function _select_root(roots, phase, T, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    scores = Float64[]
    for eta in roots
        e = _eos_eta(T, eta, x, m, sigma, epsilon, kij)
        push!(scores, e.Z > 0.0 ? e.ares + e.Z - 1.0 - log(e.Z) : Inf)
    end
    roots[argmin(scores)]
end

function _residual_total(T, rho_mol, nvec, m, sigma, epsilon, kij)
    nt = sum(nvec)
    nt > 0.0 || throw(ArgumentError("invalid mole-number perturbation"))
    x = nvec ./ nt
    nt * _eos_density(T, rho_mol * nt, x, m, sigma, epsilon, kij).ares
end

function _residual_mu(T, rho_mol, x, m, sigma, epsilon, kij, base)
    mu = zeros(Float64, length(x))
    for k in eachindex(x)
        h = min(1.0e-6, max(1.0e-8, 1.0e-4 * max(x[k], 1.0e-4)))
        np = copy(x)
        np[k] += h
        fp = _residual_total(T, rho_mol, np, m, sigma, epsilon, kij)
        if x[k] > h
            nm = copy(x)
            nm[k] -= h
            fm = _residual_total(T, rho_mol, nm, m, sigma, epsilon, kij)
            mu[k] = (fp - fm) / (2.0 * h)
        else
            mu[k] = (fp - base.ares) / h
        end
    end
    mu
end

function _phase_evaluation(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _find_roots(T, P, x, m, sigma, epsilon, kij)
    eta = _select_root(roots, phase, T, x, m, sigma, epsilon, kij)
    eta === nothing && (eta = _newton_fallback(T, P, x, m, sigma, epsilon, kij, phase))
    eta === nothing && return nothing

    e = _eos_eta(T, eta, x, m, sigma, epsilon, kij)
    e.Z > 0.0 || return nothing
    mu = _residual_mu(T, e.rho_mol, x, m, sigma, epsilon, kij, e)
    lnphi = mu .- log(e.Z)
    all(isfinite, lnphi) || return nothing
    (e=e, lnphi=lnphi)
end

function _state_failure(n, phase)
    v = fill(NaN, n)
    (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
     Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
     lnphi=v, phi=copy(v), converged=false, phase=phase)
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
    hT = min(1.0e-3, 1.0e-4 * T, 0.25 * T)
    e1 = _eos_density(T - hT, e.rho_mol, xx, mm, ss, ee, K)
    e2 = _eos_density(T + hT, e.rho_mol, xx, mm, ss, ee, K)
    dadt = (e2.ares - e1.ares) / (2.0 * hT)

    hres_rt = -T * dadt + e.Z - 1.0
    sres_r = -T * dadt - e.ares
    rho_mass = e.rho_mol * dot(xx, M) / 1000.0

    good = isfinite(e.rho_mol) && isfinite(e.Z) && e.Z > 0.0 &&
           isfinite(e.ares) && isfinite(hres_rt) && isfinite(sres_r) &&
           all(isfinite, q.lnphi)

    good || return _state_failure(length(xx), ph)

    (rho_mol_m3=e.rho_mol,
     rho_kg_m3=rho_mass,
     Z=e.Z,
     Ares_J_mol=R * T * e.ares,
     Hres_J_mol=R * T * hres_rt,
     Sres_J_mol_K=R * sres_r,
     lnphi=q.lnphi,
     phi=exp.(q.lnphi),
     converged=true,
     phase=ph,
     eta=e.eta)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    rho > 0.0 || throw(ArgumentError("molar density must be positive"))

    xx, mm, ss, ee, K = _validated_inputs(x, m, sigma_A, epsilon_K, kij)
    e = _eos_density(T, rho, xx, mm, ss, ee, K)
    good = isfinite(e.P) && isfinite(e.Z) && e.Z > 0.0 && isfinite(e.ares)

    (P_Pa=good ? e.P : NaN,
     Z=good ? e.Z : NaN,
     Ares_J_mol=good ? R * T * e.ares : NaN,
     converged=good,
     rho_mol_m3=rho,
     eta=e.eta)
end

_logistic(v) = v >= 0.0 ? 1.0 / (1.0 + exp(-v)) : exp(v) / (1.0 + exp(v))
_logit(y) = log(y / (1.0 - y))

function _bubble_residual(T, P, xliq, y1, m, sigma, epsilon, kij)
    y = [y1, 1.0 - y1]
    ql = _phase_evaluation(T, P, xliq, m, sigma, epsilon, kij, "liquid")
    qv = _phase_evaluation(T, P, y, m, sigma, epsilon, kij, "vapor")
    (ql === nothing || qv === nothing) && return nothing
    F = log.(xliq) .+ ql.lnphi .- log.(y) .- qv.lnphi
    (F=F, liquid=ql, vapor=qv)
end

function _bubble_try(T, xliq, m, sigma, epsilon, kij, pstart, ystart)
    u = log(pstart)
    v = _logit(ystart)

    for _ in 1:80
        P = exp(clamp(u, log(1.0e-3), log(1.0e10)))
        y1 = clamp(_logistic(clamp(v, -35.0, 35.0)), 1.0e-14, 1.0 - 1.0e-14)
        q = _bubble_residual(T, P, xliq, y1, m, sigma, epsilon, kij)
        q === nothing && return nothing

        norm(q.F, Inf) < 1.0e-8 &&
            return (P_Pa=P, y_vapor=[y1, 1.0 - y1],
                    rho_liquid_mol_m3=q.liquid.e.rho_mol,
                    rho_vapor_mol_m3=q.vapor.e.rho_mol,
                    converged=true)

        du = 2.0e-4
        dv = 2.0e-4
        qp = _bubble_residual(T, exp(clamp(u + du, log(1.0e-3), log(1.0e10))),
                              xliq, y1, m, sigma, epsilon, kij)
        qv = _bubble_residual(T, P, xliq,
                              clamp(_logistic(clamp(v + dv, -35.0, 35.0)),
                                    1.0e-14, 1.0 - 1.0e-14),
                              m, sigma, epsilon, kij)
        (qp === nothing || qv === nothing) && return nothing

        J11 = (qp.F[1] - q.F[1]) / du
        J21 = (qp.F[2] - q.F[2]) / du
        J12 = (qv.F[1] - q.F[1]) / dv
        J22 = (qv.F[2] - q.F[2]) / dv
        det = J11 * J22 - J12 * J21
        isfinite(det) && abs(det) > 1.0e-14 || return nothing

        su = (-q.F[1] * J22 + J12 * q.F[2]) / det
        sv = (-J11 * q.F[2] + q.F[1] * J21) / det
        oldnorm = norm(q.F, Inf)
        accepted = false

        for damp in (1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125)
            un = clamp(u + damp * su, log(1.0e-3), log(1.0e10))
            vn = clamp(v + damp * sv, -35.0, 35.0)
            qn = _bubble_residual(T, exp(un), xliq, _logistic(vn),
                                  m, sigma, epsilon, kij)
            if qn !== nothing && norm(qn.F, Inf) < oldnorm
                u = un
                v = vn
                accepted = true
                break
            end
        end
        accepted || return nothing
    end
    nothing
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
    all(xx .> 0.0) && all(xx .< 1.0) ||
        throw(ArgumentError("bubble composition must be strictly interior"))

    for p0 in (1.0e3, 1.0e4, 1.0e5, 1.0e6, 1.0e7, 1.0e8)
        for y0 in (xx[1], 0.1, 0.5, 0.9)
            0.0 < y0 < 1.0 || continue
            result = _bubble_try(T, xx, mm, ss, ee, K, p0, y0)
            result !== nothing && return result
        end
    end

    (P_Pa=NaN, y_vapor=[NaN, NaN],
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false)
end

end