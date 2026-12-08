module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANG3_TO_M3 = 1.0e-30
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

function _prepare(T, x, m, sigma, epsilon, mass, kij; require_mass=false)
    T > 0 || throw(ArgumentError("temperature must be positive"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    n = length(xv)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mv) == n || throw(ArgumentError("m has the wrong length"))
    length(sv) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ev) == n || throw(ArgumentError("epsilon_K has the wrong length"))

    all(isfinite, xv) && all(xv .>= 0.0) ||
        throw(ArgumentError("composition must be finite and nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    abs(sx - 1.0) < 1.0e-8 ||
        throw(ArgumentError("composition must sum to one"))
    xv ./= sx

    all(isfinite, mv) && all(mv .> 0.0) ||
        throw(ArgumentError("m must be finite and positive"))
    all(isfinite, sv) && all(sv .> 0.0) ||
        throw(ArgumentError("sigma_A must be finite and positive"))
    all(isfinite, ev) && all(ev .> 0.0) ||
        throw(ArgumentError("epsilon_K must be finite and positive"))

    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    km = Float64.(kij)
    all(isfinite, km) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(km - transpose(km))) < 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(km))) < 1.0e-10 ||
        throw(ArgumentError("kij diagonal must be zero"))

    if require_mass
        length(mass) == n ||
            throw(ArgumentError("molar_mass_g_mol has the wrong length"))
        mm = Float64.(collect(mass))
        all(isfinite, mm) && all(mm .> 0.0) ||
            throw(ArgumentError("molar mass must be finite and positive"))
    end

    return xv, mv, sv, ev, km
end

function _diameters(T, sigma, epsilon)
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _rho_from_eta(eta, T, x, m, sigma, epsilon)
    eta > 0.0 || throw(ArgumentError("packing fraction must be positive"))
    d = _diameters(T, sigma, epsilon)
    vseg = sum(x .* m .* d.^3)
    rho_angstrom = 6.0 * eta / (pi * vseg)
    rho_angstrom / (NA * ANG3_TO_M3)
end

function _coefficient(c0, c1, c2, mbar)
    q1 = (mbar - 1.0) / mbar
    q2 = q1 * (mbar - 2.0) / mbar
    c0 + q1 * c1 + q2 * c2
end

function _integrals(eta, mbar)
    i1 = 0.0
    i2 = 0.0
    di1 = 0.0
    di2 = 0.0

    for j in 0:6
        aj = _coefficient(A0[j + 1], A1[j + 1], A2[j + 1], mbar)
        bj = _coefficient(B0[j + 1], B1[j + 1], B2[j + 1], mbar)
        p = eta^j
        i1 += aj * p
        i2 += bj * p
        di1 += aj * (j + 1.0) * p
        di2 += bj * (j + 1.0) * p
    end

    return i1, i2, di1, di2
end

function _hard_sphere_a(z)
    z0, z1, z2, z3 = z
    z3 < 1.0 || throw(DomainError(z3, "packing fraction is too large"))

    if z3 < 1.0e-8
        return 4.0 * z3
    end

    l = log1p(-z3)
    (3.0 * z1 * z2 / (1.0 - z3) +
     z2^3 / (z3 * (1.0 - z3)^2) +
     (z2^3 / z3^2 - z0) * l) / z0
end

function _g_hs(di, dj, z3, z2)
    q = di * dj / (di + dj)
    1.0 / (1.0 - z3) +
    q * 3.0 * z2 / (1.0 - z3)^2 +
    q^2 * 2.0 * z2^2 / (1.0 - z3)^3
end

function _rho_dg(di, dj, z3, z2)
    q = di * dj / (di + dj)
    z3 / (1.0 - z3)^2 +
    q * (3.0 * z2 / (1.0 - z3)^2 +
         6.0 * z2 * z3 / (1.0 - z3)^3) +
    q^2 * (4.0 * z2^2 / (1.0 - z3)^3 +
           6.0 * z2^2 * z3 / (1.0 - z3)^4)
end

function _z_hs(z)
    z0, z1, z2, z3 = z
    z3 / (1.0 - z3) +
    3.0 * z1 * z2 / (z0 * (1.0 - z3)^2) +
    z2^3 * (3.0 - z3) / (z0 * (1.0 - z3)^3)
end

function _c1_c2(eta, mbar)
    q1 = (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4
    q2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         ((1.0 - eta) * (2.0 - eta))^2
    c1 = 1.0 / (1.0 + mbar * q1 + (1.0 - mbar) * q2)

    r1 = (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5
    r2 = (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
         ((1.0 - eta) * (2.0 - eta))^3
    c2 = -c1^2 * (mbar * r1 + (1.0 - mbar) * r2)

    return c1, c2
end

function _core(T, rho, x, m, sigma, epsilon, kij)
    rho > 0.0 || throw(ArgumentError("molar density must be positive"))

    d = _diameters(T, sigma, epsilon)
    rho_a3 = rho * NA * ANG3_TO_M3

    zeta = zeros(4)
    for n in 0:3
        zeta[n + 1] = pi / 6.0 * rho_a3 * sum(x .* m .* d.^n)
    end

    eta = zeta[4]
    eta < ETA_MAX + 1.0e-4 ||
        throw(DomainError(eta, "density exceeds the hard-sphere limit"))

    mbar = sum(x .* m)
    ahs = _hard_sphere_a(zeta)

    gii = zeros(length(x))
    rhodgii = zeros(length(x))
    for i in eachindex(x)
        gii[i] = _g_hs(d[i], d[i], eta, zeta[3])
        rhodgii[i] = _rho_dg(d[i], d[i], eta, zeta[3])
    end

    zhs = _z_hs(zeta)
    zhc = mbar * zhs - sum(x .* (m .- 1.0) .* (rhodgii ./ gii))
    ahc = mbar * ahs - sum(x .* (m .- 1.0) .* log.(gii))

    e3 = 0.0
    e23 = 0.0
    for i in eachindex(x), j in eachindex(x)
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        eij > 0.0 ||
            throw(ArgumentError("kij produces a nonpositive unlike energy"))
        sij = 0.5 * (sigma[i] + sigma[j])
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        e3 += w * eij / T
        e23 += w * (eij / T)^2
    end

    i1, i2, di1, di2 = _integrals(eta, mbar)
    c1, c2 = _c1_c2(eta, mbar)

    adisp = -2.0 * pi * rho_a3 * i1 * e3 -
            pi * rho_a3 * mbar * c1 * i2 * e23
    zdisp = -2.0 * pi * rho_a3 * di1 * e3 -
            pi * rho_a3 * mbar * (c1 * di2 + c2 * eta * i2) * e23

    return (ares=ahc + adisp, z=1.0 + zhc + zdisp,
            eta=eta, d=d, rho_a3=rho_a3, mbar=mbar)
end

_ares_only(T, rho, x, m, sigma, epsilon, kij) =
    _core(T, rho, x, m, sigma, epsilon, kij).ares

function _lnphi(T, rho, x, m, sigma, epsilon, kij, z)
    n = length(x)
    h = 1.0e-6
    base = _ares_only(T, rho, x, m, sigma, epsilon, kij)
    deriv = zeros(n)

    for k in 1:n
        xp = copy(x)
        xm = copy(x)
        xp[k] += h
        xm[k] -= h
        deriv[k] = (_ares_only(T, rho, xp, m, sigma, epsilon, kij) -
                    _ares_only(T, rho, xm, m, sigma, epsilon, kij)) / (2.0 * h)
    end

    mu = base .+ (z - 1.0) .+ deriv .- dot(x, deriv)
    mu .- log(z)
end

function _thermo(T, rho, x, m, sigma, epsilon, kij)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    dt = max(1.0e-3, 1.0e-4 * T)

    ap = _ares_only(T + dt, rho, x, m, sigma, epsilon, kij)
    am = _ares_only(T - dt, rho, x, m, sigma, epsilon, kij)
    dadt = (ap - am) / (2.0 * dt)

    hres = R * T * (-T * dadt + c.z - 1.0)
    sres = R * (-T * dadt - c.ares + log(c.z))
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, c.z)

    return c, hres, sres, lnphi
end

function _pressure_at_eta(eta, T, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(eta, T, x, m, sigma, epsilon)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    c.z * R * T * rho
end

function _bisect_eta(target, lo, hi, T, x, m, sigma, epsilon, kij)
    flo = _pressure_at_eta(lo, T, x, m, sigma, epsilon, kij) - target

    for _ in 1:90
        mid = 0.5 * (lo + hi)
        fmid = _pressure_at_eta(mid, T, x, m, sigma, epsilon, kij) - target

        if abs(fmid) <= max(1.0e-6, abs(target) * 1.0e-11)
            return mid
        end

        if flo * fmid <= 0.0
            hi = mid
        else
            lo = mid
            flo = fmid
        end
    end

    0.5 * (lo + hi)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    P > 0.0 || throw(ArgumentError("pressure must be positive"))

    grid = Float64[]
    for q in 0:360
        push!(grid, 10.0^(-12.0 + 9.0 * q / 360.0))
    end
    for q in 1:560
        push!(grid, 1.0e-3 + (ETA_MAX - 1.0e-3) * q / 560.0)
    end

    roots = Float64[]
    previous_eta = grid[1]
    previous_f = _pressure_at_eta(previous_eta, T, x, m, sigma, epsilon, kij) - P

    for eta in grid[2:end]
        f = _pressure_at_eta(eta, T, x, m, sigma, epsilon, kij) - P
        if isfinite(previous_f) && isfinite(f) && previous_f * f < 0.0
            root = _bisect_eta(P, previous_eta, eta, T, x, m, sigma, epsilon, kij)
            if isempty(roots) || abs(root - roots[end]) > 1.0e-7
                push!(roots, root)
            end
        end
        previous_eta = eta
        previous_f = f
    end

    roots
end

function _select_eta(roots, phase, T, x, m, sigma, epsilon, kij)
    isempty(roots) && error("density equation has no physical root")

    ph = phase isa Symbol ? String(phase) : String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    ph == "vapor" && return first(roots)
    ph == "liquid" && return last(roots)

    best = first(roots)
    bestg = Inf
    for eta in roots
        rho = _rho_from_eta(eta, T, x, m, sigma, epsilon)
        c = _core(T, rho, x, m, sigma, epsilon, kij)
        if c.z > 0.0
            g = c.ares + c.z - 1.0 - log(c.z)
            if g < bestg
                bestg = g
                best = eta
            end
        end
    end
    best
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 > 0.0 ||
        throw(ArgumentError("molar density must be positive"))

    xv, mv, sv, ev, km = _prepare(T_K, x, m, sigma_A, epsilon_K,
                                  nothing, kij)
    c = _core(Float64(T_K), Float64(rho_mol_m3),
              xv, mv, sv, ev, km)

    (P_Pa=c.z * R * T_K * rho_mol_m3,
     Z=c.z,
     Ares_J_mol=R * T_K * c.ares,
     converged=true)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase="stable")
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij; phase=phase)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij; phase="stable")
    P_Pa > 0.0 || throw(ArgumentError("pressure must be positive"))

    xv, mv, sv, ev, km = _prepare(T_K, x, m, sigma_A, epsilon_K,
                                  molar_mass_g_mol, kij;
                                  require_mass=true)
    roots = _density_roots(Float64(T_K), Float64(P_Pa),
                           xv, mv, sv, ev, km)
    eta = _select_eta(roots, phase, Float64(T_K),
                      xv, mv, sv, ev, km)
    rho = _rho_from_eta(eta, Float64(T_K), xv, mv, sv, ev)
    c, hres, sres, lnphi = _thermo(Float64(T_K), rho,
                                   xv, mv, sv, ev, km)

    mm = Float64.(collect(molar_mass_g_mol))
    massrho = rho * sum(xv .* (mm ./ 1000.0))

    (rho_mol_m3=rho,
     mass_density_kg_m3=massrho,
     rho_mass_kg_m3=massrho,
     Z=c.z,
     Ares_J_mol=R * T_K * c.ares,
     Hres_J_mol=hres,
     Sres_J_mol_K=sres,
     lnphi=lnphi,
     phi=exp.(lnphi),
     converged=true)
end

function _bubble_at_pressure(T, P, xl, m, sigma, epsilon, kij)
    try
        liquid_roots = _density_roots(T, P, xl, m, sigma, epsilon, kij)
        isempty(liquid_roots) && return nothing

        rhol = _rho_from_eta(last(liquid_roots), T, xl, m, sigma, epsilon)
        cl, _, _, lnphil = _thermo(T, rhol, xl, m, sigma, epsilon, kij)

        function residual(y1)
            y1 > 0.0 && y1 < 1.0 || return nothing
            y = [y1, 1.0 - y1]
            vapor_roots = _density_roots(T, P, y, m, sigma, epsilon, kij)
            isempty(vapor_roots) && return nothing

            rhov = _rho_from_eta(first(vapor_roots), T, y, m, sigma, epsilon)
            cv, _, _, lnphiv = _thermo(T, rhov, y, m, sigma, epsilon, kij)

            r = log(xl[1]) + lnphil[1] - log(y1) - lnphiv[1] -
                (log(xl[2]) + lnphil[2] -
                 log1p(-y1) - lnphiv[2])
            (r, rhov, cv, lnphiv)
        end

        ys = collect(range(1.0e-7, 1.0 - 1.0e-7, length=90))
        previous_y = ys[1]
        previous = residual(previous_y)
        bracket = nothing

        for y in ys[2:end]
            current = residual(y)
            if previous !== nothing && current !== nothing &&
               isfinite(previous[1]) && isfinite(current[1]) &&
               previous[1] * current[1] <= 0.0
                bracket = (previous_y, y)
                break
            end
            previous_y = y
            previous = current
        end

        bracket === nothing && return nothing
        lo, hi = bracket

        for _ in 1:70
            mid = 0.5 * (lo + hi)
            qlo = residual(lo)
            qmid = residual(mid)
            qlo === nothing && break
            qmid === nothing && break

            if qlo[1] * qmid[1] <= 0.0
                hi = mid
            else
                lo = mid
            end
        end

        y1 = 0.5 * (lo + hi)
        q = residual(y1)
        q === nothing && return nothing

        (y=[y1, 1.0 - y1], rhol=rhol, rhov=q[2],
         residual=q[1])
    catch
        nothing
    end
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T_K > 0.0 || throw(ArgumentError("temperature must be positive"))

    xl = Float64.(collect(x_liquid))
    length(xl) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    all(isfinite, xl) && all(xl .> 0.0) ||
        throw(ArgumentError("liquid composition must be strictly positive"))
    abs(sum(xl) - 1.0) < 1.0e-8 ||
        throw(ArgumentError("liquid composition must sum to one"))
    xl ./= sum(xl)

    _, mv, sv, ev, km = _prepare(T_K, xl, m, sigma_A, epsilon_K,
                                 molar_mass_g_mol, kij;
                                 require_mass=true)

    pressures = [10.0^(2.0 + 7.0 * q / 100.0) for q in 0:100]
    valid = Tuple[]

    for p in pressures
        q = _bubble_at_pressure(Float64(T_K), p, xl, mv, sv, ev, km)
        q === nothing || push!(valid, (p, q))
    end

    bracket = nothing
    for i in 2:length(valid)
        q1 = valid[i - 1][2]
        q2 = valid[i][2]
        if q1.residual * q2.residual <= 0.0
            bracket = (valid[i - 1], valid[i])
            break
        end
    end

    bracket === nothing &&
        return (P_Pa=NaN, y_vapor=[NaN, NaN],
                rho_liquid_mol_m3=NaN,
                rho_vapor_mol_m3=NaN,
                converged=false)

    (plo, qlo), (phi, qhi) = bracket

    for _ in 1:60
        pmid = sqrt(plo * phi)
        qm = _bubble_at_pressure(Float64(T_K), pmid,
                                 xl, mv, sv, ev, km)

        if qm === nothing
            plo = pmid
            continue
        end

        if qlo.residual * qm.residual <= 0.0
            phi = pmid
            qhi = qm
        else
            plo = pmid
            qlo = qm
        end
    end

    p = sqrt(plo * phi)
    q = _bubble_at_pressure(Float64(T_K), p, xl, mv, sv, ev, km)

    q === nothing &&
        return (P_Pa=NaN, y_vapor=[NaN, NaN],
                rho_liquid_mol_m3=NaN,
                rho_vapor_mol_m3=NaN,
                converged=false)

    (P_Pa=p,
     y_vapor=q.y ./ sum(q.y),
     rho_liquid_mol_m3=q.rhol,
     rho_vapor_mol_m3=q.rhov,
     converged=true)
end

end