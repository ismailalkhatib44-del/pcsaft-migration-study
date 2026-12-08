module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const A3_PER_M3 = 1.0e30
const ETA_MAX = 0.7405

const ACOEFF = [
    0.91056314451539 -0.30840169182720 -0.09061483509767
    0.63612814494991  0.18605311591713  0.45278428063920
    2.68613478913903 -2.50300472586548  0.59627007280101
  -26.5473624914884  21.4197936296668 -1.72418291311787
   97.7592087835073 -65.2558853303492 -4.13021125311661
 -159.591540865600   83.3186804808856 13.7766318697211
   91.2977740839123 -33.7469229297323 -8.67284703679646
]

const BCOEFF = [
   0.72409469413165  -0.57554980753450   0.09768831158356
   2.23827918609380   0.69950955214436  -0.25575749816100
  -4.00258494846342   3.89256733895307  -9.15585615397321
 -21.0035768158072  -17.2154716480158   20.6420759739321
  26.8556413631331  192.672264470249   -38.8044300520629
 206.551338408619  -161.826461648873    93.6267740778571
-355.602356121079  -165.207693461017   -29.6669055852198
]

function _vector(v, name)
    a = v isa Number ? [Float64(v)] : Float64.(collect(v))
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite values"))
    return a
end

function _composition(v)
    x = _vector(v, "x")
    all(z -> z >= 0.0, x) ||
        throw(ArgumentError("composition entries must be nonnegative"))
    s = sum(x)
    s > 0.0 || throw(ArgumentError("composition sum must be positive"))
    abs(s - 1.0) <= 1.0e-7 ||
        throw(ArgumentError("composition must be sum-normalized"))
    return x ./ s
end

function _kij(v, n)
    if v isa Number
        n == 2 || throw(ArgumentError("scalar kij requires a binary system"))
        isfinite(Float64(v)) || throw(ArgumentError("kij must be finite"))
        k = zeros(2, 2)
        k[1, 2] = Float64(v)
        k[2, 1] = Float64(v)
        return k
    end

    k = Float64.(Array(v))
    size(k) == (n, n) ||
        throw(ArgumentError("kij must be an n-by-n matrix"))
    all(isfinite, k) || throw(ArgumentError("kij must contain finite values"))

    for i in 1:n
        abs(k[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij diagonal entries must be zero"))
        for j in i+1:n
            abs(k[i, j] - k[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return k
end

function _prepare(x, m, sigma, epsilon, mass, kij)
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    mm = _vector(mass, "molar_mass_g_mol")

    n = length(mv)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(sv) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ev) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(mm) == n ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))

    all(z -> z > 0.0, mv) || throw(ArgumentError("m must be positive"))
    all(z -> z > 0.0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(z -> z > 0.0, ev) || throw(ArgumentError("epsilon_K must be positive"))
    all(z -> z > 0.0, mm) ||
        throw(ArgumentError("molar masses must be positive"))

    xv = _composition(x)
    length(xv) == n || throw(ArgumentError("x has the wrong length"))

    return (x=xv, m=mv, sigma=sv, epsilon=ev, mass=mm,
            kij=_kij(kij, n), n=n)
end

function _diameters(T, sigma, epsilon)
    return [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
            for i in eachindex(sigma)]
end

function _poly(c, mbar, j)
    q1 = (mbar - 1.0) / mbar
    q2 = (mbar - 2.0) / mbar
    return c[1, j] + q1*c[2, j] + q1*q2*c[3, j]
end

function _core(T, rho, x, m, sigma, epsilon, kij)
    n = length(m)
    CT = promote_type(typeof(T), typeof(rho), eltype(x))
    d = _diameters(T, sigma, epsilon)
    rhoa = rho * NA / A3_PER_M3

    zeta = zeros(CT, 4)
    for q in 0:3
        zeta[q+1] = rhoa * (pi / 6.0) *
            sum(x[i] * m[i] * d[i]^q for i in 1:n)
    end

    z0, z1, z2, eta = zeta
    zms = 1.0 - eta
    mbar = sum(x[i] * m[i] for i in 1:n)

    gij = Matrix{CT}(undef, n, n)
    dgij = Matrix{CT}(undef, n, n)

    for i in 1:n, j in 1:n
        dij = d[i] * d[j] / (d[i] + d[j])
        gij[i, j] = 1.0/zms + 3.0*dij*z2/zms^2 +
                     2.0*(dij*z2)^2/zms^3
        dgij[i, j] = 1.0/zms^2 +
                     3.0*dij*z2*(1.0 + eta)/(eta*zms^3) +
                     (dij*z2/zms^2)^2*(4.0 + 2.0*eta)/eta
    end

    zhs = mbar * (eta/zms + 3.0*z1*z2/(z0*zms^2) +
          z2^3*(3.0 - eta)/(z0*zms^3))

    zhc = zero(eta)
    for i in 1:n
        zhc += x[i] * (1.0 - m[i]) * eta/gij[i, i] * dgij[i, i]
    end

    c1 = 1.0 / (1.0 +
        mbar*(8.0*eta - 2.0*eta^2)/zms^4 +
        (1.0 - mbar)*(20.0*eta - 27.0*eta^2 +
        12.0*eta^3 - 2.0*eta^4)/(zms*(2.0 - eta))^2)

    c2 = -c1^2 * (
        mbar*(-4.0*eta^2 + 20.0*eta + 8.0)/zms^5 +
        (1.0 - mbar)*(2.0*eta^3 + 12.0*eta^2 -
        48.0*eta + 40.0)/(zms*(2.0 - eta))^3)

    a = [_poly(ACOEFF, mbar, j) for j in 1:7]
    b = [_poly(BCOEFF, mbar, j) for j in 1:7]

    I1 = zero(eta)
    I2 = zero(eta)
    d_eta_I1 = zero(eta)
    d_eta_I2 = zero(eta)

    for j in 0:6
        I1 += a[j+1] * eta^j
        I2 += b[j+1] * eta^j
        d_eta_I1 += a[j+1] * (j + 1) * eta^j
        d_eta_I2 += b[j+1] * (j + 1) * eta^j
    end

    order1 = zero(eta)
    order2 = zero(eta)

    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        u = sij^3 * eij / T
        order1 += x[i] * x[j] * m[i] * m[j] * u
        order2 += x[i] * x[j] * m[i] * m[j] * u^2
    end

    zdisp = -2.0*pi*rhoa*order1*d_eta_I1 -
            pi*rhoa*order2*mbar*(c2*I2*eta + c1*d_eta_I2)

    fhs = mbar/z0 * (3.0*z1*z2/zms + z2^3/(eta*zms^2) +
          (z2^3/eta^2 - z0)*log(zms))

    fhc = zero(eta)
    for i in 1:n
        fhc += x[i] * (1.0 - m[i]) * log(gij[i, i])
    end

    fdisp = -2.0*pi*rhoa*order1*I1 -
            pi*rhoa*order2*mbar*c1*I2

    return (ares=fhs + fhc + fdisp,
            Z=1.0 + zhs + zhc + zdisp,
            eta=eta,
            gij=gij)
end

function _pressure_value(T, rho, x, m, sigma, epsilon, kij, target)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    z = real(c.Z)
    return isfinite(z) ? z*rho*R*T - target : NaN
end

function _bisect(T, P, lo, hi, x, m, sigma, epsilon, kij)
    flo = _pressure_value(T, lo, x, m, sigma, epsilon, kij, P)
    fhi = _pressure_value(T, hi, x, m, sigma, epsilon, kij, P)

    isfinite(flo) && isfinite(fhi) ||
        return NaN

    for _ in 1:160
        mid = 0.5*(lo + hi)
        fm = _pressure_value(T, mid, x, m, sigma, epsilon, kij, P)
        isfinite(fm) || return NaN

        if abs(fm) <= max(1.0e-5, P*1.0e-12) ||
           abs(hi-lo) <= max(1.0e-8, mid*1.0e-12)
            return mid
        end

        if (flo <= 0.0 && fm >= 0.0) || (flo >= 0.0 && fm <= 0.0)
            hi = mid
            fhi = fm
        else
            lo = mid
            flo = fm
        end
    end

    return 0.5*(lo + hi)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    q3 = (pi/6.0) * sum(x[i]*m[i]*d[i]^3 for i in eachindex(m))
    q3 > 0.0 || return Float64[]

    rho_max = ETA_MAX * A3_PER_M3 / (NA*q3)
    ideal = P/(R*T)

    lo = max(rho_max*1.0e-14,
            min(rho_max*1.0e-7,
                max(ideal*1.0e-8, rho_max*1.0e-12)))
    hi = rho_max*(1.0 - 1.0e-10)

    grid = [exp(log(lo) + (j-1)*(log(hi)-log(lo))/719.0)
            for j in 1:720]
    vals = [_pressure_value(T, r, x, m, sigma, epsilon, kij, P)
            for r in grid]

    roots = Float64[]

    for j in 1:length(grid)-1
        f1, f2 = vals[j], vals[j+1]

        if isfinite(f1) && abs(f1) <= max(1.0e-5, P*1.0e-12)
            push!(roots, grid[j])
        elseif isfinite(f1) && isfinite(f2) &&
               ((f1 < 0.0 && f2 > 0.0) ||
                (f1 > 0.0 && f2 < 0.0))
            r = _bisect(T, P, grid[j], grid[j+1],
                        x, m, sigma, epsilon, kij)
            isfinite(r) && push!(roots, r)
        end
    end

    if isfinite(vals[end]) &&
       abs(vals[end]) <= max(1.0e-5, P*1.0e-12)
        push!(roots, grid[end])
    end

    sort!(roots)
    unique_roots = Float64[]

    for r in roots
        if isempty(unique_roots) ||
           abs(r - unique_roots[end]) > max(1.0e-7, r*1.0e-8)
            push!(unique_roots, r)
        end
    end

    return unique_roots
end

function _choose_density(roots, phase, T, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    best = first(roots)
    bestg = Inf

    for r in roots
        c = _core(T, r, x, m, sigma, epsilon, kij)
        z = real(c.Z)

        if isfinite(z) && z > 0.0
            g = real(c.ares + z - 1.0 - log(z))
            if g < bestg
                bestg = g
                best = r
            end
        end
    end

    return best
end

function _complex_derivative_x(T, rho, x, m, sigma, epsilon, kij, k)
    h = 1.0e-20
    xc = complex.(x)
    xc[k] += im*h
    return imag(_core(T, rho, xc, m, sigma, epsilon, kij).ares)/h
end

function _state_result(T, rho, x, m, sigma, epsilon, mass, kij)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    z = real(c.Z)
    eta = real(c.eta)

    isfinite(z) && z > 0.0 && eta > 0.0 && eta < ETA_MAX ||
        return nothing

    n = length(m)
    partial = zeros(Float64, n)

    for k in 1:n
        partial[k] = _complex_derivative_x(
            T, rho, x, m, sigma, epsilon, kij, k)
    end

    ht = 1.0e-20
    at = _core(T + im*ht, rho, x, m, sigma, epsilon, kij).ares
    daT = imag(at)/ht

    if !isfinite(daT) || !all(isfinite, partial)
        hT = max(1.0e-5, T*1.0e-5)
        daT = (_core(T+hT, rho, x, m, sigma, epsilon, kij).ares -
               _core(T-hT, rho, x, m, sigma, epsilon, kij).ares)/(2.0*hT)

        for k in 1:n
            hx = 1.0e-5
            xp = copy(x)
            xm = copy(x)
            xp[k] += hx
            xm[k] -= hx
            partial[k] = (_core(T, rho, xp, m, sigma, epsilon, kij).ares -
                          _core(T, rho, xm, m, sigma, epsilon, kij).ares) /
                         (2.0*hx)
        end
    end

    a = real(c.ares)
    mix = sum(x[i]*partial[i] for i in 1:n)

    lnphi = [a + z - 1.0 + partial[i] - mix - log(z)
             for i in 1:n]
    all(isfinite, lnphi) || return nothing

    sres = R * (-T*daT - a + log(z))
    hres = R * T * (-T*daT + z - 1.0)
    meanmass = sum(x[i]*mass[i] for i in 1:n)

    return (
        rho_mol_m3 = rho,
        mass_density_kg_m3 = rho * meanmass / 1000.0,
        Z = z,
        Ares_J_mol = R*T*a,
        Hres_J_mol = hres,
        Sres_J_mol_K = sres,
        lnphi = lnphi,
        phi = exp.(lnphi),
        converged = true
    )
end

function _failure(n, phase)
    return (
        rho_mol_m3 = NaN,
        mass_density_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = fill(NaN, n),
        phi = fill(NaN, n),
        phase = phase,
        converged = false
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)

    T > 0.0 || throw(ArgumentError("T_K must be positive"))
    P > 0.0 || throw(ArgumentError("P_Pa must be positive"))

    ph = String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    p = _prepare(x, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

    roots = _density_roots(T, P, p.x, p.m, p.sigma, p.epsilon, p.kij)
    rho = _choose_density(roots, ph, T, p.x, p.m,
                          p.sigma, p.epsilon, p.kij)

    rho === nothing && return _failure(p.n, ph)

    result = _state_result(T, rho, p.x, p.m, p.sigma,
                           p.epsilon, p.mass, p.kij)
    result === nothing && return _failure(p.n, ph)

    return merge(result, (phase=ph,))
end

function evaluate_pressure(T_K, rho_mol_m3, x, m,
                           sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)

    T > 0.0 || throw(ArgumentError("T_K must be positive"))
    rho > 0.0 || throw(ArgumentError("rho_mol_m3 must be positive"))

    mv = _vector(m, "m")
    p = _prepare(x, mv, sigma_A, epsilon_K,
                 fill(1.0, length(mv)), kij)

    c = _core(T, rho, p.x, p.m, p.sigma, p.epsilon, p.kij)
    z = real(c.Z)
    eta = real(c.eta)

    ok = isfinite(z) && isfinite(eta) &&
         z > 0.0 && eta > 0.0 && eta < ETA_MAX

    return (
        P_Pa = ok ? z*rho*R*T : NaN,
        Z = ok ? z : NaN,
        Ares_J_mol = ok ? R*T*real(c.ares) : NaN,
        converged = ok
    )
end

function _phase_state(T, P, x, p, phase)
    roots = _density_roots(T, P, x, p.m, p.sigma, p.epsilon, p.kij)
    rho = _choose_density(roots, phase, T, x,
                          p.m, p.sigma, p.epsilon, p.kij)
    rho === nothing && return nothing

    return _state_result(T, rho, x, p.m, p.sigma,
                         p.epsilon, p.mass, p.kij)
end

function _bubble_eval(T, logP, logit, xliq, p)
    P = exp(logP)
    y1 = 1.0/(1.0 + exp(-clamp(logit, -40.0, 40.0)))
    y = [y1, 1.0-y1]

    liquid = _phase_state(T, P, xliq, p, "liquid")
    vapor = _phase_state(T, P, y, p, "vapor")
    liquid === nothing && return nothing
    vapor === nothing && return nothing

    residual = [
        log(xliq[i]) + liquid.lnphi[i] -
        log(y[i]) - vapor.lnphi[i]
        for i in 1:2
    ]

    return (P=P, y=y, liquid=liquid, vapor=vapor, r=residual)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    T > 0.0 || throw(ArgumentError("T_K must be positive"))

    p = _prepare(x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)
    p.n == 2 || throw(ArgumentError("bubble_point requires a binary system"))
    all(z -> z > 0.0, p.x) ||
        throw(ArgumentError("bubble_point requires positive liquid fractions"))

    x = p.x
    starts = (1.0e3, 1.0e4, 1.0e5, 1.0e6, 1.0e7,
              1.0e8, 1.0e9, 1.0e10)

    for ps in starts
        u = log(ps)
        v = log(x[1]/x[2])
        cur = _bubble_eval(T, u, v, x, p)
        cur === nothing && continue

        for _ in 1:70
            nr = maximum(abs, cur.r)

            if nr < 1.0e-7
                return (
                    P_Pa = cur.P,
                    y_vapor = cur.y,
                    rho_liquid_mol_m3 = cur.liquid.rho_mol_m3,
                    rho_vapor_mol_m3 = cur.vapor.rho_mol_m3,
                    converged = true
                )
            end

            h = 2.0e-4
            up = _bubble_eval(T, u+h, v, x, p)
            um = _bubble_eval(T, u-h, v, x, p)
            vp = _bubble_eval(T, u, v+h, x, p)
            vm = _bubble_eval(T, u, v-h, x, p)

            (up === nothing || um === nothing ||
             vp === nothing || vm === nothing) && break

            j11 = (up.r[1]-um.r[1])/(2.0*h)
            j21 = (up.r[2]-um.r[2])/(2.0*h)
            j12 = (vp.r[1]-vm.r[1])/(2.0*h)
            j22 = (vp.r[2]-vm.r[2])/(2.0*h)

            det = j11*j22 - j12*j21
            abs(det) > 1.0e-12 || break

            du = (-j22*cur.r[1] + j12*cur.r[2])/det
            dv = (j21*cur.r[1] - j11*cur.r[2])/det
            du = clamp(du, -2.0, 2.0)
            dv = clamp(dv, -2.0, 2.0)

            accepted = false
            alpha = 1.0

            for _ in 1:18
                uu = clamp(u + alpha*du, log(1.0e-3), log(1.0e12))
                vv = clamp(v + alpha*dv, -40.0, 40.0)
                cand = _bubble_eval(T, uu, vv, x, p)

                if cand !== nothing &&
                   maximum(abs, cand.r) < nr
                    u, v, cur = uu, vv, cand
                    accepted = true
                    break
                end

                alpha *= 0.5
            end

            accepted || break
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