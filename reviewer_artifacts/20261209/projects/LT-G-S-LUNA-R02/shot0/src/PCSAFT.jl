module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const PI = π
const ETA_MAX = 0.7404

const ACOEFF = [
    0.9105631445  -0.3084016918  -0.0906148351
    0.6361281449   0.1860531159   0.4527842806
    2.6861347891  -2.5030047259   0.5962700728
  -26.547362491   21.419793629  -1.7241829131
   97.759208784  -65.255885330  -4.1302112531
 -159.59154087    83.318680481  13.776631870
   91.297774084  -33.746922930  -8.6728470368
]

const BCOEFF = [
    0.7240946941  -0.5755498075   0.0976883116
    2.2382791861   0.6995095521  -0.2557574982
   -4.0025849485   3.8925673390  -9.1558561530
  -21.003576815  -17.215471648  20.642075974
   26.855641363  192.67226447  -38.804430052
  206.55133841  -161.82646165   93.626774077
 -355.60235612  -165.20769346  -29.666905585
]

function _vector(v, name)
    a = Float64.(collect(v))
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite values"))
    return a
end

function _prepare(T, x, m, sigma, epsilon, kij)
    T > 0 && isfinite(T) || throw(ArgumentError("temperature must be positive"))
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n || throw(ArgumentError("m has the wrong dimension"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong dimension"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong dimension"))
    all(mm .> 0) || throw(ArgumentError("m must be positive"))
    all(ss .> 0) || throw(ArgumentError("sigma_A must be positive"))
    all(ee .> 0) || throw(ArgumentError("epsilon_K must be positive"))
    all(xx .>= 0) || throw(ArgumentError("composition cannot be negative"))
    sx = sum(xx)
    sx > 0 || throw(ArgumentError("composition must have a positive sum"))
    xx ./= sx
    kk = Matrix{Float64}(kij)
    size(kk) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    all(isfinite, kk) || throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kk[i, i]) < 1e-10 || throw(ArgumentError("kij diagonal must be zero"))
        for j in i+1:n
            abs(kk[i, j] - kk[j, i]) < 1e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return xx, mm, ss, ee, kk
end

function _parameters(T, m, sigma, epsilon, kij)
    n = length(m)
    d = sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))
    sij = zeros(n, n)
    uij = zeros(n, n)
    for i in 1:n, j in 1:n
        sij[i, j] = 0.5 * (sigma[i] + sigma[j])
        uij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j])
    end
    return (m=m, sigma=sigma, epsilon=epsilon, d=d, sij=sij, uij=uij)
end

function _coefficients(mbar)
    q1 = (mbar - 1) / mbar
    q2 = q1 * (mbar - 2) / mbar
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    for i in 1:7
        a[i] = ACOEFF[i, 1] + q1 * ACOEFF[i, 2] + q2 * ACOEFF[i, 3]
        b[i] = BCOEFF[i, 1] + q1 * BCOEFF[i, 2] + q2 * BCOEFF[i, 3]
    end
    return a, b
end

function _c1(eta, mbar)
    s = 1 - eta
    q = 20eta - 27eta^2 + 12eta^3 - 2eta^4
    den = 1 + mbar * (8eta - 2eta^2) / s^4 +
          (1 - mbar) * q / (s * (2 - eta))^2
    return 1 / den
end

function _c2(eta, mbar, c1)
    s = 1 - eta
    q = (-4eta^2 + 20eta + 8) / s^5 +
        (1 - mbar) / mbar *
        (2eta^3 + 12eta^2 - 48eta + 40) / (s * (2 - eta))^3
    return -c1^2 * (mbar * (-4eta^2 + 20eta + 8) / s^5 +
        (1 - mbar) * (2eta^3 + 12eta^2 - 48eta + 40) /
        (s * (2 - eta))^3)
end

function _raw_calculation(T, rho, x, p)
    rho > 0 && isfinite(rho) || throw(ArgumentError("density must be positive"))
    m = p.m
    d = p.d
    mbar = dot(x, m)
    mbar > 0 || throw(ArgumentError("mean segment number must be positive"))

    rhoA = rho * NA / 1e30
    z0 = PI / 6 * rhoA * dot(x, m)
    z1 = PI / 6 * rhoA * dot(x, m .* d)
    z2 = PI / 6 * rhoA * dot(x, m .* d.^2)
    z3 = PI / 6 * rhoA * dot(x, m .* d.^3)
    eta = z3
    0 < eta < ETA_MAX || throw(ArgumentError("density is outside the physical packing range"))

    s = 1 - eta
    fhs = mbar * (3z1*z2/s + z2^3/(z3*s^2) +
        (z2^3/z3^2 - z0) * log(s)) / z0

    gij = zeros(length(m), length(m))
    dg = zeros(length(m), length(m))
    for i in eachindex(m), j in eachindex(m)
        q = d[i] * d[j] / (d[i] + d[j])
        gij[i, j] = 1/s + 3q*z2/s^2 + 2q^2*z2^2/s^3
        dg[i, j] = 1/s^2 + 3q*z2*(1 + eta)/(eta*s^3) +
                    q^2*z2^2/s^4 * (4 + 6eta) / eta
    end

    fhc = 0.0
    for i in eachindex(m)
        fhc += x[i] * (1 - m[i]) * log(gij[i, i])
    end

    acoef, bcoef = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    for i in 0:6
        I1 += acoef[i + 1] * eta^i
        I2 += bcoef[i + 1] * eta^i
    end

    order1 = 0.0
    order2 = 0.0
    for i in eachindex(m), j in eachindex(m)
        q3 = p.sij[i, j]^3 * m[i] * m[j] * x[i] * x[j]
        order1 += q3 * p.uij[i, j] / T
        order2 += q3 * (p.uij[i, j] / T)^2
    end

    c1 = _c1(eta, mbar)
    fdsp = -2PI*rhoA*I1*order1 - PI*rhoA*mbar*c1*I2*order2
    ares = fhs + fhc + fdsp

    zhs = mbar * (eta/s + 3z1*z2/z0/s^2 +
        z2^3/z0 * (3 - eta)/s^3)
    zhc = 0.0
    for i in eachindex(m)
        zhc += x[i] * (1 - m[i]) * eta * dg[i, i] / gij[i, i]
    end

    eI1 = 0.0
    eI2 = 0.0
    for i in 0:6
        eI1 += acoef[i + 1] * (i + 1) * eta^i
        eI2 += bcoef[i + 1] * (i + 1) * eta^i
    end
    c2 = _c2(eta, mbar, c1)
    zdsp = -2PI*rhoA*eI1*order1 -
           PI*rhoA*mbar*order2*(c2*eta*I2 + c1*eI2)
    Z = 1 + zhs + zhc + zdsp

    return (a=ares, Z=Z, eta=eta, gij=gij, rhoA=rhoA)
end

function _calculation(T, rho, x, p)
    return _raw_calculation(T, rho, x, p)
end

function _pressure_from_eta(T, eta, x, p)
    z3t = PI / 6 * dot(x, p.m .* p.d.^3)
    rhoA = eta / z3t
    rho = rhoA * 1e30 / NA
    c = _calculation(T, rho, x, p)
    return c.Z * rho * R * T, rho, c
end

function _roots(T, P, x, p)
    grid = Float64[]
    append!(grid, 10 .^ range(-12, -2, length=360))
    append!(grid, collect(range(1e-3, ETA_MAX, length=760)))
    sort!(grid)
    roots = Tuple{Float64, Float64, Any}[]
    previous_eta = grid[1]
    previous_p, previous_rho, previous_c = _pressure_from_eta(T, previous_eta, x, p)
    previous_f = previous_p - P

    for eta in grid[2:end]
        pp, rr, cc = _pressure_from_eta(T, eta, x, p)
        ff = pp - P
        if isfinite(previous_f) && isfinite(ff) &&
           (previous_f == 0 || ff == 0 || sign(previous_f) != sign(ff))
            lo = previous_eta
            hi = eta
            flo = previous_f
            rη = abs(flo) < abs(ff) ? lo : hi
            for _ in 1:100
                mid = 0.5 * (lo + hi)
                pm, rm, cm = _pressure_from_eta(T, mid, x, p)
                fm = pm - P
                rη = mid
                if abs(fm) / max(P, 1.0) < 1e-11 || hi - lo < 1e-12
                    break
                end
                if sign(flo) == sign(fm)
                    lo = mid
                    flo = fm
                else
                    hi = mid
                end
            end
            pr, rr2, cr = _pressure_from_eta(T, rη, x, p)
            if all(abs(rη - q[1]) > 1e-7 for q in roots)
                push!(roots, (rη, rr2, cr))
            end
        end
        previous_eta = eta
        previous_p = pp
        previous_rho = rr
        previous_c = cc
        previous_f = ff
    end
    return roots
end

function _select_state(T, P, x, p, phase)
    P > 0 && isfinite(P) || throw(ArgumentError("pressure must be positive"))
    roots = _roots(T, P, x, p)
    isempty(roots) && return nothing

    key = lowercase(String(phase))
    selected = if key == "vapor"
        roots[argmin(first.(roots))]
    elseif key == "liquid"
        roots[argmax(first.(roots))]
    elseif key == "stable"
        roots[argmin([q[3].a + q[3].Z - 1 - log(q[3].Z) for q in roots])]
    else
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    end

    eta, rho, c = selected
    hstep = max(1e-3, 1e-4 * T)
    am2 = _calculation(T - 2hstep, rho, x, _parameters(T - 2hstep, p.m, p.sigma, p.epsilon, zeros(length(p.m), length(p.m)))).a
    am1 = _calculation(T - hstep, rho, x, _parameters(T - hstep, p.m, p.sigma, p.epsilon, zeros(length(p.m), length(p.m)))).a
    ap1 = _calculation(T + hstep, rho, x, _parameters(T + hstep, p.m, p.sigma, p.epsilon, zeros(length(p.m), length(p.m)))).a
    ap2 = _calculation(T + 2hstep, rho, x, _parameters(T + 2hstep, p.m, p.sigma, p.epsilon, zeros(length(p.m), length(p.m)))).a
    dadt = (am2 - 8am1 + 8ap1 - ap2) / (12hstep)

    lnphi = zeros(length(x))
    for k in eachindex(x)
        h = 1e-6
        xp = copy(x)
        xm = copy(x)
        xp[k] += h
        if x[k] > h
            xm[k] -= h
            da = (_raw_calculation(T, rho, xp, p).a -
                  _raw_calculation(T, rho, xm, p).a) / (2h)
        else
            da = (_raw_calculation(T, rho, xp, p).a - c.a) / h
        end
        lnphi[k] = c.a + c.Z - 1 + da
    end

    derivatives = zeros(length(x))
    for k in eachindex(x)
        h = 1e-6
        xp = copy(x)
        xm = copy(x)
        xp[k] += h
        if x[k] > h
            xm[k] -= h
            derivatives[k] = (_raw_calculation(T, rho, xp, p).a -
                              _raw_calculation(T, rho, xm, p).a) / (2h)
        else
            derivatives[k] = (_raw_calculation(T, rho, xp, p).a - c.a) / h
        end
    end
    correction = dot(x, derivatives)
    for k in eachindex(x)
        lnphi[k] -= correction + log(c.Z)
    end

    hres = R * T * (-T*dadt + c.Z - 1)
    sres = R * (-T*dadt - c.a + log(c.Z))
    return (rho=rho, Z=c.Z, a=c.a, lnphi=lnphi,
            Ares=R*T*c.a, Hres=hres, Sres=sres, eta=eta)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    xx, mm, ss, ee, kk = _prepare(Float64(T_K), x, m, sigma_A, epsilon_K, kij)
    mw = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(mw) == length(xx) || throw(ArgumentError("molar mass has the wrong dimension"))
    all(mw .> 0) || throw(ArgumentError("molar mass must be positive"))
    p = _parameters(Float64(T_K), mm, ss, ee, kk)
    result = _select_state(Float64(T_K), Float64(P_Pa), xx, p, phase)
    result === nothing && return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN,
        Z=NaN, Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        phi=fill(NaN, length(xx)), lnphi=fill(NaN, length(xx)),
        converged=false)
    phi = exp.(result.lnphi)
    mwmix = dot(xx, mw) / 1000
    return (rho_mol_m3=result.rho, rho_mass_kg_m3=result.rho*mwmix,
        Z=result.Z, Ares_J_mol=result.Ares, Hres_J_mol=result.Hres,
        Sres_J_mol_K=result.Sres, phi=phi, lnphi=result.lnphi,
        converged=true)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    xx, mm, ss, ee, kk = _prepare(Float64(T_K), x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 > 0 && isfinite(rho_mol_m3) ||
        throw(ArgumentError("density must be positive"))
    p = _parameters(Float64(T_K), mm, ss, ee, kk)
    c = _calculation(Float64(T_K), Float64(rho_mol_m3), xx, p)
    return (P_Pa=c.Z*rho_mol_m3*R*Float64(T_K), Z=c.Z,
            Ares_J_mol=R*Float64(T_K)*c.a, converged=isfinite(c.Z))
end

function _bubble_at(T, P, xl, p)
    liquid = _select_state(T, P, xl, p, "liquid")
    liquid === nothing && return nothing
    y = copy(xl)
    for _ in 1:80
        vapor = _select_state(T, P, y, p, "vapor")
        vapor === nothing && return nothing
        logr = clamp.(liquid.lnphi - vapor.lnphi, -100.0, 100.0)
        raw = xl .* exp.(logr)
        f = sum(raw) - 1
        yn = raw ./ max(sum(raw), eps())
        y = 0.5 .* y .+ 0.5 .* yn
        if maximum(abs.(yn .- y)) < 1e-10
            vapor = _select_state(T, P, yn, p, "vapor")
            return (f=f, y=yn, liquid=liquid, vapor=vapor)
        end
    end
    vapor = _select_state(T, P, y, p, "vapor")
    vapor === nothing && return nothing
    raw = xl .* exp.(clamp.(liquid.lnphi - vapor.lnphi, -100.0, 100.0))
    return (f=sum(raw)-1, y=raw ./ sum(raw), liquid=liquid, vapor=vapor)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    xl = x_liquid isa Number ? [Float64(x_liquid), 1 - Float64(x_liquid)] :
         Float64.(collect(x_liquid))
    length(xl) == 2 || throw(ArgumentError("bubble point requires a binary liquid"))
    xx, mm, ss, ee, kk = _prepare(Float64(T_K), xl, m, sigma_A, epsilon_K, kij)
    p = _parameters(Float64(T_K), mm, ss, ee, kk)

    pressures = 10 .^ range(-1, 10, length=120)
    lastP = 0.0
    lastF = NaN
    bracket = nothing
    for P in pressures
        q = _bubble_at(Float64(T_K), P, xx, p)
        q === nothing && continue
        if isfinite(lastF) && sign(lastF) != sign(q.f)
            bracket = (lastP, P, lastF, q.f)
            break
        end
        lastP = P
        lastF = q.f
    end

    bracket === nothing && return (P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN, converged=false)

    lo, hi, flo, fhi = bracket
    best = nothing
    for _ in 1:90
        mid = sqrt(lo * hi)
        q = _bubble_at(Float64(T_K), mid, xx, p)
        q === nothing && break
        best = (mid, q)
        abs(q.f) < 1e-9 && break
        if sign(flo) == sign(q.f)
            lo = mid
            flo = q.f
        else
            hi = mid
            fhi = q.f
        end
    end

    best === nothing && return (P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN, converged=false)
    P, q = best
    q.vapor === nothing && return (P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN, converged=false)
    return (P_Pa=P, y_vapor=q.y,
        rho_liquid_mol_m3=q.liquid.rho,
        rho_vapor_mol_m3=q.vapor.rho,
        converged=abs(q.f) < 1e-7)
end

end