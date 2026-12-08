module YourModule

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NAV = 6.022e23

const ACOEF = [
    0.9105631445  -0.3084016918  -0.0906148351;
    0.6361281449   0.1860531159   0.4527842806;
    2.6861347891  -2.5030047259   0.5962700728;
  -26.547362491  21.419793629   -1.7241829131;
   97.759208784 -65.255885330  -4.1302112531;
 -159.59154087   83.318680481  13.776631870;
   91.297774084 -33.746922930  -8.6728470368
]

const BCOEF = [
    0.7240946941  -0.5755498075   0.0976883116;
    2.2382791861   0.6995095521  -0.2557574982;
   -4.0025849485   3.8925673390  -9.1558561530;
  -21.003576815  -17.215471648   20.642075974;
   26.855641363  192.67226447  -38.804430052;
  206.55133841  -161.82646165   93.626774077;
 -355.60235612  -165.20769346  -29.666905585
]

_asvec(v) = v isa Number ? [Float64(v)] : Float64.(collect(v))

function _prepare(x, m, sigma, eps, mass, kij)
    xx = _asvec(x)
    mm = _asvec(m)
    ss = _asvec(sigma)
    ee = _asvec(eps)
    mw = _asvec(mass)
    n = length(xx)

    n == 1 || n == 2 || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n || throw(ArgumentError("m has the wrong length"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(mw) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))

    all(isfinite, xx) || throw(ArgumentError("composition must be finite"))
    all(isfinite, mm) && all(mm .> 0) || throw(ArgumentError("m must be positive"))
    all(isfinite, ss) && all(ss .> 0) || throw(ArgumentError("sigma_A must be positive"))
    all(isfinite, ee) && all(ee .> 0) || throw(ArgumentError("epsilon_K must be positive"))
    all(isfinite, mw) && all(mw .> 0) || throw(ArgumentError("molar masses must be positive"))
    all(xx .>= 0) || throw(ArgumentError("composition cannot contain negative values"))
    sx = sum(xx)
    sx > 0 || throw(ArgumentError("composition must have positive sum"))
    xx ./= sx

    kk = if kij isa Number
        reshape([Float64(kij)], 1, 1)
    else
        Float64.(kij)
    end
    size(kk) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(kk .- transpose(kk))) < 1e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    all(abs(kk[i, i]) < 1e-10 for i in 1:n) ||
        throw(ArgumentError("kij diagonal must be zero"))

    return (x=xx, m=mm, sigma=ss, eps=ee, mass=mw, kij=kk)
end

function _diameters(T, p)
    p.sigma .* (1 .- 0.12 .* exp.(-3.0 .* p.eps ./ T))
end

function _xi(rho, x, m, d)
    [pi / 6.0 * rho * sum(x .* m .* d .^ n) for n in 0:3]
end

function _hard(eta, T, x, p)
    eta > 0 && eta < 0.7405 || throw(ArgumentError("packing fraction outside physical range"))
    d = _diameters(T, p)
    s3 = sum(x .* p.m .* d .^ 3)
    rho = 6.0 * eta / (pi * s3)
    xi = _xi(rho, x, p.m, d)
    xi0, xi1, xi2, xi3 = xi
    om = 1.0 - xi3

    zhs = xi3 / om +
          3.0 * xi1 * xi2 / (xi0 * om^2) +
          (3.0 * xi2^3 - xi3 * xi2^3) / (xi0 * om^3)

    g = zeros(length(x))
    rdg = zeros(length(x))
    for i in eachindex(x)
        li = d[i] / 2.0
        g[i] = 1.0 / om +
               li * 3.0 * xi2 / om^2 +
               li^2 * 2.0 * xi2^2 / om^3
        rdg[i] = xi3 / om^2 +
                 3.0 * li * xi2 * (1.0 / om^2 + 2.0 * xi3 / om^3) +
                 2.0 * li^2 * xi2^2 * (2.0 / om^3 + 3.0 * xi3 / om^4)
    end

    mbar = sum(x .* p.m)
    zhc = mbar * zhs - sum(x .* (p.m .- 1.0) .* rdg ./ g)
    return (rho=rho, d=d, xi=xi, zhc=zhc, g=g, rdg=rdg, mbar=mbar)
end

function _deriv(f, x)
    h = max(1.0e-6, abs(x) * 1.0e-4)
    if x - h > 1.0e-10
        return (f(x + h) - f(x - h)) / (2.0 * h)
    else
        return (f(x + h) - f(x)) / h
    end
end

function _c1(eta, T, x, p)
    f = e -> _hard(e, T, x, p).zhc
    h = _hard(eta, T, x, p)
    1.0 / (1.0 + h.zhc + eta * _deriv(f, eta))
end

function _c2(eta, T, x, p)
    _deriv(e -> _c1(e, T, x, p), eta)
end

function _series(eta, mbar, table)
    c = zeros(7)
    u1 = (mbar - 1.0) / mbar
    u2 = u1 * (mbar - 2.0) / mbar
    for i in 1:7
        c[i] = table[i, 1] + u1 * table[i, 2] + u2 * table[i, 3]
    end
    value = sum(c[i] * eta^(i - 1) for i in 1:7)
    derivative = sum((i - 1) * c[i] * eta^(i - 2) for i in 2:7)
    return value, derivative
end

function _free_eta(eta, T, x, p)
    h = _hard(eta, T, x, p)
    xi0, xi1, xi2, xi3 = h.xi
    om = 1.0 - xi3

    ahs = (
        3.0 * xi1 * xi2 / om +
        xi2^3 / (xi3 * om^2) +
        (xi2^3 / xi3^2 - xi0) * log1p(-xi3)
    ) / xi0

    ahc = h.mbar * ahs - sum(
        x[i] * (p.m[i] - 1.0) * log(h.g[i]) for i in eachindex(x)
    )

    I1, dI1 = _series(eta, h.mbar, ACOEF)
    I2, dI2 = _series(eta, h.mbar, BCOEF)
    c1 = _c1(eta, T, x, p)

    q1 = 0.0
    q2 = 0.0
    n = length(x)
    for i in 1:n, j in 1:n
        sij = 0.5 * (p.sigma[i] + p.sigma[j])
        eij = sqrt(p.eps[i] * p.eps[j]) * (1.0 - p.kij[i, j])
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        q1 += w * (eij / T)
        q2 += w * (eij / T)^2
    end

    adisp = -2.0 * pi * h.rho * I1 * q1 -
            pi * h.rho * h.mbar * c1 * I2 * q2

    return (
        a=ahc + adisp,
        hard=h,
        c1=c1,
        I1=I1,
        I2=I2,
        dI1=dI1,
        dI2=dI2,
        q1=q1,
        q2=q2
    )
end

function _thermo_eta(eta, T, x, p)
    f = _free_eta(eta, T, x, p)
    c2 = _c2(eta, T, x, p)
    h = f.hard

    zdisp = -2.0 * pi * h.rho * (f.I1 + eta * f.dI1) * f.q1 -
            pi * h.rho * h.mbar *
            (f.c1 * (f.I2 + eta * f.dI2) + c2 * eta * f.I2) * f.q2

    return (a=f.a, z=1.0 + h.zhc + zdisp, hard=h, free=f)
end

function _eta_from_rho(rho, T, x, p)
    d = _diameters(T, p)
    pi / 6.0 * rho * sum(x .* p.m .* d .^ 3)
end

function _free_rho(rho, T, x, p)
    eta = _eta_from_rho(rho, T, x, p)
    _free_eta(eta, T, x, p)
end

function _thermo_rho(rho, T, x, p)
    eta = _eta_from_rho(rho, T, x, p)
    _thermo_eta(eta, T, x, p)
end

function _pressure_eta(eta, T, x, p)
    q = _thermo_eta(eta, T, x, p)
    rhomol = q.hard.rho * 1.0e30 / NAV
    q.z * R * T * rhomol
end

function _roots(T, P, x, p)
    es = vcat(
        10.0 .^ collect(range(-12.0, -3.0, length=55)),
        collect(range(1.0e-3, 0.7400, length=220))
    )
    roots = NamedTuple[]
    previous_eta = nothing
    previous_f = nothing

    for eta in es
        f = try
            _pressure_eta(eta, T, x, p) - P
        catch
            NaN
        end
        if isfinite(f)
            if f == 0.0
                q = _thermo_eta(eta, T, x, p)
                push!(roots, (eta=eta, q=q))
            elseif previous_eta !== nothing && isfinite(previous_f) &&
                   ((previous_f < 0.0 && f > 0.0) ||
                    (previous_f > 0.0 && f < 0.0))
                lo = previous_eta
                hi = eta
                flo = previous_f
                for _ in 1:80
                    mid = (lo + hi) / 2.0
                    fm = _pressure_eta(mid, T, x, p) - P
                    if (flo < 0.0 && fm <= 0.0) ||
                       (flo > 0.0 && fm >= 0.0)
                        lo = mid
                        flo = fm
                    else
                        hi = mid
                    end
                end
                er = (lo + hi) / 2.0
                q = _thermo_eta(er, T, x, p)
                push!(roots, (eta=er, q=q))
            end
            previous_eta = eta
            previous_f = f
        end
    end

    unique_roots = NamedTuple[]
    for r in roots
        if r.q.z > 0.0 &&
           isfinite(r.q.z) &&
           all(abs(r.eta - u.eta) > 1.0e-5 for u in unique_roots)
            push!(unique_roots, r)
        end
    end
    unique_roots
end

function _select_root(T, P, x, p, phase)
    roots = _roots(T, P, x, p)
    isempty(roots) && throw(ArgumentError("no physical density root was found"))

    s = lowercase(string(phase))
    if s == "vapor"
        return roots[argmin([r.eta for r in roots])]
    elseif s == "liquid"
        return roots[argmax([r.eta for r in roots])]
    elseif s == "stable"
        vals = [
            log(r.q.hard.rho * 1.0e30 / NAV) + r.q.a + r.q.z - 1.0
            for r in roots
        ]
        return roots[argmin(vals)]
    else
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    end
end

function _state_core(T, P, x, p, phase)
    root = _select_root(T, P, x, p, phase)
    eta = root.eta
    q = root.q
    rho = q.hard.rho * 1.0e30 / NAV
    a = q.a

    ht = max(1.0e-3, 1.0e-4 * T)
    ap = _free_rho(rho * NAV / 1.0e30, T + ht, x, p).a
    am = _free_rho(rho * NAV / 1.0e30, T - ht, x, p).a
    dadt = (ap - am) / (2.0 * ht)

    n = length(x)
    grad = zeros(n)
    for i in 1:n
        h = min(1.0e-5, max(1.0e-7, 0.25 * max(x[i], 1.0e-6)))
        xp = copy(x)
        xp[i] += h
        if x[i] >= h
            xm = copy(x)
            xm[i] -= h
            grad[i] = (
                _free_rho(rho * NAV / 1.0e30, T, xp, p).a -
                _free_rho(rho * NAV / 1.0e30, T, xm, p).a
            ) / (2.0 * h)
        else
            grad[i] = (
                _free_rho(rho * NAV / 1.0e30, T, xp, p).a - a
            ) / h
        end
    end

    lz = log(q.z)
    lnphi = fill(a, n)
    for i in 1:n
        lnphi[i] = a + q.z - 1.0 + grad[i] - sum(x .* grad) - lz
    end

    hres = R * T * (-T * dadt + q.z - 1.0)
    sres = R * (-T * dadt - a + lz)
    massrho = rho * sum(x .* p.mass) / 1000.0

    return (
        rho_mol_m3=rho,
        mass_density_kg_m3=massrho,
        rho_mass_kg_m3=massrho,
        Z=q.z,
        Ares_J_mol=R * T * a,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        lnphi=lnphi,
        phi=exp.(lnphi),
        converged=true,
        P_Pa=P,
        phase=lowercase(string(phase))
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K,
                           kij)
    T_K > 0.0 || throw(ArgumentError("temperature must be positive"))
    rho_mol_m3 > 0.0 || throw(ArgumentError("molar density must be positive"))
    p = _prepare(x, m, sigma_A, epsilon_K, ones(length(_asvec(m))), kij)
    q = _thermo_rho(rho_mol_m3 * NAV / 1.0e30, T_K, p.x, p)
    P = q.z * R * T_K * rho_mol_m3
    return (
        P_Pa=P,
        Z=q.z,
        Ares_J_mol=R * T_K * q.a,
        converged=isfinite(P) && isfinite(q.z)
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T_K > 0.0 || throw(ArgumentError("temperature must be positive"))
    P_Pa > 0.0 || throw(ArgumentError("pressure must be positive"))
    p = _prepare(x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    _state_core(T_K, P_Pa, p.x, p, phase)
end

function _bubble_value(T, P, x, p)
    l = _state_core(T, P, x, p, "liquid")
    v = _state_core(T, P, x, p, "vapor")
    log(sum(x .* exp.(l.lnphi .- v.lnphi))), l, v
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T_K > 0.0 || throw(ArgumentError("temperature must be positive"))
    p = _prepare(x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    length(p.x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    all(p.x .> 0.0) || throw(ArgumentError("bubble composition must contain both components"))

    logs = collect(range(log(10.0), log(1.0e10), length=70))
    valid = Tuple{Float64,Float64}[]
    for lp in logs
        P = exp(lp)
        val = try
            first(_bubble_value(T_K, P, p.x, p))
        catch
            NaN
        end
        isfinite(val) && push!(valid, (lp, val))
    end

    bracket = nothing
    for i in 2:length(valid)
        if (valid[i-1][2] <= 0.0 && valid[i][2] >= 0.0) ||
           (valid[i-1][2] >= 0.0 && valid[i][2] <= 0.0)
            bracket = (valid[i-1], valid[i])
            break
        end
    end

    if bracket === nothing
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    lo, hi = bracket
    for _ in 1:70
        mid = (lo[1] + hi[1]) / 2.0
        fm = try
            first(_bubble_value(T_K, exp(mid), p.x, p))
        catch
            NaN
        end
        if !isfinite(fm)
            hi = (mid, fm)
        elseif (lo[2] <= 0.0 && fm >= 0.0) ||
               (lo[2] >= 0.0 && fm <= 0.0)
            hi = (mid, fm)
        else
            lo = (mid, fm)
        end
    end

    P = exp((lo[1] + hi[1]) / 2.0)
    val, l, v = _bubble_value(T_K, P, p.x, p)
    y = p.x .* exp.(l.lnphi .- v.lnphi)
    y ./= sum(y)

    return (
        P_Pa=P,
        y_vapor=y,
        rho_liquid_mol_m3=l.rho_mol_m3,
        rho_vapor_mol_m3=v.rho_mol_m3,
        converged=isfinite(val) && l.converged && v.converged
    )
end

end