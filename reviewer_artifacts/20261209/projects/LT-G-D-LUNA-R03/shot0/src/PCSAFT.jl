module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const PI = π
const ETA_MAX = 0.7404

const A0 = [
    0.91056314451539, 0.63612814494991, 2.68613478913903,
   -26.5473624914884, 97.7592087835073, -159.591540865600,
    91.2977740839123
]
const A1 = [
   -0.30840169182720, 0.18605311591713, -2.50300472586548,
    21.4197936296668, -65.2558853303492, 83.3186804808856,
   -33.7469229297323
]
const A2 = [
   -0.09061483509767, 0.45278428063920, 0.59627007280101,
   -1.72418291311787, -4.13021125311661, 13.7766318697211,
   -8.67284703679646
]
const B0 = [
    0.72409469413165, 2.23827918609380, -4.00258494846342,
   -21.0035768148465, 26.8556413626615, 206.551338406619,
   -355.602356122079
]
const B1 = [
   -0.57554980753450, 0.69950955214436, 3.89256733901307,
   -17.2154716477721, 192.672264469749, -161.826461651704,
   -165.207693460566
]
const B2 = [
    0.09768831158356, -0.25575749816100, -9.15585615297321,
    20.6420759739732, -38.8044300524953, 93.6267740774752,
   -29.6669055851473
]

function _vec(v, n, name)
    if v isa Number
        n == 1 || throw(ArgumentError("$name must have length $n"))
        return [Float64(v)]
    end
    a = Float64.(collect(v))
    length(a) == n || throw(ArgumentError("$name must have length $n"))
    all(isfinite, a) || throw(ArgumentError("$name contains a non-finite value"))
    return a
end

function _inputs(x, m, sigma, eps, kij; molar_mass=nothing)
    xv = x isa Number ? [Float64(x)] : Float64.(collect(x))
    n = length(xv)
    (1 <= n <= 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    all(isfinite, xv) || throw(ArgumentError("composition contains a non-finite value"))
    any(v -> v < -1e-12, xv) && throw(ArgumentError("composition cannot contain negative values"))
    sx = sum(xv)
    sx > 0 || throw(ArgumentError("composition sum must be positive"))
    abs(sx - 1.0) <= 1e-7 || throw(ArgumentError("composition must be normalized to sum to one"))
    xv = max.(xv, 0.0)
    xv ./= sum(xv)

    mv = _vec(m, n, "m")
    sv = _vec(sigma, n, "sigma_A")
    ev = _vec(eps, n, "epsilon_K")
    any(v -> v <= 0, mv) && throw(ArgumentError("m must be positive"))
    any(v -> v <= 0, sv) && throw(ArgumentError("sigma_A must be positive"))
    any(v -> v <= 0, ev) && throw(ArgumentError("epsilon_K must be positive"))

    K = Matrix{Float64}(kij)
    size(K) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij contains a non-finite value"))
    for i in 1:n
        abs(K[i, i]) <= 1e-10 || throw(ArgumentError("kij diagonal must be zero"))
        for j in i+1:n
            abs(K[i, j] - K[j, i]) <= 1e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    mm = nothing
    if molar_mass !== nothing
        mm = _vec(molar_mass, n, "molar_mass_g_mol")
        any(v -> v <= 0, mm) && throw(ArgumentError("molar mass must be positive"))
    end
    return xv, mv, sv, ev, K, mm
end

function _prepare(T, x, m, sigma, eps, kij)
    T > 0 && isfinite(T) || throw(ArgumentError("temperature must be positive"))
    xv, mv, sv, ev, K, _ = _inputs(x, m, sigma, eps, kij)

    d = sv .* (1 .- 0.12 .* exp.(-3 .* ev ./ T))
    n = length(xv)
    sij = zeros(n, n)
    uij = zeros(n, n)
    dij = zeros(n, n)
    for i in 1:n, j in 1:n
        sij[i, j] = 0.5 * (sv[i] + sv[j])
        uij[i, j] = sqrt(ev[i] * ev[j]) * (1 - K[i, j])
        dij[i, j] = d[i] * d[j] / (d[i] + d[j])
    end

    z0t = PI / 6 * sum(xv .* mv)
    z1t = PI / 6 * sum(xv .* mv .* d)
    z2t = PI / 6 * sum(xv .* mv .* d.^2)
    z3t = PI / 6 * sum(xv .* mv .* d.^3)
    mbar = sum(xv .* mv)

    aa = zeros(7)
    bb = zeros(7)
    da = zeros(n, 7)
    db = zeros(n, 7)
    q1 = (mbar - 1) / mbar
    q2 = q1 * (mbar - 2) / mbar
    for l in 1:7
        aa[l] = A0[l] + q1 * A1[l] + q2 * A2[l]
        bb[l] = B0[l] + q1 * B1[l] + q2 * B2[l]
        for k in 1:n
            da[k, l] = mv[k] / mbar^2 * A1[l] +
                       (3 * mv[k] / mbar^2 - 4 * mv[k] / mbar^3) * A2[l]
            db[k, l] = mv[k] / mbar^2 * B1[l] +
                       (3 * mv[k] / mbar^2 - 4 * mv[k] / mbar^3) * B2[l]
        end
    end

    o1 = 0.0
    o2 = 0.0
    for i in 1:n, j in 1:n
        w = xv[i] * xv[j] * mv[i] * mv[j] * sij[i, j]^3
        o1 += w * uij[i, j] / T
        o2 += w * (uij[i, j] / T)^2
    end

    return (x=xv, m=mv, sigma=sv, eps=ev, d=d, sij=sij, uij=uij,
            dij=dij, z0t=z0t, z1t=z1t, z2t=z2t, z3t=z3t, mbar=mbar,
            a=aa, b=bb, da=da, db=db, order1=o1, order2=o2)
end

function _poly(c, η)
    s = 0.0
    p = 1.0
    for v in c
        s += v * p
        p *= η
    end
    return s
end

function _c_terms(η, mbar)
    zms = 1 - η
    den = 1 + mbar * (8η - 2η^2) / zms^4 +
          (1 - mbar) * (20η - 27η^2 + 12η^3 - 2η^4) /
          (zms * (2 - η))^2
    c1 = 1 / den
    c2 = -c1^2 * (
        mbar * (-4η^2 + 20η + 8) / zms^5 +
        (1 - mbar) * (2η^3 + 12η^2 - 48η + 40) /
        (zms * (2 - η))^3
    )
    c3 = 2 * c2^2 / c1 - c1^2 * (
        mbar * (-12η^2 + 72η + 60) / zms^6 +
        (1 - mbar) * (-6η^4 - 48η^3 + 288η^2 - 480η + 264) /
        (zms * (2 - η))^4
    )
    return c1, c2, c3
end

function _raw(T, η, q)
    η > 0 && η < ETA_MAX || throw(DomainError(η, "packing fraction is outside the physical range"))
    ρ = η / q.z3t
    z0 = q.z0t * ρ
    z1 = q.z1t * ρ
    z2 = q.z2t * ρ
    z3 = η
    zms = 1 - η

    gij = zeros(length(q.x), length(q.x))
    dg = zeros(size(gij))
    d2g = zeros(size(gij))
    for i in axes(gij, 1), j in axes(gij, 2)
        dij = q.dij[i, j]
        gij[i, j] = 1 / zms + 3 * dij * z2 / zms^2 +
                    2 * (dij * z2)^2 / zms^3
        dg[i, j] = 1 / zms^2 +
                   3 * dij * z2 * (1 + z3) / z3 / zms^3 +
                   (dij * z2 / zms^2)^2 * (4 + 2z3) / z3
        d2g[i, j] = 2 / zms^3 +
                    6 * dij * z2 / z3 / zms^4 * (2 + z3) +
                    (2 * dij * z2 / z3)^2 / zms^5 *
                    (1 + 4z3 + z3^2)
    end

    zhs = q.mbar * (
        z3 / zms + 3 * z1 * z2 / z0 / zms^2 +
        z2^3 / z0 * (3 - z3) / zms^3
    )
    zhsd = q.mbar * (
        1 / zms^2 +
        3 * z1 * z2 / z0 / z3 * (1 + z3) / zms^3 +
        6 * z2^3 / z0 / z3 / zms^4
    )

    zhc = 0.0
    zhcd = 0.0
    for i in eachindex(q.x)
        fac = q.x[i] * (1 - q.m[i])
        g = gij[i, i]
        gd = dg[i, i]
        zhc += fac * η / g * gd
        zhcd += fac * (-η * (gd / g)^2 + gd / g + η / g * d2g[i, i])
    end

    ed1 = 0.0
    ed2 = 0.0
    ed12 = 0.0
    ed22 = 0.0
    for l in 0:6
        ed1 += q.a[l + 1] * (l + 1) * η^l
        ed2 += q.b[l + 1] * (l + 1) * η^l
        if l > 0
            ed12 += q.a[l + 1] * (l + 1) * l * η^(l - 1)
            ed22 += q.b[l + 1] * (l + 1) * l * η^(l - 1)
        end
    end

    c1, c2, c3 = _c_terms(η, q.mbar)
    zd = -2 * PI * ρ * ed1 * q.order1 -
         PI * ρ * q.order2 * q.mbar * (c2 * _poly(q.b, η) * η + c1 * ed2)
    zdd = zd / η - 2 * PI * ρ * ed12 * q.order1 -
          PI * ρ * q.order2 * q.mbar *
          (c3 * _poly(q.b, η) * η + 2 * c2 * ed2 + c1 * ed22)

    Z = 1 + zhs + zhc + zd
    ρmol = ρ * 1e30 / NA
    P = Z * R * T * ρmol
    dPdη = R * T * (zhsd + zhcd + zdd) * ρmol +
           R * T * Z * ρmol / η

    fhs = q.mbar * (
        3 * z1 * z2 / zms + z2^3 / z3 / zms^2 +
        (z2^3 / z3^2 - z0) * log(zms)
    ) / z0
    fhc = sum(q.x[i] * (1 - q.m[i]) * log(gij[i, i])
              for i in eachindex(q.x))
    I1 = _poly(q.a, η)
    I2 = _poly(q.b, η)
    fdsp = -2 * PI * ρ * I1 * q.order1 -
           PI * ρ * c1 * q.mbar * I2 * q.order2
    fres = fhs + fhc + fdsp

    return (eta=η, rhoA=ρ, rho_mol=ρmol, z0=z0, z1=z1, z2=z2,
            z3=z3, zms=zms, gij=gij, dg=dg, d2g=d2g, zhs=zhs,
            zhc=zhc, zdsp=zd, Z=Z, P=P, dPdeta=dPdη, fres=fres,
            I1=I1, I2=I2, c1=c1, c2=c2, c3=c3)
end

function _lnphi(T, raw, q)
    n = length(q.x)
    ρ = raw.rhoA
    z0, z1, z2, z3, zms = raw.z0, raw.z1, raw.z2, raw.z3, raw.zms
    zges = raw.Z
    lnφ = zeros(n)

    for k in 1:n
        z0dx = ρ * PI / 6 * q.m[k]
        z1dx = ρ * PI / 6 * q.m[k] * q.d[k]
        z2dx = ρ * PI / 6 * q.m[k] * q.d[k]^2
        z3dx = ρ * PI / 6 * q.m[k] * q.d[k]^3

        fhssg = (
            3 * z1 * z2 / zms + z2^3 / z3 / zms^2 +
            (z2^3 / z3^2 - z0) * log(zms)
        ) / z0
        fhssx = -z0dx / z0 * fhssg + (
            3 * (z1dx * z2 + z1 * z2dx) / zms +
            3 * z1 * z2 * z3dx / zms^2 +
            3 * z2^2 * z2dx / z3 / zms^2 +
            z2^3 * z3dx * (3z3 - 1) / z3^2 / zms^3 +
            ((3 * z2^2 * z2dx * z3 - 2 * z2^3 * z3dx) / z3^3 - z0dx) *
            log(zms) + (z0 - z2^3 / z3^2) * z3dx / zms
        ) / z0
        mhs = q.m[k] * fhssg + q.mbar * fhssx

        mhc = (1 - q.m[k]) * log(raw.gij[k, k])
        for i in 1:n
            dgdx = z3dx / zms^2 +
                   3 * q.dij[i, i] *
                   (z2dx + 2 * z2 * z3dx / zms) / zms^2 +
                   q.dij[i, i]^2 * z2 / zms^3 *
                   (4 * z2dx + 6 * z2 * z3dx / zms)
            mhc += q.x[i] * (1 - q.m[i]) / raw.gij[i, i] * dgdx
        end

        I1dx = 0.0
        I2dx = 0.0
        for l in 0:6
            if l > 0
                I1dx += q.a[l + 1] * l * raw.eta^(l - 1) * z3dx
                I2dx += q.b[l + 1] * l * raw.eta^(l - 1) * z3dx
            end
            I1dx += q.da[k, l + 1] * raw.eta^l
            I2dx += q.db[k, l + 1] * raw.eta^l
        end

        o1dx = 0.0
        o2dx = 0.0
        for i in 1:n
            w = 2 * q.m[k] * q.x[i] * q.m[i] * q.sij[i, k]^3
            o1dx += w * q.uij[i, k] / T
            o2dx += w * (q.uij[i, k] / T)^2
        end

        c1dx = raw.c2 * z3dx - raw.c1^2 * q.m[k] * (
            (8 * z3 - 2 * z3^2) / zms^4 -
            (-2 * z3^4 + 12 * z3^3 - 27 * z3^2 + 20 * z3) /
            (zms * (2 - z3))^2
        )

        mdsp = -2 * PI * ρ * (q.order1 * I1dx + o1dx * raw.I1) -
               PI * ρ * raw.c1 * q.mbar *
               (q.order2 * I2dx + o2dx * raw.I2) -
               PI * ρ * (raw.c1 * q.m[k] + c1dx * q.mbar) *
               q.order2 * raw.I2

        mpart = mhs + mhc + mdsp
        if k == 1
            # assembled below after all component derivatives are known
        end
        lnφ[k] = mpart
    end

    myresq = -sum(q.x[k] * lnφ[k] for k in 1:n)
    for k in 1:n
        lnφ[k] = myresq + lnφ[k] + raw.fres + (raw.Z - 1) - log(raw.Z)
    end
    return lnφ
end

function _caloric(T, raw, q)
    ρ = raw.rhoA
    η = raw.eta
    zms = raw.zms
    n = length(q.x)

    ddt = q.sigma .* (-3 .* q.eps ./ T^2) .* 0.12 .* exp.(-3 .* q.eps ./ T)
    dijdt = zeros(n, n)
    for i in 1:n, j in 1:n
        dijdt[i, j] = q.dij[i, j] *
            (ddt[i] / q.d[i] + ddt[j] / q.d[j] -
             (ddt[i] + ddt[j]) / (q.d[i] + q.d[j]))
    end

    z1dt = PI / 6 * ρ * sum(q.x[i] * q.m[i] * ddt[i] for i in 1:n)
    z2dt = PI / 6 * ρ * sum(q.x[i] * q.m[i] * 2 * q.d[i] * ddt[i] for i in 1:n)
    z3dt = PI / 6 * ρ * sum(q.x[i] * q.m[i] * 3 * q.d[i]^2 * ddt[i] for i in 1:n)

    gdt = zeros(n, n)
    for i in 1:n, j in 1:n
        dij = q.dij[i, j]
        gdt[i, j] = z3dt / zms^2 +
            3 * (dijdt[i, j] * raw.z2 + dij * z2dt) / zms^2 +
            4 * dij * raw.z2 *
            (1.5 * z3dt + dijdt[i, j] * raw.z2 + dij * z2dt) / zms^3 +
            6 * (dij * raw.z2)^2 * z3dt / zms^4
    end

    fhsdt = 6 / PI / ρ * (
        3 * (z1dt * raw.z2 + raw.z1 * z2dt) / zms +
        3 * raw.z1 * raw.z2 * z3dt / zms^2 +
        3 * raw.z2^2 * z2dt / raw.z3 / zms^2 +
        raw.z2^3 * (2 * raw.z3 * z3dt - z3dt * zms) /
        (raw.z3^2 * zms^3) +
        (3 * raw.z2^2 * z2dt * raw.z3 -
         2 * raw.z2^3 * z3dt) / raw.z3^3 * log(zms) +
        (PI / 6 * ρ * q.mbar - raw.z2^3 / raw.z3^2) * z3dt / zms
    )
    fhcdt = sum(q.x[i] * (1 - q.m[i]) * gdt[i, i] / raw.gij[i, i]
                for i in 1:n)

    I1dt = 0.0
    I2dt = 0.0
    for l in 0:6
        if l > 0
            I1dt += q.a[l + 1] * z3dt * l * raw.z3^(l - 1)
            I2dt += q.b[l + 1] * z3dt * l * raw.z3^(l - 1)
        end
    end

    c1dt = raw.c2 * z3dt
    fdspdt = -2 * PI * ρ * (I1dt - raw.I1 / T) * q.order1 -
             PI * ρ * q.mbar *
             (c1dt * raw.I2 + raw.c1 * I2dt -
              2 * raw.c1 * raw.I2 / T) * q.order2
    dfdt = fhsdt + fhcdt + fdspdt

    sres = (-dfdt - raw.fres / T) * R * T + R * log(raw.Z)
    hres = (-T * dfdt + raw.Z - 1) * R * T
    return hres, sres
end

function _eta_grid()
    g = Float64[]
    for i in 0:55
        push!(g, 10.0^(-12 + i * 9 / 55))
    end
    append!(g, collect(range(0.001, ETA_MAX, length=240)))
    sort!(g)
    unique!(g)
    return g
end

function _bisect(f, a, b, fa, fb)
    for _ in 1:100
        c = 0.5 * (a + b)
        fc = f(c)
        if !isfinite(fc)
            b = c
            fb = fc
            continue
        end
        if abs(fc) <= 1e-9 * max(1.0, abs(fa), abs(fb))
            return c
        end
        if fa * fc <= 0
            b, fb = c, fc
        else
            a, fa = c, fc
        end
        if abs(b - a) <= 1e-12 * max(1.0, abs(c))
            return 0.5 * (a + b)
        end
    end
    return 0.5 * (a + b)
end

function _roots(T, P, q)
    grid = _eta_grid()
    vals = Vector{Float64}(undef, length(grid))
    for i in eachindex(grid)
        vals[i] = try
            _raw(T, grid[i], q).P - P
        catch
            NaN
        end
    end

    roots = Float64[]
    for i in 1:length(grid)-1
        a, b = grid[i], grid[i + 1]
        fa, fb = vals[i], vals[i + 1]
        if isfinite(fa) && abs(fa) < 1e-8 * max(P, 1.0)
            push!(roots, a)
        elseif isfinite(fa) && isfinite(fb) && fa * fb < 0
            f = η -> _raw(T, η, q).P - P
            push!(roots, _bisect(f, a, b, fa, fb))
        end
    end
    if isfinite(vals[end]) && abs(vals[end]) < 1e-8 * max(P, 1.0)
        push!(roots, grid[end])
    end

    sort!(roots)
    out = Float64[]
    for r in roots
        isempty(out) || abs(r - out[end]) < 1e-7 && continue
        push!(out, r)
    end
    return out
end

function _failure(n, phase)
    return (rho_mol_m3=NaN, mass_density_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            phi=fill(NaN, n), lnphi=fill(NaN, n),
            converged=false, phase=phase)
end

function _state(T, P, x, m, sigma, eps, kij, phase)
    P > 0 && isfinite(P) || throw(ArgumentError("pressure must be positive"))
    ph = String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    q = _prepare(T, x, m, sigma, eps, kij)
    roots = _roots(T, P, q)
    isempty(roots) && return _failure(length(q.x), ph)

    rraw = [_raw(T, η, q) for η in roots]
    valid = [i for i in eachindex(rraw) if isfinite(rraw[i].Z) && rraw[i].Z > 0]
    isempty(valid) && return _failure(length(q.x), ph)

    idx = if ph == "vapor"
        first(valid)
    elseif ph == "liquid"
        last(valid)
    else
        gv = [rraw[i].fres + rraw[i].Z - 1 - log(rraw[i].Z) for i in valid]
        valid[argmin(gv)]
    end

    raw = rraw[idx]
    lnφ = _lnphi(T, raw, q)
    hres, sres = _caloric(T, raw, q)
    mm = _inputs(x, m, sigma, eps, kij; molar_mass=nothing)[1]
    # Mass density is calculated by the caller when molar masses are supplied.
    return (rho_mol_m3=raw.rho_mol, mass_density_kg_m3=NaN,
            Z=raw.Z, Ares_J_mol=raw.fres * R * T,
            Hres_J_mol=hres, Sres_J_mol_K=sres,
            phi=exp.(lnφ), lnphi=lnφ, converged=true, phase=ph,
            eta=raw.eta)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    xv, _, _, _, _, mm = _inputs(x, m, sigma_A, epsilon_K, kij;
                                  molar_mass=molar_mass_g_mol)
    ans = _state(Float64(T_K), Float64(P_Pa), xv, m, sigma_A, epsilon_K,
                 kij, phase)
    if ans.converged
        mw = sum(xv .* mm) / 1000
        return merge(ans, (mass_density_kg_m3=ans.rho_mol_m3 * mw,))
    end
    return ans
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    ρmol = Float64(rho_mol_m3)
    T > 0 && isfinite(T) || throw(ArgumentError("temperature must be positive"))
    ρmol > 0 && isfinite(ρmol) || throw(ArgumentError("molar density must be positive"))
    q = _prepare(T, x, m, sigma_A, epsilon_K, kij)
    η = ρmol * NA / 1e30 * q.z3t
    if !(0 < η < ETA_MAX)
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    end
    raw = _raw(T, η, q)
    return (P_Pa=raw.P, Z=raw.Z, Ares_J_mol=raw.fres * R * T,
            converged=isfinite(raw.P) && isfinite(raw.Z))
end

function _bubble_residual(T, P, xl, m, sigma, eps, kij)
    l = _state(T, P, xl, m, sigma, eps, kij, "liquid")
    v = _state(T, P, xl, m, sigma, eps, kij, "vapor")
    if !(l.converged && v.converged)
        return nothing
    end
    K = exp.(l.lnphi .- v.lnphi)
    return sum(xl .* K) - 1, K, l, v
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    T > 0 && isfinite(T) || throw(ArgumentError("temperature must be positive"))
    xv, _, _, _, _, _ = _inputs(x_liquid, m, sigma_A, epsilon_K, kij;
                                molar_mass=molar_mass_g_mol)
    length(xv) == 2 || throw(ArgumentError("bubble_point requires a binary mixture"))

    pressures = 10.0 .^ range(-1, 10, length=90)
    previous = nothing
    bracket = nothing
    for P in pressures
        r = try
            _bubble_residual(T, P, xv, m, sigma_A, epsilon_K, kij)
        catch
            nothing
        end
        r === nothing && continue
        f = r[1]
        if abs(f) < 1e-10
            bracket = (P, P, r, r)
            break
        end
        if previous !== nothing && isfinite(previous[2]) && previous[2] * f < 0
            bracket = (previous[1], P, previous[3], r)
            break
        end
        previous = (P, f, r)
    end

    if bracket === nothing
        return (P_Pa=NaN, y_vapor=fill(NaN, 2),
                rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
                converged=false)
    end

    lo, hi, rlo, rhi = bracket
    if lo != hi
        flo = rlo[1]
        for _ in 1:90
            mid = sqrt(lo * hi)
            rm = try
                _bubble_residual(T, mid, xv, m, sigma_A, epsilon_K, kij)
            catch
                nothing
            end
            if rm === nothing
                lo = mid
                continue
            end
            fm = rm[1]
            if abs(fm) < 1e-9
                lo = hi = mid
                rlo = rhi = rm
                break
            elseif flo * fm <= 0
                hi = mid
                rhi = rm
            else
                lo = mid
                rlo = rm
                flo = fm
            end
        end
    end

    Pout = sqrt(lo * hi)
    rout = try
        _bubble_residual(T, Pout, xv, m, sigma_A, epsilon_K, kij)
    catch
        nothing
    end
    rout === nothing && (rout = lo == hi ? rlo : rhi)
    f, K, l, v = rout
    y = xv .* K
    sy = sum(y)
    sy > 0 || return (P_Pa=NaN, y_vapor=fill(NaN, 2),
                      rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
                      converged=false)
    y ./= sy

    return (P_Pa=Pout, y_vapor=y,
            rho_liquid_mol_m3=l.rho_mol_m3,
            rho_vapor_mol_m3=v.rho_mol_m3,
            converged=l.converged && v.converged && abs(f) < 1e-6)
end

end