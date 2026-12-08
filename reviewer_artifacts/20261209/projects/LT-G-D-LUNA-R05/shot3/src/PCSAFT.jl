module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const A3 = 1.0e-30
const PI = π
const ETA_MAX = π / (3.0 * sqrt(2.0))

const ACOEF = [
    0.91056314451539  -0.30840169182720  -0.09061483509767
    0.63612814494991   0.18605311591713   0.45278428063920
    2.68613478913903  -2.50300472586548   0.59627007280101
  -26.5473624914884   21.4197936296668   -1.72418291311787
   97.7592087835073  -65.2558853303492   -4.13021125311661
 -159.591540865600    83.3186804808856   13.7766318697211
   91.2977740839123  -33.7469229297323   -8.67284703679646
]

const BCOEF = [
    0.72409469413165  -0.57554980753450   0.09768831158356
    2.23827918609380   0.69950955214436  -0.25575749816100
   -4.00258494846342   3.89256733905307  -9.15585615397321
  -21.0035768148465  -17.2154716477741   20.6420759747724
   26.8556413635581  192.6722644750000  -38.8044300520629
  206.5513384066190 -161.8264616487650   93.6267740770146
 -355.602356122080  -165.2076934555610  -29.6669055851473
]

struct Model
    n::Int
    T::Float64
    x::Vector{Float64}
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mw::Vector{Float64}
    kij::Matrix{Float64}
    d::Vector{Float64}
    sigmaij::Matrix{Float64}
    uij::Matrix{Float64}
    dab::Matrix{Float64}
    zt::Vector{Float64}
    mbar::Float64
    a::Vector{Float64}
    b::Vector{Float64}
    da::Matrix{Float64}
    db::Matrix{Float64}
    order1::Float64
    order2::Float64
end

function _vec(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    isempty(v) && throw(ArgumentError("$name must not be empty"))
    y = Float64.(v)
    all(isfinite, y) || throw(ArgumentError("$name must contain finite values"))
    y
end

function _model(T, x, m, sigma, epsilon, mw, kij)
    TT = Float64(T)
    isfinite(TT) && TT > 0.0 ||
        throw(ArgumentError("temperature must be positive"))

    xx = _vec(x, "composition")
    mm = _vec(m, "m")
    ss = _vec(sigma, "sigma_A")
    ee = _vec(epsilon, "epsilon_K")
    ww = _vec(mw, "molar_mass_g_mol")
    n = length(xx)

    length(mm) == n && length(ss) == n && length(ee) == n && length(ww) == n ||
        throw(ArgumentError("all component vectors must have equal lengths"))

    all(xx .>= 0.0) ||
        throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 ||
        throw(ArgumentError("composition must contain a positive amount"))
    abs(sx - 1.0) <= 1.0e-7 ||
        throw(ArgumentError("composition must be normalized to sum to one"))
    xx ./= sx

    all(mm .>= 1.0) ||
        throw(ArgumentError("segment numbers must be at least one"))
    all(ss .> 0.0) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(ee .> 0.0) ||
        throw(ArgumentError("energy parameters must be positive"))
    all(ww .> 0.0) ||
        throw(ArgumentError("molar masses must be positive"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be n by n"))
    kk = Float64.(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(kk .- transpose(kk))) <= 1.0e-9 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(kk))) <= 1.0e-9 ||
        throw(ArgumentError("kij diagonal must be zero"))

    d = ss .* (1.0 .- 0.12 .* exp.(-3.0 .* ee ./ TT))
    sigmaij = zeros(n, n)
    uij = zeros(n, n)
    dab = zeros(n, n)

    for i in 1:n, j in 1:n
        sigmaij[i, j] = 0.5 * (ss[i] + ss[j])
        uij[i, j] = (1.0 - kk[i, j]) * sqrt(ee[i] * ee[j])
        dab[i, j] = d[i] * d[j] / (d[i] + d[j])
    end

    mbar = dot(xx, mm)
    zt = zeros(4)
    zt[1] = PI / 6.0 * sum(xx .* mm)
    zt[2] = PI / 6.0 * sum(xx .* mm .* d)
    zt[3] = PI / 6.0 * sum(xx .* mm .* d.^2)
    zt[4] = PI / 6.0 * sum(xx .* mm .* d.^3)

    a = zeros(7)
    b = zeros(7)
    da = zeros(n, 7)
    db = zeros(n, 7)
    q1 = 1.0 - 1.0 / mbar
    q2 = 1.0 - 2.0 / mbar

    for k in 1:7
        a[k] = ACOEF[k, 1] + q1 * ACOEF[k, 2] +
            q1 * q2 * ACOEF[k, 3]
        b[k] = BCOEF[k, 1] + q1 * BCOEF[k, 2] +
            q1 * q2 * BCOEF[k, 3]

        for i in 1:n
            da[i, k] = mm[i] / mbar^2 * ACOEF[k, 2] +
                (3.0 * mm[i] / mbar^2 -
                4.0 * mm[i] / mbar^3) * ACOEF[k, 3]
            db[i, k] = mm[i] / mbar^2 * BCOEF[k, 2] +
                (3.0 * mm[i] / mbar^2 -
                4.0 * mm[i] / mbar^3) * BCOEF[k, 3]
        end
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        w = xx[i] * xx[j] * mm[i] * mm[j] * sigmaij[i, j]^3
        order1 += w * uij[i, j] / TT
        order2 += w * (uij[i, j] / TT)^2
    end

    Model(n, TT, xx, mm, ss, ee, ww, kk, d, sigmaij, uij, dab, zt,
        mbar, a, b, da, db, order1, order2)
end

function _core(pm::Model, eta::Float64)
    isfinite(eta) && eta > 0.0 && eta < 1.0 ||
        throw(ArgumentError("packing fraction must lie between zero and one"))

    rho = eta / pm.zt[4]
    z0 = pm.zt[1] * rho
    z1 = pm.zt[2] * rho
    z2 = pm.zt[3] * rho
    z3 = eta
    zms = 1.0 - eta

    gij = zeros(pm.n, pm.n)
    dg = zeros(pm.n, pm.n)
    ddg = zeros(pm.n, pm.n)

    for i in 1:pm.n, j in 1:pm.n
        dij = pm.dab[i, j]
        gij[i, j] = 1.0 / zms +
            3.0 * dij * z2 / zms^2 +
            2.0 * (dij * z2)^2 / zms^3

        dg[i, j] = 1.0 / zms^2 +
            3.0 * dij * z2 * (1.0 + z3) / (z3 * zms^3) +
            (dij * z2 / zms^2)^2 * (4.0 + 2.0 * z3) / z3

        ddg[i, j] = 2.0 / zms^3 +
            6.0 * dij * z2 * (2.0 + z3) / (z3 * zms^4) +
            (2.0 * dij * z2 / z3)^2 *
            (1.0 + 4.0 * z3 + z3^2) / zms^5
    end

    zhs = pm.mbar * (
        z3 / zms +
        3.0 * z1 * z2 / (z0 * zms^2) +
        z2^3 * (3.0 - z3) / (z0 * zms^3))

    zhsd = pm.mbar * (
        1.0 / zms^2 +
        3.0 * z1 * z2 * (1.0 + z3) /
        (z0 * z3 * zms^3) +
        6.0 * z2^3 / (z0 * z3 * zms^4))

    zhc = 0.0
    zhcd = 0.0
    for i in 1:pm.n
        q = pm.x[i] * (1.0 - pm.m[i])
        g = gij[i, i]
        dgii = dg[i, i]
        zhc += q * eta * dgii / g
        zhcd += q * (
            -eta * (dgii / g)^2 +
            dgii / g +
            eta * ddg[i, i] / g)
    end

    I1 = 0.0
    I2 = 0.0
    eI1 = 0.0
    eI2 = 0.0
    eI1d = 0.0
    eI2d = 0.0

    for q in 0:6
        p = eta^q
        I1 += pm.a[q + 1] * p
        I2 += pm.b[q + 1] * p
        eI1 += pm.a[q + 1] * (q + 1.0) * p
        eI2 += pm.b[q + 1] * (q + 1.0) * p

        if q > 0
            eI1d += pm.a[q + 1] * (q + 1.0) * q * eta^(q - 1)
            eI2d += pm.b[q + 1] * (q + 1.0) * q * eta^(q - 1)
        end
    end

    c1 = 1.0 / (
        1.0 +
        pm.mbar * (8.0 * eta - 2.0 * eta^2) / zms^4 +
        (1.0 - pm.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
        2.0 * eta^4) / (zms * (2.0 - eta))^2)

    c2 = -c1^2 * (
        pm.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / zms^5 +
        (1.0 - pm.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (zms * (2.0 - eta))^3)

    c3 = 2.0 * c2^2 / c1 - c1^2 * (
        pm.mbar * (-12.0 * eta^2 + 72.0 * eta + 60.0) / zms^6 +
        (1.0 - pm.mbar) *
        (-6.0 * eta^4 - 48.0 * eta^3 + 288.0 * eta^2 -
        480.0 * eta + 264.0) / (zms * (2.0 - eta))^4)

    zdsp = -2.0 * PI * rho * eI1 * pm.order1 -
        PI * rho * pm.order2 * pm.mbar *
        (c2 * I2 * eta + c1 * eI2)

    zdspd = zdsp / eta -
        2.0 * PI * rho * eI1d * pm.order1 -
        PI * rho * pm.order2 * pm.mbar *
        (c3 * I2 * eta + 2.0 * c2 * eI2 + c1 * eI2d)

    Z = 1.0 + zhs + zhc + zdsp
    dZdeta = zhsd + zhcd + zdspd
    P = Z * rho * KB * pm.T / A3
    dP = (dZdeta * rho + Z * rho / eta) * KB * pm.T / A3

    fhs = pm.mbar * (
        3.0 * z1 * z2 / zms +
        z2^3 / (z3 * zms^2) +
        (z2^3 / z3^2 - z0) * log1p(-eta)) / z0

    fhc = 0.0
    for i in 1:pm.n
        fhc += pm.x[i] * (1.0 - pm.m[i]) * log(gij[i, i])
    end

    fdsp = -2.0 * PI * rho * I1 * pm.order1 -
        PI * rho * c1 * pm.mbar * I2 * pm.order2

    (
        eta=eta,
        rho=rho,
        z0=z0,
        z1=z1,
        z2=z2,
        z3=z3,
        zms=zms,
        gij=gij,
        dg=dg,
        ddg=ddg,
        Z=Z,
        dZdeta=dZdeta,
        P=P,
        dP=dP,
        fres=fhs + fhc + fdsp,
        I1=I1,
        I2=I2,
        c1=c1,
        c2=c2,
        c3=c3
    )
end

function _lnphi(pm::Model, c)
    n = pm.n
    mpart = zeros(n)
    z0, z1, z2, z3 = c.z0, c.z1, c.z2, c.z3
    zms, rho = c.zms, c.rho

    fhs = (
        3.0 * z1 * z2 / zms +
        z2^3 / (z3 * zms^2) +
        (z2^3 / z3^2 - z0) * log1p(-c.eta)) / z0

    for k in 1:n
        z0x = rho * PI / 6.0 * pm.m[k]
        z1x = rho * PI / 6.0 * pm.m[k] * pm.d[k]
        z2x = rho * PI / 6.0 * pm.m[k] * pm.d[k]^2
        z3x = rho * PI / 6.0 * pm.m[k] * pm.d[k]^3

        fhsx = -z0x / z0 * fhs +
            (
                3.0 * (z1x * z2 + z1 * z2x) / zms +
                3.0 * z1 * z2 * z3x / zms^2 +
                3.0 * z2^2 * z2x / (z3 * zms^2) +
                z2^3 * z3x * (3.0 * z3 - 1.0) /
                (z3^2 * zms^3) +
                ((3.0 * z2^2 * z2x * z3 -
                2.0 * z2^3 * z3x) / z3^3 - z0x) *
                log1p(-c.eta) +
                (z0 - z2^3 / z3^2) * z3x / zms
            ) / z0

        mhs = pm.m[k] * fhs + pm.mbar * fhsx

        mhc = 0.0
        for i in 1:n
            dgx = z3x / zms^2 +
                3.0 * pm.dab[i, i] *
                (z2x + 2.0 * z2 * z3x / zms) / zms^2 +
                pm.dab[i, i]^2 * z2 / zms^3 *
                (4.0 * z2x + 6.0 * z2 * z3x / zms)

            mhc += pm.x[i] * (1.0 - pm.m[i]) *
                dgx / c.gij[i, i]
        end
        mhc += (1.0 - pm.m[k]) * log(c.gij[k, k])

        I1x = 0.0
        I2x = 0.0
        for q in 0:6
            if q > 0
                I1x += pm.a[q + 1] * q *
                    c.eta^(q - 1) * z3x
                I2x += pm.b[q + 1] * q *
                    c.eta^(q - 1) * z3x
            end

            I1x += pm.da[k, q + 1] * c.eta^q
            I2x += pm.db[k, q + 1] * c.eta^q
        end

        o1x = 0.0
        o2x = 0.0
        for i in 1:n
            w = 2.0 * pm.m[k] * pm.x[i] * pm.m[i] *
                pm.sigmaij[i, k]^3
            o1x += w * pm.uij[i, k] / pm.T
            o2x += w * (pm.uij[i, k] / pm.T)^2
        end

        c1x = c.c2 * z3x - c.c1^2 * pm.m[k] * (
            (8.0 * c.eta - 2.0 * c.eta^2) / zms^4 -
            (-2.0 * c.eta^4 + 12.0 * c.eta^3 -
            27.0 * c.eta^2 + 20.0 * c.eta) /
            (zms * (2.0 - c.eta))^2)

        mdsp = -2.0 * PI * rho *
            (pm.order1 * I1x + o1x * c.I1) -
            PI * rho * c.c1 * pm.mbar *
            (pm.order2 * I2x + o2x * c.I2) -
            PI * rho * (c.c1 * pm.m[k] + c1x * pm.mbar) *
            pm.order2 * c.I2

        mpart[k] = mhs + mhc + mdsp
    end

    q = -dot(pm.x, mpart)
    lnphi = zeros(n)

    for k in 1:n
        lnphi[k] = q + mpart[k] + c.fres +
            c.Z - 1.0 - log(c.Z)
    end

    lnphi
end

function _dfdt(pm::Model, c)
    n = pm.n
    eta = c.eta
    rho = c.rho
    z1, z2, z3 = c.z1, c.z2, c.z3
    zms = c.zms

    ds = pm.sigma .* (-3.0 .* pm.epsilon ./ pm.T^2) .*
        0.12 .* exp.(-3.0 .* pm.epsilon ./ pm.T)

    dabdt = zeros(n, n)
    for i in 1:n, j in 1:n
        dabdt[i, j] = pm.dab[i, j] * (
            ds[i] / pm.d[i] +
            ds[j] / pm.d[j] -
            (ds[i] + ds[j]) / (pm.d[i] + pm.d[j]))
    end

    z1t = 0.0
    z2t = 0.0
    z3t = 0.0
    for i in 1:n
        z1t += pm.x[i] * pm.m[i] * ds[i]
        z2t += pm.x[i] * pm.m[i] * 2.0 * pm.d[i] * ds[i]
        z3t += pm.x[i] * pm.m[i] * 3.0 * pm.d[i]^2 * ds[i]
    end

    z1t *= PI / 6.0 * rho
    z2t *= PI / 6.0 * rho
    z3t *= PI / 6.0 * rho

    gdt = zeros(n, n)
    for i in 1:n, j in 1:n
        dij = pm.dab[i, j]
        gdt[i, j] = z3t / zms^2 +
            3.0 * (dabdt[i, j] * z2 + dij * z2t) / zms^2 +
            4.0 * dij * z2 *
            (1.5 * z3t + dabdt[i, j] * z2 + dij * z2t) /
            zms^3 +
            6.0 * (dij * z2)^2 * z3t / zms^4
    end

    fhsdt = 6.0 / PI / rho * (
        3.0 * (z1t * z2 + z1 * z2t) / zms +
        3.0 * z1 * z2 * z3t / zms^2 +
        3.0 * z2^2 * z2t / (z3 * zms^2) +
        z2^3 * (2.0 * z3 * z3t - z3t * zms) /
        (z3^2 * zms^3) +
        (3.0 * z2^2 * z2t * z3 -
        2.0 * z2^3 * z3t) / z3^3 * log1p(-eta) +
        (PI / 6.0 * rho * pm.mbar -
        z2^3 / z3^2) * z3t / zms)

    fhcdt = 0.0
    for i in 1:n
        fhcdt += pm.x[i] * (1.0 - pm.m[i]) *
            gdt[i, i] / c.gij[i, i]
    end

    I1t = 0.0
    I2t = 0.0
    for q in 1:6
        I1t += pm.a[q + 1] * q * z3t * z3^(q - 1)
        I2t += pm.b[q + 1] * q * z3t * z3^(q - 1)
    end

    c1t = c.c2 * z3t
    fdspt = -2.0 * PI * rho *
        (I1t - c.I1 / pm.T) * pm.order1 -
        PI * rho * pm.mbar *
        (c1t * c.I2 + c.c1 * I2t -
        2.0 * c.c1 * c.I2 / pm.T) * pm.order2

    fhsdt + fhcdt + fdspt
end

function _properties(pm, eta)
    c = _core(pm, eta)
    dfdt = _dfdt(pm, c)
    lnphi = _lnphi(pm, c)
    zres = c.Z - 1.0

    (
        c=c,
        lnphi=lnphi,
        phi=exp.(lnphi),
        Ares=c.fres * R * pm.T,
        Hres=(-pm.T * dfdt + zres) * R * pm.T,
        Sres=(-pm.T * dfdt - c.fres) * R
    )
end

function _pressure(pm, eta)
    try
        _core(pm, Float64(eta)).P
    catch
        NaN
    end
end

function _roots(pm, P)
    grid = sort(unique(vcat(
        [exp(v) for v in range(log(1.0e-10),
            log(ETA_MAX), length=260)],
        collect(range(1.0e-8, ETA_MAX, length=180)))))

    vals = [_pressure(pm, q) - P for q in grid]
    roots = Float64[]

    for i in 1:length(grid)-1
        f1, f2 = vals[i], vals[i + 1]
        isfinite(f1) && isfinite(f2) || continue

        if f1 == 0.0
            push!(roots, grid[i])
        elseif f1 * f2 < 0.0
            lo, hi = grid[i], grid[i + 1]
            flo = f1

            for _ in 1:100
                mid = 0.5 * (lo + hi)
                fm = _pressure(pm, mid) - P
                isfinite(fm) || break

                if abs(fm) <= max(1.0e-8, abs(P) * 1.0e-12)
                    lo = mid
                    hi = mid
                    break
                elseif flo * fm <= 0.0
                    hi = mid
                else
                    lo = mid
                    flo = fm
                end

                hi - lo <= 1.0e-13 * max(1.0, mid) && break
            end

            push!(roots, 0.5 * (lo + hi))
        end
    end

    if isfinite(vals[end]) && vals[end] == 0.0
        push!(roots, grid[end])
    end

    sort!(roots)
    out = Float64[]

    for q in roots
        isempty(out) ||
            (abs(q - out[end]) <= 1.0e-7 * max(1.0, q) &&
            continue)
        push!(out, q)
    end

    out
end

function _select(pm, P, phase)
    roots = _roots(pm, P)
    isempty(roots) && return nothing

    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    best = first(roots)
    bestg = Inf

    for eta in roots
        c = _core(pm, eta)
        g = c.fres + c.Z - 1.0 - log(c.Z)

        if g < bestg
            bestg = g
            best = eta
        end
    end

    best
end

function _failure(n, phase)
    (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        converged=false,
        phase=phase
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase)

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be positive"))

    phase isa Symbol && (phase = String(phase))
    ps = String(phase)
    ps in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    pm = _model(T_K, x, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij)

    eta = _select(pm, P, ps)
    eta === nothing && return _failure(pm.n, ps)

    pr = _properties(pm, eta)
    rho_mol = pr.c.rho / A3 / NA
    mw = dot(pm.x, pm.mw) / 1000.0

    (
        rho_mol_m3=rho_mol,
        rho_mass_kg_m3=rho_mol * mw,
        Z=pr.c.Z,
        Ares_J_mol=pr.Ares,
        Hres_J_mol=pr.Hres,
        Sres_J_mol_K=pr.Sres,
        lnphi=pr.lnphi,
        phi=pr.phi,
        converged=isfinite(rho_mol) && isfinite(pr.c.Z),
        phase=ps
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A,
    epsilon_K, kij)

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be positive"))

    xx = _vec(x, "composition")
    pm = _model(T_K, xx, m, sigma_A, epsilon_K,
        ones(length(xx)), kij)

    eta = rho * NA * A3 * pm.zt[4]
    eta > 0.0 && eta < ETA_MAX ||
        throw(ArgumentError(
            "density is outside the physical packing-fraction range"))

    pr = _properties(pm, eta)

    (
        P_Pa=pr.c.P,
        Z=pr.c.Z,
        Ares_J_mol=pr.Ares,
        converged=isfinite(pr.c.P) && isfinite(pr.c.Z)
    )
end

function _bubble_at(T, xl, m, sigma, epsilon, mw, kij, P)
    liquid = evaluate_state(T, P, xl, m, sigma, epsilon,
        mw, kij, "liquid")
    liquid.converged || return nothing

    y = copy(xl)
    vapor = nothing
    converged = false

    for _ in 1:120
        vapor = evaluate_state(T, P, y, m, sigma, epsilon,
            mw, kij, "vapor")
        vapor.converged || return nothing

        K = xl .* exp.(liquid.lnphi .- vapor.lnphi)
        all(isfinite, K) || return nothing
        sum(K) > 0.0 || return nothing

        yn = K ./ sum(K)

        if maximum(abs.(yn .- y)) < 1.0e-10
            y = yn
            converged = true
            break
        end

        y = 0.5 .* y .+ 0.5 .* yn
    end

    converged || return nothing

    vapor = evaluate_state(T, P, y, m, sigma, epsilon,
        mw, kij, "vapor")
    vapor.converged || return nothing

    K = xl .* exp.(liquid.lnphi .- vapor.lnphi)

    (
        residual=log(sum(K)),
        y=y,
        rho_l=liquid.rho_mol_m3,
        rho_v=vapor.rho_mol_m3
    )
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij)

    xl = _vec(x_liquid, "x_liquid")
    length(xl) == 2 ||
        throw(ArgumentError("bubble_point requires a binary composition"))
    abs(sum(xl) - 1.0) <= 1.0e-7 ||
        throw(ArgumentError("x_liquid must sum to one"))
    all(xl .> 0.0) ||
        throw(ArgumentError(
            "bubble_point requires an interior composition"))

    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive"))

    pressures = [exp(v) for v in range(log(1.0),
        log(1.0e9), length=120)]

    previous = nothing
    bracket = nothing

    for P in pressures
        q = _bubble_at(T, xl, m, sigma_A, epsilon_K,
            molar_mass_g_mol, kij, P)
        q === nothing && continue

        if previous !== nothing &&
            previous.residual * q.residual <= 0.0
            bracket = (previous.P, P, previous.q, q)
            break
        end

        previous = (P=P, residual=q.residual, q=q)
    end

    bracket === nothing &&
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )

    lo, hi, qlo, qhi = bracket
    qmid = qlo

    for _ in 1:90
        mid = sqrt(lo * hi)
        qm = _bubble_at(T, xl, m, sigma_A, epsilon_K,
            molar_mass_g_mol, kij, mid)
        qm === nothing && break

        qmid = qm

        if abs(qm.residual) < 1.0e-9
            lo = mid
            hi = mid
            break
        elseif qlo.residual * qm.residual <= 0.0
            hi = mid
            qhi = qm
        else
            lo = mid
            qlo = qm
        end

        hi / lo - 1.0 < 1.0e-10 && break
    end

    Pout = sqrt(lo * hi)
    qout = _bubble_at(T, xl, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij, Pout)
    qout === nothing && (qout = qmid)

    ok = qout !== nothing && abs(qout.residual) < 1.0e-6

    (
        P_Pa=Pout,
        y_vapor=qout.y,
        rho_liquid_mol_m3=qout.rho_l,
        rho_vapor_mol_m3=qout.rho_v,
        converged=ok
    )
end

end