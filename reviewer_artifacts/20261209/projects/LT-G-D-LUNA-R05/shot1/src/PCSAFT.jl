module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const PI = π
const ANGSTROM3_TO_M3 = 1.0e-30
const ETA_MAX = 0.74045

const ACOEF = [
  0.91056314451539  -0.30840169182720  -0.09061483509767
  0.63612814494991   0.18605311591713   0.45278428063920
  2.68613478913903  -2.50300472586548   0.59627007280101
 -26.5473624914884   21.4197936296668   -1.72418291311787
 97.7592087835073  -65.2558853303492   -4.13021125311661
-159.591540865600   83.3186804808856   13.7766318697211
 91.2977740839123  -33.7469229297323  -8.67284703679646
]

const BCOEF = [
   0.72409469413165  -0.57554980753450   0.09768831158356
   2.23827918609380   0.69950955214436  -0.25575749816100
  -4.00258494846342   3.89256733905307  -9.15585615297321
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
    molar_mass::Vector{Float64}
    kij::Matrix{Float64}
    d::Vector{Float64}
    sigmaij::Matrix{Float64}
    uij::Matrix{Float64}
    dab::Matrix{Float64}
    ztt::Vector{Float64}
    mbar::Float64
    a::Vector{Float64}
    b::Vector{Float64}
    da::Matrix{Float64}
    db::Matrix{Float64}
    order1::Float64
    order2::Float64
end

function _vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    isempty(v) && throw(ArgumentError("$name must not be empty"))
    out = Float64.(v)
    all(isfinite, out) || throw(ArgumentError("$name must contain finite values"))
    return out
end

function _make_model(T, x, m, sigma, epsilon, molar_mass, kij)
    TT = Float64(T)
    isfinite(TT) && TT > 0.0 || throw(ArgumentError("temperature must be positive"))
    xx = _vector(x, "composition")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    mw = _vector(molar_mass, "molar_mass_g_mol")
    n = length(xx)
    length(mm) == n || throw(ArgumentError("m, x, sigma_A, epsilon_K, and molar_mass_g_mol must have equal lengths"))
    length(ss) == n || throw(ArgumentError("m, x, sigma_A, epsilon_K, and molar_mass_g_mol must have equal lengths"))
    length(ee) == n || throw(ArgumentError("m, x, sigma_A, epsilon_K, and molar_mass_g_mol must have equal lengths"))
    length(mw) == n || throw(ArgumentError("m, x, sigma_A, epsilon_K, and molar_mass_g_mol must have equal lengths"))
    all(xx .>= 0.0) || throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 || throw(ArgumentError("composition must contain a positive amount"))
    abs(sx - 1.0) <= 1.0e-7 || throw(ArgumentError("composition must be normalized to sum to one"))
    xx ./= sx
    all(mm .>= 1.0) || throw(ArgumentError("segment numbers m must be at least one"))
    all(ss .> 0.0) || throw(ArgumentError("sigma_A entries must be positive"))
    all(ee .> 0.0) || throw(ArgumentError("epsilon_K entries must be positive"))
    all(mw .> 0.0) || throw(ArgumentError("molar masses must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a square matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must have dimensions n by n"))
    kk = Float64.(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(kk .- transpose(kk))) <= 1.0e-9 || throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(kk))) <= 1.0e-9 || throw(ArgumentError("kij diagonal must be zero"))

    d = ss .* (1.0 .- 0.12 .* exp.(-3.0 .* ee ./ TT))
    sigmaij = Matrix{Float64}(undef, n, n)
    uij = Matrix{Float64}(undef, n, n)
    dab = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        sigmaij[i,j] = 0.5 * (ss[i] + ss[j])
        uij[i,j] = (1.0 - kk[i,j]) * sqrt(ee[i] * ee[j])
        dab[i,j] = d[i] * d[j] / (d[i] + d[j])
    end

    mbar = dot(xx, mm)
    ztt = zeros(4)
    ztt[1] = PI / 6.0 * sum(xx .* mm)
    ztt[2] = PI / 6.0 * sum(xx .* mm .* d)
    ztt[3] = PI / 6.0 * sum(xx .* mm .* d.^2)
    ztt[4] = PI / 6.0 * sum(xx .* mm .* d.^3)

    a = zeros(7)
    b = zeros(7)
    da = zeros(n, 7)
    db = zeros(n, 7)
    q1 = 1.0 - 1.0 / mbar
    q2 = 1.0 - 2.0 / mbar
    for q in 1:7
        a[q] = ACOEF[q,1] + q1 * ACOEF[q,2] + q1 * q2 * ACOEF[q,3]
        b[q] = BCOEF[q,1] + q1 * BCOEF[q,2] + q1 * q2 * BCOEF[q,3]
        for k in 1:n
            da[k,q] = mm[k] / mbar^2 * ACOEF[q,2] +
                      (3.0 * mm[k] / mbar^2 - 4.0 * mm[k] / mbar^3) * ACOEF[q,3]
            db[k,q] = mm[k] / mbar^2 * BCOEF[q,2] +
                      (3.0 * mm[k] / mbar^2 - 4.0 * mm[k] / mbar^3) * BCOEF[q,3]
        end
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        w = xx[i] * xx[j] * mm[i] * mm[j] * sigmaij[i,j]^3
        order1 += w * uij[i,j] / TT
        order2 += w * (uij[i,j] / TT)^2
    end

    return Model(n, TT, xx, mm, ss, ee, mw, kk, d, sigmaij, uij, dab,
                 ztt, mbar, a, b, da, db, order1, order2)
end

function _core(pm::Model, eta::Float64)
    eta > 0.0 && eta < 1.0 || throw(ArgumentError("reduced density must lie between zero and one"))
    rho = eta / pm.ztt[4]
    z0 = pm.ztt[1] * rho
    z1 = pm.ztt[2] * rho
    z2 = pm.ztt[3] * rho
    z3 = eta
    zms = 1.0 - eta

    gij = Matrix{Float64}(undef, pm.n, pm.n)
    dgijdz = Matrix{Float64}(undef, pm.n, pm.n)
    dgijd2 = Matrix{Float64}(undef, pm.n, pm.n)
    for i in 1:pm.n, j in 1:pm.n
        d = pm.dab[i,j]
        gij[i,j] = 1.0 / zms + 3.0 * d * z2 / zms^2 +
                   2.0 * (d * z2)^2 / zms^3
        dgijdz[i,j] = 1.0 / zms^2 +
                      3.0 * d * z2 * (1.0 + z3) / (z3 * zms^3) +
                      (d * z2 / zms^2)^2 * (4.0 + 2.0 * z3) / z3
        dgijd2[i,j] = 2.0 / zms^3 +
                      6.0 * d * z2 / (z3 * zms^4) * (2.0 + z3) +
                      (2.0 * d * z2 / z3)^2 / zms^5 *
                      (1.0 + 4.0 * z3 + z3^2)
    end

    zhs = pm.mbar * (z3 / zms + 3.0 * z1 * z2 / (z0 * zms^2) +
                     z2^3 / z0 * (3.0 - z3) / zms^3)
    zhsdz = pm.mbar * (1.0 / zms^2 +
                       3.0 * z1 * z2 / (z0 * z3) * (1.0 + z3) / zms^3 +
                       6.0 * z2^3 / (z0 * z3) / zms^4)

    zhc = 0.0
    zhcdz = 0.0
    for i in 1:pm.n
        q = pm.x[i] * (1.0 - pm.m[i])
        g = gij[i,i]
        dg = dgijdz[i,i]
        zhc += q * eta / g * dg
        zhcdz += q * (-eta * (dg / g)^2 + dg / g + eta / g * dgijd2[i,i])
    end

    I1 = 0.0
    I2 = 0.0
    edI1dz = 0.0
    edI2dz = 0.0
    edI1d2 = 0.0
    edI2d2 = 0.0
    for q in 0:6
        power = eta^q
        I1 += pm.a[q+1] * power
        I2 += pm.b[q+1] * power
        edI1dz += pm.a[q+1] * (q + 1.0) * power
        edI2dz += pm.b[q+1] * (q + 1.0) * power
        if q > 0
            edI1d2 += pm.a[q+1] * (q + 1.0) * q * eta^(q-1)
            edI2d2 += pm.b[q+1] * (q + 1.0) * q * eta^(q-1)
        end
    end

    c1 = 1.0 / (1.0 +
        pm.mbar * (8.0 * eta - 2.0 * eta^2) / zms^4 +
        (1.0 - pm.mbar) * (20.0 * eta - 27.0 * eta^2 +
        12.0 * eta^3 - 2.0 * eta^4) / (zms * (2.0 - eta))^2)

    c2 = -c1^2 * (
        pm.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / zms^5 +
        (1.0 - pm.mbar) * (2.0 * eta^3 + 12.0 * eta^2 -
        48.0 * eta + 40.0) / (zms * (2.0 - eta))^3)

    c3 = 2.0 * c2^2 / c1 - c1^2 * (
        pm.mbar * (-12.0 * eta^2 + 72.0 * eta + 60.0) / zms^6 +
        (1.0 - pm.mbar) * (-6.0 * eta^4 - 48.0 * eta^3 +
        288.0 * eta^2 - 480.0 * eta + 264.0) /
        (zms * (2.0 - eta))^4)

    zdsp = -2.0 * PI * rho * edI1dz * pm.order1 -
           PI * rho * pm.order2 * pm.mbar *
           (c2 * I2 * eta + c1 * edI2dz)

    zdspdz = zdsp / eta - 2.0 * PI * rho * edI1d2 * pm.order1 -
             PI * rho * pm.order2 * pm.mbar *
             (c3 * I2 * eta + 2.0 * c2 * edI2dz + c1 * edI2d2)

    Z = 1.0 + zhs + zhc + zdsp
    dZdeta = zhsdz + zhcdz + zdspdz
    P = Z * rho * KB * pm.T / ANGSTROM3_TO_M3
    dPdeta = (dZdeta * rho + Z * rho / eta) * KB * pm.T /
             ANGSTROM3_TO_M3

    fres = pm.mbar * (3.0 * z1 * z2 / zms +
           z2^3 / z3 / zms^2 +
           (z2^3 / z3^2 - z0) * log1p(-eta)) / z0
    fhc = 0.0
    for i in 1:pm.n
        fhc += pm.x[i] * (1.0 - pm.m[i]) * log(gij[i,i])
    end
    fdsp = -2.0 * PI * rho * I1 * pm.order1 -
           PI * rho * c1 * pm.mbar * I2 * pm.order2
    fres += fhc + fdsp

    return (eta=eta, rho=rho, z0=z0, z1=z1, z2=z2, z3=z3, zms=zms,
            gij=gij, dgijdz=dgijdz, dgijd2=dgijd2, Z=Z, dZdeta=dZdeta,
            P=P, dPdeta=dPdeta, fres=fres, I1=I1, I2=I2, c1=c1, c2=c2,
            c3=c3)
end

function _lnphi(pm::Model, c)
    n = pm.n
    eta = c.eta
    rho = c.rho
    z0, z1, z2, z3, zms = c.z0, c.z1, c.z2, c.z3, c.zms
    fhs_sg = (3.0 * z1 * z2 / zms + z2^3 / z3 / zms^2 +
              (z2^3 / z3^2 - z0) * log1p(-eta)) / z0
    mpart = zeros(n)

    for k in 1:n
        z0dx = rho * PI / 6.0 * pm.m[k]
        z1dx = rho * PI / 6.0 * pm.m[k] * pm.d[k]
        z2dx = rho * PI / 6.0 * pm.m[k] * pm.d[k]^2
        z3dx = rho * PI / 6.0 * pm.m[k] * pm.d[k]^3

        fhs_sx = -z0dx / z0 * fhs_sg +
            (3.0 * (z1dx * z2 + z1 * z2dx) / zms +
             3.0 * z1 * z2 * z3dx / zms^2 +
             3.0 * z2^2 * z2dx / z3 / zms^2 +
             z2^3 * z3dx * (3.0 * z3 - 1.0) / z3^2 / zms^3 +
             ((3.0 * z2^2 * z2dx * z3 - 2.0 * z2^3 * z3dx) /
              z3^3 - z0dx) * log1p(-eta) +
             (z0 - z2^3 / z3^2) * z3dx / zms) / z0
        mhs = pm.m[k] * fhs_sg + pm.mbar * fhs_sx

        mhc = 0.0
        for i in 1:n
            dgdx = z3dx / zms^2 +
                   3.0 * pm.dab[i,i] *
                   (z2dx + 2.0 * z2 * z3dx / zms) / zms^2 +
                   pm.dab[i,i]^2 * z2 / zms^3 *
                   (4.0 * z2dx + 6.0 * z3dx * z2 / zms)
            mhc += pm.x[i] * (1.0 - pm.m[i]) /
                   c.gij[i,i] * dgdx
        end
        mhc += (1.0 - pm.m[k]) * log(c.gij[k,k])

        I1dx = 0.0
        I2dx = 0.0
        for q in 0:6
            if q > 0
                I1dx += pm.a[q+1] * q * eta^(q-1) * z3dx
                I2dx += pm.b[q+1] * q * eta^(q-1) * z3dx
            end
            I1dx += pm.da[k,q+1] * eta^q
            I2dx += pm.db[k,q+1] * eta^q
        end

        ord1dx = 0.0
        ord2dx = 0.0
        for i in 1:n
            w = 2.0 * pm.m[k] * pm.x[i] * pm.m[i] *
                pm.sigmaij[i,k]^3
            ord1dx += w * pm.uij[i,k] / pm.T
            ord2dx += w * (pm.uij[i,k] / pm.T)^2
        end

        c1dx = c.c2 * z3dx - c.c1^2 * pm.m[k] *
            ((8.0 * eta - 2.0 * eta^2) / zms^4 -
             (-2.0 * eta^4 + 12.0 * eta^3 - 27.0 * eta^2 +
              20.0 * eta) / (zms * (2.0 - eta))^2)

        mdsp = -2.0 * PI * rho *
               (pm.order1 * I1dx + ord1dx * c.I1) -
                PI * rho * c.c1 * c.mbar *
               (pm.order2 * I2dx + ord2dx * c.I2) -
                PI * rho * (c.c1 * pm.m[k] + c1dx * c.mbar) *
                pm.order2 * c.I2

        mpart[k] = mhs + mhc + mdsp
    end

    myresq = -dot(pm.x, mpart)
    lnphi = zeros(n)
    for k in 1:n
        myres = myresq + mpart[k] + c.fres + (c.Z - 1.0)
        lnphi[k] = myres - log(c.Z)
    end
    return lnphi
end

function _temperature_derivative(pm::Model, c)
    n = pm.n
    eta, rho, z1, z2, z3, zms = c.eta, c.rho, c.z1, c.z2, c.z3, c.zms
    sigtdt = pm.sigma .* (-3.0 .* pm.epsilon ./ pm.T^2) .*
             0.12 .* exp.(-3.0 .* pm.epsilon ./ pm.T)
    dabdt = zeros(n,n)
    for i in 1:n, j in 1:n
        dabdt[i,j] = pm.dab[i,j] *
            (sigtdt[i] / pm.d[i] + sigtdt[j] / pm.d[j] -
             (sigtdt[i] + sigtdt[j]) / (pm.d[i] + pm.d[j]))
    end

    z1dt = 0.0
    z2dt = 0.0
    z3dt = 0.0
    for i in 1:n
        z1dt += pm.x[i] * pm.m[i] * sigtdt[i]
        z2dt += pm.x[i] * pm.m[i] * 2.0 * pm.d[i] * sigtdt[i]
        z3dt += pm.x[i] * pm.m[i] * 3.0 * pm.d[i]^2 * sigtdt[i]
    end
    z1dt *= PI / 6.0 * rho
    z2dt *= PI / 6.0 * rho
    z3dt *= PI / 6.0 * rho

    gijdt = zeros(n,n)
    for i in 1:n, j in 1:n
        d = pm.dab[i,j]
        gijdt[i,j] = z3dt / zms^2 +
            3.0 * (dabdt[i,j] * z2 + d * z2dt) / zms^2 +
            4.0 * d * z2 *
            (1.5 * z3dt + dabdt[i,j] * z2 + d * z2dt) / zms^3 +
            6.0 * (d * z2)^2 * z3dt / zms^4
    end

    fhsdt = 6.0 / PI / rho * (
        3.0 * (z1dt * z2 + z1 * z2dt) / zms +
        3.0 * z1 * z2 * z3dt / zms^2 +
        3.0 * z2^2 * z2dt / z3 / zms^2 +
        z2^3 * (2.0 * z3 * z3dt - z3dt * zms) /
        (z3^2 * zms^3) +
        (3.0 * z2^2 * z2dt * z3 - 2.0 * z2^3 * z3dt) /
        z3^3 * log1p(-eta) +
        (PI / 6.0 * rho * pm.mbar - z2^3 / z3^2) *
        z3dt / zms)

    fhcdt = 0.0
    for i in 1:n
        fhcdt += pm.x[i] * (1.0 - pm.m[i]) *
                  gijdt[i,i] / c.gij[i,i]
    end

    I1dt = 0.0
    I2dt = 0.0
    for q in 1:6
        I1dt += pm.a[q+1] * z3dt * q * z3^(q-1)
        I2dt += pm.b[q+1] * z3dt * q * z3^(q-1)
    end
    c1dt = c.c2 * z3dt
    fdspdt = -2.0 * PI * rho *
             (I1dt - c.I1 / pm.T) * pm.order1 -
             PI * rho * pm.mbar *
             (c1dt * c.I2 + c.c1 * I2dt -
              2.0 * c.c1 * c.I2 / pm.T) * pm.order2
    return fhsdt + fhcdt + fdspdt
end

function _properties(pm::Model, eta::Float64)
    c = _core(pm, eta)
    lnphi = _lnphi(pm, c)
    dfdt = _temperature_derivative(pm, c)
    zres = c.Z - 1.0
    Ares = c.fres * R * pm.T
    Hres = (-pm.T * dfdt + zres) * R * pm.T
    Sres = (-dfdt - c.fres / pm.T) * R * pm.T + R * log(c.Z)
    return (c=c, lnphi=lnphi, phi=exp.(lnphi), Ares=Ares,
            Hres=Hres, Sres=Sres)
end

function _pressure_at(pm::Model, eta)
    try
        return _core(pm, Float64(eta)).P
    catch
        return NaN
    end
end

function _density_roots(pm::Model, P::Float64)
    grid = sort(unique(vcat(
        [exp(v) for v in range(log(1.0e-12), log(ETA_MAX), length=220)],
        collect(range(1.0e-8, ETA_MAX, length=180)))))
    vals = [_pressure_at(pm, q) - P for q in grid]
    roots = Float64[]

    for i in 1:length(grid)-1
        f1, f2 = vals[i], vals[i+1]
        if !isfinite(f1) || !isfinite(f2)
            continue
        end
        if abs(f1) <= max(1.0e-8, abs(P) * 1.0e-11)
            push!(roots, grid[i])
        end
        if f1 * f2 < 0.0
            lo, hi = grid[i], grid[i+1]
            flo, fhi = f1, f2
            for _ in 1:90
                mid = 0.5 * (lo + hi)
                fm = _pressure_at(pm, mid) - P
                if !isfinite(fm)
                    hi = mid
                    continue
                end
                if abs(fm) <= max(1.0e-7, abs(P) * 1.0e-11)
                    lo, hi = mid, mid
                    break
                elseif flo * fm <= 0.0
                    hi, fhi = mid, fm
                else
                    lo, flo = mid, fm
                end
                hi - lo <= 1.0e-12 * max(1.0, mid) && break
            end
            push!(roots, 0.5 * (lo + hi))
        end
    end
    if isfinite(vals[end]) && abs(vals[end]) <= max(1.0e-8, abs(P) * 1.0e-11)
        push!(roots, grid[end])
    end
    sort!(roots)
    unique_roots = Float64[]
    for q in roots
        isempty(unique_roots) || abs(q - unique_roots[end]) > 1.0e-7 * max(1.0, q) || continue
        push!(unique_roots, q)
    end
    return unique_roots
end

function _select_eta(pm::Model, P::Float64, phase::String)
    roots = _density_roots(pm, P)
    isempty(roots) && return nothing
    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    elseif phase == "stable"
        best = roots[1]
        bestg = Inf
        for q in roots
            c = _core(pm, q)
            g = c.fres + c.Z - 1.0 - log(c.Z)
            if g < bestg
                bestg = g
                best = q
            end
        end
        return best
    end
    throw(ArgumentError("phase must be stable, vapor, or liquid"))
end

function _state_failure(n, phase)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            lnphi=fill(NaN, n), phi=fill(NaN, n),
            converged=false, phase=phase)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 || throw(ArgumentError("pressure must be positive"))
    ps = String(phase)
    ps in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    pm = _make_model(T_K, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    eta = _select_eta(pm, P, ps)
    eta === nothing && return _state_failure(pm.n, ps)
    pr = _properties(pm, eta)
    rho = pr.c.rho / ANGSTROM3_TO_M3 * NA
    mw = dot(pm.x, pm.molar_mass) / 1000.0
    return (rho_mol_m3=rho, rho_mass_kg_m3=rho * mw, Z=pr.c.Z,
            Ares_J_mol=pr.Ares, Hres_J_mol=pr.Hres,
            Sres_J_mol_K=pr.Sres, lnphi=pr.lnphi, phi=pr.phi,
            converged=true, phase=ps)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 || throw(ArgumentError("molar density must be positive"))
    pm = _make_model(T_K, x, m, sigma_A, epsilon_K,
                     ones(length(_vector(x, "composition"))), kij)
    rhoA = rho / NA * ANGSTROM3_TO_M3
    eta = rhoA * pm.ztt[4]
    eta > 0.0 && eta < ETA_MAX ||
        throw(ArgumentError("density is outside the physical PC-SAFT packing-fraction range"))
    pr = _properties(pm, eta)
    return (P_Pa=pr.c.P, Z=pr.c.Z, Ares_J_mol=pr.Ares,
            converged=isfinite(pr.c.P) && isfinite(pr.c.Z))
end

function _bubble_at(T, xl, m, sigma, epsilon, mw, kij, P)
    liq = evaluate_state(T, P, xl, m, sigma, epsilon, mw, kij, "liquid")
    liq.converged || return nothing
    y = copy(xl)
    vapor = nothing
    K = ones(2)
    vok = false
    for _ in 1:100
        vapor = evaluate_state(T, P, y, m, sigma, epsilon, mw, kij, "vapor")
        vapor.converged || return nothing
        K = xl .* exp.(liq.lnphi .- vapor.lnphi)
        sk = sum(K)
        sk > 0.0 && isfinite(sk) || return nothing
        yn = K ./ sk
        if maximum(abs.(yn .- y)) < 1.0e-9
            y = yn
            vok = true
            break
        end
        y = 0.5 .* y .+ 0.5 .* yn
    end
    vok || return nothing
    vapor = evaluate_state(T, P, y, m, sigma, epsilon, mw, kij, "vapor")
    vapor.converged || return nothing
    K = xl .* exp.(liq.lnphi .- vapor.lnphi)
    return (residual=log(sum(K)), y=y,
            rho_l=liq.rho_mol_m3, rho_v=vapor.rho_mol_m3)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    xl = _vector(x_liquid, "x_liquid")
    length(xl) == 2 || throw(ArgumentError("bubble_point requires a binary composition"))
    abs(sum(xl) - 1.0) <= 1.0e-7 || throw(ArgumentError("x_liquid must sum to one"))
    all(xl .> 0.0) || throw(ArgumentError("bubble_point requires an interior binary composition"))
    T = Float64(T_K)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive"))

    pressures = [exp(v) for v in range(log(1.0), log(1.0e9), length=100)]
    previous = nothing
    bracket = nothing
    for P in pressures
        q = _bubble_at(T, xl, m, sigma_A, epsilon_K,
                       molar_mass_g_mol, kij, P)
        q === nothing && continue
        if previous !== nothing && previous.residual * q.residual <= 0.0
            bracket = (previous.P, P, previous.q, q)
            break
        end
        previous = (P=P, residual=q.residual, q=q)
    end

    bracket === nothing &&
        return (P_Pa=NaN, y_vapor=fill(NaN, 2),
                rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
                converged=false)

    lo, hi, qlo, qhi = bracket
    qmid = qlo
    for _ in 1:70
        mid = sqrt(lo * hi)
        qm = _bubble_at(T, xl, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, mid)
        qm === nothing && break
        qmid = qm
        if abs(qm.residual) < 1.0e-8
            lo = hi = mid
            break
        elseif qlo.residual * qm.residual <= 0.0
            hi, qhi = mid, qm
        else
            lo, qlo = mid, qm
        end
        hi / lo - 1.0 < 1.0e-9 && break
    end
    Pout = sqrt(lo * hi)
    qout = _bubble_at(T, xl, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij, Pout)
    qout === nothing && (qout = qmid)
    ok = qout !== nothing && abs(qout.residual) < 1.0e-6
    return (P_Pa=Pout, y_vapor=qout.y,
            rho_liquid_mol_m3=qout.rho_l,
            rho_vapor_mol_m3=qout.rho_v, converged=ok)
end

end