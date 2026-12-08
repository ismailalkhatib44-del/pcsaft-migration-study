module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const PI = π
const MAX_PACKING = 0.7404

const A_COEFF = [
     0.91056314451539   -0.30840169182720  -0.09061483509767
     0.63612814494991    0.18605311591713   0.45278428063920
     2.68613478913903   -2.50300472586548   0.59627007280101
   -26.5473624914884    21.4197936296668   -1.72418291311787
    97.7592087835073   -65.2558853303492   -4.13021125311661
  -159.591540865600     83.3186804808856   13.7766318697211
    91.2977740839123   -33.7469229297323   -8.67284703679646
]

const B_COEFF = [
     0.72409469413165   -0.57554980753450    0.09768831158356
     2.23827918609380    0.69950955214436   -0.25575749816100
    -4.00258494846342    3.89256733902538   -9.15585615297321
   -21.0035768148465   -17.2154716485934   20.6420759747732
    26.8556413635910   192.672264471000   -38.8044300520630
   206.551338410619   -161.826461648765    93.6267740770146
  -355.602356119669   -165.207693460000   -29.6669055851473
]

function _fail_state(n)
    nanvec = fill(NaN, n)
    return (
        rho_mol_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = nanvec,
        phi = copy(nanvec),
        converged = false
    )
end

function _fail_bubble()
    return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

function _prepare(x, m, sigma_A, epsilon_K, kij)
    n = length(m)
    n == 1 || n == 2 || throw(ArgumentError("only one- and two-component systems are supported"))
    length(x) == n || throw(ArgumentError("x and m must have the same length"))
    length(sigma_A) == n || throw(ArgumentError("sigma_A and m must have the same length"))
    length(epsilon_K) == n || throw(ArgumentError("epsilon_K and m must have the same length"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))

    xx = Float64.(x)
    mm = Float64.(m)
    ss = Float64.(sigma_A)
    ee = Float64.(epsilon_K)
    kk = Float64.(kij)

    all(isfinite, xx) || throw(ArgumentError("composition must be finite"))
    all(isfinite, mm) || throw(ArgumentError("m must be finite"))
    all(isfinite, ss) || throw(ArgumentError("sigma_A must be finite"))
    all(isfinite, ee) || throw(ArgumentError("epsilon_K must be finite"))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))

    all(v -> v >= 0.0, xx) || throw(ArgumentError("composition cannot contain negative values"))
    sumx = sum(xx)
    sumx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    xx ./= sumx

    all(v -> v > 0.0, mm) || throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, ss) || throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0.0, ee) || throw(ArgumentError("epsilon_over_k values must be positive"))

    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij diagonal elements must be zero"))
        for j in i+1:n
            abs(kk[i, j] - kk[j, i]) <= 1e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return (x = xx, m = mm, sigma_A = ss, epsilon_K = ee, kij = kk)
end

function _check_temperature(T)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))
    return Float64(T)
end

function _check_pressure(P)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))
    return Float64(P)
end

function _diameters(T, p)
    return p.sigma_A .* 1.0e-10 .* (1.0 .- 0.12 .* exp.(-3.0 .* p.epsilon_K ./ T))
end

function _coefficients(mbar)
    q1 = 1.0 - 1.0 / mbar
    q2 = q1 * (1.0 - 2.0 / mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    for i in 1:7
        a[i] = A_COEFF[i, 1] + q1 * A_COEFF[i, 2] + q2 * A_COEFF[i, 3]
        b[i] = B_COEFF[i, 1] + q1 * B_COEFF[i, 2] + q2 * B_COEFF[i, 3]
    end
    return a, b
end

function _poly(coeff, ξ)
    value = 0.0
    derivative_scaled = 0.0
    second_scaled = 0.0
    for j in 0:6
        xj = ξ^j
        value += coeff[j + 1] * xj
        derivative_scaled += coeff[j + 1] * (j + 1) * xj
        if j >= 1
            second_scaled += coeff[j + 1] * (j + 1) * j * ξ^(j - 1)
        end
    end
    return value, derivative_scaled, second_scaled
end

function _core(T, rho, p)
    x = p.x
    m = p.m
    ncomp = length(x)
    d = _diameters(T, p)
    n = rho * N_A
    c = PI / 6.0

    ξ0 = c * n * sum(x .* m)
    ξ1 = c * n * sum(x .* m .* d)
    ξ2 = c * n * sum(x .* m .* d.^2)
    ξ3 = c * n * sum(x .* m .* d.^3)
    mbar = sum(x .* m)

    ξ3 < MAX_PACKING || return nothing
    zms = 1.0 - ξ3
    z0 = ξ0
    z1 = ξ1
    z2 = ξ2
    z3 = ξ3

    dij = Matrix{Float64}(undef, ncomp, ncomp)
    sigij = Matrix{Float64}(undef, ncomp, ncomp)
    uij = Matrix{Float64}(undef, ncomp, ncomp)

    for i in 1:ncomp
        for j in 1:ncomp
            dij[i, j] = d[i] * d[j] / (d[i] + d[j])
            sigij[i, j] = 0.5 * (p.sigma_A[i] + p.sigma_A[j]) * 1.0e-10
            uij[i, j] = (1.0 - p.kij[i, j]) *
                        sqrt(p.epsilon_K[i] * p.epsilon_K[j])
        end
    end

    gij = Matrix{Float64}(undef, ncomp, ncomp)
    dgijdξ = Matrix{Float64}(undef, ncomp, ncomp)
    dgijd2ξ = Matrix{Float64}(undef, ncomp, ncomp)

    for i in 1:ncomp
        for j in 1:ncomp
            aij = dij[i, j] * z2
            gij[i, j] = 1.0 / zms +
                         3.0 * aij / zms^2 +
                         2.0 * aij^2 / zms^3

            dgijdξ[i, j] = 1.0 / zms^2 +
                           3.0 * dij[i, j] * z2 * (1.0 + z3) /
                           (z3 * zms^3) +
                           (dij[i, j] * z2 / zms^2)^2 *
                           (4.0 + 2.0 * z3) / z3

            dgijd2ξ[i, j] = 2.0 / zms^3 +
                            6.0 * dij[i, j] * z2 * (2.0 + z3) /
                            (z3 * zms^4) +
                            (2.0 * dij[i, j] * z2 / z3)^2 *
                            (1.0 + 4.0 * z3 + z3^2) / zms^5
        end
    end

    zhs = mbar * (
        z3 / zms +
        3.0 * z1 * z2 / (z0 * zms^2) +
        z2^3 / z0 * (3.0 - z3) / zms^3
    )

    zhsdξ = mbar * (
        1.0 / zms^2 +
        3.0 * z1 * z2 / (z0 * z3) * (1.0 + z3) / zms^3 +
        6.0 * z2^3 / (z0 * z3) / zms^4
    )

    zhc = 0.0
    zhcdξ = 0.0
    for i in 1:ncomp
        factor = x[i] * (1.0 - m[i])
        gii = gij[i, i]
        dg = dgijdξ[i, i]
        d2g = dgijd2ξ[i, i]
        zhc += factor * ξ3 / gii * dg
        zhcdξ += factor * (
            -ξ3 * (dg / gii)^2 +
            dg / gii +
            ξ3 / gii * d2g
        )
    end

    a, b = _coefficients(mbar)
    I1, edI1dξ, edI1d2ξ = _poly(a, ξ3)
    I2, edI2dξ, edI2d2ξ = _poly(b, ξ3)

    c1 = 1.0 / (
        1.0 +
        mbar * (8.0 * ξ3 - 2.0 * ξ3^2) / zms^4 +
        (1.0 - mbar) *
        (20.0 * ξ3 - 27.0 * ξ3^2 + 12.0 * ξ3^3 - 2.0 * ξ3^4) /
        (zms * (2.0 - ξ3))^2
    )

    c2 = -c1^2 * (
        mbar * (-4.0 * ξ3^2 + 20.0 * ξ3 + 8.0) / zms^5 +
        (1.0 - mbar) *
        (2.0 * ξ3^3 + 12.0 * ξ3^2 - 48.0 * ξ3 + 40.0) /
        (zms * (2.0 - ξ3))^3
    )

    c3 = 2.0 * c2^2 / c1 - c1^2 * (
        mbar * (-12.0 * ξ3^2 + 72.0 * ξ3 + 60.0) / zms^6 +
        (1.0 - mbar) *
        (-6.0 * ξ3^4 - 48.0 * ξ3^3 + 288.0 * ξ3^2 -
         480.0 * ξ3 + 264.0) /
        (zms * (2.0 - ξ3))^4
    )

    order1 = 0.0
    order2 = 0.0
    for i in 1:ncomp
        for j in 1:ncomp
            pair = x[i] * x[j] * m[i] * m[j] * sigij[i, j]^3
            order1 += pair * uij[i, j] / T
            order2 += pair * (uij[i, j] / T)^2
        end
    end

    fhs = mbar * (
        3.0 * z1 * z2 / zms +
        z2^3 / z3 / zms^2 +
        (z2^3 / z3^2 - z0) * log(zms)
    ) / z0

    fhc = 0.0
    for i in 1:ncomp
        fhc += x[i] * (1.0 - m[i]) * log(gij[i, i])
    end

    fdsp = -2.0 * PI * n * order1 * I1 -
           PI * n * c1 * mbar * order2 * I2
    fres = fhs + fhc + fdsp

    zdsp = -2.0 * PI * n * edI1dξ * order1 -
           PI * n * order2 * mbar *
           (c2 * I2 * ξ3 + c1 * edI2dξ)

    zdspdξ = zdsp / ξ3 -
             2.0 * PI * n * edI1d2ξ * order1 -
             PI * n * order2 * mbar *
             (c3 * I2 * ξ3 +
              2.0 * c2 * edI2dξ +
              c1 * edI2d2ξ)

    Z = 1.0 + zhs + zhc + zdsp
    Zdξ = zhsdξ + zhcdξ + zdspdξ
    P = Z * rho * R * T
    dPdrho = R * T * (Z + ξ3 * Zdξ)

    return (
        T = T,
        rho = rho,
        n = n,
        x = x,
        m = m,
        sigma_A = p.sigma_A,
        epsilon_K = p.epsilon_K,
        d = d,
        dij = dij,
        sigij = sigij,
        uij = uij,
        ξ0 = ξ0,
        ξ1 = ξ1,
        ξ2 = ξ2,
        ξ3 = ξ3,
        zms = zms,
        mbar = mbar,
        gij = gij,
        dgijdξ = dgijdξ,
        dgijd2ξ = dgijd2ξ,
        a = a,
        b = b,
        I1 = I1,
        I2 = I2,
        c1 = c1,
        c2 = c2,
        order1 = order1,
        order2 = order2,
        fhs = fhs,
        fhc = fhc,
        fdsp = fdsp,
        fres = fres,
        Z = Z,
        Zdξ = Zdξ,
        P = P,
        dPdrho = dPdrho
    )
end

function _density_roots(T, Ptarget, p)
    d = _diameters(T, p)
    v3 = PI / 6.0 * sum(p.x .* p.m .* d.^3)
    v3 > 0.0 || return Float64[]

    ξmax = MAX_PACKING
    ξmin = max(1.0e-18, ξmax * 1.0e-13)
    grid = Float64[]

    for i in 0:360
        exponent = log10(ξmin) +
                    i * (log10(ξmax) - log10(ξmin)) / 360.0
        push!(grid, 10.0^exponent)
    end

    for i in 1:320
        push!(grid, ξmax * i / 320.0)
    end

    sort!(unique!(grid))
    roots = Float64[]

    previous_ξ = grid[1]
    previous_core = _core(T, previous_ξ / v3 / N_A, p)
    previous_f = previous_core === nothing ? NaN : previous_core.P - Ptarget

    for ξ in grid[2:end]
        current_core = _core(T, ξ / v3 / N_A, p)
        current_f = current_core === nothing ? NaN : current_core.P - Ptarget

        if isfinite(previous_f) && isfinite(current_f)
            if previous_f == 0.0
                push!(roots, previous_ξ / v3 / N_A)
            elseif current_f == 0.0
                push!(roots, ξ / v3 / N_A)
            elseif (previous_f < 0.0 && current_f > 0.0) ||
                   (previous_f > 0.0 && current_f < 0.0)

                lo = previous_ξ
                hi = ξ
                flo = previous_f
                rootξ = 0.5 * (lo + hi)

                for _ in 1:100
                    mid = 0.5 * (lo + hi)
                    cmid = _core(T, mid / v3 / N_A, p)
                    cmid === nothing && break
                    fmid = cmid.P - Ptarget
                    rootξ = mid

                    if abs(fmid) <= max(1.0e-7, abs(Ptarget) * 1.0e-12)
                        break
                    end

                    if (flo < 0.0 && fmid > 0.0) ||
                       (flo > 0.0 && fmid < 0.0)
                        hi = mid
                    else
                        lo = mid
                        flo = fmid
                    end
                end

                push!(roots, rootξ / v3 / N_A)
            end
        end

        previous_ξ = ξ
        previous_f = current_f
    end

    sort!(roots)
    merged = Float64[]
    for r in roots
        if isempty(merged) ||
           abs(r - merged[end]) > 1.0e-7 * max(abs(r), abs(merged[end]), 1.0)
            push!(merged, r)
        end
    end

    mechanically_stable = Float64[]
    for r in merged
        c = _core(T, r, p)
        if c !== nothing && isfinite(c.Z) && c.Z > 0.0 &&
           isfinite(c.dPdrho) && c.dPdrho > 0.0
            push!(mechanically_stable, r)
        end
    end

    if isempty(mechanically_stable)
        for r in merged
            c = _core(T, r, p)
            if c !== nothing && isfinite(c.Z) && c.Z > 0.0
                push!(mechanically_stable, r)
            end
        end
    end

    return mechanically_stable
end

function _temperature_derivative(c, p)
    ncomp = length(c.x)
    dT = p.sigma_A .* 1.0e-10 .* (
        -0.36 .* p.epsilon_K ./ c.T^2 .* exp.(-3.0 .* p.epsilon_K ./ c.T)
    )

    dijT = Matrix{Float64}(undef, ncomp, ncomp)
    for i in 1:ncomp
        for j in 1:ncomp
            dijT[i, j] = c.dij[i, j] * (
                dT[i] / c.d[i] +
                dT[j] / c.d[j] -
                (dT[i] + dT[j]) / (c.d[i] + c.d[j])
            )
        end
    end

    cvol = PI / 6.0
    ξ1T = cvol * c.n * sum(c.x .* c.m .* dT)
    ξ2T = cvol * c.n * sum(c.x .* c.m .* 2.0 .* c.d .* dT)
    ξ3T = cvol * c.n * sum(c.x .* c.m .* 3.0 .* c.d.^2 .* dT)

    zms = c.zms
    z1 = c.ξ1
    z2 = c.ξ2
    z3 = c.ξ3
    z0 = c.ξ0

    gT = Matrix{Float64}(undef, ncomp, ncomp)
    for i in 1:ncomp
        for j in 1:ncomp
            gT[i, j] =
                ξ3T / zms^2 +
                3.0 * (dijT[i, j] * z2 + c.dij[i, j] * ξ2T) / zms^2 +
                4.0 * c.dij[i, j] * z2 *
                (1.5 * ξ3T + dijT[i, j] * z2 +
                 c.dij[i, j] * ξ2T) / zms^3 +
                6.0 * (c.dij[i, j] * z2)^2 * ξ3T / zms^4
        end
    end

    fhsT = 6.0 / PI / c.n * (
        3.0 * (ξ1T * z2 + z1 * ξ2T) / zms +
        3.0 * z1 * z2 * ξ3T / zms^2 +
        3.0 * z2^2 * ξ2T / z3 / zms^2 +
        z2^3 * (2.0 * z3 * ξ3T - ξ3T * zms) /
        (z3^2 * zms^3) +
        (3.0 * z2^2 * ξ2T * z3 -
         2.0 * z2^3 * ξ3T) / z3^3 * log(zms) +
        (c.ξ0 - z2^3 / z3^2) * ξ3T / zms
    )

    fhcT = 0.0
    for i in 1:ncomp
        fhcT += c.x[i] * (1.0 - c.m[i]) *
                gT[i, i] / c.gij[i, i]
    end

    I1T = 0.0
    I2T = 0.0
    for j in 1:6
        power = j
        I1T += c.a[j + 1] * ξ3T * power * z3^(power - 1)
        I2T += c.b[j + 1] * ξ3T * power * z3^(power - 1)
    end

    c1T = c.c2 * ξ3T
    fdspT = -2.0 * PI * c.n *
            (I1T - c.I1 / c.T) * c.order1 -
            PI * c.n * c.mbar *
            (c1T * c.I2 + c.c1 * I2T -
             2.0 * c.c1 * c.I2 / c.T) * c.order2

    dfdt = fhsT + fhcT + fdspT

    if !isfinite(dfdt)
        h = max(1.0e-4 * c.T, 1.0e-3)
        cp = _core(c.T + h, c.rho, p)
        cm = _core(c.T - h, c.rho, p)
        if cp !== nothing && cm !== nothing
            dfdt = (cp.fres - cm.fres) / (2.0 * h)
        end
    end

    return dfdt
end

function _composition_lnphi(c, p)
    ncomp = length(c.x)
    x = c.x
    m = c.m
    zms = c.zms
    z0 = c.ξ0
    z1 = c.ξ1
    z2 = c.ξ2
    z3 = c.ξ3
    n = c.n
    cvol = PI / 6.0

    fhs_sg = (
        3.0 * z1 * z2 / zms +
        z2^3 / z3 / zms^2 +
        (z2^3 / z3^2 - z0) * log(zms)
    ) / z0

    da = Matrix{Float64}(undef, ncomp, 7)
    db = Matrix{Float64}(undef, ncomp, 7)
    for k in 1:ncomp
        for j in 1:7
            da[k, j] =
                m[k] / c.mbar^2 * A_COEFF[j, 2] +
                (3.0 * m[k] / c.mbar^2 -
                 4.0 * m[k] / c.mbar^3) * A_COEFF[j, 3]
            db[k, j] =
                m[k] / c.mbar^2 * B_COEFF[j, 2] +
                (3.0 * m[k] / c.mbar^2 -
                 4.0 * m[k] / c.mbar^3) * B_COEFF[j, 3]
        end
    end

    mpart = zeros(ncomp)

    for k in 1:ncomp
        z0dx = n * cvol * m[k]
        z1dx = n * cvol * m[k] * c.d[k]
        z2dx = n * cvol * m[k] * c.d[k]^2
        z3dx = n * cvol * m[k] * c.d[k]^3

        fhs_sx = -z0dx / z0 * fhs_sg +
            (
                3.0 * (z1dx * z2 + z1 * z2dx) / zms +
                3.0 * z1 * z2 * z3dx / zms^2 +
                3.0 * z2^2 * z2dx / z3 / zms^2 +
                z2^3 * z3dx * (3.0 * z3 - 1.0) /
                (z3^2 * zms^3) +
                (
                    (3.0 * z2^2 * z2dx * z3 -
                     2.0 * z2^3 * z3dx) / z3^3 - z0dx
                ) * log(zms) +
                (z0 - z2^3 / z3^2) * z3dx / zms
            ) / z0

        mhs = m[k] * fhs_sg + c.mbar * fhs_sx

        dgdiag = zeros(ncomp)
        for i in 1:ncomp
            dab = c.dij[i, i]
            dgdiag[i] =
                z3dx / zms^2 +
                3.0 * dab * (z2dx + 2.0 * z2 * z3dx / zms) / zms^2 +
                dab^2 * z2 / zms^3 *
                (4.0 * z2dx + 6.0 * z2 * z3dx / zms)
        end

        mhc = 0.0
        for i in 1:ncomp
            mhc += x[i] * (1.0 - m[i]) *
                    dgdiag[i] / c.gij[i, i]
        end
        mhc += (1.0 - m[k]) * log(c.gij[k, k])

        I1dx = 0.0
        I2dx = 0.0
        for j in 0:6
            if j == 0
                power_term_1 = 0.0
                power_term_2 = 0.0
            else
                power_term_1 = c.a[j + 1] * j * z3^(j - 1) * z3dx
                power_term_2 = c.b[j + 1] * j * z3^(j - 1) * z3dx
            end
            I1dx += power_term_1 + da[k, j + 1] * z3^j
            I2dx += power_term_2 + db[k, j + 1] * z3^j
        end

        ord1dx = 0.0
        ord2dx = 0.0
        for i in 1:ncomp
            pair = 2.0 * m[k] * x[i] * m[i] * c.sigij[i, k]^3
            ord1dx += pair * c.uij[i, k] / c.T
            ord2dx += pair * (c.uij[i, k] / c.T)^2
        end

        c1dx = c.c2 * z3dx -
               c.c1^2 * m[k] * (
                   (8.0 * z3 - 2.0 * z3^2) / zms^4 -
                   (-2.0 * z3^4 + 12.0 * z3^3 -
                    27.0 * z3^2 + 20.0 * z3) /
                   (zms * (2.0 - z3))^2
               )

        mdsp = -2.0 * PI * n *
               (c.order1 * I1dx + ord1dx * c.I1) -
               PI * n * c.c1 * c.mbar *
               (c.order2 * I2dx + ord2dx * c.I2) -
               PI * n *
               (c.c1 * m[k] + c1dx * c.mbar) *
               c.order2 * c.I2

        mpart[k] = mhs + mhc + mdsp
    end

    residual_sum = -sum(x .* mpart)
    lnphi = similar(mpart)

    for k in 1:ncomp
        lnphi[k] = residual_sum + mpart[k] +
                   c.fres + c.Z - 1.0 - log(c.Z)
    end

    return lnphi
end

function _state_prepared(T, P, p, phase)
    roots = _density_roots(T, P, p)
    isempty(roots) && return _fail_state(length(p.x))

    selected = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        best_rho = first(roots)
        best_g = Inf
        for rho in roots
            c = _core(T, rho, p)
            c === nothing && continue
            if c.Z > 0.0
                g = c.fres + c.Z - 1.0 - log(c.Z)
                if g < best_g
                    best_g = g
                    best_rho = rho
                end
            end
        end
        best_rho
    end

    c = _core(T, selected, p)
    c === nothing && return _fail_state(length(p.x))
    c.Z > 0.0 && isfinite(c.Z) ||
        return _fail_state(length(p.x))

    lnphi = _composition_lnphi(c, p)
    all(isfinite, lnphi) || return _fail_state(length(p.x))

    dfdt = _temperature_derivative(c, p)
    isfinite(dfdt) || return _fail_state(length(p.x))

    zres = c.Z - 1.0
    Ares = c.fres * R * T
    Sres = R * (-T * dfdt - c.fres + log(c.Z))
    Hres = R * T * (-T * dfdt + zres)
    phi = exp.(lnphi)

    return (
        rho_mol_m3 = selected,
        Z = c.Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lnphi,
        phi = phi,
        converged = true
    )
end

function evaluate_state(
    T_K,
    P_Pa,
    x,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
    phase
)
    T = _check_temperature(T_K)
    P = _check_pressure(P_Pa)
    p = _prepare(x, m, sigma_A, epsilon_K, kij)

    phase_name = string(phase)
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    M = Float64.(molar_mass_g_mol)
    length(M) == length(p.x) ||
        throw(ArgumentError("molar_mass_g_mol must match the component count"))
    all(isfinite, M) && all(v -> v > 0.0, M) ||
        throw(ArgumentError("molar masses must be finite and positive"))

    result = _state_prepared(T, P, p, phase_name)
    if result.converged
        mass_density = result.rho_mol_m3 *
                       sum(p.x .* M) / 1000.0
        return merge(result, (mass_density_kg_m3 = mass_density,))
    end
    return merge(result, (mass_density_kg_m3 = NaN,))
end

function evaluate_pressure(
    T_K,
    rho_mol_m3,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij
)
    T = _check_temperature(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    p = _prepare(x, m, sigma_A, epsilon_K, kij)
    c = _core(T, rho, p)
    c === nothing && return (
        P_Pa = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        converged = false
    )

    c.Z > 0.0 && isfinite(c.Z) ||
        return (
            P_Pa = NaN,
            Z = c.Z,
            Ares_J_mol = NaN,
            converged = false
        )

    return (
        P_Pa = c.P,
        Z = c.Z,
        Ares_J_mol = c.fres * R * T,
        converged = isfinite(c.P)
    )
end

function _bubble_at_pressure(T, P, p, xliq)
    liquid = _state_prepared(T, P, p, "liquid")
    liquid.converged || return (ok = false, B = NaN)

    xl1 = xliq[1]
    xl2 = xliq[2]
    lo = 1.0e-9
    hi = 1.0 - 1.0e-9

    function vapor_state(y1)
        y = [y1, 1.0 - y1]
        return _state_prepared(T, P,
            (x = y, m = p.m, sigma_A = p.sigma_A,
             epsilon_K = p.epsilon_K, kij = p.kij),
            "vapor")
    end

    vlo = vapor_state(lo)
    vhi = vapor_state(hi)
    (vlo.converged && vhi.converged) ||
        return (ok = false, B = NaN)

    function ratio_residual(v)
        return log(v[1].rho_mol_m3) * 0.0 +
               log(v.y1) + v.lnphi[1] - log(xl1) - liquid.lnphi[1] -
               (log(1.0 - v.y1) + v.lnphi[2] -
                log(xl2) - liquid.lnphi[2])
    end

    hlo = log(lo) + vlo.lnphi[1] - log(xl1) - liquid.lnphi[1] -
          (log(1.0 - lo) + vlo.lnphi[2] -
           log(xl2) - liquid.lnphi[2])
    hhi = log(hi) + vhi.lnphi[1] - log(xl1) - liquid.lnphi[1] -
          (log(1.0 - hi) + vhi.lnphi[2] -
           log(xl2) - liquid.lnphi[2])

    (isfinite(hlo) && isfinite(hhi)) ||
        return (ok = false, B = NaN)

    if !((hlo <= 0.0 && hhi >= 0.0) ||
         (hlo >= 0.0 && hhi <= 0.0))
        return (ok = false, B = NaN)
    end

    y1 = 0.5 * (lo + hi)
    vfinal = vlo

    for _ in 1:70
        y1 = 0.5 * (lo + hi)
        v = vapor_state(y1)
        v.converged || return (ok = false, B = NaN)
        h = log(y1) + v.lnphi[1] - log(xl1) - liquid.lnphi[1] -
            (log(1.0 - y1) + v.lnphi[2] -
             log(xl2) - liquid.lnphi[2])
        vfinal = v

        if abs(h) < 1.0e-10
            break
        end

        if (hlo <= 0.0 && h >= 0.0) ||
           (hlo >= 0.0 && h <= 0.0)
            hi = y1
            hhi = h
        else
            lo = y1
            hlo = h
        end
    end

    q1 = exp(clamp(log(xl1) + liquid.lnphi[1] -
                   vfinal.lnphi[1], -700.0, 700.0))
    q2 = exp(clamp(log(xl2) + liquid.lnphi[2] -
                   vfinal.lnphi[2], -700.0, 700.0))
    B = q1 + q2 - 1.0

    return (
        ok = isfinite(B),
        B = B,
        y = [y1, 1.0 - y1],
        liquid = liquid,
        vapor = vfinal
    )
end

function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij
)
    T = _check_temperature(T_K)
    p0 = _prepare(x_liquid, m, sigma_A, epsilon_K, kij)
    length(p0.x) == 2 ||
        throw(ArgumentError("bubble_point requires a binary system"))
    p0.x[1] > 0.0 && p0.x[2] > 0.0 ||
        throw(ArgumentError("bubble_point requires both liquid components to be present"))

    M = Float64.(molar_mass_g_mol)
    length(M) == 2 ||
        throw(ArgumentError("molar_mass_g_mol must contain two values"))
    all(isfinite, M) && all(v -> v > 0.0, M) ||
        throw(ArgumentError("molar masses must be finite and positive"))

    pressures = [10.0^(-1.0 + 13.0 * i / 90.0) for i in 0:90]
    previous_P = NaN
    previous_B = NaN
    bracket = nothing

    for P in pressures
        result = _bubble_at_pressure(T, P, p0, p0.x)
        if result.ok
            if isfinite(previous_B) &&
               ((previous_B <= 0.0 && result.B >= 0.0) ||
                (previous_B >= 0.0 && result.B <= 0.0))
                bracket = (previous_P, P)
                break
            end
            previous_P = P
            previous_B = result.B
        end
    end

    bracket === nothing && return _fail_bubble()

    plo, phi = bracket
    rlo = _bubble_at_pressure(T, plo, p0, p0.x)
    rhi = _bubble_at_pressure(T, phi, p0, p0.x)
    (rlo.ok && rhi.ok) || return _fail_bubble()

    final = rlo
    pf = plo

    for _ in 1:80
        pm = sqrt(plo * phi)
        rm = _bubble_at_pressure(T, pm, p0, p0.x)
        rm.ok || return _fail_bubble()
        final = rm
        pf = pm

        if abs(rm.B) < 1.0e-8
            break
        end

        if (rlo.B <= 0.0 && rm.B >= 0.0) ||
           (rlo.B >= 0.0 && rm.B <= 0.0)
            phi = pm
            rhi = rm
        else
            plo = pm
            rlo = rm
        end
    end

    if !final.ok || abs(final.B) > 1.0e-5
        return _fail_bubble()
    end

    return (
        P_Pa = pf,
        y_vapor = final.y,
        rho_liquid_mol_m3 = final.liquid.rho_mol_m3,
        rho_vapor_mol_m3 = final.vapor.rho_mol_m3,
        converged = true
    )
end

end