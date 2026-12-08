module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const N_AV = 6.02214076e23
const K_BOL = R_GAS / N_AV
const PI6 = pi / 6.0
const A3_TO_M3 = 1.0e-30

const ABASE = [
     0.91056314451539  -0.30840169182720  -0.09061483509767
     0.63612814494991   0.18605311591713   0.45278428063920
     2.68613478913903  -2.50300472586548   0.59627007280101
   -26.54736249148840  21.41979362966680  -1.72418291311787
    97.75920878350730 -65.25588533034920  -4.13021125311661
  -159.59154086560000  83.31868048088560  13.77663186972110
    91.29777408391230 -33.74692292973230  -8.67284703679646
]

const BBASE = [
     0.72409469413165   -0.57554980753450    0.09768831158356
     2.23827918609380    0.69950955214436   -0.25575749816100
    -4.00258494846342    3.89256733895307   -9.15585615297321
   -21.00357681484650  -17.21547164777210   20.64207597439724
    26.85564136266150  192.67226446524950  -38.80443005206285
   206.55133840661880 -161.82646164876480   93.62677407701460
  -355.60235612207950 -165.20769345556070  -29.66690558514725
]

struct MixtureData
    n::Int
    T::Float64
    x::Vector{Float64}
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    d::Vector{Float64}
    sigmaij::Matrix{Float64}
    uij::Matrix{Float64}
    dijab::Matrix{Float64}
    mbar::Float64
    z0t::Float64
    z1t::Float64
    z2t::Float64
    z3t::Float64
    acoef::Vector{Float64}
    bcoef::Vector{Float64}
    dapdx::Matrix{Float64}
    dbpdx::Matrix{Float64}
    order1::Float64
    order2::Float64
end

function _vector(name, value)
    value isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    v = Float64.(collect(value))
    isempty(v) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, v) || throw(ArgumentError("$name must contain finite values"))
    return v
end

function _validate_kij(value, n)
    value isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(value) == (n, n) || throw(ArgumentError("kij must have dimensions n x n"))
    k = Float64.(value)
    all(isfinite, k) || throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(k[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij diagonal entries must be zero"))
        for j in i+1:n
            abs(k[i, j] - k[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return k
end

function _validate_mass(value, n)
    M = _vector("molar_mass_g_mol", value)
    length(M) == n || throw(ArgumentError("molar_mass_g_mol must have length n"))
    all(>(0.0), M) || throw(ArgumentError("molar masses must be positive"))
    return M
end

function _prepare(T, xvalue, mvalue, sigmavalue, epsvalue, kijvalue)
    T isa Real && isfinite(Float64(T)) && Float64(T) > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))
    temp = Float64(T)

    x = _vector("x", xvalue)
    m = _vector("m", mvalue)
    sigma = _vector("sigma_A", sigmavalue)
    epsilon = _vector("epsilon_K", epsvalue)
    n = length(x)

    n == 1 || n == 2 || throw(ArgumentError("only one- and two-component systems are supported"))
    length(m) == n || throw(ArgumentError("m must have length n"))
    length(sigma) == n || throw(ArgumentError("sigma_A must have length n"))
    length(epsilon) == n || throw(ArgumentError("epsilon_K must have length n"))

    all(>=(0.0), x) || throw(ArgumentError("compositions must be nonnegative"))
    sumx = sum(x)
    sumx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    x ./= sumx

    all(>(0.0), m) || throw(ArgumentError("segment numbers must be positive"))
    all(>(0.0), sigma) || throw(ArgumentError("segment diameters must be positive"))
    all(>=(0.0), epsilon) || throw(ArgumentError("epsilon_K values must be nonnegative"))

    kij = _validate_kij(kijvalue, n)

    d = similar(sigma)
    for i in 1:n
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / temp))
        d[i] > 0.0 || throw(ArgumentError("temperature-dependent diameter is nonpositive"))
    end

    sigmaij = zeros(n, n)
    uij = zeros(n, n)
    dijab = zeros(n, n)
    for i in 1:n
        for j in 1:n
            sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
            uij[i, j] = (1.0 - kij[i, j]) * sqrt(epsilon[i] * epsilon[j])
            dijab[i, j] = d[i] * d[j] / (d[i] + d[j])
        end
    end

    mbar = sum(x .* m)
    z0t = PI6 * sum(x .* m)
    z1t = PI6 * sum(x .* m .* d)
    z2t = PI6 * sum(x .* m .* d .^ 2)
    z3t = PI6 * sum(x .* m .* d .^ 3)

    acoef = zeros(7)
    bcoef = zeros(7)
    dapdx = zeros(n, 7)
    dbpdx = zeros(n, 7)

    q1 = 1.0 - 1.0 / mbar
    q2 = 1.0 - 2.0 / mbar
    for r in 1:7
        acoef[r] = ABASE[r, 1] + q1 * ABASE[r, 2] + q1 * q2 * ABASE[r, 3]
        bcoef[r] = BBASE[r, 1] + q1 * BBASE[r, 2] + q1 * q2 * BBASE[r, 3]
        for k in 1:n
            dapdx[k, r] = m[k] / mbar^2 * ABASE[r, 2] +
                (3.0 * m[k] / mbar^2 - 4.0 * m[k] / mbar^3) * ABASE[r, 3]
            dbpdx[k, r] = m[k] / mbar^2 * BBASE[r, 2] +
                (3.0 * m[k] / mbar^2 - 4.0 * m[k] / mbar^3) * BBASE[r, 3]
        end
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n
        for j in 1:n
            term = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
            order1 += term * uij[i, j] / temp
            order2 += term * (uij[i, j] / temp)^2
        end
    end

    return MixtureData(n, temp, x, m, sigma, epsilon, kij, d, sigmaij,
        uij, dijab, mbar, z0t, z1t, z2t, z3t, acoef, bcoef,
        dapdx, dbpdx, order1, order2)
end

function _poly(coeff, eta)
    value = 0.0
    for r in 1:7
        value += coeff[r] * eta^(r - 1)
    end
    return value
end

function _poly_eta_derivatives(coeff, eta)
    value = 0.0
    first = 0.0
    second = 0.0
    for r in 1:7
        j = r - 1
        value += coeff[r] * eta^j
        first += coeff[r] * (j + 1) * eta^j
        if j > 0
            second += coeff[r] * (j + 1) * j * eta^(j - 1)
        end
    end
    return value, first, second
end

function _c1_c2_c3(mbar, eta)
    zms = 1.0 - eta
    a = (8.0 * eta - 2.0 * eta^2) / zms^4
    b = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (zms * (2.0 - eta))^2
    c1 = 1.0 / (1.0 + mbar * a + (1.0 - mbar) * b)

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / zms^5 +
        (1.0 - mbar) * (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (zms * (2.0 - eta))^3
    )

    c3 = 2.0 * c2^2 / c1 - c1^2 * (
        mbar * (-12.0 * eta^2 + 72.0 * eta + 60.0) / zms^6 +
        (1.0 - mbar) * (-6.0 * eta^4 - 48.0 * eta^3 + 288.0 * eta^2 -
            480.0 * eta + 264.0) / (zms * (2.0 - eta))^4
    )
    return c1, c2, c3
end

function _eos_at_eta(d::MixtureData, eta)
    0.0 < eta < 0.7405 || throw(DomainError(eta, "packing fraction is outside the physical range"))

    rhoA = eta / d.z3t
    z0 = d.z0t * rhoA
    z1 = d.z1t * rhoA
    z2 = d.z2t * rhoA
    z3 = eta
    zms = 1.0 - eta

    gij = zeros(d.n, d.n)
    dgijdz = zeros(d.n, d.n)
    dgijd2 = zeros(d.n, d.n)

    for i in 1:d.n
        for j in 1:d.n
            dab = d.dijab[i, j]
            gij[i, j] = 1.0 / zms + 3.0 * dab * z2 / zms^2 +
                2.0 * (dab * z2)^2 / zms^3
            dgijdz[i, j] = 1.0 / zms^2 +
                3.0 * dab * z2 * (1.0 + z3) / (z3 * zms^3) +
                (dab * z2 / zms^2)^2 * (4.0 + 2.0 * z3) / z3
            dgijd2[i, j] = 2.0 / zms^3 +
                6.0 * dab * z2 / (z3 * zms^4) * (2.0 + z3) +
                (2.0 * dab * z2 / z3)^2 * (1.0 + 4.0 * z3 + z3^2) / zms^5
        end
    end

    zhs = d.mbar * (
        z3 / zms + 3.0 * z1 * z2 / (z0 * zms^2) +
        z2^3 / z0 * (3.0 - z3) / zms^3
    )
    zhsdz = d.mbar * (
        1.0 / zms^2 +
        3.0 * z1 * z2 / (z0 * z3) * (1.0 + z3) / zms^3 +
        6.0 * z2^3 / (z0 * z3) / zms^4
    )

    zhc = 0.0
    zhcdz = 0.0
    for i in 1:d.n
        gii = gij[i, i]
        gi1 = dgijdz[i, i]
        gi2 = dgijd2[i, i]
        factor = d.x[i] * (1.0 - d.m[i])
        zhc += factor * eta / gii * gi1
        zhcdz += factor * (-eta * (gi1 / gii)^2 + gi1 / gii + eta * gi2 / gii)
    end

    I1, edI1dz, edI1d2 = _poly_eta_derivatives(d.acoef, eta)
    I2, edI2dz, edI2d2 = _poly_eta_derivatives(d.bcoef, eta)
    c1, c2, c3 = _c1_c2_c3(d.mbar, eta)

    zdsp = -2.0 * pi * rhoA * edI1dz * d.order1 -
        pi * rhoA * d.order2 * d.mbar *
        (c2 * I2 * eta + c1 * edI2dz)

    zdspdz = zdsp / eta -
        2.0 * pi * rhoA * edI1d2 * d.order1 -
        pi * rhoA * d.order2 * d.mbar *
        (c3 * I2 * eta + 2.0 * c2 * edI2dz + c1 * edI2d2)

    Z = 1.0 + zhs + zhc + zdsp
    dZdeta = zhsdz + zhcdz + zdspdz
    pPa = Z * rhoA * K_BOL * d.T / A3_TO_M3
    dpdeta = (dZdeta * rhoA + Z * rhoA / eta) * K_BOL * d.T / A3_TO_M3

    fhs = d.mbar / z0 * (
        3.0 * z1 * z2 / zms + z2^3 / z3 / zms^2 +
        (z2^3 / z3^2 - z0) * log(zms)
    )
    fhc = 0.0
    for i in 1:d.n
        fhc += d.x[i] * (1.0 - d.m[i]) * log(gij[i, i])
    end
    fdsp = -2.0 * pi * rhoA * I1 * d.order1 -
        pi * rhoA * c1 * d.mbar * I2 * d.order2
    fres = fhs + fhc + fdsp

    return (
        eta=eta, rhoA=rhoA, z0=z0, z1=z1, z2=z2, z3=z3, zms=zms,
        gij=gij, dgijdz=dgijdz, dgijd2=dgijd2, c1=c1, c2=c2, c3=c3,
        I1=I1, I2=I2, edI1dz=edI1dz, edI2dz=edI2dz,
        edI1d2=edI1d2, edI2d2=edI2d2, zhs=zhs, zhc=zhc, zdsp=zdsp,
        Z=Z, zres=Z - 1.0, p_Pa=pPa, dpdeta=dpdeta, fres=fres
    )
end

function _fugacity(d::MixtureData, e)
    e.Z > 0.0 || throw(DomainError(e.Z, "compressibility factor is nonpositive"))

    n = d.n
    lnphi = zeros(n)
    rhoA = e.rhoA
    z0 = e.z0
    z1 = e.z1
    z2 = e.z2
    z3 = e.z3
    zms = e.zms

    for k in 1:n
        z0dx = rhoA * PI6 * d.m[k]
        z1dx = rhoA * PI6 * d.m[k] * d.d[k]
        z2dx = rhoA * PI6 * d.m[k] * d.d[k]^2
        z3dx = rhoA * PI6 * d.m[k] * d.d[k]^3

        fhs_sg = (
            3.0 * z1 * z2 / zms + z2^3 / z3 / zms^2 +
            (z2^3 / z3^2 - z0) * log(zms)
        ) / z0

        fhs_sx = -z0dx / z0 * fhs_sg +
            (
                3.0 * (z1dx * z2 + z1 * z2dx) / zms +
                3.0 * z1 * z2 * z3dx / zms^2 +
                3.0 * z2^2 * z2dx / z3 / zms^2 +
                z2^3 * z3dx * (3.0 * z3 - 1.0) / z3^2 / zms^3 +
                ((3.0 * z2^2 * z2dx * z3 - 2.0 * z2^3 * z3dx) / z3^3 - z0dx) *
                    log(zms) +
                (z0 - z2^3 / z3^2) * z3dx / zms
            ) / z0

        mhs = d.m[k] * fhs_sg + d.mbar * fhs_sx

        dgdx = zeros(n, n)
        for i in 1:n
            for j in 1:n
                dab = d.dijab[i, j]
                dgdx[i, j] = z3dx / zms^2 +
                    3.0 * dab * (z2dx + 2.0 * z2 * z3dx / zms) / zms^2 +
                    dab^2 * z2 / zms^3 *
                    (4.0 * z2dx + 6.0 * z2 * z3dx / zms)
            end
        end

        mhc = (1.0 - d.m[k]) * log(e.gij[k, k])
        for i in 1:n
            mhc += d.x[i] * (1.0 - d.m[i]) / e.gij[i, i] * dgdx[i, i]
        end

        I1dx = 0.0
        I2dx = 0.0
        for r in 1:7
            j = r - 1
            eta_term = j == 0 ? 0.0 : j * e.eta^(j - 1) * z3dx
            I1dx += d.acoef[r] * eta_term + d.dapdx[k, r] * e.eta^j
            I2dx += d.bcoef[r] * eta_term + d.dbpdx[k, r] * e.eta^j
        end

        ord1dx = 0.0
        ord2dx = 0.0
        for i in 1:n
            common = 2.0 * d.m[k] * d.x[i] * d.m[i] *
                d.sigmaij[i, k]^3
            ord1dx += common * d.uij[i, k] / d.T
            ord2dx += common * (d.uij[i, k] / d.T)^2
        end

        c1dx = e.c2 * z3dx - e.c1^2 * d.m[k] * (
            (8.0 * e.eta - 2.0 * e.eta^2) / zms^4 -
            (-2.0 * e.eta^4 + 12.0 * e.eta^3 - 27.0 * e.eta^2 +
                20.0 * e.eta) / (zms * (2.0 - e.eta))^2
        )

        mdsp = -2.0 * pi * rhoA * (d.order1 * I1dx + ord1dx * e.I1) -
            pi * rhoA * e.c1 * d.mbar *
            (d.order2 * I2dx + ord2dx * e.I2) -
            pi * rhoA * (e.c1 * d.m[k] + c1dx * d.mbar) *
            d.order2 * e.I2

        mpart = mhs + mhc + mdsp
        myresq = 0.0
        for i in 1:n
            myresq -= d.x[i] * (
                i == k ? 0.0 : 0.0
            )
        end

        lnphi[k] = mpart + e.fres + e.zres - log(e.Z)
        for i in 1:n
            if i == k
                continue
            end
        end

        dpart = zeros(n)
        dpart[k] = mpart
        for i in 1:n
            if i != k
                continue
            end
        end

        total = 0.0
        for q in 1:n
            z0d = rhoA * PI6 * d.m[q]
            z1d = rhoA * PI6 * d.m[q] * d.d[q]
            z2d = rhoA * PI6 * d.m[q] * d.d[q]^2
            z3d = rhoA * PI6 * d.m[q] * d.d[q]^3
            fsg = (
                3.0 * z1 * z2 / zms + z2^3 / z3 / zms^2 +
                (z2^3 / z3^2 - z0) * log(zms)
            ) / z0
            fsx = -z0d / z0 * fsg +
                (
                    3.0 * (z1d * z2 + z1 * z2d) / zms +
                    3.0 * z1 * z2 * z3d / zms^2 +
                    3.0 * z2^2 * z2d / z3 / zms^2 +
                    z2^3 * z3d * (3.0 * z3 - 1.0) / z3^2 / zms^3 +
                    ((3.0 * z2^2 * z2d * z3 - 2.0 * z2^3 * z3d) / z3^3 - z0d) *
                        log(zms) +
                    (z0 - z2^3 / z3^2) * z3d / zms
                ) / z0
            mpart_q = d.m[q] * fsg + d.mbar * fsx

            dgq = zeros(n, n)
            for i in 1:n
                for j in 1:n
                    dab = d.dijab[i, j]
                    dgq[i, j] = z3d / zms^2 +
                        3.0 * dab * (z2d + 2.0 * z2 * z3d / zms) / zms^2 +
                        dab^2 * z2 / zms^3 *
                        (4.0 * z2d + 6.0 * z2 * z3d / zms)
                end
            end
            mpart_q += (1.0 - d.m[q]) * log(e.gij[q, q])
            for i in 1:n
                mpart_q += d.x[i] * (1.0 - d.m[i]) /
                    e.gij[i, i] * dgq[i, i]
            end

            I1dq = 0.0
            I2dq = 0.0
            for r in 1:7
                j = r - 1
                eta_term = j == 0 ? 0.0 : j * e.eta^(j - 1) * z3d
                I1dq += d.acoef[r] * eta_term + d.dapdx[q, r] * e.eta^j
                I2dq += d.bcoef[r] * eta_term + d.dbpdx[q, r] * e.eta^j
            end
            ord1dq = 0.0
            ord2dq = 0.0
            for i in 1:n
                common = 2.0 * d.m[q] * d.x[i] * d.m[i] *
                    d.sigmaij[i, q]^3
                ord1dq += common * d.uij[i, q] / d.T
                ord2dq += common * (d.uij[i, q] / d.T)^2
            end
            c1dq = e.c2 * z3d - e.c1^2 * d.m[q] * (
                (8.0 * e.eta - 2.0 * e.eta^2) / zms^4 -
                (-2.0 * e.eta^4 + 12.0 * e.eta^3 - 27.0 * e.eta^2 +
                    20.0 * e.eta) / (zms * (2.0 - e.eta))^2
            )
            mdspq = -2.0 * pi * rhoA *
                (d.order1 * I1dq + ord1dq * e.I1) -
                pi * rhoA * e.c1 * d.mbar *
                (d.order2 * I2dq + ord2dq * e.I2) -
                pi * rhoA * (e.c1 * d.m[q] + c1dq * d.mbar) *
                d.order2 * e.I2
            total += d.x[q] * (mpart_q + mdspq)
        end

        lnphi[k] = mpart + e.fres + e.zres - log(e.Z) - total
    end

    phi = exp.(clamp.(lnphi, -700.0, 700.0))
    return lnphi, phi
end

function _caloric(d::MixtureData, e)
    rhoA = e.rhoA
    sigtdt = zeros(d.n)
    for i in 1:d.n
        sigtdt[i] = d.sigma[i] * (-3.0 * d.epsilon[i] / d.T^2) *
            0.12 * exp(-3.0 * d.epsilon[i] / d.T)
    end

    dijabdt = zeros(d.n, d.n)
    for i in 1:d.n
        for j in 1:d.n
            dijabdt[i, j] = d.dijab[i, j] * (
                sigtdt[i] / d.d[i] + sigtdt[j] / d.d[j] -
                (sigtdt[i] + sigtdt[j]) / (d.d[i] + d.d[j])
            )
        end
    end

    z1dt = 0.0
    z2dt = 0.0
    z3dt = 0.0
    for i in 1:d.n
        z1dt += d.x[i] * d.m[i] * sigtdt[i]
        z2dt += d.x[i] * d.m[i] * 2.0 * d.d[i] * sigtdt[i]
        z3dt += d.x[i] * d.m[i] * 3.0 * d.d[i]^2 * sigtdt[i]
    end
    z1dt *= PI6 * rhoA
    z2dt *= PI6 * rhoA
    z3dt *= PI6 * rhoA

    gijdt = zeros(d.n, d.n)
    for i in 1:d.n
        for j in 1:d.n
            dab = d.dijab[i, j]
            gijdt[i, j] = z3dt / e.zms^2 +
                3.0 * (dijabdt[i, j] * e.z2 + dab * z2dt) / e.zms^2 +
                4.0 * dab * e.z2 *
                (1.5 * z3dt + dijabdt[i, j] * e.z2 + dab * z2dt) /
                e.zms^3 +
                6.0 * (dab * e.z2)^2 * z3dt / e.zms^4
        end
    end

    fhsdt = 6.0 / pi / rhoA * (
        3.0 * (z1dt * e.z2 + e.z1 * z2dt) / e.zms +
        3.0 * e.z1 * e.z2 * z3dt / e.zms^2 +
        3.0 * e.z2^2 * z2dt / e.z3 / e.zms^2 +
        e.z2^3 * (2.0 * e.z3 * z3dt - z3dt * e.zms) /
            (e.z3^2 * e.zms^3) +
        (3.0 * e.z2^2 * z2dt * e.z3 - 2.0 * e.z2^3 * z3dt) /
            e.z3^3 * log(e.zms) +
        (PI6 * rhoA * d.mbar - e.z2^3 / e.z3^2) * z3dt / e.zms
    )

    fhcdt = 0.0
    for i in 1:d.n
        fhcdt += d.x[i] * (1.0 - d.m[i]) * gijdt[i, i] / e.gij[i, i]
    end

    I1dt = 0.0
    I2dt = 0.0
    for r in 1:7
        j = r - 1
        if j > 0
            I1dt += d.acoef[r] * j * e.z3^(j - 1) * z3dt
            I2dt += d.bcoef[r] * j * e.z3^(j - 1) * z3dt
        end
    end

    c1dt = e.c2 * z3dt
    fdspdt = -2.0 * pi * rhoA *
        (I1dt - e.I1 / d.T) * d.order1 -
        pi * rhoA * d.mbar *
        (c1dt * e.I2 + e.c1 * I2dt - 2.0 * e.c1 * e.I2 / d.T) *
        d.order2

    dfdt = fhsdt + fhcdt + fdspdt
    sres = R_GAS * (-d.T * dfdt - e.fres + log(e.Z))
    hres = R_GAS * d.T * (-d.T * dfdt + e.zres)
    gres = hres - d.T * sres

    return hres, sres, gres
end

function _full_state(d::MixtureData, eta)
    e = _eos_at_eta(d, eta)
    lnphi, phi = _fugacity(d, e)
    hres, sres, gres = _caloric(d, e)
    rho = e.rhoA * A3_TO_M3 * N_AV
    return (
        rho_mol_m3=rho,
        Z=e.Z,
        Ares_J_mol=R_GAS * d.T * e.fres,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        Gres_J_mol=gres,
        lnphi=lnphi,
        phi=phi,
        eta=eta,
        e=e
    )
end

function _bisect_density(d, target, a, b, fa, fb)
    left = a
    right = b
    fl = fa
    for _ in 1:120
        mid = 0.5 * (left + right)
        fm = _eos_at_eta(d, mid).p_Pa - target
        if abs(fm) <= max(1.0e-7, abs(target) * 1.0e-11) ||
            abs(right - left) <= 1.0e-12
            return mid
        end
        if fl * fm <= 0.0
            right = mid
        else
            left = mid
            fl = fm
        end
    end
    return 0.5 * (left + right)
end

function _density_roots(d, target)
    target isa Real && isfinite(Float64(target)) && Float64(target) > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))
    ptarget = Float64(target)

    grid = Float64[]
    for i in 0:360
        push!(grid, exp(log(1.0e-10) +
            (log(0.7404) - log(1.0e-10)) * i / 360.0))
    end
    for i in 0:360
        push!(grid, 1.0e-10 + (0.7404 - 1.0e-10) * i / 360.0)
    end
    sort!(unique!(grid))

    values = zeros(length(grid))
    for i in eachindex(grid)
        values[i] = _eos_at_eta(d, grid[i]).p_Pa - ptarget
    end

    roots = Float64[]
    for i in 1:length(grid)-1
        a = grid[i]
        b = grid[i + 1]
        fa = values[i]
        fb = values[i + 1]
        if abs(fa) <= max(1.0e-7, ptarget * 1.0e-10)
            push!(roots, a)
        elseif fa * fb < 0.0
            push!(roots, _bisect_density(d, ptarget, a, b, fa, fb))
        end
    end
    if abs(values[end]) <= max(1.0e-7, ptarget * 1.0e-10)
        push!(roots, grid[end])
    end

    sort!(roots)
    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) || abs(root - unique_roots[end]) > 1.0e-7
            push!(unique_roots, root)
        end
    end
    return unique_roots
end

function _select_root(d, pressure, phase)
    roots = _density_roots(d, pressure)
    isempty(roots) && return nothing

    name = lowercase(String(phase))
    name == "vapor" || name == "liquid" || name == "stable" ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    if name == "vapor"
        return first(roots)
    elseif name == "liquid"
        return last(roots)
    end

    best = first(roots)
    bestg = Inf
    for root in roots
        e = _eos_at_eta(d, root)
        g = R_GAS * d.T * (e.fres + e.Z - 1.0 - log(e.Z))
        if g < bestg
            bestg = g
            best = root
        end
    end
    return best
end

function _state_failure(n, status, phase)
    nanv = fill(NaN, n)
    return (
        rho_mol_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        Gres_J_mol=NaN,
        phi=nanv,
        lnphi=copy(nanv),
        converged=false,
        status=status,
        phase=phase
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase)

    ph = lowercase(String(phase))
    ph == "stable" || ph == "vapor" || ph == "liquid" ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    d = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    M = _validate_mass(molar_mass_g_mol, d.n)

    P_Pa isa Real && isfinite(Float64(P_Pa)) && Float64(P_Pa) > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    eta = try
        _select_root(d, Float64(P_Pa), ph)
    catch
        nothing
    end
    eta === nothing && return _state_failure(d.n, :density_nonconvergence, ph)

    result = try
        _full_state(d, eta)
    catch
        nothing
    end
    result === nothing && return _state_failure(d.n, :property_nonconvergence, ph)

    return (
        rho_mol_m3=result.rho_mol_m3,
        mass_density_kg_m3=result.rho_mol_m3 * (dot(d.x, M) / 1000.0),
        Z=result.Z,
        Ares_J_mol=result.Ares_J_mol,
        Hres_J_mol=result.Hres_J_mol,
        Sres_J_mol_K=result.Sres_J_mol_K,
        Gres_J_mol=result.Gres_J_mol,
        phi=result.phi,
        lnphi=result.lnphi,
        converged=true,
        status=:ok,
        phase=ph
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    d = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real && isfinite(Float64(rho_mol_m3)) &&
        Float64(rho_mol_m3) > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    rho = Float64(rho_mol_m3)
    eta = rho * N_AV * A3_TO_M3 * d.z3t
    if !(0.0 < eta < 0.7405)
        return (
            P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
            rho_mol_m3=rho, converged=false, status=:invalid_packing_fraction
        )
    end

    e = try
        _eos_at_eta(d, eta)
    catch
        nothing
    end
    e === nothing && return (
        P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
        rho_mol_m3=rho, converged=false, status=:property_nonconvergence
    )

    return (
        P_Pa=e.p_Pa,
        Z=e.Z,
        Ares_J_mol=R_GAS * d.T * e.fres,
        rho_mol_m3=rho,
        converged=isfinite(e.p_Pa) && isfinite(e.Z),
        status=:ok
    )
end

function _logistic(s)
    q = clamp(Float64(s), -40.0, 40.0)
    if q >= 0.0
        z = exp(-q)
        return 1.0 / (1.0 + z)
    else
        z = exp(q)
        return z / (1.0 + z)
    end
end

function _bubble_eval(dliq, xliq, pressure, vapor_logit)
    pressure > 0.0 || return nothing
    eta_l = try
        _select_root(dliq, pressure, "liquid")
    catch
        nothing
    end
    eta_l === nothing && return nothing

    y1 = _logistic(vapor_logit)
    y = [y1, 1.0 - y1]
    dv = try
        _prepare(dliq.T, y, dliq.m, dliq.sigma, dliq.epsilon, dliq.kij)
    catch
        nothing
    end
    dv === nothing && return nothing

    eta_v = try
        _select_root(dv, pressure, "vapor")
    catch
        nothing
    end
    eta_v === nothing && return nothing

    sl = try
        _full_state(dliq, eta_l)
    catch
        nothing
    end
    sv = try
        _full_state(dv, eta_v)
    catch
        nothing
    end
    (sl === nothing || sv === nothing) && return nothing

    r1 = log(xliq[1]) + sl.lnphi[1] - log(y[1]) - sv.lnphi[1]
    r2 = log(xliq[2]) + sl.lnphi[2] - log(y[2]) - sv.lnphi[2]
    isfinite(r1) && isfinite(r2) || return nothing

    return (
        r=[r1, r2],
        y=y,
        eta_l=eta_l,
        eta_v=eta_v,
        rho_l=sl.rho_mol_m3,
        rho_v=sv.rho_mol_m3
    )
end

function _bubble_failure()
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        status=:bubble_nonconvergence
    )
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij)

    dliq = _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    dliq.n == 2 || throw(ArgumentError("bubble_point requires exactly two components"))
    _validate_mass(molar_mass_g_mol, 2)
    xliq = dliq.x
    xliq[1] > 0.0 && xliq[2] > 0.0 ||
        throw(ArgumentError("bubble-point liquid composition must contain both components"))

    initial_q = NaN
    initial_s = log(xliq[1] / xliq[2])
    bestnorm = Inf

    for i in 0:100
        q = log(1.0e-3) + (log(1.0e14) - log(1.0e-3)) * i / 100.0
        ev = _bubble_eval(dliq, xliq, exp(q), initial_s)
        if ev !== nothing
            nr = hypot(ev.r[1], ev.r[2])
            if nr < bestnorm
                bestnorm = nr
                initial_q = q
            end
        end
    end

    isfinite(initial_q) || return _bubble_failure()

    q = initial_q
    s = initial_s
    current = _bubble_eval(dliq, xliq, exp(q), s)
    current === nothing && return _bubble_failure()

    for _ in 1:80
        nr = hypot(current.r[1], current.r[2])
        nr < 1.0e-8 && break

        h = 1.0e-4
        ep = _bubble_eval(dliq, xliq, exp(q + h), s)
        em = _bubble_eval(dliq, xliq, exp(q - h), s)
        sp = _bubble_eval(dliq, xliq, exp(q), s + h)
        sm = _bubble_eval(dliq, xliq, exp(q), s - h)

        if ep === nothing || em === nothing || sp === nothing || sm === nothing
            break
        end

        j11 = (ep.r[1] - em.r[1]) / (2.0 * h)
        j21 = (ep.r[2] - em.r[2]) / (2.0 * h)
        j12 = (sp.r[1] - sm.r[1]) / (2.0 * h)
        j22 = (sp.r[2] - sm.r[2]) / (2.0 * h)
        det = j11 * j22 - j12 * j21
        abs(det) > 1.0e-14 || break

        dq = (-current.r[1] * j22 + j12 * current.r[2]) / det
        ds = (j21 * current.r[1] - j11 * current.r[2]) / det
        scale = max(1.0, abs(dq) / 2.0, abs(ds) / 2.0)
        dq /= scale
        ds /= scale

        accepted = false
        alpha = 1.0
        while alpha >= 1.0 / 128.0
            trial = _bubble_eval(dliq, xliq, exp(q + alpha * dq), s + alpha * ds)
            if trial !== nothing &&
                hypot(trial.r[1], trial.r[2]) < nr
                q += alpha * dq
                s += alpha * ds
                current = trial
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || break
    end

    final = _bubble_eval(dliq, xliq, exp(q), s)
    final === nothing && return _bubble_failure()

    residual = hypot(final.r[1], final.r[2])
    return (
        P_Pa=exp(q),
        y_vapor=final.y,
        rho_liquid_mol_m3=final.rho_l,
        rho_vapor_mol_m3=final.rho_v,
        converged=residual < 1.0e-7,
        status=residual < 1.0e-7 ? :ok : :bubble_nonconvergence
    )
end

end