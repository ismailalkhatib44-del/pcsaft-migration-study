module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const ETA_MAX = π / (3.0 * sqrt(2.0))
const ANGSTROM3_TO_M3 = 1.0e-30

const ACOEF = [
     0.91056314451539  -0.30840169182720  -0.09061483509767
     0.63612814494991   0.18605311591713   0.45278428063920
     2.68613478913903  -2.50300472586548   0.59627007280101
   -26.5473624914884    21.4197936296668   -1.72418291311787
    97.7592087835073  -65.2558853303492   -4.13021125311661
  -159.591540865600    83.3186804808856   13.7766318697211
    91.2977740839123  -33.7469229297323   -8.67284703679646
]

const BCOEF = [
     0.72409469413165  -0.57554980753450   0.09768831158356
     2.23827918609380   0.69950955214436  -0.25575749816200
    -4.00258494846354   3.89256733908363  -9.1558561530
   -21.0035768149318  -17.2154716482290  20.6420759732284
    26.8556413634187  192.672264470000  -38.804430051
   206.551338410000 -161.826461650000   93.626774077
  -355.602356120000 -165.207693460000  -29.666905585
]

struct ModelParams
    n::Int
    x::Vector{Float64}
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    molar_mass::Vector{Float64}
    kij::Matrix{Float64}
    d::Vector{Float64}
    sigma_ij::Matrix{Float64}
    epsilon_ij::Matrix{Float64}
    d_ab::Matrix{Float64}
    mbar::Float64
    z0t::Float64
    z1t::Float64
    z2t::Float64
    z3t::Float64
    apar::Vector{Float64}
    bpar::Vector{Float64}
    dap_dx::Matrix{Float64}
    dbp_dx::Matrix{Float64}
    order1::Float64
    order2::Float64
    T::Float64
end

function _as_vector(v, name)
    try
        return Float64.(collect(v))
    catch
        throw(ArgumentError("$name must be a numeric vector"))
    end
end

function _validate_inputs(T, x, m, sigma, epsilon, molar_mass, kij)
    TT = Float64(T)
    TT > 0.0 || throw(ArgumentError("temperature must be positive"))

    xv = _as_vector(x, "x")
    mv = _as_vector(m, "m")
    sv = _as_vector(sigma, "sigma_A")
    ev = _as_vector(epsilon, "epsilon_K")
    mmv = _as_vector(molar_mass, "molar_mass_g_mol")

    n = length(xv)
    n == 1 || n == 2 || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mv) == n || throw(ArgumentError("m has the wrong length"))
    length(sv) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ev) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(mmv) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))

    all(isfinite, xv) || throw(ArgumentError("composition contains non-finite values"))
    all(isfinite, mv) || throw(ArgumentError("m contains non-finite values"))
    all(isfinite, sv) || throw(ArgumentError("sigma_A contains non-finite values"))
    all(isfinite, ev) || throw(ArgumentError("epsilon_K contains non-finite values"))
    all(isfinite, mmv) || throw(ArgumentError("molar masses contain non-finite values"))

    all(v -> v >= 0.0, xv) || throw(ArgumentError("composition must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx

    all(v -> v > 0.0, mv) || throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, sv) || throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0.0, ev) || throw(ArgumentError("energy parameters must be positive"))
    all(v -> v > 0.0, mmv) || throw(ArgumentError("molar masses must be positive"))

    ndims(kij) == 2 || throw(ArgumentError("kij must be a square matrix"))
    size(kij, 1) == n && size(kij, 2) == n ||
        throw(ArgumentError("kij must have one row and column per component"))
    km = Matrix{Float64}(kij)
    all(isfinite, km) || throw(ArgumentError("kij contains non-finite values"))
    for i in 1:n
        abs(km[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in i+1:n
            abs(km[i, j] - km[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return TT, xv, mv, sv, ev, mmv, km
end

function _prepare(T, x, m, sigma, epsilon, molar_mass, kij)
    TT, xv, mv, sv, ev, mmv, km =
        _validate_inputs(T, x, m, sigma, epsilon, molar_mass, kij)

    n = length(xv)
    d = [sv[i] * (1.0 - 0.12 * exp(-3.0 * ev[i] / TT)) for i in 1:n]

    sij = zeros(n, n)
    eij = zeros(n, n)
    dab = zeros(n, n)

    for i in 1:n
        for j in 1:n
            sij[i, j] = 0.5 * (sv[i] + sv[j])
            eij[i, j] = sqrt(ev[i] * ev[j]) * (1.0 - km[i, j])
            dab[i, j] = d[i] * d[j] / (d[i] + d[j])
        end
    end

    mbar = sum(xv .* mv)
    z0t = (π / 6.0) * sum(xv[i] * mv[i] for i in 1:n)
    z1t = (π / 6.0) * sum(xv[i] * mv[i] * d[i] for i in 1:n)
    z2t = (π / 6.0) * sum(xv[i] * mv[i] * d[i]^2 for i in 1:n)
    z3t = (π / 6.0) * sum(xv[i] * mv[i] * d[i]^3 for i in 1:n)

    apar = zeros(7)
    bpar = zeros(7)
    for r in 1:7
        q1 = 1.0 - 1.0 / mbar
        q2 = 1.0 - 2.0 / mbar
        apar[r] = ACOEF[r, 1] + q1 * ACOEF[r, 2] + q1 * q2 * ACOEF[r, 3]
        bpar[r] = BCOEF[r, 1] + q1 * BCOEF[r, 2] + q1 * q2 * BCOEF[r, 3]
    end

    dap = zeros(n, 7)
    dbp = zeros(n, 7)
    for k in 1:n
        for r in 1:7
            dap[k, r] = mv[k] / mbar^2 * ACOEF[r, 2] +
                        (3.0 * mv[k] / mbar^2 - 4.0 * mv[k] / mbar^3) * ACOEF[r, 3]
            dbp[k, r] = mv[k] / mbar^2 * BCOEF[r, 2] +
                        (3.0 * mv[k] / mbar^2 - 4.0 * mv[k] / mbar^3) * BCOEF[r, 3]
        end
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n
        for j in 1:n
            w = xv[i] * xv[j] * mv[i] * mv[j] * sij[i, j]^3
            order1 += w * eij[i, j] / TT
            order2 += w * (eij[i, j] / TT)^2
        end
    end

    return ModelParams(n, xv, mv, sv, ev, mmv, km, d, sij, eij, dab,
                       mbar, z0t, z1t, z2t, z3t, apar, bpar, dap, dbp,
                       order1, order2, TT)
end

function _series(c, eta)
    value = 0.0
    for i in 0:6
        value += c[i + 1] * eta^i
    end
    return value
end

function _series_eta_times_derivative(c, eta)
    value = 0.0
    for i in 0:6
        value += c[i + 1] * (i + 1) * eta^i
    end
    return value
end

function _series_second_eta(c, eta)
    value = 0.0
    for i in 1:6
        value += c[i + 1] * (i + 1) * i * eta^(i - 1)
    end
    return value
end

function _c_values(mbar, eta)
    zms = 1.0 - eta
    den = 1.0 +
          mbar * (8.0 * eta - 2.0 * eta^2) / zms^4 +
          (1.0 - mbar) *
          (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
          (zms * (2.0 - eta))^2

    c1 = 1.0 / den
    c2 = -c1^2 *
         (mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / zms^5 +
          (1.0 - mbar) *
          (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (zms * (2.0 - eta))^3)

    c3 = 2.0 * c2^2 / c1 -
         c1^2 *
         (mbar * (-12.0 * eta^2 + 72.0 * eta + 60.0) / zms^6 +
          (1.0 - mbar) *
          (-6.0 * eta^4 - 48.0 * eta^3 + 288.0 * eta^2 -
           480.0 * eta + 264.0) /
          (zms * (2.0 - eta))^4)

    return c1, c2, c3
end

function _core(q::ModelParams, eta; want_phi=true, want_caloric=true)
    if !(isfinite(eta) && eta > 0.0 && eta < ETA_MAX)
        return nothing
    end

    rho_a = eta / q.z3t
    z0 = q.z0t * rho_a
    z1 = q.z1t * rho_a
    z2 = q.z2t * rho_a
    z3 = eta
    zms = 1.0 - eta

    gij = zeros(q.n, q.n)
    dg_deta = zeros(q.n, q.n)
    d2g_deta2 = zeros(q.n, q.n)

    for i in 1:q.n
        for j in 1:q.n
            dab = q.d_ab[i, j]
            gij[i, j] = 1.0 / zms +
                        3.0 * dab * z2 / zms^2 +
                        2.0 * (dab * z2)^2 / zms^3

            dg_deta[i, j] = 1.0 / zms^2 +
                            3.0 * dab * z2 * (1.0 + eta) /
                            (eta * zms^3) +
                            (dab * z2 / zms^2)^2 * (4.0 + 2.0 * eta) / eta

            d2g_deta2[i, j] = 2.0 / zms^3 +
                              6.0 * dab * z2 / eta / zms^4 * (2.0 + eta) +
                              (2.0 * dab * z2 / eta)^2 *
                              (1.0 + 4.0 * eta + eta^2) / zms^5
        end
    end

    zhs = q.mbar * (z3 / zms +
                    3.0 * z1 * z2 / z0 / zms^2 +
                    z2^3 / z0 * (3.0 - z3) / zms^3)

    zhs_deta = q.mbar * (1.0 / zms^2 +
                         3.0 * z1 * z2 / z0 / z3 *
                         (1.0 + z3) / zms^3 +
                         6.0 * z2^3 / z0 / z3 / zms^4)

    zhc = 0.0
    zhc_deta = 0.0
    for i in 1:q.n
        factor = q.x[i] * (1.0 - q.m[i])
        g = gij[i, i]
        dg = dg_deta[i, i]
        d2g = d2g_deta2[i, i]
        zhc += factor * eta / g * dg
        zhc_deta += factor * (-eta * (dg / g)^2 + dg / g + eta / g * d2g)
    end

    I1 = _series(q.apar, eta)
    I2 = _series(q.bpar, eta)
    etaI1_deta = _series_eta_times_derivative(q.apar, eta)
    etaI2_deta = _series_eta_times_derivative(q.bpar, eta)
    etaI1_deta2 = _series_second_eta(q.apar, eta)
    etaI2_deta2 = _series_second_eta(q.bpar, eta)

    c1, c2, c3 = _c_values(q.mbar, eta)

    zdsp = -2.0 * π * rho_a * etaI1_deta * q.order1 -
           π * rho_a * q.order2 * q.mbar *
           (c2 * I2 * eta + c1 * etaI2_deta)

    zdsp_deta = zdsp / eta -
                2.0 * π * rho_a * etaI1_deta2 * q.order1 -
                π * rho_a * q.order2 * q.mbar *
                (c3 * I2 * eta + 2.0 * c2 * etaI2_deta +
                 c1 * etaI2_deta2)

    Z = 1.0 + zhs + zhc + zdsp
    dZ_deta = zhs_deta + zhc_deta + zdsp_deta
    P = Z * rho_a * K_B * q.T / ANGSTROM3_TO_M3
    dP_deta = (dZ_deta * rho_a + Z * rho_a / eta) *
              K_B * q.T / ANGSTROM3_TO_M3

    fhs = q.mbar *
          (3.0 * z1 * z2 / zms +
           z2^3 / z3 / zms^2 +
           (z2^3 / z3^2 - z0) * log(zms)) / z0

    fhc = 0.0
    for i in 1:q.n
        fhc += q.x[i] * (1.0 - q.m[i]) * log(gij[i, i])
    end

    fdsp = -2.0 * π * rho_a * I1 * q.order1 -
           π * rho_a * c1 * q.mbar * I2 * q.order2
    fres = fhs + fhc + fdsp

    lnphi = fill(NaN, q.n)
    if want_phi && Z > 0.0
        for k in 1:q.n
            z0dx = rho_a * π / 6.0 * q.m[k]
            z1dx = rho_a * π / 6.0 * q.m[k] * q.d[k]
            z2dx = rho_a * π / 6.0 * q.m[k] * q.d[k]^2
            z3dx = rho_a * π / 6.0 * q.m[k] * q.d[k]^3

            fhs_sg = (3.0 * z1 * z2 / zms +
                      z2^3 / z3 / zms^2 +
                      (z2^3 / z3^2 - z0) * log(zms)) / z0

            fhs_sx = -z0dx / z0 * fhs_sg +
                      (3.0 * (z1dx * z2 + z1 * z2dx) / zms +
                       3.0 * z1 * z2 * z3dx / zms^2 +
                       3.0 * z2 * z2 * z2dx / z3 / zms^2 +
                       z2^3 * z3dx * (3.0 * z3 - 1.0) /
                       z3^3 / zms^3 +
                       ((3.0 * z2^2 * z2dx * z3 -
                         2.0 * z2^3 * z3dx) / z3^3 - z0dx) * log(zms) +
                       (z0 - z2^3 / z3^2) * z3dx / zms) / z0

            mhs = q.m[k] * fhs_sg + q.mbar * fhs_sx

            dgijdx = zeros(q.n, q.n)
            for i in 1:q.n
                for j in 1:q.n
                    dab = q.d_ab[i, j]
                    dgijdx[i, j] = z3dx / zms^2 +
                                  3.0 * dab *
                                  (z2dx + 2.0 * z2 * z3dx / zms) / zms^2 +
                                  dab^2 * z2 / zms^3 *
                                  (4.0 * z2dx + 6.0 * z2 * z3dx / zms)
                end
            end

            mhc = (1.0 - q.m[k]) * log(gij[k, k])
            for i in 1:q.n
                mhc += q.x[i] * (1.0 - q.m[i]) /
                       gij[i, i] * dgijdx[i, i]
            end

            I1_dx = 0.0
            I2_dx = 0.0
            for r in 0:6
                if r > 0
                    I1_dx += q.apar[r + 1] * r *
                             eta^(r - 1) * z3dx
                    I2_dx += q.bpar[r + 1] * r *
                             eta^(r - 1) * z3dx
                end
                I1_dx += q.dap_dx[k, r + 1] * eta^r
                I2_dx += q.dbp_dx[k, r + 1] * eta^r
            end

            ord1dx = 0.0
            ord2dx = 0.0
            for i in 1:q.n
                w = 2.0 * q.m[k] * q.x[i] * q.m[i] *
                    q.sigma_ij[i, k]^3
                ord1dx += w * q.epsilon_ij[i, k] / q.T
                ord2dx += w * (q.epsilon_ij[i, k] / q.T)^2
            end

            A = (8.0 * eta - 2.0 * eta^2) / zms^4
            B = (-2.0 * eta^4 + 12.0 * eta^3 -
                 27.0 * eta^2 + 20.0 * eta) /
                (zms * (2.0 - eta))^2
            c1_dx = c2 * z3dx - c1^2 * q.m[k] * (A - B)

            mdsp = -2.0 * π * rho_a *
                   (q.order1 * I1_dx + ord1dx * I1) -
                   π * rho_a * c1 * q.mbar *
                   (q.order2 * I2_dx + ord2dx * I2) -
                   π * rho_a *
                   (c1 * q.m[k] + c1_dx * q.mbar) *
                   q.order2 * I2

            mpart = mhs + mhc + mdsp
            if !isfinite(mpart)
                lnphi[k] = NaN
            else
                myresq = 0.0
                for i in 1:q.n
                    myresq -= q.x[i] * mpart
                end
                myres = myresq + mpart + fres + (Z - 1.0)
                lnphi[k] = myres - log(Z)
            end
        end
    end

    Hres = NaN
    Sres = NaN

    if want_caloric && Z > 0.0
        sigtdt = zeros(q.n)
        for i in 1:q.n
            sigtdt[i] = q.sigma[i] *
                        (-3.0 * q.epsilon[i] / q.T^2) *
                        0.12 * exp(-3.0 * q.epsilon[i] / q.T)
        end

        dijabdt = zeros(q.n, q.n)
        for i in 1:q.n
            for j in 1:q.n
                dijabdt[i, j] = q.d_ab[i, j] *
                    (sigtdt[i] / q.d[i] +
                     sigtdt[j] / q.d[j] -
                     (sigtdt[i] + sigtdt[j]) /
                     (q.d[i] + q.d[j]))
            end
        end

        z1dt = 0.0
        z2dt = 0.0
        z3dt = 0.0
        for i in 1:q.n
            z1dt += q.x[i] * q.m[i] * sigtdt[i]
            z2dt += q.x[i] * q.m[i] * 2.0 * q.d[i] * sigtdt[i]
            z3dt += q.x[i] * q.m[i] * 3.0 * q.d[i]^2 * sigtdt[i]
        end
        z1dt *= π / 6.0 * rho_a
        z2dt *= π / 6.0 * rho_a
        z3dt *= π / 6.0 * rho_a

        gijdt = zeros(q.n, q.n)
        for i in 1:q.n
            for j in 1:q.n
                dab = q.d_ab[i, j]
                gijdt[i, j] = z3dt / zms^2 +
                              3.0 * (dijabdt[i, j] * z2 +
                                     dab * z2dt) / zms^2 +
                              4.0 * dab * z2 *
                              (1.5 * z3dt + dijabdt[i, j] * z2 +
                               dab * z2dt) / zms^3 +
                              6.0 * (dab * z2)^2 * z3dt / zms^4
            end
        end

        fhsdt = 6.0 / π / rho_a *
                (3.0 * (z1dt * z2 + z1 * z2dt) / zms +
                 3.0 * z1 * z2 * z3dt / zms^2 +
                 3.0 * z2 * z2 * z2dt / z3 / zms^2 +
                 z2^3 * (2.0 * z3 * z3dt - z3dt * zms) /
                 (z3^2 * zms^3) +
                 (3.0 * z2^2 * z2dt * z3 -
                  2.0 * z2^3 * z3dt) / z3^3 * log(zms) +
                 (π / 6.0 * rho_a * q.mbar -
                  z2^3 / z3^2) * z3dt / zms)

        fhcdt = 0.0
        for i in 1:q.n
            fhcdt += q.x[i] * (1.0 - q.m[i]) *
                     gijdt[i, i] / gij[i, i]
        end

        I1dt = 0.0
        I2dt = 0.0
        for r in 1:6
            I1dt += q.apar[r + 1] * r * z3dt * eta^(r - 1)
            I2dt += q.bpar[r + 1] * r * z3dt * eta^(r - 1)
        end

        c1dt = c2 * z3dt
        fdspdt = -2.0 * π * rho_a *
                 (I1dt - I1 / q.T) * q.order1 -
                 π * rho_a * q.mbar *
                 (c1dt * I2 + c1 * I2dt -
                  2.0 * c1 * I2 / q.T) * q.order2

        dfdt = fhsdt + fhcdt + fdspdt
        Sres = R * (-q.T * dfdt - fres + log(Z))
        Hres = R * q.T * (-q.T * dfdt + (Z - 1.0))
    end

    gres_dimless = Z > 0.0 ? fres + (Z - 1.0) - log(Z) : NaN
    Ares = R * q.T * fres

    return (rho_a=rho_a, rho_mol_m3=rho_a / (N_A * ANGSTROM3_TO_M3),
            Z=Z, dZ_deta=dZ_deta, P=P, dP_deta=dP_deta,
            fres=fres, Ares=Ares, gij=gij, lnphi=lnphi,
            Hres=Hres, Sres=Sres, gres_dimless=gres_dimless)
end

function _pressure_at_eta(q, eta)
    c = _core(q, eta; want_phi=false, want_caloric=false)
    return c === nothing ? NaN : c.P
end

function _density_roots(q, Ptarget)
    Ptarget > 0.0 || return Float64[]

    eta_min = 1.0e-24
    eta_hi = ETA_MAX * (1.0 - 1.0e-10)
    grid = Float64[]
    nscan = 720

    for j in 0:nscan
        u = j / nscan
        push!(grid, exp(log(eta_min) + u * (log(eta_hi) - log(eta_min))))
    end

    eta_ideal = Ptarget * ANGSTROM3_TO_M3 /
                (K_B * q.T) * q.z3t
    if isfinite(eta_ideal) && eta_ideal > eta_min && eta_ideal < eta_hi
        push!(grid, eta_ideal)
    end
    push!(grid, eta_hi)
    sort!(grid)

    roots = Float64[]
    previous_eta = NaN
    previous_f = NaN

    for eta in grid
        f = _pressure_at_eta(q, eta) - Ptarget
        if isfinite(f)
            if isfinite(previous_f)
                if f == 0.0
                    push!(roots, eta)
                elseif previous_f * f < 0.0
                    lo = previous_eta
                    hi = eta
                    flo = previous_f
                    fhi = f

                    for _ in 1:120
                        mid = 0.5 * (lo + hi)
                        fm = _pressure_at_eta(q, mid) - Ptarget
                        if !isfinite(fm)
                            break
                        end
                        if abs(fm) <= max(1.0e-10 * Ptarget, 1.0e-8)
                            lo = mid
                            hi = mid
                            break
                        end
                        if flo * fm <= 0.0
                            hi = mid
                            fhi = fm
                        else
                            lo = mid
                            flo = fm
                        end
                    end
                    push!(roots, 0.5 * (lo + hi))
                end
            end
            previous_eta = eta
            previous_f = f
        else
            previous_eta = NaN
            previous_f = NaN
        end
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        if isempty(unique_roots) ||
           abs(r - unique_roots[end]) > 1.0e-7 * max(r, 1.0e-12)
            push!(unique_roots, r)
        end
    end
    return unique_roots
end

function _phase_core(q, P, phase)
    roots = _density_roots(q, P)
    isempty(roots) && return nothing

    selected = 1
    if phase == "liquid"
        selected = length(roots)
    elseif phase == "stable"
        best = Inf
        for (i, eta) in enumerate(roots)
            c = _core(q, eta; want_phi=false, want_caloric=false)
            if c !== nothing && isfinite(c.gres_dimless) &&
               c.gres_dimless < best
                best = c.gres_dimless
                selected = i
            end
        end
    elseif phase != "vapor"
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    end

    c = _core(q, roots[selected]; want_phi=true, want_caloric=true)
    return c === nothing ? nothing : (eta=roots[selected], core=c, roots=roots)
end

function _failed_state(n)
    return (rho_mol_m3=NaN, Z=NaN, Ares_J_mol=NaN,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            lnphi=fill(NaN, n), phi=fill(NaN, n), converged=false)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    P = Float64(P_Pa)
    P > 0.0 || throw(ArgumentError("pressure must be positive"))

    q = _prepare(T_K, x, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)
    ph = phase isa Symbol ? String(phase) : String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    result = _phase_core(q, P, ph)
    result === nothing && return _failed_state(q.n)

    c = result.core
    converged = isfinite(c.rho_mol_m3) && isfinite(c.Z) &&
                isfinite(c.Ares) && all(isfinite, c.lnphi)

    if !converged
        return _failed_state(q.n)
    end

    phi = exp.(c.lnphi)
    mass_density = c.rho_mol_m3 * sum(q.x .* q.molar_mass) / 1000.0

    return (rho_mol_m3=c.rho_mol_m3,
            rho_mass_kg_m3=mass_density,
            Z=c.Z,
            Ares_J_mol=c.Ares,
            Hres_J_mol=c.Hres,
            Sres_J_mol_K=c.Sres,
            lnphi=c.lnphi,
            phi=phi,
            phase=ph,
            converged=true)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    rho > 0.0 || throw(ArgumentError("molar density must be positive"))

    q = _prepare(T_K, x, m, sigma_A, epsilon_K,
                 ones(length(collect(m))), kij)

    eta = rho * N_A * ANGSTROM3_TO_M3 * q.z3t
    c = _core(q, eta; want_phi=false, want_caloric=false)

    if c === nothing || !isfinite(c.P) || !isfinite(c.Z) ||
       !isfinite(c.Ares)
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    end

    return (P_Pa=c.P, Z=c.Z, Ares_J_mol=c.Ares, converged=true)
end

function _pure_sat_pressure(T, index, m, sigma, epsilon, molar_mass)
    q = _prepare(T, [1.0], [m[index]], [sigma[index]],
                 [epsilon[index]], [molar_mass[index]], zeros(1, 1))

    function sat_residual(u)
        P = exp(u)
        roots = _density_roots(q, P)
        length(roots) >= 2 || return NaN
        cl = _core(q, roots[end]; want_phi=true, want_caloric=false)
        cv = _core(q, roots[1]; want_phi=true, want_caloric=false)
        if cl === nothing || cv === nothing ||
           !isfinite(cl.lnphi[1]) || !isfinite(cv.lnphi[1])
            return NaN
        end
        return cl.lnphi[1] - cv.lnphi[1]
    end

    last_u = NaN
    last_r = NaN
    for j in 0:180
        u = -8.0 + j * 20.0 / 180.0
        r = sat_residual(u)
        if isfinite(r) && isfinite(last_r) && last_r * r < 0.0
            lo = last_u
            hi = u
            flo = last_r
            for _ in 1:90
                mid = 0.5 * (lo + hi)
                fm = sat_residual(mid)
                if !isfinite(fm)
                    break
                end
                if abs(fm) < 1.0e-9
                    lo = mid
                    hi = mid
                    break
                end
                if flo * fm <= 0.0
                    hi = mid
                else
                    lo = mid
                    flo = fm
                end
            end
            return exp(0.5 * (lo + hi))
        end
        if isfinite(r)
            last_u = u
            last_r = r
        else
            last_u = NaN
            last_r = NaN
        end
    end

    return NaN
end

function _bubble_residual(q_liq, T, x_liq, m, sigma, epsilon,
                          molar_mass, kij, u, v)
    if !(isfinite(u) && isfinite(v)) || u < -18.0 || u > 30.0 ||
       abs(v) > 45.0
        return nothing
    end

    P = exp(u)
    y1 = 1.0 / (1.0 + exp(-clamp(v, -700.0, 700.0)))
    y = [y1, 1.0 - y1]

    liquid = _phase_core(q_liq, P, "liquid")
    liquid === nothing && return nothing

    q_vap = _prepare(T, y, m, sigma, epsilon, molar_mass, kij)
    vapor = _phase_core(q_vap, P, "vapor")
    vapor === nothing && return nothing

    cl = liquid.core
    cv = vapor.core
    all(isfinite, cl.lnphi) || return nothing
    all(isfinite, cv.lnphi) || return nothing

    residual = zeros(2)
    for i in 1:2
        residual[i] = log(x_liq[i]) + cl.lnphi[i] -
                      log(y[i]) - cv.lnphi[i]
    end

    return (residual=residual, P=P, y=y,
            rho_liq=cl.rho_mol_m3, rho_vap=cv.rho_mol_m3)
end

function _failed_bubble()
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    xv = _as_vector(x_liquid, "x_liquid")
    length(xv) == 2 ||
        throw(ArgumentError("bubble_point requires a binary composition"))
    all(isfinite, xv) || throw(ArgumentError("x_liquid contains non-finite values"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("x_liquid must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("x_liquid must have a positive sum"))
    xv ./= sx

    mv = _as_vector(m, "m")
    sv = _as_vector(sigma_A, "sigma_A")
    ev = _as_vector(epsilon_K, "epsilon_K")
    mmv = _as_vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(mv) == 2 && length(sv) == 2 && length(ev) == 2 &&
        length(mmv) == 2 ||
        throw(ArgumentError("binary parameter vectors must have length two"))

    if xv[1] <= 1.0e-12 || xv[2] <= 1.0e-12
        index = xv[1] > xv[2] ? 1 : 2
        psat = _pure_sat_pressure(T_K, index, mv, sv, ev, mmv)
        isfinite(psat) || return _failed_bubble()

        qpure = _prepare(T_K, [1.0], [mv[index]], [sv[index]],
                         [ev[index]], [mmv[index]], zeros(1, 1))
        roots = _density_roots(qpure, psat)
        length(roots) >= 2 || return _failed_bubble()

        return (P_Pa=psat,
                y_vapor=copy(xv),
                rho_liquid_mol_m3=_core(qpure, roots[end],
                                        want_phi=false,
                                        want_caloric=false).rho_mol_m3,
                rho_vapor_mol_m3=_core(qpure, roots[1],
                                       want_phi=false,
                                       want_caloric=false).rho_mol_m3,
                converged=true)
    end

    q_liq = _prepare(T_K, xv, mv, sv, ev, mmv, kij)

    ps1 = _pure_sat_pressure(T_K, 1, mv, sv, ev, mmv)
    ps2 = _pure_sat_pressure(T_K, 2, mv, sv, ev, mmv)

    if isfinite(ps1) && isfinite(ps2)
        p0 = exp(xv[1] * log(ps1) + xv[2] * log(ps2))
    elseif isfinite(ps1)
        p0 = ps1
    elseif isfinite(ps2)
        p0 = ps2
    else
        p0 = 1.0e5
    end
    p0 = clamp(p0, 1.0e-8, 1.0e12)

    y0 = copy(xv)
    liq0 = _phase_core(q_liq, p0, "liquid")
    if liq0 !== nothing
        qv0 = _prepare(T_K, y0, mv, sv, ev, mmv, kij)
        vap0 = _phase_core(qv0, p0, "vapor")
        if vap0 !== nothing &&
           all(isfinite, liq0.core.lnphi) &&
           all(isfinite, vap0.core.lnphi)
            weights = xv .* exp.(clamp.(liq0.core.lnphi -
                                         vap0.core.lnphi, -30.0, 30.0))
            if all(isfinite, weights) && sum(weights) > 0.0
                y0 = weights ./ sum(weights)
            end
        end
    end

    u = log(p0)
    v = log(y0[1] / y0[2])
    current = _bubble_residual(q_liq, T_K, xv, mv, sv, ev, mmv, kij, u, v)

    for _ in 1:80
        current === nothing && break
        r = current.residual
        maximum(abs.(r)) < 1.0e-8 &&
            return (P_Pa=current.P, y_vapor=current.y,
                    rho_liquid_mol_m3=current.rho_liq,
                    rho_vapor_mol_m3=current.rho_vap,
                    converged=true)

        h = 2.0e-4
        rp = _bubble_residual(q_liq, T_K, xv, mv, sv, ev, mmv, kij,
                              u + h, v)
        rq = _bubble_residual(q_liq, T_K, xv, mv, sv, ev, mmv, kij,
                              u, v + h)
        (rp === nothing || rq === nothing) && break

        a = (rp.residual[1] - r[1]) / h
        b = (rq.residual[1] - r[1]) / h
        c = (rp.residual[2] - r[2]) / h
        d = (rq.residual[2] - r[2]) / h
        det = a * d - b * c
        isfinite(det) && abs(det) > 1.0e-14 || break

        du = (-d * r[1] + b * r[2]) / det
        dv = (c * r[1] - a * r[2]) / det
        du = clamp(du, -3.0, 3.0)
        dv = clamp(dv, -5.0, 5.0)

        accepted = false
        step = 1.0
        oldnorm = maximum(abs.(r))
        for _ in 1:15
            trial = _bubble_residual(q_liq, T_K, xv, mv, sv, ev,
                                     mmv, kij, u + step * du, v + step * dv)
            if trial !== nothing &&
               maximum(abs.(trial.residual)) < oldnorm
                u += step * du
                v += step * dv
                current = trial
                accepted = true
                break
            end
            step *= 0.5
        end
        accepted || break
    end

    return _failed_bubble()
end

end