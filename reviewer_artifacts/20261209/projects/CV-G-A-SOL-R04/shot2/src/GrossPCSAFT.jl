module GrossPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ETA_LIMIT = 0.7404

const ACOEF = [
     0.91056314451539   -0.30840169182720  -0.09061483509767;
     0.63612814494991    0.18605311591713   0.45278428063920;
     2.68613478913903   -2.50300472586548   0.59627007280101;
   -26.5473624914884    21.4197936296668   -1.72418291311787;
    97.7592087835073   -65.2558853303492   -4.13021125311661;
  -159.591540865600     83.3186804808856   13.7766318697211;
    91.2977740839123   -33.7469229297323   -8.67284703679646
]

const BCOEF = [
      0.72409469413165    -0.57554980753450     0.09768831158356;
      2.23827918609380     0.69950955214436    -0.25575749816100;
     -4.00258494846342     3.89256733895307    -9.15585615297321;
    -21.0035768148465    -17.2154716477721     20.6420759743972;
     26.8556413626615    192.672264465250     -38.8044300520629;
    206.551338406619    -161.826461648765      93.6267740770146;
   -355.602356122080    -165.207693455561     -29.6669055851473
]

function _validate(T, x, m, sigma, epsilon, kij; pressure=nothing, mw=nothing)
    isfinite(T) && T > 0 ||
        throw(ArgumentError("temperature must be positive and finite"))
    pressure === nothing || (isfinite(pressure) && pressure > 0) ||
        throw(ArgumentError("pressure must be positive and finite"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))
    all(isfinite, xv) && all(v -> v >= 0, xv) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))

    sx = sum(xv)
    isfinite(sx) && sx > 0 ||
        throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx

    all(v -> isfinite(v) && v > 0, mv) ||
        throw(ArgumentError("segment numbers must be positive and finite"))
    all(v -> isfinite(v) && v > 0, sv) ||
        throw(ArgumentError("segment diameters must be positive and finite"))
    all(v -> isfinite(v) && v > 0, ev) ||
        throw(ArgumentError("energy parameters must be positive and finite"))

    K = Matrix{Float64}(kij)
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))

    for i in 1:n
        abs(K[i, i]) <= 1e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        for j in 1:n
            abs(K[i, j] - K[j, i]) <= 1e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    if mw !== nothing
        w = Float64.(collect(mw))
        length(w) == n ||
            throw(DimensionMismatch("molar-mass vector has the wrong length"))
        all(v -> isfinite(v) && v > 0, w) ||
            throw(ArgumentError("molar masses must be positive and finite"))
    end

    return xv, mv, sv, ev, K
end

function _mixdata(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    rhoN = rho * AVOGADRO * 1e-30

    d = similar(sigma)
    for i in eachindex(d)
        d[i] = sigma[i] * (1 - 0.12 * exp(-3 * epsilon[i] / T))
    end

    sigmaij = Matrix{Float64}(undef, n, n)
    epsilonij = Matrix{Float64}(undef, n, n)
    dab = Matrix{Float64}(undef, n, n)

    for i in 1:n, j in 1:n
        sigmaij[i, j] = (sigma[i] + sigma[j]) / 2
        epsilonij[i, j] =
            sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j])
        dab[i, j] = d[i] * d[j] / (d[i] + d[j])
    end

    s0 = sum(x .* m)
    s1 = sum(x .* m .* d)
    s2 = sum(x .* m .* d.^2)
    s3 = sum(x .* m .* d.^3)
    factor = pi * rhoN / 6
    z0 = factor * s0
    z1 = factor * s1
    z2 = factor * s2
    z3 = factor * s3

    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    q1 = 1 - 1 / s0
    q2 = q1 * (1 - 2 / s0)

    for k in 1:7
        a[k] = ACOEF[k, 1] + q1 * ACOEF[k, 2] + q2 * ACOEF[k, 3]
        b[k] = BCOEF[k, 1] + q1 * BCOEF[k, 2] + q2 * BCOEF[k, 3]
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        base = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        eT = epsilonij[i, j] / T
        order1 += base * eT
        order2 += base * eT^2
    end

    return (; rhoN, d, dab, z0, z1, z2, z3, mbar=s0,
            a, b, order1, order2)
end

function _c1c2(eta, mbar)
    om = 1 - eta
    q = om * (2 - eta)
    den = 1 +
          mbar * (8eta - 2eta^2) / om^4 +
          (1 - mbar) *
          (20eta - 27eta^2 + 12eta^3 - 2eta^4) / q^2

    c1 = inv(den)
    c2 = -c1^2 * (
        mbar * (-4eta^2 + 20eta + 8) / om^5 +
        (1 - mbar) *
        (2eta^3 + 12eta^2 - 48eta + 40) / q^3
    )
    return c1, c2
end

function _ares(T, rho, x, m, sigma, epsilon, kij)
    rho > 0 || return 0.0
    q = _mixdata(T, rho, x, m, sigma, epsilon, kij)
    z0, z1, z2, eta = q.z0, q.z1, q.z2, q.z3

    0 < eta < 0.999 || return NaN
    om = 1 - eta

    ahs = (
        3z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0

    ahc = q.mbar * ahs
    for i in eachindex(x)
        gii = inv(om) +
              3q.dab[i, i] * z2 / om^2 +
              2(q.dab[i, i] * z2)^2 / om^3
        ahc -= x[i] * (m[i] - 1) * log(gii)
    end

    I1 = 0.0
    I2 = 0.0
    peta = 1.0
    for k in 1:7
        I1 += q.a[k] * peta
        I2 += q.b[k] * peta
        peta *= eta
    end

    c1, _ = _c1c2(eta, q.mbar)
    adisp = -2pi * q.rhoN * I1 * q.order1 -
            pi * q.rhoN * q.mbar * c1 * I2 * q.order2

    return ahc + adisp
end

function _zfactor(T, rho, x, m, sigma, epsilon, kij)
    q = _mixdata(T, rho, x, m, sigma, epsilon, kij)
    z0, z1, z2, eta = q.z0, q.z1, q.z2, q.z3

    0 < eta < ETA_LIMIT || return NaN
    om = 1 - eta

    zhs = q.mbar * (
        eta / om +
        3z1 * z2 / (z0 * om^2) +
        z2^3 * (3 - eta) / (z0 * om^3)
    )

    zhc = 0.0
    for i in eachindex(x)
        dij = q.dab[i, i]
        g = inv(om) +
            3dij * z2 / om^2 +
            2(dij * z2)^2 / om^3
        dg = inv(om^2) +
             3dij * z2 * (1 + eta) / (eta * om^3) +
             (dij * z2 / om^2)^2 * (4 + 2eta) / eta
        zhc += x[i] * (1 - m[i]) * eta * dg / g
    end

    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    peta = 1.0

    for j in 0:6
        I2 += q.b[j + 1] * peta
        d_eta_I1 += q.a[j + 1] * (j + 1) * peta
        d_eta_I2 += q.b[j + 1] * (j + 1) * peta
        peta *= eta
    end

    c1, c2 = _c1c2(eta, q.mbar)
    zdsp = -2pi * q.rhoN * d_eta_I1 * q.order1 -
            pi * q.rhoN * q.order2 * q.mbar *
            (c2 * I2 * eta + c1 * d_eta_I2)

    return 1 + zhs + zhc + zdsp
end

function _pressure_value(T, rho, x, m, sigma, epsilon, kij)
    Z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
    return Z * rho * R * T, Z
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0 ||
        throw(ArgumentError("molar density must be positive and finite"))

    xv, mv, sv, ev, K =
        _validate(T_K, x, m, sigma_A, epsilon_K, kij)

    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    P, Z = _pressure_value(T, rho, xv, mv, sv, ev, K)
    a = _ares(T, rho, xv, mv, sv, ev, K)

    ok = isfinite(P) && isfinite(Z) && isfinite(a) && Z > 0
    return (P_Pa=P, Z=Z, Ares_J_mol=R * T * a, converged=ok)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    d = sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))
    eta_per_rho =
        pi * AVOGADRO * 1e-30 / 6 * sum(x .* m .* d.^3)
    eta_per_rho > 0 || return Float64[]

    loggrid = exp.(range(log(1e-12), log(0.02), length=150))
    lingrid = collect(range(0.02, ETA_LIMIT, length=360))
    grid = sort!(unique(vcat(loggrid, lingrid)))
    roots = Float64[]

    eta_prev = grid[1]
    rho_prev = eta_prev / eta_per_rho
    pprev, _ =
        _pressure_value(T, rho_prev, x, m, sigma, epsilon, kij)
    fprev = pprev - P

    for idx in 2:length(grid)
        eta_now = grid[idx]
        rho_now = eta_now / eta_per_rho
        pnow, _ =
            _pressure_value(T, rho_now, x, m, sigma, epsilon, kij)
        fnow = pnow - P

        if isfinite(fprev) && isfinite(fnow) &&
           (fprev == 0 || fnow == 0 || signbit(fprev) != signbit(fnow))
            lo, hi = eta_prev, eta_now
            flo = fprev

            for _ in 1:90
                mid = (lo + hi) / 2
                pmid, _ =
                    _pressure_value(T, mid / eta_per_rho,
                                    x, m, sigma, epsilon, kij)
                fm = pmid - P

                if !isfinite(fm)
                    hi = mid
                elseif abs(fm) <= max(1e-7, 1e-12P)
                    lo = hi = mid
                    break
                elseif signbit(fm) == signbit(flo)
                    lo = mid
                    flo = fm
                else
                    hi = mid
                end
            end

            root = ((lo + hi) / 2) / eta_per_rho
            if isempty(roots) ||
               abs(root - roots[end]) > 1e-7 * max(root, 1.0)
                push!(roots, root)
            end
        end

        eta_prev = eta_now
        fprev = fnow
    end

    return roots
end

function _choose_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false, 0

    if phase == "vapor"
        return first(roots), true, length(roots)
    elseif phase == "liquid"
        return last(roots), true, length(roots)
    end

    best = roots[1]
    bestg = Inf

    for rho in roots
        Z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
        a = _ares(T, rho, x, m, sigma, epsilon, kij)
        if isfinite(Z) && Z > 0 && isfinite(a)
            g = log(rho) + a + Z - 1
            if g < bestg
                bestg = g
                best = rho
            end
        end
    end

    return best, isfinite(bestg), length(roots)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z, a)
    n = length(x)
    dadx = zeros(n)

    for k in 1:n
        h = 1e-6 * max(1.0, abs(x[k]))
        xp = copy(x)
        xm = copy(x)
        xp[k] += h
        xm[k] -= h

        ap = _ares(T, rho, xp, m, sigma, epsilon, kij)
        am = _ares(T, rho, xm, m, sigma, epsilon, kij)
        dadx[k] = (ap - am) / (2h)
    end

    correction = sum(x .* dadx)
    return [
        a + Z - 1 + dadx[k] - correction - log(Z)
        for k in 1:n
    ]
end

function _phase_properties(T, P, x, m, sigma, epsilon, kij, phase)
    rho, ok, nr =
        _choose_density(T, P, x, m, sigma, epsilon, kij, phase)

    if !ok
        return (rho=NaN, Z=NaN, a=NaN,
                lnphi=fill(NaN, length(x)),
                converged=false, roots=nr)
    end

    pcalc, Z =
        _pressure_value(T, rho, x, m, sigma, epsilon, kij)
    a = _ares(T, rho, x, m, sigma, epsilon, kij)

    good = isfinite(Z) && Z > 0 && isfinite(a) &&
           abs(pcalc - P) <= max(1e-3, 1e-8P)

    lp = good ?
         _lnphi(T, rho, x, m, sigma, epsilon, kij, Z, a) :
         fill(NaN, length(x))

    good &= all(isfinite, lp)

    return (rho=rho, Z=Z, a=a, lnphi=lp,
            converged=good, roots=nr)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    xv, mv, sv, ev, K =
        _validate(T_K, x, m, sigma_A, epsilon_K, kij;
                  pressure=P_Pa, mw=molar_mass_g_mol)
    wv = Float64.(collect(molar_mass_g_mol))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    T = Float64(T_K)
    P = Float64(P_Pa)
    st = _phase_properties(T, P, xv, mv, sv, ev, K, ph)

    if !st.converged
        return (
            rho_mol_m3=NaN,
            mass_density_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            phi=fill(NaN, length(xv)),
            lnphi=fill(NaN, length(xv)),
            converged=false
        )
    end

    h = 1e-4 * T
    am2 = _ares(T - 2h, st.rho, xv, mv, sv, ev, K)
    am1 = _ares(T - h, st.rho, xv, mv, sv, ev, K)
    ap1 = _ares(T + h, st.rho, xv, mv, sv, ev, K)
    ap2 = _ares(T + 2h, st.rho, xv, mv, sv, ev, K)
    dadt = (am2 - 8am1 + 8ap1 - ap2) / (12h)

    Hres = R * T * (-T * dadt + st.Z - 1)

    # The supplied reference convention reports the residual entropy
    # evaluated at the specified density and temperature:
    # s_res(v,T)/R = -T*(∂a_res/∂T)_rho,x - a_res.
    # The additional ln(Z) conversion of eq. A.47 is therefore not
    # included in this returned field.
    Sres = R * (-T * dadt - st.a)

    phi = exp.(st.lnphi)
    mass_density = st.rho * sum(xv .* wv) / 1000

    good = isfinite(Hres) &&
           isfinite(Sres) &&
           isfinite(mass_density) &&
           all(isfinite, phi)

    return (
        rho_mol_m3=st.rho,
        mass_density_kg_m3=mass_density,
        Z=st.Z,
        Ares_J_mol=R * T * st.a,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        phi=phi,
        lnphi=st.lnphi,
        converged=good
    )
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij, yguess)
    liquid =
        _phase_properties(T, P, x, m, sigma, epsilon, kij, "liquid")

    liquid.converged ||
        return (
            f=NaN,
            y=copy(yguess),
            liquid=liquid,
            vapor=liquid,
            converged=false
        )

    y = copy(yguess)
    y ./= sum(y)
    vapor = liquid
    S = NaN
    settled = false

    for _ in 1:100
        vapor =
            _phase_properties(T, P, y, m, sigma, epsilon, kij, "vapor")
        vapor.converged || break

        Kval = exp.(liquid.lnphi .- vapor.lnphi)
        terms = x .* Kval
        S = sum(terms)
        isfinite(S) && S > 0 || break

        yn = terms ./ S
        dy = maximum(abs.(yn .- y))
        y .= 0.5 .* y .+ 0.5 .* yn
        y ./= sum(y)

        if dy < 2e-10
            settled = true
            vapor =
                _phase_properties(T, P, y, m, sigma, epsilon, kij,
                                  "vapor")
            if vapor.converged
                Kval = exp.(liquid.lnphi .- vapor.lnphi)
                S = sum(x .* Kval)
            end
            break
        end
    end

    distinct =
        vapor.converged && liquid.rho > 1.05 * vapor.rho

    return (
        f=(settled && distinct ? log(S) : NaN),
        y=y,
        liquid=liquid,
        vapor=vapor,
        converged=settled && distinct && isfinite(S)
    )
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    xv, mv, sv, ev, K =
        _validate(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                  mw=molar_mass_g_mol)

    length(xv) == 2 ||
        throw(ArgumentError(
            "bubble_point requires exactly two components"
        ))
    all(v -> v > 0, xv) ||
        throw(ArgumentError(
            "binary bubble compositions must be strictly positive"
        ))

    T = Float64(T_K)
    initial_y = copy(xv)
    records = NamedTuple[]
    pressures = exp.(range(log(1e3), log(2e8), length=110))

    for P in pressures
        trial =
            _bubble_residual(T, P, xv, mv, sv, ev, K, initial_y)
        if trial.converged
            push!(records,
                  (P=P, f=trial.f, y=copy(trial.y), trial=trial))
            initial_y = trial.y
        end
    end

    bracket = nothing
    for i in 1:max(0, length(records) - 1)
        a = records[i]
        b = records[i + 1]
        if a.f == 0 || b.f == 0 ||
           signbit(a.f) != signbit(b.f)
            bracket = (a, b)
            break
        end
    end

    if bracket === nothing
        return (
            P_Pa=NaN,
            y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    left, right = bracket

    if left.f == 0
        result = left.trial
        Psol = left.P
    elseif right.f == 0
        result = right.trial
        Psol = right.P
    else
        result = left.trial
        Psol = left.P

        for _ in 1:70
            Pmid = sqrt(left.P * right.P)
            ymid = (left.y .+ right.y) ./ 2

            midtrial =
                _bubble_residual(T, Pmid, xv, mv, sv, ev, K, ymid)

            if !midtrial.converged
                Pmid = (left.P + right.P) / 2
                midtrial =
                    _bubble_residual(T, Pmid, xv, mv, sv, ev, K,
                                     left.y)
            end

            midtrial.converged || break
            mid = (
                P=Pmid,
                f=midtrial.f,
                y=copy(midtrial.y),
                trial=midtrial
            )

            result = midtrial
            Psol = Pmid

            if abs(mid.f) < 2e-10 ||
               abs(right.P - left.P) / Pmid < 2e-10
                break
            elseif signbit(mid.f) == signbit(left.f)
                left = mid
            else
                right = mid
            end
        end
    end

    ok = result.converged &&
         isfinite(Psol) &&
         Psol > 0 &&
         abs(result.f) < 2e-7 &&
         result.liquid.rho > result.vapor.rho > 0

    return (
        P_Pa=Psol,
        y_vapor=result.y ./ sum(result.y),
        rho_liquid_mol_m3=result.liquid.rho,
        rho_vapor_mol_m3=result.vapor.rho,
        converged=ok
    )
end

end