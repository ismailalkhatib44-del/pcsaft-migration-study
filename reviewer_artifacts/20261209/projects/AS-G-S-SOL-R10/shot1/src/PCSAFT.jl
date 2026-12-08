module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.74045

# Rows correspond to powers 0:6. Columns are the 0, 1, and 2
# chain-length coefficients of Gross and Sadowski (2001).
const ACOEF = [
     0.91056314451539   -0.30840169182720   -0.09061483509767;
     0.63612814494991    0.18605311591713    0.45278428063920;
     2.68613478913903   -2.50300472586548    0.59627007280101;
   -26.5473624914884    21.4197936296668    -1.72418291311787;
    97.7592087835073   -65.2558853303492    -4.13021125311661;
  -159.591540865600     83.3186804808856    13.7766318697211;
    91.2977740839123   -33.7469229297323    -8.67284703679646
]

const BCOEF = [
     0.72409469413165    -0.57554980753450     0.09768831158356;
     2.23827918609380     0.69950955214436    -0.25575749816100;
    -4.00258494846342     3.89256733895307    -9.15585615297321;
   -21.0035768148465    -17.2154716477721     20.6420759743972;
    26.8556413626615    192.672264465249     -38.8044300520629;
   206.551338406619    -161.826461648765      93.6267740770146;
  -355.602356122080    -165.207693455561     -29.6669055851473
]

function _vectors(x, m, sigma_A, epsilon_K)
    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mv) == n || throw(DimensionMismatch("m and x lengths differ"))
    length(sv) == n || throw(DimensionMismatch("sigma_A and x lengths differ"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K and x lengths differ"))
    all(isfinite, xv) || throw(ArgumentError("composition must be finite"))
    all(isfinite, mv) || throw(ArgumentError("m must be finite"))
    all(isfinite, sv) || throw(ArgumentError("sigma_A must be finite"))
    all(isfinite, ev) || throw(ArgumentError("epsilon_K must be finite"))
    all(v -> v >= 0.0, xv) || throw(ArgumentError("composition cannot be negative"))
    all(v -> v > 0.0, mv) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ev) || throw(ArgumentError("epsilon_K must be positive"))

    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    xv ./= sx
    return xv, mv, sv, ev
end

function _matrix(kij, n)
    K = Float64.(collect(kij))
    ndims(K) == 2 || throw(DimensionMismatch("kij must be a matrix"))
    size(K) == (n, n) || throw(DimensionMismatch("kij must be $n by $n"))
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(K .- transpose(K))) <= 1e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(K[i, i]) <= 1e-10, 1:n) ||
        throw(ArgumentError("kij diagonal must be zero"))
    return K
end

function _mass_vector(molar_mass_g_mol, n)
    M = Float64.(collect(molar_mass_g_mol))
    length(M) == n || throw(DimensionMismatch("molar-mass and x lengths differ"))
    all(isfinite, M) || throw(ArgumentError("molar masses must be finite"))
    all(v -> v > 0.0, M) || throw(ArgumentError("molar masses must be positive"))
    return M
end

function _parameters(T, x, m, sigma, epsilon, kij)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    n = length(x)
    sigmaij = Matrix{Float64}(undef, n, n)
    epsilonij = Matrix{Float64}(undef, n, n)

    for i in 1:n, j in 1:n
        sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsilonij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
    end

    mbar = sum(x .* m)
    q1 = 1.0 - 1.0 / mbar
    q2 = q1 * (1.0 - 2.0 / mbar)
    a = ACOEF[:, 1] .+ q1 .* ACOEF[:, 2] .+ q2 .* ACOEF[:, 3]
    b = BCOEF[:, 1] .+ q1 .* BCOEF[:, 2] .+ q2 .* BCOEF[:, 3]

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        w = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        et = epsilonij[i, j] / T
        order1 += w * et
        order2 += w * et^2
    end

    return d, sigmaij, epsilonij, mbar, a, b, order1, order2
end

function _thermo(T, rho_mol, x, m, sigma, epsilon, kij)
    d, sigmaij, epsilonij, mbar, ac, bc, order1, order2 =
        _parameters(T, x, m, sigma, epsilon, kij)

    rhoN = rho_mol * N_A * 1e-30
    zeta = zeros(Float64, 4)
    for q in 0:3
        zeta[q + 1] = (pi / 6.0) * rhoN * sum(x .* m .* (d .^ q))
    end
    z0, z1, z2, eta = zeta
    if !(rhoN > 0.0 && eta > 0.0 && eta < ETA_MAX)
        return nothing
    end

    om = 1.0 - eta
    gij = Matrix{Float64}(undef, length(x), length(x))
    dgij = similar(gij)

    for i in eachindex(x), j in eachindex(x)
        dab = d[i] * d[j] / (d[i] + d[j])
        gij[i, j] = 1.0 / om +
                    3.0 * dab * z2 / om^2 +
                    2.0 * (dab * z2)^2 / om^3
        dgij[i, j] = 1.0 / om^2 +
                     3.0 * dab * z2 * (1.0 + eta) / (eta * om^3) +
                     (dab * z2 / om^2)^2 * (4.0 + 2.0 * eta) / eta
    end

    ahs_segment = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs_segment
    for i in eachindex(x)
        ahc -= x[i] * (m[i] - 1.0) * log(gij[i, i])
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    for j in 0:6
        p = eta^j
        I1 += ac[j + 1] * p
        I2 += bc[j + 1] * p
        d_eta_I1 += ac[j + 1] * (j + 1) * p
        d_eta_I2 += bc[j + 1] * (j + 1) * p
    end

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
           (1.0 - mbar) *
           (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
           ((om * (2.0 - eta))^2)
    C1 = 1.0 / cden
    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((om * (2.0 - eta))^3)
    )

    adisp = -2.0 * pi * rhoN * I1 * order1 -
            pi * rhoN * mbar * C1 * I2 * order2
    ares = ahc + adisp

    Zhs = mbar * (
        eta / om +
        3.0 * z1 * z2 / (z0 * om^2) +
        z2^3 * (3.0 - eta) / (z0 * om^3)
    )

    Zhc = 0.0
    for i in eachindex(x)
        Zhc += x[i] * (1.0 - m[i]) * eta * dgij[i, i] / gij[i, i]
    end

    Zdisp = -2.0 * pi * rhoN * d_eta_I1 * order1 -
            pi * rhoN * order2 * mbar *
            (C2 * I2 * eta + C1 * d_eta_I2)

    Z = 1.0 + Zhs + Zhc + Zdisp
    P = Z * rho_mol * R * T

    if !(isfinite(ares) && isfinite(Z) && isfinite(P))
        return nothing
    end

    return (
        P=P,
        Z=Z,
        ares=ares,
        eta=eta,
        rho_number_A3=rhoN,
        gij=gij
    )
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    volume_sum = sum(x .* m .* d.^3)
    rhoN = 6.0 * eta / (pi * volume_sum)
    return rhoN * 1e30 / N_A
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    lo = 10.0 .^ collect(range(-12.0, log10(0.02), length=150))
    hi = collect(range(0.02, ETA_MAX - 1e-7, length=520))
    grid = vcat(lo, hi[2:end])
    roots_eta = Float64[]

    last_eta = NaN
    last_f = NaN
    have_last = false

    for eta in grid
        rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
        th = _thermo(T, rho, x, m, sigma, epsilon, kij)
        f = th === nothing ? NaN : th.P - P

        if isfinite(f)
            if f == 0.0
                push!(roots_eta, eta)
            elseif have_last && ((f < 0.0) != (last_f < 0.0))
                aeta, beta = last_eta, eta
                fa, fb = last_f, f
                for iteration in 1:90
                    mid = 0.5 * (aeta + beta)
                    rmid = _rho_from_eta(T, mid, x, m, sigma, epsilon)
                    tm = _thermo(T, rmid, x, m, sigma, epsilon, kij)
                    fm = tm === nothing ? NaN : tm.P - P
                    if !isfinite(fm)
                        beta = mid
                        continue
                    end
                    if abs(fm) <= max(1e-9 * P, 1e-5) ||
                       abs(beta - aeta) <= 2e-13 * max(mid, 1e-8)
                        aeta = beta = mid
                        break
                    elseif (fm < 0.0) == (fa < 0.0)
                        aeta, fa = mid, fm
                    else
                        beta, fb = mid, fm
                    end
                end
                push!(roots_eta, 0.5 * (aeta + beta))
            end
            last_eta, last_f, have_last = eta, f, true
        else
            have_last = false
        end
    end

    sort!(roots_eta)
    unique_eta = Float64[]
    for eta in roots_eta
        if isempty(unique_eta) ||
           abs(eta - unique_eta[end]) > 1e-7 * max(eta, 1e-6)
            push!(unique_eta, eta)
        end
    end
    return [_rho_from_eta(T, eta, x, m, sigma, epsilon)
            for eta in unique_eta]
end

function _select_density(T, roots, x, m, sigma, epsilon, kij, phase)
    isempty(roots) && return nothing
    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    elseif phase == "stable"
        best_rho = first(roots)
        best_g = Inf
        for rho in roots
            th = _thermo(T, rho, x, m, sigma, epsilon, kij)
            if th !== nothing && th.Z > 0.0
                gres = th.ares + th.Z - 1.0 - log(th.Z)
                if gres < best_g
                    best_g = gres
                    best_rho = rho
                end
            end
        end
        return best_rho
    end
    throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1e-3, 1e-3 * T)
    h = min(h, 0.2 * T)
    f1 = _thermo(T - 2h, rho, x, m, sigma, epsilon, kij)
    f2 = _thermo(T - h, rho, x, m, sigma, epsilon, kij)
    f3 = _thermo(T + h, rho, x, m, sigma, epsilon, kij)
    f4 = _thermo(T + 2h, rho, x, m, sigma, epsilon, kij)
    any(v -> v === nothing, (f1, f2, f3, f4)) && return NaN
    return (f1.ares - 8.0*f2.ares + 8.0*f3.ares - f4.ares) / (12.0*h)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    ncomp = length(x)
    result = Vector{Float64}(undef, ncomp)
    rho0 = rho

    function total_residual(nvec)
        nt = sum(nvec)
        nt > 0.0 || return NaN
        any(v -> v < 0.0, nvec) && return NaN
        xx = nvec ./ nt
        th = _thermo(T, rho0 * nt, xx, m, sigma, epsilon, kij)
        th === nothing && return NaN
        return nt * th.ares
    end

    n0 = copy(x)
    f0 = total_residual(n0)

    for k in 1:ncomp
        if n0[k] > 5e-5
            h = 1e-5
            nm2 = copy(n0); nm2[k] -= 2h
            nm1 = copy(n0); nm1[k] -= h
            np1 = copy(n0); np1[k] += h
            np2 = copy(n0); np2[k] += 2h
            mu = (total_residual(nm2) -
                  8.0*total_residual(nm1) +
                  8.0*total_residual(np1) -
                  total_residual(np2)) / (12.0*h)
        else
            h = 2e-6
            n1 = copy(n0); n1[k] += h
            n2 = copy(n0); n2[k] += 2h
            n3 = copy(n0); n3[k] += 3h
            n4 = copy(n0); n4[k] += 4h
            mu = (-25.0*f0 +
                  48.0*total_residual(n1) -
                  36.0*total_residual(n2) +
                  16.0*total_residual(n3) -
                  3.0*total_residual(n4)) / (12.0*h)
        end
        result[k] = mu - log(Z)
    end
    return result
end

function _failed_state(n)
    return (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        converged=false
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a prescribed molar density. Inputs and
outputs are SI except for `sigma_A`, which is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive"))
    isfinite(rho) && rho > 0.0 || throw(ArgumentError("density must be positive"))
    xv, mv, sv, ev = _vectors(x, m, sigma_A, epsilon_K)
    K = _matrix(kij, length(xv))
    th = _thermo(T, rho, xv, mv, sv, ev, K)

    if th === nothing || !(th.P > 0.0)
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    end

    return (
        P_Pa=th.P,
        Z=th.Z,
        Ares_J_mol=th.ares * R * T,
        converged=true
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive"))
    isfinite(P) && P > 0.0 || throw(ArgumentError("pressure must be positive"))

    xv, mv, sv, ev = _vectors(x, m, sigma_A, epsilon_K)
    n = length(xv)
    K = _matrix(kij, n)
    M = _mass_vector(molar_mass_g_mol, n)
    phase_string = lowercase(string(phase))
    phase_string in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("invalid phase selection"))

    roots = _density_roots(T, P, xv, mv, sv, ev, K)
    rho = _select_density(T, roots, xv, mv, sv, ev, K, phase_string)
    rho === nothing && return _failed_state(n)

    th = _thermo(T, rho, xv, mv, sv, ev, K)
    th === nothing && return _failed_state(n)
    pressure_ok = abs(th.P - P) <= max(2e-7 * P, 0.1)
    th.Z > 0.0 || return _failed_state(n)

    dadt = _temperature_derivative(T, rho, xv, mv, sv, ev, K)
    isfinite(dadt) || return _failed_state(n)

    hres_RT = -T * dadt + th.Z - 1.0
    sres_R = -T * dadt - th.ares + log(th.Z)
    lnphi = _lnphi(T, rho, xv, mv, sv, ev, K, th.Z)
    all(isfinite, lnphi) || return _failed_state(n)

    mean_M_kg_mol = sum(xv .* M) / 1000.0
    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * mean_M_kg_mol,
        Z=th.Z,
        Ares_J_mol=th.ares * R * T,
        Hres_J_mol=hres_RT * R * T,
        Sres_J_mol_K=sres_R * R,
        lnphi=lnphi,
        phi=exp.(clamp.(lnphi, -700.0, 700.0)),
        converged=pressure_ok
    )
end

function _phase_basic(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    rho = _select_density(T, roots, x, m, sigma, epsilon, kij, phase)
    rho === nothing && return nothing
    th = _thermo(T, rho, x, m, sigma, epsilon, kij)
    th === nothing && return nothing
    th.Z > 0.0 || return nothing
    lp = _lnphi(T, rho, x, m, sigma, epsilon, kij, th.Z)
    all(isfinite, lp) || return nothing
    return (rho=rho, lnphi=lp, roots=roots, Z=th.Z)
end

function _pure_psat(T, m, sigma, epsilon)
    x = [1.0]
    K = zeros(1, 1)

    function residual(P)
        roots = _density_roots(T, P, x, m, sigma, epsilon, K)
        length(roots) >= 2 || return nothing
        rv, rl = first(roots), last(roots)
        tv = _thermo(T, rv, x, m, sigma, epsilon, K)
        tl = _thermo(T, rl, x, m, sigma, epsilon, K)
        (tv === nothing || tl === nothing || tv.Z <= 0.0 || tl.Z <= 0.0) &&
            return nothing
        lv = _lnphi(T, rv, x, m, sigma, epsilon, K, tv.Z)[1]
        ll = _lnphi(T, rl, x, m, sigma, epsilon, K, tl.Z)[1]
        return ll - lv
    end

    pressures = 10.0 .^ collect(range(0.0, 9.0, length=90))
    lastP = NaN
    lastR = NaN
    have = false

    for P in pressures
        r = residual(P)
        r === nothing && continue
        if abs(r) < 1e-8
            return P
        end
        if have && ((r < 0.0) != (lastR < 0.0))
            lo, hi = lastP, P
            flo, fhi = lastR, r
            for iteration in 1:60
                mid = sqrt(lo * hi)
                fm = residual(mid)
                fm === nothing && break
                if abs(fm) < 1e-9
                    return mid
                elseif (fm < 0.0) == (flo < 0.0)
                    lo, flo = mid, fm
                else
                    hi, fhi = mid, fm
                end
            end
            return sqrt(lo * hi)
        end
        lastP, lastR, have = P, r, true
    end
    return nothing
end

function _bubble_failure()
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by enforcing equality of each
component fugacity in the liquid and vapor phases.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive"))

    x, mv, sv, ev = _vectors(x_liquid, m, sigma_A, epsilon_K)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    K = _matrix(kij, 2)
    _mass_vector(molar_mass_g_mol, 2)

    active = findall(v -> v > 1e-12, x)
    if length(active) == 1
        k = active[1]
        ps = _pure_psat(T, [mv[k]], [sv[k]], [ev[k]])
        ps === nothing && return _bubble_failure()
        roots = _density_roots(T, ps, x, mv, sv, ev, K)
        length(roots) >= 2 || return _bubble_failure()
        return (
            P_Pa=ps,
            y_vapor=copy(x),
            rho_liquid_mol_m3=last(roots),
            rho_vapor_mol_m3=first(roots),
            converged=true
        )
    end

    psat = Vector{Union{Nothing,Float64}}(undef, 2)
    for i in 1:2
        psat[i] = _pure_psat(T, [mv[i]], [sv[i]], [ev[i]])
    end

    estimates = [
        psat[i] === nothing ? 1.0e6 : Float64(psat[i])
        for i in 1:2
    ]
    P0 = clamp(sum(x .* estimates), 10.0, 1.0e9)
    y0 = x .* estimates
    y0 ./= sum(y0)
    y0 .= clamp.(y0, 1e-8, 1.0 - 1e-8)
    y0 ./= sum(y0)

    u = [log(P0), log(y0[1] / y0[2])]

    function residual(uv)
        P = exp(clamp(uv[1], log(1.0), log(1.0e10)))
        y1 = 1.0 / (1.0 + exp(-clamp(uv[2], -35.0, 35.0)))
        y = [y1, 1.0 - y1]

        liquid = _phase_basic(T, P, x, mv, sv, ev, K, "liquid")
        vapor = _phase_basic(T, P, y, mv, sv, ev, K, "vapor")
        (liquid === nothing || vapor === nothing) && return nothing

        r = [
            log(x[i]) + liquid.lnphi[i] -
            log(y[i]) - vapor.lnphi[i] for i in 1:2
        ]
        all(isfinite, r) || return nothing
        return (r=r, P=P, y=y, liquid=liquid, vapor=vapor)
    end

    best = residual(u)
    bestnorm = best === nothing ? Inf : maximum(abs.(best.r))

    for iteration in 1:60
        cur = residual(u)
        cur === nothing && break
        nr = maximum(abs.(cur.r))
        if nr < bestnorm
            best, bestnorm = cur, nr
        end
        if nr < 2e-8 && cur.liquid.rho > 1.01 * cur.vapor.rho
            return (
                P_Pa=cur.P,
                y_vapor=cur.y,
                rho_liquid_mol_m3=cur.liquid.rho,
                rho_vapor_mol_m3=cur.vapor.rho,
                converged=true
            )
        end

        h1 = 2e-5
        h2 = 2e-5
        c1 = residual([u[1] + h1, u[2]])
        c2 = residual([u[1], u[2] + h2])
        (c1 === nothing || c2 === nothing) && break

        J11 = (c1.r[1] - cur.r[1]) / h1
        J21 = (c1.r[2] - cur.r[2]) / h1
        J12 = (c2.r[1] - cur.r[1]) / h2
        J22 = (c2.r[2] - cur.r[2]) / h2
        detJ = J11 * J22 - J12 * J21
        (!isfinite(detJ) || abs(detJ) < 1e-12) && break

        du1 = (-J22 * cur.r[1] + J12 * cur.r[2]) / detJ
        du2 = ( J21 * cur.r[1] - J11 * cur.r[2]) / detJ
        stepnorm = max(abs(du1), abs(du2))
        if stepnorm > 2.0
            du1 *= 2.0 / stepnorm
            du2 *= 2.0 / stepnorm
        end

        accepted = false
        alpha = 1.0
        for trial in 1:12
            candidate_u = [
                clamp(u[1] + alpha * du1, log(1.0), log(1.0e10)),
                clamp(u[2] + alpha * du2, -35.0, 35.0)
            ]
            candidate = residual(candidate_u)
            if candidate !== nothing &&
               maximum(abs.(candidate.r)) < nr
                u = candidate_u
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || break
    end

    if best !== nothing &&
       bestnorm < 1e-6 &&
       best.liquid.rho > 1.01 * best.vapor.rho
        return (
            P_Pa=best.P,
            y_vapor=best.y,
            rho_liquid_mol_m3=best.liquid.rho,
            rho_vapor_mol_m3=best.vapor.rho,
            converged=true
        )
    end
    return _bubble_failure()
end

end