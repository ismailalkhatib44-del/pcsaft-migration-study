module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const k_B = R / N_A
const ANGSTROM3_TO_M3 = 1.0e-30
const ETA_MAX = 0.7404

const ACOEF = [
     0.9105631445   -0.3084016918   -0.0906148351
     0.6361281449    0.1860531159    0.4527842806
     2.6861347891   -2.5030047259    0.5962700728
   -26.547362491    21.419793629   -1.7241829131
    97.759208784   -65.255885330   -4.1302112531
  -159.59154087     83.318680481   13.776631870
    91.297774084   -33.746922930   -8.6728470368
]

const BCOEF = [
     0.7240946941   -0.5755498075    0.0976883116
     2.2382791861    0.6995095521   -0.2557574982
    -4.0025849485    3.8925673390   -9.1558561530
   -21.003576815   -17.215471648   20.642075974
    26.855641363   192.67226447   -38.804430052
   206.55133841   -161.82646165    93.626774077
  -355.60235612   -165.20769346   -29.666905585
]

_isfinite_vector(v) = all(isfinite, v)

function _prepare(T_K, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij;
                  require_mass::Bool=false)
    T = Float64(T_K)
    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma_A))
    ee = Float64.(collect(epsilon_K))
    masses = Float64.(collect(molar_mass_g_mol))
    kk = Matrix{Float64}(kij)

    n = length(xx)
    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n || throw(ArgumentError("m has the wrong length"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    (!require_mass || length(masses) == n) ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    size(kk) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))

    T > 0.0 && isfinite(T) || throw(ArgumentError("temperature must be finite and positive"))
    _isfinite_vector(xx) && all(xx .>= 0.0) ||
        throw(ArgumentError("composition must be finite and nonnegative"))
    sumx = sum(xx)
    sumx > 0.0 || throw(ArgumentError("composition must contain a positive amount"))
    xx ./= sumx

    _isfinite_vector(mm) && all(mm .> 0.0) ||
        throw(ArgumentError("segment numbers must be finite and positive"))
    _isfinite_vector(ss) && all(ss .> 0.0) ||
        throw(ArgumentError("segment diameters must be finite and positive"))
    _isfinite_vector(ee) && all(ee .> 0.0) ||
        throw(ArgumentError("segment energies must be finite and positive"))
    if require_mass
        _isfinite_vector(masses) && all(masses .> 0.0) ||
            throw(ArgumentError("molar masses must be finite and positive"))
    end
    _isfinite_vector(kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in i+1:n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return T, xx, mm, ss, ee, masses, kk
end

function _core(T, rho_mol_m3, x, m, sigma, epsilon, kij;
               composition_derivatives::Bool=false)
    rho_mol_m3 > 0.0 && isfinite(rho_mol_m3) ||
        return nothing

    n = length(x)
    mbar = dot(x, m)
    mbar > 0.0 || return nothing

    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    all(d .> 0.0) || return nothing

    rho_number_A3 = rho_mol_m3 * N_A * ANGSTROM3_TO_M3
    moments = zeros(4)
    for q in 0:3
        moments[q + 1] = sum(x .* m .* d.^q)
    end

    eta = (pi / 6.0) * rho_number_A3 * moments[4]
    (eta > 0.0 && eta < 0.95) || return nothing

    zeta = (pi / 6.0) .* rho_number_A3 .* moments
    z0, z1, z2, z3 = zeta

    z0 > 0.0 || return nothing
    one_minus_z3 = 1.0 - z3
    one_minus_z3 > 0.0 || return nothing

    z_hs = z3 / one_minus_z3 +
           3.0 * z1 * z2 / z0 / one_minus_z3^2 +
           (3.0 - z3) * z2^3 / z0 / one_minus_z3^3

    gii = zeros(n)
    rho_dgii = zeros(n)
    for i in 1:n
        di2 = d[i] / 2.0
        gii[i] = 1.0 / one_minus_z3 +
                  di2 * 3.0 * z2 / one_minus_z3^2 +
                  di2^2 * 2.0 * z2^2 / one_minus_z3^3
        rho_dgii[i] = z3 / one_minus_z3^2 +
                      di2 * (3.0 * z2 / one_minus_z3^2 +
                             6.0 * z2 * z3 / one_minus_z3^3) +
                      di2^2 * (4.0 * z2^2 / one_minus_z3^3 +
                               6.0 * z2^2 * z3 / one_minus_z3^4)
    end

    z_hc = mbar * z_hs -
           sum(x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i] for i in 1:n)

    c1den = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4 +
            (1.0 - mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            ((1.0 - eta)^2 * (2.0 - eta)^2)
    c1den != 0.0 || return nothing
    c1 = 1.0 / c1den

    sigma_ij = zeros(n, n)
    epsilon_ij = zeros(n, n)
    for i in 1:n, j in 1:n
        sigma_ij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsilon_ij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
    end

    ai = zeros(7)
    bi = zeros(7)
    q1 = (mbar - 1.0) / mbar
    q2 = (mbar - 2.0) / mbar
    for j in 1:7
        ai[j] = ACOEF[j, 1] + q1 * ACOEF[j, 2] + q1 * q2 * ACOEF[j, 3]
        bi[j] = BCOEF[j, 1] + q1 * BCOEF[j, 2] + q1 * q2 * BCOEF[j, 3]
    end

    i1 = sum(ai[j] * eta^(j - 1) for j in 1:7)
    i2 = sum(bi[j] * eta^(j - 1) for j in 1:7)
    deta_i1 = sum(j * ai[j] * eta^(j - 1) for j in 1:7)
    deta_i2 = sum(j * bi[j] * eta^(j - 1) for j in 1:7)

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta)^3 * (2.0 - eta)^3)
    )

    moment_e1 = 0.0
    moment_e2 = 0.0
    for i in 1:n, j in 1:n
        eover = epsilon_ij[i, j] / T
        factor = x[i] * x[j] * m[i] * m[j] * sigma_ij[i, j]^3
        moment_e1 += factor * eover
        moment_e2 += factor * eover^2
    end

    z_disp = -2.0 * pi * rho_number_A3 * deta_i1 * moment_e1 -
             pi * rho_number_A3 * mbar *
             (c1 * deta_i2 + c2 * eta * i2) * moment_e2

    z = 1.0 + z_hc + z_disp
    isfinite(z) || return nothing

    a_hs = (
        3.0 * z1 * z2 / one_minus_z3 +
        z2^3 / z3 / one_minus_z3^2 +
        (z2^3 / z3^2 - z0) * log(one_minus_z3)
    ) / z0

    a_hc = mbar * a_hs -
           sum(x[i] * (m[i] - 1.0) * log(gii[i]) for i in 1:n)

    a_disp = -2.0 * pi * rho_number_A3 * i1 * moment_e1 -
             pi * rho_number_A3 * mbar * c1 * i2 * moment_e2

    a_red = a_hc + a_disp
    pressure = z * R * T * rho_mol_m3
    ares = R * T * a_red

    da = zeros(n)
    if composition_derivatives
        for k in 1:n
            h = min(1.0e-5, max(1.0e-8, 1.0e-4 * max(abs(x[k]), 1.0e-4)))
            xp = copy(x)
            xm = copy(x)
            xp[k] += h
            xm[k] -= h
            cp = _core(T, rho_mol_m3, xp, m, sigma, epsilon, kij;
                       composition_derivatives=false)
            cm = _core(T, rho_mol_m3, xm, m, sigma, epsilon, kij;
                       composition_derivatives=false)
            (cp === nothing || cm === nothing) && return nothing
            da[k] = (cp.a_red - cm.a_red) / (2.0 * h)
        end
    end

    lnphi = zeros(n)
    if composition_derivatives
        weighted_da = dot(x, da)
        mu_red = a_red .+ (z - 1.0) .+ da .- weighted_da
        z > 0.0 || return nothing
        lnphi .= mu_red .- log(z)
    end

    return (
        pressure=pressure,
        rho_mol_m3=rho_mol_m3,
        rho_number_A3=rho_number_A3,
        eta=eta,
        Z=z,
        a_red=a_red,
        Ares_J_mol=ares,
        lnphi=lnphi,
        phi=exp.(lnphi)
    )
end

function _density_from_eta(T, eta, x, m, sigma, epsilon, kij)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    moment3 = sum(x .* m .* d.^3)
    moment3 > 0.0 || return nothing
    rho_number_A3 = 6.0 * eta / (pi * moment3)
    rho_number_A3 * 1.0e30 / N_A
end

function _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
    rho = _density_from_eta(T, eta, x, m, sigma, epsilon, kij)
    rho === nothing && return NaN
    c = _core(T, rho, x, m, sigma, epsilon, kij;
              composition_derivatives=false)
    c === nothing ? NaN : c.pressure
end

function _roots(T, P, x, m, sigma, epsilon, kij)
    grid = collect(10.0 .^ range(log10(1.0e-10), log10(ETA_MAX), length=700))
    vals = [_pressure_at_eta(T, η, x, m, sigma, epsilon, kij) - P for η in grid]
    roots = Float64[]

    for i in 1:length(grid)-1
        fa, fb = vals[i], vals[i + 1]
        (isfinite(fa) && isfinite(fb)) || continue

        if fa == 0.0
            push!(roots, grid[i])
        elseif fa * fb < 0.0
            lo, hi = grid[i], grid[i + 1]
            flo = fa
            for _ in 1:100
                mid = 0.5 * (lo + hi)
                fm = _pressure_at_eta(T, mid, x, m, sigma, epsilon, kij) - P
                if !isfinite(fm)
                    break
                end
                if abs(fm) / P < 1.0e-11 || abs(hi - lo) < 1.0e-12
                    lo = mid
                    hi = mid
                    break
                elseif flo * fm <= 0.0
                    hi = mid
                else
                    lo = mid
                    flo = fm
                end
            end
            push!(roots, 0.5 * (lo + hi))
        end
    end

    if isfinite(vals[end]) && vals[end] == 0.0
        push!(roots, grid[end])
    end

    sort!(roots)
    unique_roots = Float64[]
    for η in roots
        isempty(unique_roots) ||
            abs(η - unique_roots[end]) <= 1.0e-6 * max(η, 1.0e-8) && continue
        push!(unique_roots, η)
    end

    result = NamedTuple[]
    for η in unique_roots
        rho = _density_from_eta(T, η, x, m, sigma, epsilon, kij)
        rho === nothing && continue
        c = _core(T, rho, x, m, sigma, epsilon, kij;
                  composition_derivatives=false)
        c === nothing && continue
        c.Z > 0.0 || continue
        push!(result, c)
    end
    result
end

function _select_state(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    selected = if phase == "vapor"
        roots[1]
    elseif phase == "liquid"
        roots[end]
    else
        minimum(roots, by=c -> c.a_red + c.Z - 1.0 - log(c.Z))
    end

    _core(T, selected.rho_mol_m3, x, m, sigma, epsilon, kij;
          composition_derivatives=true)
end

function _failed_state(n)
    (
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

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, mm, ss, ee, masses, kk = _prepare(
        T_K, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij;
        require_mass=true
    )
    P = Float64(P_Pa)
    P > 0.0 && isfinite(P) ||
        throw(ArgumentError("pressure must be finite and positive"))

    ph = String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _select_state(T, P, xx, mm, ss, ee, kk, ph)
    c === nothing && return _failed_state(length(xx))

    dt = 1.0e-4
    t1 = T * (1.0 - dt)
    t2 = T * (1.0 + dt)
    c1 = _core(t1, c.rho_mol_m3, xx, mm, ss, ee, kk;
               composition_derivatives=false)
    c2 = _core(t2, c.rho_mol_m3, xx, mm, ss, ee, kk;
               composition_derivatives=false)

    (c1 === nothing || c2 === nothing) && return _failed_state(length(xx))

    dadT = (c2.a_red - c1.a_red) / (t2 - t1)
    hres = R * T * (-T * dadT + c.Z - 1.0)
    sres = R * (-T * dadT - c.a_red)
    mbar = dot(xx, masses)

    return (
        rho_mol_m3=c.rho_mol_m3,
        rho_mass_kg_m3=c.rho_mol_m3 * mbar / 1000.0,
        Z=c.Z,
        Ares_J_mol=c.Ares_J_mol,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        lnphi=c.lnphi,
        phi=c.phi,
        eta=c.eta,
        converged=true
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, mm, ss, ee, _, kk = _prepare(
        T_K, x, m, sigma_A, epsilon_K, zeros(length(x)), kij;
        require_mass=false
    )
    rho = Float64(rho_mol_m3)
    rho > 0.0 && isfinite(rho) ||
        throw(ArgumentError("molar density must be finite and positive"))

    c = _core(T, rho, xx, mm, ss, ee, kk;
              composition_derivatives=false)
    c === nothing && return (
        P_Pa=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        converged=false
    )

    (
        P_Pa=c.pressure,
        Z=c.Z,
        Ares_J_mol=c.Ares_J_mol,
        converged=true
    )
end

_logit(y) = log(y / (1.0 - y))
_sigmoid(v) = 1.0 / (1.0 + exp(-clamp(v, -40.0, 40.0)))

function _bubble_residual(T, P, xL, y1, m, sigma, epsilon, kij)
    y = [y1, 1.0 - y1]
    rootsL = _roots(T, P, xL, m, sigma, epsilon, kij)
    rootsV = _roots(T, P, y, m, sigma, epsilon, kij)

    (length(rootsL) >= 2 && length(rootsV) >= 2) || return nothing

    l = _core(T, rootsL[end].rho_mol_m3, xL, m, sigma, epsilon, kij;
              composition_derivatives=true)
    v = _core(T, rootsV[1].rho_mol_m3, y, m, sigma, epsilon, kij;
              composition_derivatives=true)

    (l === nothing || v === nothing) && return nothing
    all(isfinite, l.lnphi) && all(isfinite, v.lnphi) || return nothing

    residual = [
        log(xL[1]) + l.lnphi[1] - log(y[1]) - v.lnphi[1],
        log(xL[2]) + l.lnphi[2] - log(y[2]) - v.lnphi[2]
    ]

    (residual=residual, liquid=l, vapor=v, y=y)
end

function _bubble_attempt(T, xL, m, sigma, epsilon, kij, P0, y10)
    u = log(P0)
    v = _logit(clamp(y10, 1.0e-8, 1.0 - 1.0e-8))
    current = _bubble_residual(T, exp(u), xL, _sigmoid(v),
                               m, sigma, epsilon, kij)
    current === nothing && return nothing

    for _ in 1:60
        r = current.residual
        nr = sqrt(sum(abs2, r))
        nr < 1.0e-8 && return (
            P_Pa=exp(u),
            y_vapor=current.y,
            rho_liquid_mol_m3=current.liquid.rho_mol_m3,
            rho_vapor_mol_m3=current.vapor.rho_mol_m3,
            converged=true
        )

        hu = 1.0e-4
        hv = 1.0e-4
        rp = _bubble_residual(T, exp(u + hu), xL, _sigmoid(v),
                              m, sigma, epsilon, kij)
        rv = _bubble_residual(T, exp(u), xL, _sigmoid(v + hv),
                              m, sigma, epsilon, kij)
        (rp === nothing || rv === nothing) && return nothing

        j11 = (rp.residual[1] - r[1]) / hu
        j21 = (rp.residual[2] - r[2]) / hu
        j12 = (rv.residual[1] - r[1]) / hv
        j22 = (rv.residual[2] - r[2]) / hv
        det = j11 * j22 - j21 * j12
        abs(det) > 1.0e-14 || return nothing

        du = (-r[1] * j22 + r[2] * j12) / det
        dv = (-j11 * r[2] + j21 * r[1]) / det

        accepted = false
        α = 1.0
        while α >= 1.0 / 128.0
            un = clamp(u + α * du, log(1.0e-3), log(1.0e10))
            vn = clamp(v + α * dv, -35.0, 35.0)
            trial = _bubble_residual(T, exp(un), xL, _sigmoid(vn),
                                     m, sigma, epsilon, kij)
            if trial !== nothing &&
               sqrt(sum(abs2, trial.residual)) < nr
                u, v, current = un, vn, trial
                accepted = true
                break
            end
            α *= 0.5
        end
        accepted || return nothing
    end

    nothing
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, xL, mm, ss, ee, _, kk = _prepare(
        T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij;
        require_mass=true
    )
    length(xL) == 2 || throw(ArgumentError("bubble points require a binary system"))
    all(xL .> 0.0) ||
        throw(ArgumentError("bubble-point liquid composition must be strictly between zero and one"))

    pstarts = [1.0e3, 1.0e4, 1.0e5, 1.0e6, 1.0e7, 1.0e8]
    ystarts = [xL[1], 0.05, 0.20, 0.50, 0.80, 0.95]

    for p0 in pstarts, y0 in ystarts
        result = _bubble_attempt(T, xL, mm, ss, ee, kk, p0, y0)
        result !== nothing && return result
    end

    (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

end