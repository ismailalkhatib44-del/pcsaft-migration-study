module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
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
   -21.003576815   -17.215471648    20.642075974
    26.855641363   192.67226447   -38.804430052
   206.55133841   -161.82646165    93.626774077
  -355.60235612   -165.20769346   -29.666905585
]

function _prepare(T_K, x, m, sigma_A, epsilon_K, masses, kij;
                  require_mass=false)
    T = Float64(T_K)
    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma_A))
    ee = Float64.(collect(epsilon_K))
    mw = Float64.(collect(masses))
    kk = Float64.(kij)

    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n || throw(ArgumentError("m has the wrong length"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    size(kk) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))

    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))
    all(isfinite, xx) && all(xx .>= 0.0) ||
        throw(ArgumentError("composition must be finite and nonnegative"))

    sx = sum(xx)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must contain a positive amount"))
    xx ./= sx

    all(isfinite, mm) && all(mm .> 0.0) ||
        throw(ArgumentError("segment numbers must be finite and positive"))
    all(isfinite, ss) && all(ss .> 0.0) ||
        throw(ArgumentError("segment diameters must be finite and positive"))
    all(isfinite, ee) && all(ee .> 0.0) ||
        throw(ArgumentError("segment energies must be finite and positive"))

    if require_mass
        length(mw) == n ||
            throw(ArgumentError("molar_mass_g_mol has the wrong length"))
        all(isfinite, mw) && all(mw .> 0.0) ||
            throw(ArgumentError("molar masses must be finite and positive"))
    end

    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in i+1:n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return T, xx, mm, ss, ee, mw, kk
end

function _core(T, rho, x, m, sigma, epsilon, kij;
               composition_derivatives=false)
    isfinite(rho) && rho > 0.0 || return nothing

    n = length(x)
    mbar = sum(x[i] * m[i] for i in 1:n)
    mbar > 0.0 || return nothing

    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    all(isfinite, d) && all(d .> 0.0) || return nothing

    rho_number = rho * N_A * ANGSTROM3_TO_M3
    moments = [sum(x[i] * m[i] * d[i]^q for i in 1:n) for q in 0:3]
    eta = pi / 6.0 * rho_number * moments[4]
    eta > 0.0 && eta < 0.95 || return nothing

    zeta = pi / 6.0 .* rho_number .* moments
    z0, z1, z2, z3 = zeta
    z0 > 0.0 || return nothing

    omz = 1.0 - z3
    omz > 0.0 || return nothing

    zhs = z3 / omz +
          3.0 * z1 * z2 / z0 / omz^2 +
          (3.0 - z3) * z2^3 / z0 / omz^3

    gii = zeros(n)
    rho_dgii = zeros(n)

    for i in 1:n
        di = d[i] / 2.0
        gii[i] = 1.0 / omz +
                  3.0 * di * z2 / omz^2 +
                  2.0 * di^2 * z2^2 / omz^3

        rho_dgii[i] = z3 / omz^2 +
                      di * (3.0 * z2 / omz^2 +
                            6.0 * z2 * z3 / omz^3) +
                      di^2 * (4.0 * z2^2 / omz^3 +
                              6.0 * z2^2 * z3 / omz^4)
    end

    all(gii .> 0.0) || return nothing

    zhc = mbar * zhs -
          sum(x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i] for i in 1:n)

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4 +
           (1.0 - mbar) *
           (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
           ((1.0 - eta)^2 * (2.0 - eta)^2)

    isfinite(cden) && cden != 0.0 || return nothing
    c1 = 1.0 / cden

    sij = zeros(n, n)
    eij = zeros(n, n)

    for i in 1:n, j in 1:n
        sij[i, j] = 0.5 * (sigma[i] + sigma[j])
        eij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
    end

    ai = zeros(7)
    bi = zeros(7)
    q1 = (mbar - 1.0) / mbar
    q2 = (mbar - 2.0) / mbar

    for p in 1:7
        ai[p] = ACOEF[p, 1] + q1 * ACOEF[p, 2] +
                q1 * q2 * ACOEF[p, 3]
        bi[p] = BCOEF[p, 1] + q1 * BCOEF[p, 2] +
                q1 * q2 * BCOEF[p, 3]
    end

    i1 = sum(ai[p] * eta^(p - 1) for p in 1:7)
    i2 = sum(bi[p] * eta^(p - 1) for p in 1:7)

    deta_i1 = sum(p * ai[p] * eta^(p - 1) for p in 1:7)
    deta_i2 = sum(p * bi[p] * eta^(p - 1) for p in 1:7)

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta)^3 * (2.0 - eta)^3)
    )

    me1 = 0.0
    me2 = 0.0

    for i in 1:n, j in 1:n
        e = eij[i, j] / T
        weight = x[i] * x[j] * m[i] * m[j] * sij[i, j]^3
        me1 += weight * e
        me2 += weight * e^2
    end

    zdisp = -2.0 * pi * rho_number * deta_i1 * me1 -
            pi * rho_number * mbar *
            (c1 * deta_i2 + c2 * eta * i2) * me2

    z = 1.0 + zhc + zdisp
    isfinite(z) && z > 0.0 || return nothing

    z3 > 0.0 || return nothing

    ahs = (
        3.0 * z1 * z2 / omz +
        z2^3 / z3 / omz^2 +
        (z2^3 / z3^2 - z0) * log(omz)
    ) / z0

    ahc = mbar * ahs -
          sum(x[i] * (m[i] - 1.0) * log(gii[i]) for i in 1:n)

    adisp = -2.0 * pi * rho_number * i1 * me1 -
            pi * rho_number * mbar * c1 * i2 * me2

    ared = ahc + adisp
    pressure = z * R * T * rho
    ares = R * T * ared

    lnphi = zeros(n)

    if composition_derivatives
        da = zeros(n)

        for k in 1:n
            h = min(1.0e-5,
                    max(1.0e-8, 1.0e-4 * max(abs(x[k]), 1.0e-4)))

            xp = copy(x)
            xm = copy(x)
            xp[k] += h
            xm[k] -= h

            cp = _core(T, rho, xp, m, sigma, epsilon, kij)
            cm = _core(T, rho, xm, m, sigma, epsilon, kij)

            (cp === nothing || cm === nothing) && return nothing
            da[k] = (cp.ared - cm.ared) / (2.0 * h)
        end

        weighted_da = sum(x[i] * da[i] for i in 1:n)
        mured = [
            ared + (z - 1.0) + da[i] - weighted_da
            for i in 1:n
        ]
        lnphi .= mured .- log(z)
    end

    return (
        pressure=pressure,
        rho_mol_m3=rho,
        molar_density_mol_m3=rho,
        rho_number_A3=rho_number,
        eta=eta,
        Z=z,
        ared=ared,
        Ares_J_mol=ares,
        lnphi=lnphi,
        phi=exp.(lnphi)
    )
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    moment3 = sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    moment3 > 0.0 || return nothing
    6.0 * eta / (pi * moment3) * 1.0e30 / N_A
end

function _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    rho === nothing && return NaN

    c = _core(T, rho, x, m, sigma, epsilon, kij)
    c === nothing ? NaN : c.pressure
end

function _roots(T, P, x, m, sigma, epsilon, kij)
    grid = collect(10.0 .^ range(log10(1.0e-10),
                                  log10(ETA_MAX),
                                  length=1400))

    vals = [
        _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij) - P
        for eta in grid
    ]

    roots = Float64[]

    for q in 1:length(grid)-1
        fa = vals[q]
        fb = vals[q + 1]

        isfinite(fa) && isfinite(fb) || continue

        if fa == 0.0
            push!(roots, grid[q])
        elseif fa * fb < 0.0
            lo = grid[q]
            hi = grid[q + 1]
            flo = fa

            for _ in 1:140
                mid = 0.5 * (lo + hi)
                fm = _pressure_at_eta(T, mid, x, m, sigma, epsilon, kij) - P

                isfinite(fm) || break

                if abs(fm) / max(P, 1.0) < 1.0e-12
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
    for eta in roots
        if isempty(unique_roots) ||
           abs(eta - unique_roots[end]) >
           1.0e-6 * max(eta, 1.0e-8)
            push!(unique_roots, eta)
        end
    end

    states = Any[]

    for eta in unique_roots
        rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
        rho === nothing && continue

        c = _core(T, rho, x, m, sigma, epsilon, kij)
        c === nothing && continue
        c.Z > 0.0 && push!(states, c)
    end

    states
end

function _select_state(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    selected = if phase == "vapor"
        roots[1]
    elseif phase == "liquid"
        roots[end]
    else
        minimum(roots, by=c -> c.ared + c.Z - 1.0 - log(c.Z))
    end

    _core(T, selected.rho_mol_m3, x, m, sigma, epsilon, kij;
          composition_derivatives=true)
end

function _failed_state(n)
    (
        rho_mol_m3=NaN,
        molar_density_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        mass_density_kg_m3=NaN,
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
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    ph = String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _select_state(T, P, xx, mm, ss, ee, kk, ph)
    c === nothing && return _failed_state(length(xx))

    dt = 1.0e-4

    cminus = _core(T * (1.0 - dt), c.rho_mol_m3,
                   xx, mm, ss, ee, kk)
    cplus = _core(T * (1.0 + dt), c.rho_mol_m3,
                  xx, mm, ss, ee, kk)

    (cminus === nothing || cplus === nothing) &&
        return _failed_state(length(xx))

    dadt = (cplus.ared - cminus.ared) / (2.0 * dt * T)
    hres = R * T * (-T * dadt + c.Z - 1.0)
    sres = R * (-T * dadt - c.ared + log(c.Z))

    mwbar = sum(xx[i] * masses[i] for i in eachindex(xx))
    massrho = c.rho_mol_m3 * mwbar / 1000.0

    (
        rho_mol_m3=c.rho_mol_m3,
        molar_density_mol_m3=c.rho_mol_m3,
        rho_mass_kg_m3=massrho,
        mass_density_kg_m3=massrho,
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
        T_K, x, m, sigma_A, epsilon_K, zeros(length(x)), kij
    )

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    c = _core(T, rho, xx, mm, ss, ee, kk)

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

function _sigmoid(v)
    1.0 / (1.0 + exp(-clamp(v, -40.0, 40.0)))
end

function _bubble_residual(T, P, xL, y1, m, sigma, epsilon, kij)
    y = [y1, 1.0 - y1]

    lroots = _roots(T, P, xL, m, sigma, epsilon, kij)
    vroots = _roots(T, P, y, m, sigma, epsilon, kij)

    length(lroots) >= 2 && length(vroots) >= 2 || return nothing

    liquid = _core(T, lroots[end].rho_mol_m3,
                   xL, m, sigma, epsilon, kij;
                   composition_derivatives=true)

    vapor = _core(T, vroots[1].rho_mol_m3,
                  y, m, sigma, epsilon, kij;
                  composition_derivatives=true)

    (liquid === nothing || vapor === nothing) && return nothing

    residual = [
        log(xL[1]) + liquid.lnphi[1] -
        log(y[1]) - vapor.lnphi[1],

        log(xL[2]) + liquid.lnphi[2] -
        log(y[2]) - vapor.lnphi[2]
    ]

    (
        residual=residual,
        liquid=liquid,
        vapor=vapor,
        y=y
    )
end

function _bubble_attempt(T, xL, m, sigma, epsilon, kij, p0, y0)
    u = log(p0)
    v = _logit(clamp(y0, 1.0e-8, 1.0 - 1.0e-8))

    current = _bubble_residual(
        T, exp(u), xL, _sigmoid(v), m, sigma, epsilon, kij
    )
    current === nothing && return nothing

    for _ in 1:80
        r = current.residual
        normr = sqrt(sum(abs2, r))

        normr < 1.0e-8 && return (
            P_Pa=exp(u),
            y_vapor=current.y,
            rho_liquid_mol_m3=current.liquid.rho_mol_m3,
            rho_vapor_mol_m3=current.vapor.rho_mol_m3,
            converged=true
        )

        hu = 1.0e-4
        hv = 1.0e-4

        rp = _bubble_residual(
            T, exp(u + hu), xL, _sigmoid(v),
            m, sigma, epsilon, kij
        )

        rv = _bubble_residual(
            T, exp(u), xL, _sigmoid(v + hv),
            m, sigma, epsilon, kij
        )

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

            trial = _bubble_residual(
                T, exp(un), xL, _sigmoid(vn),
                m, sigma, epsilon, kij
            )

            if trial !== nothing &&
               sqrt(sum(abs2, trial.residual)) < normr
                u = un
                v = vn
                current = trial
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

    length(xL) == 2 ||
        throw(ArgumentError("bubble points require a binary system"))
    all(xL .> 0.0) ||
        throw(ArgumentError(
            "bubble-point liquid composition must be strictly positive"
        ))

    for p0 in (1.0e3, 1.0e4, 1.0e5, 1.0e6, 1.0e7, 1.0e8),
        y0 in (xL[1], 0.05, 0.20, 0.50, 0.80, 0.95)

        result = _bubble_attempt(
            T, xL, mm, ss, ee, kk, p0, y0
        )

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