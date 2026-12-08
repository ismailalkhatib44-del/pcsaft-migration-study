module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM = 1.0e-10
const PI = π

const ACONST = [
    0.9105631445 -0.3084016918 -0.0906148351;
    0.6361281449  0.1860531159  0.4527842806;
    2.6861347891 -2.5030047259  0.5962700728;
   -26.547362491 21.419793629 -1.7241829131;
    97.759208784 -65.255885330 -4.1302112531;
   -159.59154087 83.318680481 13.776631870;
    91.297774084 -33.746922930 -8.6728470368
]

const BCONST = [
    0.7240946941 -0.5755498075 0.0976883116;
    2.2382791861 0.6995095521 -0.2557574982;
   -4.0025849485 3.8925673390 -9.1558561530;
   -21.003576815 -17.215471648 20.642075974;
    26.855641363 192.67226447 -38.804430052;
    206.55133841 -161.82646165 93.626774077;
   -355.60235612 -165.20769346 -29.666905585
]

function _vectors(T_K, x, m, sigma_A, epsilon_K)
    T = Float64(T_K)
    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma_A))
    ee = Float64.(collect(epsilon_K))
    n = length(xx)

    n > 0 || throw(ArgumentError("composition must not be empty"))
    length(mm) == n || throw(ArgumentError("m has the wrong length"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    all(isfinite, xx) && all(isfinite, mm) && all(isfinite, ss) &&
        all(isfinite, ee) || throw(ArgumentError("all inputs must be finite"))
    all(xx .>= 0.0) || throw(ArgumentError("mole fractions must be nonnegative"))
    abs(sum(xx) - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    all(mm .> 0.0) || throw(ArgumentError("segment numbers must be positive"))
    all(ss .> 0.0) || throw(ArgumentError("segment diameters must be positive"))
    all(ee .> 0.0) || throw(ArgumentError("epsilon_K values must be positive"))

    return T, xx, mm, ss, ee
end

function _kij_matrix(kij, n)
    K = Matrix{Float64}(kij)
    size(K) == (n, n) || throw(ArgumentError("kij must be an n-by-n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-10 || throw(ArgumentError("kij diagonal must be zero"))
        for j in i+1:n
            abs(K[i, j] - K[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return K
end

function _phase_symbol(phase)
    p = phase isa Symbol ? phase : Symbol(lowercase(String(phase)))
    p in (:stable, :vapor, :liquid) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return p
end

function _coefficients(mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    q1 = (mbar - 1.0) / mbar
    q2 = (mbar - 2.0) / mbar
    for j in 1:7
        a[j] = ACONST[j, 1] + q1 * ACONST[j, 2] + q1 * q2 * ACONST[j, 3]
        b[j] = BCONST[j, 1] + q1 * BCONST[j, 2] + q1 * q2 * BCONST[j, 3]
    end
    return a, b
end

function _poly_and_derivative(c, eta)
    value = 0.0
    derivative = 0.0
    power = 1.0
    for j in 1:7
        value += c[j] * power
        derivative += c[j] * j * power
        power *= eta
    end
    return value, derivative
end

function _alpha_z(rho, T, x, m, sigma, epsilon, K)
    rho > 0.0 || return (alpha=NaN, Z=NaN, eta=NaN)
    mbar = dot(x, m)
    mbar > 0.0 || return (alpha=NaN, Z=NaN, eta=NaN)

    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))

    # Convert mol/m^3 to molecules/angstrom^3.
    rho_number = rho * NA * ANGSTROM^3
    sums = [dot(x, m .* d .^ n) for n in 0:3]
    zeta = (PI / 6.0) .* rho_number .* sums
    eta = zeta[4]

    eta >= 0.0 && eta < 0.999999 || return (alpha=NaN, Z=NaN, eta=eta)
    z0, z1, z2, z3 = zeta
    omz = 1.0 - z3

    zhs = z3 / omz +
          3.0 * z1 * z2 / z0 / omz^2 +
          (3.0 * z2^3 - z3 * z2^3) / z0 / omz^3

    gii = zeros(Float64, length(x))
    rhodg = zeros(Float64, length(x))
    for i in eachindex(x)
        dij = d[i] / 2.0
        gii[i] = 1.0 / omz +
                 dij * 3.0 * z2 / omz^2 +
                 dij^2 * 2.0 * z2^2 / omz^3
        rhodg[i] = z3 / omz^2 +
                   dij * (3.0 * z2 / omz^2 + 6.0 * z2 * z3 / omz^3) +
                   dij^2 * (4.0 * z2^2 / omz^3 +
                            6.0 * z2^2 * z3 / omz^4)
    end

    zhc = mbar * zhs
    for i in eachindex(x)
        zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4 +
           (1.0 - mbar) * (20.0 * eta - 27.0 * eta^2 +
           12.0 * eta^3 - 2.0 * eta^4) /
           ((1.0 - eta)^2 * (2.0 - eta)^2)
    c1 = 1.0 / cden

    acoef, bcoef = _coefficients(mbar)
    i1, di1 = _poly_and_derivative(acoef, eta)
    i2, di2 = _poly_and_derivative(bcoef, eta)

    m2e1 = 0.0
    m2e2 = 0.0
    n = length(x)
    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - K[i, j])
        wij = x[i] * x[j] * m[i] * m[j] * sij^3
        m2e1 += wij * eij / T
        m2e2 += wij * (eij / T)^2
    end

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5 +
        (1.0 - mbar) * (2.0 * eta^3 + 12.0 * eta^2 -
        48.0 * eta + 40.0) / ((1.0 - eta)^3 * (2.0 - eta)^3)
    )

    zdisp = -2.0 * PI * rho_number * di1 * m2e1 -
            PI * rho_number * mbar * (c1 * di2 + c2 * eta * i2) * m2e2
    Z = 1.0 + zhc + zdisp

    ahs = (3.0 * z1 * z2 / omz +
           z2^3 / z3 / omz^2 +
           (z2^3 / z3^2 - z0) * log(omz)) / z0

    ahc = mbar * ahs
    for i in eachindex(x)
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * PI * rho_number * i1 * m2e1 -
            PI * rho_number * mbar * c1 * i2 * m2e2

    return (alpha=ahc + adisp, Z=Z, eta=eta)
end

_alpha(rho, T, x, m, sigma, epsilon, K) =
    _alpha_z(rho, T, x, m, sigma, epsilon, K).alpha

function _pressure_at_eta(eta, T, x, m, sigma, epsilon, K)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    denom = dot(x, m .* d.^3)
    denom > 0.0 || return (rho=NaN, pressure=NaN, Z=NaN)

    rho_number = 6.0 * eta / (PI * denom)

    # Convert molecules/angstrom^3 to mol/m^3.
    rho = rho_number / (NA * ANGSTROM^3)
    q = _alpha_z(rho, T, x, m, sigma, epsilon, K)
    return (rho=rho, pressure=q.Z * R * T * rho, Z=q.Z)
end

function _bisect_pressure(Ptarget, lo, hi, flo, fhi, T, x, m, sigma, epsilon, K)
    a, b = lo, hi
    fa, fb = flo, fhi
    for _ in 1:160
        mid = 0.5 * (a + b)
        q = _pressure_at_eta(mid, T, x, m, sigma, epsilon, K)
        fm = q.pressure - Ptarget
        if !isfinite(fm)
            b, fb = mid, fm
            continue
        end
        abs(fm) <= 1.0e-10 * max(Ptarget, 1.0) && return mid
        if fa * fm <= 0.0
            b, fb = mid, fm
        else
            a, fa = mid, fm
        end
    end
    return 0.5 * (a + b)
end

function _density_roots(P, T, x, m, sigma, epsilon, K)
    P > 0.0 || return Float64[]

    etas = collect(exp.(range(log(1.0e-12), log(0.7402), length=700)))
    roots = Float64[]

    previous_eta = etas[1]
    previous = _pressure_at_eta(previous_eta, T, x, m, sigma, epsilon, K)
    previous_f = previous.pressure - P

    for eta in etas[2:end]
        q = _pressure_at_eta(eta, T, x, m, sigma, epsilon, K)
        f = q.pressure - P

        if isfinite(previous_f) && isfinite(f)
            if f == 0.0
                push!(roots, q.rho)
            elseif previous_f * f < 0.0
                root_eta = _bisect_pressure(P, previous_eta, eta,
                                            previous_f, f, T, x, m,
                                            sigma, epsilon, K)
                push!(roots,
                      _pressure_at_eta(root_eta, T, x, m, sigma,
                                       epsilon, K).rho)
            end
        end

        previous_eta = eta
        previous_f = f
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        isempty(unique_roots) ||
            abs(r - unique_roots[end]) <= 1.0e-7 * max(r, 1.0) && continue
        push!(unique_roots, r)
    end
    return unique_roots
end

function _select_density(P, T, x, m, sigma, epsilon, K, phase)
    roots = _density_roots(P, T, x, m, sigma, epsilon, K)
    isempty(roots) && return (rho=NaN, converged=false)

    if phase == :vapor
        return (rho=first(roots), converged=true)
    elseif phase == :liquid
        return (rho=last(roots), converged=true)
    end

    scores = Float64[]
    for rho in roots
        q = _alpha_z(rho, T, x, m, sigma, epsilon, K)
        push!(scores, log(rho) + q.alpha + q.Z - log(q.Z))
    end

    return (rho=roots[argmin(scores)], converged=true)
end

function _lnphi_at_density(rho, T, x, m, sigma, epsilon, K)
    q = _alpha_z(rho, T, x, m, sigma, epsilon, K)
    isfinite(q.alpha) && isfinite(q.Z) && q.Z > 0.0 ||
        return fill(NaN, length(x))

    n = length(x)
    deriv = zeros(Float64, n)

    for k in 1:n
        h = 1.0e-6
        xp = copy(x)
        xm = copy(x)
        xp[k] += h

        if x[k] >= h
            xm[k] -= h
            deriv[k] = (_alpha(rho, T, xp, m, sigma, epsilon, K) -
                        _alpha(rho, T, xm, m, sigma, epsilon, K)) / (2.0 * h)
        else
            deriv[k] = (_alpha(rho, T, xp, m, sigma, epsilon, K) -
                        q.alpha) / h
        end
    end

    weighted = dot(x, deriv)
    mu = q.alpha + (q.Z - 1.0) .+ deriv .- weighted
    return mu .- log(q.Z)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, mm, ss, ee = _vectors(T_K, x, m, sigma_A, epsilon_K)
    K = _kij_matrix(kij, length(xx))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be positive and finite"))

    q = _alpha_z(rho, T, xx, mm, ss, ee, K)
    ok = isfinite(q.alpha) && isfinite(q.Z) && q.Z > 0.0
    P = q.Z * R * T * rho

    return (
        P_Pa=P,
        Z=q.Z,
        Ares_J_mol=R * T * q.alpha,
        converged=ok
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, mm, ss, ee = _vectors(T_K, x, m, sigma_A, epsilon_K)
    K = _kij_matrix(kij, length(xx))

    M = Float64.(collect(molar_mass_g_mol))
    length(M) == length(xx) ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(isfinite, M) && all(M .> 0.0) ||
        throw(ArgumentError("molar masses must be positive and finite"))

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be positive and finite"))

    ph = _phase_symbol(phase)
    sol = _select_density(P, T, xx, mm, ss, ee, K, ph)

    if !sol.converged
        nanv = fill(NaN, length(xx))
        return (
            rho_mol_m3=NaN,
            molar_density_mol_m3=NaN,
            rho_kg_m3=NaN,
            mass_density_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=nanv,
            ln_phi=nanv,
            phi=nanv,
            converged=false
        )
    end

    rho = sol.rho
    q = _alpha_z(rho, T, xx, mm, ss, ee, K)

    ht = max(1.0e-4 * T, 1.0e-4)
    ap = _alpha(rho, T + ht, xx, mm, ss, ee, K)
    am = _alpha(rho, T - ht, xx, mm, ss, ee, K)
    dalpha_dT = (ap - am) / (2.0 * ht)

    lnphi = _lnphi_at_density(rho, T, xx, mm, ss, ee, K)
    hres = -R * T^2 * dalpha_dT + R * T * (q.Z - 1.0)
    sres = -R * (q.alpha + T * dalpha_dT)
    mass_density = rho * dot(xx, M) / 1000.0
    phival = exp.(lnphi)
    valid = all(isfinite, lnphi) && isfinite(mass_density)

    return (
        rho_mol_m3=rho,
        molar_density_mol_m3=rho,
        rho_kg_m3=mass_density,
        mass_density_kg_m3=mass_density,
        Z=q.Z,
        Ares_J_mol=R * T * q.alpha,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        lnphi=lnphi,
        ln_phi=lnphi,
        phi=phival,
        converged=valid
    )
end

function _vapor_composition(P, T, xl, m, sigma, epsilon, K)
    liquid = _select_density(P, T, xl, m, sigma, epsilon, K, :liquid)
    liquid.converged ||
        return (y=fill(NaN, length(xl)), residual=NaN, ok=false)

    lnphi_l = _lnphi_at_density(liquid.rho, T, xl, m, sigma, epsilon, K)
    all(isfinite, lnphi_l) ||
        return (y=fill(NaN, length(xl)), residual=NaN, ok=false)

    y = copy(xl)

    for _ in 1:120
        vapor = _select_density(P, T, y, m, sigma, epsilon, K, :vapor)
        vapor.converged || return (y=y, residual=NaN, ok=false)

        lnphi_v = _lnphi_at_density(vapor.rho, T, y, m, sigma, epsilon, K)
        all(isfinite, lnphi_v) ||
            return (y=y, residual=NaN, ok=false)

        lnK = clamp.(lnphi_l .- lnphi_v, -700.0, 700.0)
        raw = xl .* exp.(lnK)
        yn = raw / sum(raw)
        ynew = 0.5 .* y .+ 0.5 .* yn

        if maximum(abs.(ynew .- y)) < 1.0e-10
            y = ynew
            break
        end
        y = ynew
    end

    vapor = _select_density(P, T, y, m, sigma, epsilon, K, :vapor)
    vapor.converged || return (y=y, residual=NaN, ok=false)

    lnphi_v = _lnphi_at_density(vapor.rho, T, y, m, sigma, epsilon, K)
    all(isfinite, lnphi_v) ||
        return (y=y, residual=NaN, ok=false)

    lnK = clamp.(lnphi_l .- lnphi_v, -700.0, 700.0)
    residual = log(sum(xl .* exp.(lnK)))

    return (y=y, residual=residual, ok=isfinite(residual))
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, xl, mm, ss, ee = _vectors(T_K, x_liquid, m, sigma_A, epsilon_K)
    length(xl) == 2 ||
        throw(ArgumentError("bubble_point requires a binary mixture"))
    K = _kij_matrix(kij, 2)

    logpressures = collect(range(log(1.0e-1), log(1.0e8), length=100))
    previous = nothing
    bracket = nothing

    for lp in logpressures
        P = exp(lp)
        q = _vapor_composition(P, T, xl, mm, ss, ee, K)

        if q.ok
            if previous !== nothing &&
               previous.residual * q.residual <= 0.0
                bracket = (previous.P, P, previous.residual, q.residual)
                break
            end
            previous = (P=P, residual=q.residual)
        end
    end

    if bracket === nothing
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    plo, phi, flo, fhi = bracket

    for _ in 1:120
        pm = sqrt(plo * phi)
        qm = _vapor_composition(pm, T, xl, mm, ss, ee, K)

        if !qm.ok
            plo = pm
            continue
        end

        if abs(qm.residual) < 1.0e-10
            plo = pm
            phi = pm
            break
        elseif flo * qm.residual <= 0.0
            phi, fhi = pm, qm.residual
        else
            plo, flo = pm, qm.residual
        end
    end

    P = sqrt(plo * phi)
    q = _vapor_composition(P, T, xl, mm, ss, ee, K)
    liquid = _select_density(P, T, xl, mm, ss, ee, K, :liquid)
    vapor = _select_density(P, T, q.y, mm, ss, ee, K, :vapor)

    ok = q.ok && liquid.converged && vapor.converged &&
         abs(q.residual) < 1.0e-6

    return (
        P_Pa=P,
        y_vapor=q.y / sum(q.y),
        rho_liquid_mol_m3=liquid.rho,
        rho_vapor_mol_m3=vapor.rho,
        converged=ok
    )
end

end