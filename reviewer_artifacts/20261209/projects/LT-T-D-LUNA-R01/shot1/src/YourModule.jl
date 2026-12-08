module YourModule

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const PI = π
const ETA_MAX = 0.7404

const ACOEFF = [
     0.9105631445  -0.3084016918  -0.0906148351
     0.6361281449   0.1860531159   0.4527842806
     2.6861347891  -2.5030047259   0.5962700728
   -26.547362491   21.419793629  -1.7241829131
    97.759208784  -65.255885330  -4.1302112531
  -159.59154087    83.318680481  13.776631870
    91.297774084  -33.746922930  -8.6728470368
]

const BCOEFF = [
     0.7240946941  -0.5755498075   0.0976883116
     2.2382791861   0.6995095521  -0.2557574982
    -4.0025849485   3.8925673390  -9.1558561530
   -21.003576815  -17.215471648   20.642075974
    26.855641363  192.67226447  -38.804430052
   206.55133841  -161.82646165   93.626774077
  -355.60235612  -165.20769346  -29.666905585
]

const POWERS = collect(0:6)

function _vector(v, name)
    a = Float64.(collect(v))
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite values"))
    return a
end

function _validate_common(T, x, m, sigma, epsilon, kij;
                          need_mass=false, molar_mass=nothing)
    isfinite(T) && T > 0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xx = _vector(x, "composition")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)

    n <= 2 || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n || throw(ArgumentError("m has the wrong dimension"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong dimension"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong dimension"))

    all(xx .>= 0) || throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0 || throw(ArgumentError("composition sum must be positive"))
    abs(sx - 1.0) <= 1e-8 ||
        throw(ArgumentError("mole fractions must be normalized to sum to one"))
    xx ./= sx

    all(mm .> 0) || throw(ArgumentError("all segment numbers must be positive"))
    all(ss .> 0) || throw(ArgumentError("all segment diameters must be positive"))
    all(ee .> 0) || throw(ArgumentError("all segment energies must be positive"))

    K = Matrix{Float64}(kij)
    size(K) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(K - K')) <= 1e-10 ||
        throw(ArgumentError("kij must be symmetric"))

    for i in 1:n
        abs(K[i, i]) <= 1e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
    end

    if need_mass
        molar_mass === nothing &&
            throw(ArgumentError("molar masses are required for state evaluation"))
        MW = _vector(molar_mass, "molar_mass_g_mol")
        length(MW) == n ||
            throw(ArgumentError("molar_mass_g_mol has the wrong dimension"))
        all(MW .> 0) ||
            throw(ArgumentError("molar masses must be positive"))
        return xx, mm, ss, ee, K, MW
    end

    return xx, mm, ss, ee, K
end

function _diameters(T, sigma, epsilon)
    sigma .* (1 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _core(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    rho_mol_m3 > 0 && isfinite(rho_mol_m3) ||
        throw(ArgumentError("molar density must be finite and positive"))

    n = length(x)
    d = _diameters(T, sigma, epsilon)

    # Number density in inverse cubic angstroms.
    rho_a = rho_mol_m3 * 1e-30 * NA

    moments = zeros(4)
    for q in 0:3
        moments[q + 1] = dot(x, m .* d .^ q)
    end

    moments[4] > 0 ||
        throw(ArgumentError("segment third moment must be positive"))

    zeta = (PI / 6.0) .* rho_a .* moments
    z0, z1, z2, z3 = zeta
    z3 < 1.0 ||
        throw(ArgumentError("packing fraction is outside the physical range"))

    mbar = dot(x, m)

    zhs = z3 / (1.0 - z3) +
          3.0 * z1 * z2 / (z0 * (1.0 - z3)^2) +
          (3.0 * z2^3 - z3 * z2^3) / (z0 * (1.0 - z3)^3)

    gii = zeros(n)
    rhodg = zeros(n)

    for i in 1:n
        di = d[i]
        dij = di / 2.0

        gii[i] = 1.0 / (1.0 - z3) +
                  dij * 3.0 * z2 / (1.0 - z3)^2 +
                  dij^2 * 2.0 * z2^2 / (1.0 - z3)^3

        rhodg[i] = z3 / (1.0 - z3)^2 +
                   dij * (3.0 * z2 / (1.0 - z3)^2 +
                          6.0 * z2 * z3 / (1.0 - z3)^3) +
                   dij^2 * (4.0 * z2^2 / (1.0 - z3)^3 +
                            6.0 * z2^2 * z3 / (1.0 - z3)^4)
    end

    zhc = mbar * zhs
    for i in 1:n
        zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    c1den = 1.0 +
            mbar * (8.0 * z3 - 2.0 * z3^2) / (1.0 - z3)^4 +
            (1.0 - mbar) *
            (20.0 * z3 - 27.0 * z3^2 + 12.0 * z3^3 - 2.0 * z3^4) /
            ((1.0 - z3)^2 * (2.0 - z3)^2)

    c1 = 1.0 / c1den

    aa = ACOEFF[:, 1] .+
         ((mbar - 1.0) / mbar) .* ACOEFF[:, 2] .+
         ((mbar - 1.0) / mbar) * ((mbar - 2.0) / mbar) .* ACOEFF[:, 3]

    bb = BCOEFF[:, 1] .+
         ((mbar - 1.0) / mbar) .* BCOEFF[:, 2] .+
         ((mbar - 1.0) / mbar) * ((mbar - 2.0) / mbar) .* BCOEFF[:, 3]

    eta_powers = z3 .^ POWERS
    i1 = dot(aa, eta_powers)
    i2 = dot(bb, eta_powers)

    di1 = dot(aa .* (POWERS .+ 1), eta_powers)
    di2 = dot(bb .* (POWERS .+ 1), eta_powers)

    c2 = -c1^2 * (
        mbar * (-4.0 * z3^2 + 20.0 * z3 + 8.0) / (1.0 - z3)^5 +
        (1.0 - mbar) *
        (2.0 * z3^3 + 12.0 * z3^2 - 48.0 * z3 + 40.0) /
        ((1.0 - z3)^3 * (2.0 - z3)^3)
    )

    m2es3 = 0.0
    m2e2s3 = 0.0

    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        term = x[i] * x[j] * m[i] * m[j] * sij^3

        m2es3 += term * eij / T
        m2e2s3 += term * (eij / T)^2
    end

    zdisp = -2.0 * PI * rho_a * di1 * m2es3 -
            PI * rho_a * mbar * (c1 * di2 + c2 * z3 * i2) * m2e2s3

    Z = 1.0 + zhc + zdisp

    ahs = (
        3.0 * z1 * z2 / (1.0 - z3) +
        z2^3 / z3 / (1.0 - z3)^2 +
        (z2^3 / z3^2 - z0) * log(1.0 - z3)
    ) / z0

    ahc = mbar * ahs -
          sum(x[i] * (m[i] - 1.0) * log(gii[i]) for i in 1:n)

    adisp = -2.0 * PI * rho_a * i1 * m2es3 -
            PI * rho_a * mbar * c1 * i2 * m2e2s3

    areduced = ahc + adisp

    isfinite(Z) && Z > 0 ||
        throw(ArgumentError("PC-SAFT produced a nonpositive or nonfinite Z"))

    return (
        rho_mol_m3 = rho_mol_m3,
        rho_a = rho_a,
        d = d,
        zeta = zeta,
        eta = z3,
        mbar = mbar,
        Z = Z,
        a = areduced,
        Ares_J_mol = R * T * areduced,
        gii = gii
    )
end

function _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
    eta > 0 && eta < ETA_MAX || return NaN

    d = _diameters(T, sigma, epsilon)
    moment3 = dot(x, m .* d.^3)
    rho_a = 6.0 * eta / (PI * moment3)
    rho_mol = rho_a * NA * 1e30

    c = _core(T, rho_mol, x, m, sigma, epsilon, kij)
    return c.Z * rho_mol * R * T
end

function _rho_at_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    moment3 = dot(x, m .* d.^3)
    rho_a = 6.0 * eta / (PI * moment3)
    return rho_a * NA * 1e30
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    eta_min = 1e-12

    loggrid = collect(
        10.0 .^ range(log10(eta_min), log10(ETA_MAX), length=280)
    )
    lingrid = collect(range(1e-5, ETA_MAX, length=280))
    grid = sort(unique(vcat([eta_min], loggrid, lingrid)))

    values = similar(grid)

    for i in eachindex(grid)
        values[i] = try
            _pressure_at_eta(T, grid[i], x, m, sigma, epsilon, kij) - P
        catch
            NaN
        end
    end

    roots = Float64[]

    for i in 1:length(grid)-1
        f1, f2 = values[i], values[i + 1]

        if !(isfinite(f1) && isfinite(f2))
            continue
        end

        if f1 == 0.0
            push!(roots, grid[i])
            continue
        end

        if (f1 < 0.0) != (f2 < 0.0)
            lo, hi = grid[i], grid[i + 1]
            flo = f1
            root = (lo + hi) / 2.0

            for _ in 1:100
                root = (lo + hi) / 2.0

                fm = try
                    _pressure_at_eta(T, root, x, m, sigma, epsilon, kij) - P
                catch
                    NaN
                end

                if !isfinite(fm)
                    break
                end

                if abs(fm) / max(P, 1.0) < 1e-10
                    break
                end

                if (flo < 0.0) != (fm < 0.0)
                    hi = root
                else
                    lo = root
                    flo = fm
                end
            end

            push!(roots, root)
        end
    end

    sort!(roots)

    unique_roots = Float64[]
    for r in roots
        isempty(unique_roots) ||
            abs(r - unique_roots[end]) > 1e-6 ||
            continue
        push!(unique_roots, r)
    end

    return unique_roots
end

function _composition_derivatives(T, rho, x, m, sigma, epsilon, kij, abase)
    n = length(x)
    grad = zeros(n)

    for k in 1:n
        h = 1e-6 * max(1.0, abs(x[k]))

        if x[k] > h
            xp = copy(x)
            xm = copy(x)
            xp[k] += h
            xm[k] -= h

            ap = _core(T, rho, xp, m, sigma, epsilon, kij).a
            am = _core(T, rho, xm, m, sigma, epsilon, kij).a

            grad[k] = (ap - am) / (2.0 * h)
        else
            xp = copy(x)
            xp[k] += h

            ap = _core(T, rho, xp, m, sigma, epsilon, kij).a
            grad[k] = (ap - abase) / h
        end
    end

    return grad
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1e-5, 1e-4 * T)
    tm = T - h
    tp = T + h

    am = _core(tm, rho, x, m, sigma, epsilon, kij).a
    ap = _core(tp, rho, x, m, sigma, epsilon, kij).a

    return (ap - am) / (tp - tm)
end

function _failure_state(n)
    nanvec = fill(NaN, n)

    return (
        rho_mol_m3 = NaN,
        rho_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        phi = nanvec,
        lnphi = copy(nanvec),
        converged = false
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                       molar_mass_g_mol, kij, phase)
    xx, mm, ss, ee, K, MW = _validate_common(
        T_K, x, m, sigma_A, epsilon_K, kij;
        need_mass=true, molar_mass=molar_mass_g_mol
    )

    P_Pa > 0 && isfinite(P_Pa) ||
        throw(ArgumentError("pressure must be finite and positive"))

    ph = lowercase(strip(String(phase)))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T_K, P_Pa, xx, mm, ss, ee, K)
    isempty(roots) && return _failure_state(length(xx))

    chosen = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        candidates = [
            _core(
                T_K,
                _rho_at_eta(T_K, r, xx, mm, ss, ee),
                xx, mm, ss, ee, K
            )
            for r in roots
        ]

        scores = [
            c.a + c.Z - 1.0 - log(c.Z)
            for c in candidates
        ]

        roots[argmin(scores)]
    end

    rho = _rho_at_eta(T_K, chosen, xx, mm, ss, ee)
    c = _core(T_K, rho, xx, mm, ss, ee, K)

    grad = _composition_derivatives(
        T_K, rho, xx, mm, ss, ee, K, c.a
    )

    weighted_grad = dot(xx, grad)
    mu = c.a .+ (c.Z - 1.0) .+ grad .- weighted_grad
    lnphi = mu .- log(c.Z)

    dadt = _temperature_derivative(
        T_K, rho, xx, mm, ss, ee, K
    )

    Hres = R * T_K * (-T_K * dadt + c.Z - 1.0)
    Sres = R * (-T_K * dadt - c.a + log(c.Z))
    rho_mass = rho * dot(xx, MW) / 1000.0

    return (
        rho_mol_m3 = rho,
        rho_kg_m3 = rho_mass,
        Z = c.Z,
        Ares_J_mol = c.Ares_J_mol,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        phi = exp.(lnphi),
        lnphi = lnphi,
        converged = true
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    xx, mm, ss, ee, K = _validate_common(
        T_K, x, m, sigma_A, epsilon_K, kij
    )

    rho_mol_m3 > 0 && isfinite(rho_mol_m3) ||
        throw(ArgumentError("molar density must be finite and positive"))

    c = _core(T_K, rho_mol_m3, xx, mm, ss, ee, K)

    return (
        P_Pa = c.Z * rho_mol_m3 * R * T_K,
        Z = c.Z,
        Ares_J_mol = c.Ares_J_mol,
        converged = true
    )
end

function _logistic(v)
    z = clamp(v, -40.0, 40.0)
    1.0 / (1.0 + exp(-z))
end

function _logit(y)
    log(y / (1.0 - y))
end

function _bubble_residual(u, v, T, xl, m, sigma, epsilon, MW, kij)
    p = exp(clamp(u, log(1e-3), log(1e12)))
    y1 = _logistic(v)
    y = [y1, 1.0 - y1]

    liquid = try
        evaluate_state(
            T, p, xl, m, sigma, epsilon, MW, kij, "liquid"
        )
    catch
        nothing
    end

    vapor = try
        evaluate_state(
            T, p, y, m, sigma, epsilon, MW, kij, "vapor"
        )
    catch
        nothing
    end

    liquid === nothing && return nothing
    vapor === nothing && return nothing
    liquid.converged && vapor.converged || return nothing

    residual = [
        log(xl[1]) + liquid.lnphi[1] - log(y[1]) - vapor.lnphi[1],
        log(xl[2]) + liquid.lnphi[2] - log(y[2]) - vapor.lnphi[2]
    ]

    return residual, liquid, vapor, p, y
end

function _bubble_attempt(T, xl, m, sigma, epsilon, MW, kij, p0, y10)
    u = log(p0)
    v = _logit(clamp(y10, 1e-8, 1.0 - 1e-8))

    best = Inf
    bestdata = nothing

    for _ in 1:45
        current = _bubble_residual(
            u, v, T, xl, m, sigma, epsilon, MW, kij
        )

        current === nothing && return nothing

        r, liquid, vapor, p, y = current
        normr = maximum(abs.(r))

        if normr < best
            best = normr
            bestdata = (p, y, liquid, vapor)
        end

        normr < 1e-7 && return bestdata

        hu = 2e-4
        hv = 2e-4

        rp = _bubble_residual(
            u + hu, v, T, xl, m, sigma, epsilon, MW, kij
        )
        rm = _bubble_residual(
            u - hu, v, T, xl, m, sigma, epsilon, MW, kij
        )
        sp = _bubble_residual(
            u, v + hv, T, xl, m, sigma, epsilon, MW, kij
        )
        sm = _bubble_residual(
            u, v - hv, T, xl, m, sigma, epsilon, MW, kij
        )

        (rp === nothing || rm === nothing ||
         sp === nothing || sm === nothing) && return nothing

        J = hcat(
            (rp[1] - rm[1]) / (2.0 * hu),
            (sp[1] - sm[1]) / (2.0 * hv)
        )

        detJ = J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1]
        isfinite(detJ) && abs(detJ) > 1e-14 || return nothing

        step = zeros(2)
        step[1] = (-r[1] * J[2, 2] + J[1, 2] * r[2]) / detJ
        step[2] = (J[2, 1] * r[1] - J[1, 1] * r[2]) / detJ

        all(isfinite, step) || return nothing

        accepted = false

        for damping in (1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125)
            un = u + damping * step[1]
            vn = v + damping * step[2]

            candidate = _bubble_residual(
                un, vn, T, xl, m, sigma, epsilon, MW, kij
            )

            candidate === nothing && continue
            maximum(abs.(candidate[1])) < normr || continue

            u, v = un, vn
            accepted = true
            break
        end

        accepted || return nothing
    end

    best !== Inf && best < 1e-5 ? bestdata : nothing
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    xx, mm, ss, ee, K, MW = _validate_common(
        T_K, [0.5, 0.5], m, sigma_A, epsilon_K, kij;
        need_mass=true, molar_mass=molar_mass_g_mol
    )

    length(mm) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))

    xl = if x_liquid isa Number
        [Float64(x_liquid), 1.0 - Float64(x_liquid)]
    else
        _vector(x_liquid, "x_liquid")
    end

    length(xl) == 2 ||
        throw(ArgumentError("x_liquid must be a scalar or length-two vector"))

    all(xl .> 0.0) ||
        throw(ArgumentError("bubble-point liquid fractions must be strictly positive"))

    abs(sum(xl) - 1.0) <= 1e-8 ||
        throw(ArgumentError("x_liquid must sum to one"))

    xl ./= sum(xl)

    starts_p = (1e3, 1e4, 1e5, 1e6, 1e7)
    starts_y = (
        clamp(xl[1], 1e-4, 1.0 - 1e-4),
        0.1,
        0.5,
        0.9
    )

    best = nothing
    bestnorm = Inf

    for p0 in starts_p, y0 in starts_y
        candidate = try
            _bubble_attempt(
                T_K, xl, mm, ss, ee, MW, K, p0, y0
            )
        catch
            nothing
        end

        candidate === nothing && continue

        p, y, liquid, vapor = candidate

        residual = _bubble_residual(
            log(p), _logit(y[1]), T_K, xl, mm, ss, ee, MW, K
        )

        residual === nothing && continue

        nrm = maximum(abs.(residual[1]))

        if nrm < bestnorm
            bestnorm = nrm
            best = (p, y, liquid, vapor)
        end
    end

    best === nothing && return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )

    p, y, liquid, vapor = best

    return (
        P_Pa = p,
        y_vapor = y ./ sum(y),
        rho_liquid_mol_m3 = liquid.rho_mol_m3,
        rho_vapor_mol_m3 = vapor.rho_mol_m3,
        converged = bestnorm < 1e-6
    )
end

end