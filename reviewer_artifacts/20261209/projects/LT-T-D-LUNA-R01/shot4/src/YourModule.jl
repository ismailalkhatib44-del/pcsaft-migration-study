module YourModule

using LinearAlgebra: dot

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM_M = 1.0e-10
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
   -21.003576815  -17.215471648  20.642075974
    26.855641363  192.67226447  -38.804430052
   206.55133841  -161.82646165   93.626774077
  -355.60235612  -165.20769346  -29.666905585
]

const POWERS = collect(0:6)

function _vector(v, name)
    a = Float64.(collect(v))
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite values"))
    a
end

function _validate(T, x, m, sigma, epsilon, kij; masses=nothing)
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
    sum(xx) > 0 || throw(ArgumentError("composition sum must be positive"))
    abs(sum(xx) - 1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sum(xx)

    all(mm .> 0) || throw(ArgumentError("segment numbers must be positive"))
    all(ss .> 0) || throw(ArgumentError("segment diameters must be positive"))
    all(ee .> 0) || throw(ArgumentError("segment energies must be positive"))

    K = Float64.(kij)
    size(K, 1) == n && size(K, 2) == n ||
        throw(ArgumentError("kij must be an n by n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must contain finite values"))

    for i in 1:n, j in 1:n
        abs(K[i, j] - K[j, i]) <= 1e-10 ||
            throw(ArgumentError("kij must be symmetric"))
    end
    for i in 1:n
        abs(K[i, i]) <= 1e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
    end

    if masses === nothing
        return xx, mm, ss, ee, K
    end

    MW = _vector(masses, "molar_mass_g_mol")
    length(MW) == n ||
        throw(ArgumentError("molar_mass_g_mol has the wrong dimension"))
    all(MW .> 0) || throw(ArgumentError("molar masses must be positive"))

    xx, mm, ss, ee, K, MW
end

_diameters(T, sigma, epsilon) =
    sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))

function _core(T, rho, x, m, sigma, epsilon, kij)
    isfinite(rho) && rho > 0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    d = _diameters(T, sigma, epsilon)
    rho_a = rho * NA * ANGSTROM_M^3
    moments = [dot(x, m .* d.^q) for q in 0:3]
    zeta = (π / 6) .* rho_a .* moments
    z0, z1, z2, z3 = zeta

    z0 > 0 || throw(ArgumentError("invalid segment moment"))
    z3 < 1 || throw(ArgumentError("packing fraction is outside the physical range"))

    mbar = dot(x, m)

    zhs = z3 / (1 - z3) +
          3 * z1 * z2 / (z0 * (1 - z3)^2) +
          z2^3 * (3 - z3) / (z0 * (1 - z3)^3)

    n = length(x)
    gii = zeros(n)
    rhodg = zeros(n)

    for i in 1:n
        dij = d[i] / 2
        gii[i] = 1 / (1 - z3) +
                  3 * dij * z2 / (1 - z3)^2 +
                  2 * dij^2 * z2^2 / (1 - z3)^3

        rhodg[i] = z3 / (1 - z3)^2 +
                   dij * (3 * z2 / (1 - z3)^2 +
                          6 * z2 * z3 / (1 - z3)^3) +
                   dij^2 * (4 * z2^2 / (1 - z3)^3 +
                            6 * z2^2 * z3 / (1 - z3)^4)
    end

    zhc = mbar * zhs -
          sum(x[i] * (m[i] - 1) * rhodg[i] / gii[i] for i in 1:n)

    c1den = 1 +
            mbar * (8 * z3 - 2 * z3^2) / (1 - z3)^4 +
            (1 - mbar) * (20 * z3 - 27 * z3^2 + 12 * z3^3 - 2 * z3^4) /
            ((1 - z3)^2 * (2 - z3)^2)
    c1 = 1 / c1den

    aa = ACOEFF[:, 1] .+
         ((mbar - 1) / mbar) .* ACOEFF[:, 2] .+
         ((mbar - 1) / mbar) * ((mbar - 2) / mbar) .* ACOEFF[:, 3]

    bb = BCOEFF[:, 1] .+
         ((mbar - 1) / mbar) .* BCOEFF[:, 2] .+
         ((mbar - 1) / mbar) * ((mbar - 2) / mbar) .* BCOEFF[:, 3]

    powers = z3 .^ POWERS
    I1 = dot(aa, powers)
    I2 = dot(bb, powers)

    dηI1 = dot(aa .* (POWERS .+ 1), powers)
    dηI2 = dot(bb .* (POWERS .+ 1), powers)

    c2 = -c1^2 * (
        mbar * (-4 * z3^2 + 20 * z3 + 8) / (1 - z3)^5 +
        (1 - mbar) * (2 * z3^3 + 12 * z3^2 - 48 * z3 + 40) /
        ((1 - z3)^3 * (2 - z3)^3)
    )

    m2es3 = 0.0
    m2e2s3 = 0.0

    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2
        eij = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        m2es3 += weight * eij / T
        m2e2s3 += weight * (eij / T)^2
    end

    zdisp = -2 * π * rho_a * dηI1 * m2es3 -
            π * rho_a * mbar * (c1 * dηI2 + c2 * z3 * I2) * m2e2s3

    Z = 1 + zhc + zdisp

    ahs = (
        3 * z1 * z2 / (1 - z3) +
        z2^3 / (z3 * (1 - z3)^2) +
        (z2^3 / z3^2 - z0) * log(1 - z3)
    ) / z0

    ahc = mbar * ahs -
          sum(x[i] * (m[i] - 1) * log(gii[i]) for i in 1:n)

    adisp = -2 * π * rho_a * I1 * m2es3 -
            π * rho_a * mbar * c1 * I2 * m2e2s3

    areduced = ahc + adisp

    (
        rho_mol_m3 = rho,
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

function _pressure_eta(T, eta, x, m, sigma, epsilon, kij)
    0 < eta < ETA_MAX || return NaN

    d = _diameters(T, sigma, epsilon)
    rho_a = 6 * eta / (π * dot(x, m .* d.^3))

    # rho_a is molecules per Å³; convert to mol/m³ by dividing by N_A
    # and converting Å³ to m³.
    rho = rho_a / (NA * ANGSTROM_M^3)

    c = _core(T, rho, x, m, sigma, epsilon, kij)
    c.Z * rho * R * T
end

function _rho_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    rho_a = 6 * eta / (π * dot(x, m .* d.^3))
    rho_a / (NA * ANGSTROM_M^3)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    upper = ETA_MAX * (1 - 1e-12)
    grid = sort(unique(vcat(
        10.0 .^ range(-12, log10(upper), length=600),
        range(1e-8, upper, length=600)
    )))

    vals = fill(NaN, length(grid))
    for i in eachindex(grid)
        vals[i] = try
            _pressure_eta(T, grid[i], x, m, sigma, epsilon, kij) - P
        catch
            NaN
        end
    end

    roots = Float64[]

    for i in 1:length(grid)-1
        f1, f2 = vals[i], vals[i + 1]
        isfinite(f1) && isfinite(f2) || continue

        if f1 == 0
            push!(roots, grid[i])
        elseif (f1 < 0) != (f2 < 0)
            lo, hi = grid[i], grid[i + 1]
            flo = f1
            root = (lo + hi) / 2

            for _ in 1:140
                root = (lo + hi) / 2
                fm = try
                    _pressure_eta(T, root, x, m, sigma, epsilon, kij) - P
                catch
                    NaN
                end
                isfinite(fm) || break

                if abs(fm) <= 1e-11 * max(P, 1)
                    break
                end

                if (flo < 0) != (fm < 0)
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
    for root in roots
        if !isempty(unique_roots) &&
           abs(root - unique_roots[end]) <= 1e-6
            continue
        end
        push!(unique_roots, root)
    end
    unique_roots
end

function _composition_gradient(T, rho, x, m, sigma, epsilon, kij, abase)
    n = length(x)
    grad = zeros(n)

    for k in 1:n
        h = 1e-6 * max(1, abs(x[k]))

        if x[k] > h
            xp = copy(x)
            xm = copy(x)
            xp[k] += h
            xm[k] -= h
            ap = _core(T, rho, xp, m, sigma, epsilon, kij).a
            am = _core(T, rho, xm, m, sigma, epsilon, kij).a
            grad[k] = (ap - am) / (2 * h)
        else
            xp = copy(x)
            xp[k] += h
            ap = _core(T, rho, xp, m, sigma, epsilon, kij).a
            grad[k] = (ap - abase) / h
        end
    end

    grad
end

function _temperature_gradient(T, rho, x, m, sigma, epsilon, kij)
    h = max(1e-4, 1e-4 * T)
    ap = _core(T + h, rho, x, m, sigma, epsilon, kij).a
    am = _core(T - h, rho, x, m, sigma, epsilon, kij).a
    (ap - am) / (2 * h)
end

function _failed(n)
    q = fill(NaN, n)
    (
        rho_mol_m3 = NaN,
        rho_kg_m3 = NaN,
        mass_density_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        phi = copy(q),
        lnphi = q,
        converged = false
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    xx, mm, ss, ee, K, MW = _validate(
        T_K, x, m, sigma_A, epsilon_K, kij;
        masses=molar_mass_g_mol
    )

    isfinite(P_Pa) && P_Pa > 0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    ph = lowercase(strip(string(phase)))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T_K, P_Pa, xx, mm, ss, ee, K)
    positive_roots = Float64[]

    for eta in roots
        rho = _rho_eta(T_K, eta, xx, mm, ss, ee)
        c = _core(T_K, rho, xx, mm, ss, ee, K)
        isfinite(c.Z) && c.Z > 0 && push!(positive_roots, eta)
    end

    isempty(positive_roots) && return _failed(length(xx))

    chosen = if ph == "vapor"
        first(positive_roots)
    elseif ph == "liquid"
        last(positive_roots)
    else
        scores = Float64[]
        for eta in positive_roots
            rho = _rho_eta(T_K, eta, xx, mm, ss, ee)
            c = _core(T_K, rho, xx, mm, ss, ee, K)
            push!(scores, c.a + c.Z - 1 - log(c.Z))
        end
        positive_roots[argmin(scores)]
    end

    rho = _rho_eta(T_K, chosen, xx, mm, ss, ee)
    c = _core(T_K, rho, xx, mm, ss, ee, K)

    grad = _composition_gradient(T_K, rho, xx, mm, ss, ee, K, c.a)
    mu = c.a .+ (c.Z - 1) .+ grad .- dot(xx, grad)
    lnphi = mu .- log(c.Z)

    dadt = _temperature_gradient(T_K, rho, xx, mm, ss, ee, K)
    Hres = R * T_K * (-T_K * dadt + c.Z - 1)
    Sres = R * (-T_K * dadt - c.a + log(c.Z))
    rho_mass = rho * dot(xx, MW) / 1000

    (
        rho_mol_m3 = rho,
        rho_kg_m3 = rho_mass,
        mass_density_kg_m3 = rho_mass,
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
    xx, mm, ss, ee, K = _validate(
        T_K, x, m, sigma_A, epsilon_K, kij
    )

    isfinite(rho_mol_m3) && rho_mol_m3 > 0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    c = _core(T_K, rho_mol_m3, xx, mm, ss, ee, K)

    (
        P_Pa = c.Z * rho_mol_m3 * R * T_K,
        Z = c.Z,
        Ares_J_mol = c.Ares_J_mol,
        converged = isfinite(c.Z)
    )
end

_logistic(v) = 1 / (1 + exp(-clamp(v, -40, 40)))
_logit(y) = log(y / (1 - y))

function _bubble_residual(u, v, T, xl, m, sigma, epsilon, MW, kij)
    p = exp(clamp(u, log(1e-2), log(1e11)))
    y1 = _logistic(v)
    y = [y1, 1 - y1]

    liquid = try
        evaluate_state(T, p, xl, m, sigma, epsilon, MW, kij, "liquid")
    catch
        nothing
    end
    vapor = try
        evaluate_state(T, p, y, m, sigma, epsilon, MW, kij, "vapor")
    catch
        nothing
    end

    liquid === nothing && return nothing
    vapor === nothing && return nothing
    liquid.converged && vapor.converged || return nothing

    r = [
        log(xl[1]) + liquid.lnphi[1] - log(y[1]) - vapor.lnphi[1],
        log(xl[2]) + liquid.lnphi[2] - log(y[2]) - vapor.lnphi[2]
    ]

    r, liquid, vapor, p, y
end

function _bubble_attempt(T, xl, m, sigma, epsilon, MW, kij, p0, y0)
    u = log(p0)
    v = _logit(clamp(y0, 1e-8, 1 - 1e-8))
    best = Inf
    bestdata = nothing

    for _ in 1:80
        current = _bubble_residual(u, v, T, xl, m, sigma, epsilon, MW, kij)
        current === nothing && return nothing

        r, liquid, vapor, p, y = current
        nr = maximum(abs.(r))

        if nr < best
            best = nr
            bestdata = (p, y, liquid, vapor)
        end
        nr < 1e-8 && return bestdata

        hu = 2e-4
        hv = 2e-4
        rp = _bubble_residual(u + hu, v, T, xl, m, sigma, epsilon, MW, kij)
        rm = _bubble_residual(u - hu, v, T, xl, m, sigma, epsilon, MW, kij)
        sp = _bubble_residual(u, v + hv, T, xl, m, sigma, epsilon, MW, kij)
        sm = _bubble_residual(u, v - hv, T, xl, m, sigma, epsilon, MW, kij)

        any(z -> z === nothing, (rp, rm, sp, sm)) && return nothing

        J11 = (rp[1][1] - rm[1][1]) / (2 * hu)
        J21 = (rp[1][2] - rm[1][2]) / (2 * hu)
        J12 = (sp[1][1] - sm[1][1]) / (2 * hv)
        J22 = (sp[1][2] - sm[1][2]) / (2 * hv)

        detJ = J11 * J22 - J12 * J21
        isfinite(detJ) && abs(detJ) > 1e-14 || return nothing

        step1 = (-r[1] * J22 + J12 * r[2]) / detJ
        step2 = (J21 * r[1] - J11 * r[2]) / detJ

        accepted = false
        for damping in (1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125)
            un = u + damping * step1
            vn = v + damping * step2
            candidate = _bubble_residual(
                un, vn, T, xl, m, sigma, epsilon, MW, kij
            )
            candidate === nothing && continue
            maximum(abs.(candidate[1])) < nr || continue
            u, v = un, vn
            accepted = true
            break
        end

        accepted || return nothing
    end

    best < 1e-5 ? bestdata : nothing
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    _, mm, ss, ee, K, MW = _validate(
        T_K, [0.5, 0.5], m, sigma_A, epsilon_K, kij;
        masses=molar_mass_g_mol
    )

    length(mm) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))

    xl = if x_liquid isa Number
        [Float64(x_liquid), 1 - Float64(x_liquid)]
    else
        _vector(x_liquid, "x_liquid")
    end

    length(xl) == 2 ||
        throw(ArgumentError("x_liquid must be scalar or length two"))
    all(isfinite, xl) && all(xl .> 0) ||
        throw(ArgumentError("bubble-point liquid fractions must be positive"))
    abs(sum(xl) - 1) <= 1e-8 ||
        throw(ArgumentError("x_liquid must sum to one"))
    xl ./= sum(xl)

    best = nothing
    bestnorm = Inf

    p_seeds = 10.0 .^ range(1, 9, length=13)
    y_seeds = (
        clamp(xl[1], 1e-4, 1 - 1e-4),
        0.01, 0.1, 0.5, 0.9, 0.99
    )

    for p0 in p_seeds, y0 in y_seeds
        candidate = try
            _bubble_attempt(T_K, xl, mm, ss, ee, MW, K, p0, y0)
        catch
            nothing
        end
        candidate === nothing && continue

        p, y, liquid, vapor = candidate
        check = _bubble_residual(
            log(p), _logit(y[1]), T_K, xl, mm, ss, ee, MW, K
        )
        check === nothing && continue

        nr = maximum(abs.(check[1]))
        if nr < bestnorm
            bestnorm = nr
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
    (
        P_Pa = p,
        y_vapor = y ./ sum(y),
        rho_liquid_mol_m3 = liquid.rho_mol_m3,
        rho_vapor_mol_m3 = vapor.rho_mol_m3,
        converged = bestnorm < 1e-6
    )
end

end