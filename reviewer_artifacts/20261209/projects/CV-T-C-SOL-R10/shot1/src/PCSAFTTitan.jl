module PCSAFTTitan

export evaluate_state, evaluate_pressure, bubble_point, R_GAS, AVOGADRO

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ETA_MAX = 0.7404

# Rows correspond to polynomial powers 0:6 and columns to the
# zeroth-, first-, and second-order chain-length coefficients.
const A_COEFF = [
      0.9105631445    -0.3084016918    -0.0906148351;
      0.6361281449     0.1860531159     0.4527842806;
      2.6861347891    -2.5030047259     0.5962700728;
    -26.547362491     21.419793629     -1.7241829131;
     97.759208784    -65.255885330     -4.1302112531;
   -159.59154087      83.318680481     13.776631870;
     91.297774084    -33.746922930     -8.6728470368
]

const B_COEFF = [
      0.7240946941    -0.5755498075     0.0976883116;
      2.2382791861     0.6995095521    -0.2557574982;
     -4.0025849485     3.8925673390    -9.1558561530;
    -21.003576815    -17.215471648     20.642075974;
     26.855641363    192.67226447     -38.804430052;
    206.55133841    -161.82646165      93.626774077;
   -355.60235612    -165.20769346     -29.666905585
]

function _validated_inputs(T, x, m, sigma, epsilon, kij;
                           pressure=nothing, density=nothing,
                           molar_mass=nothing, binary_required=false)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    n = length(xv)

    (1 <= n <= 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    binary_required && n != 2 &&
        throw(ArgumentError("bubble_point requires exactly two components"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))
    all(isfinite, xv) && all(z -> z >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx
    all(z -> isfinite(z) && z > 0.0, mv) ||
        throw(ArgumentError("segment numbers m must be finite and positive"))
    all(z -> isfinite(z) && z > 0.0, sv) ||
        throw(ArgumentError("segment diameters sigma_A must be finite and positive"))
    all(z -> isfinite(z) && z > 0.0, ev) ||
        throw(ArgumentError("epsilon_K values must be finite and positive"))

    kv = Float64.(Matrix(kij))
    size(kv) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(kv .- transpose(kv))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs(kv[i, i]) for i in 1:n) <= 1.0e-12 ||
        throw(ArgumentError("kij must have a zero diagonal"))

    if pressure !== nothing
        p = Float64(pressure)
        isfinite(p) && p > 0.0 ||
            throw(ArgumentError("pressure must be finite and positive"))
    end
    if density !== nothing
        rho = Float64(density)
        isfinite(rho) && rho > 0.0 ||
            throw(ArgumentError("molar density must be finite and positive"))
    end

    masses = nothing
    if molar_mass !== nothing
        masses = Float64.(collect(molar_mass))
        length(masses) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must have one entry per component"))
        all(z -> isfinite(z) && z > 0.0, masses) ||
            throw(ArgumentError("molar masses must be finite and positive"))
    end

    return T, xv, mv, sv, ev, kv, masses
end

function _diameters(T, sigma, epsilon)
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _density_scale(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    sum3 = sum(x .* m .* d.^3)
    scale = (pi / 6.0) * AVOGADRO * 1.0e-30 * sum3
    return d, scale
end

function _core(T, rho_mol, x, m, sigma, epsilon_K, kij)
    d, eta_scale = _density_scale(T, x, m, sigma, epsilon_K)
    eta = rho_mol * eta_scale
    0.0 < eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must lie between zero and $ETA_MAX"))

    rhoN = rho_mol * AVOGADRO * 1.0e-30
    mbar = sum(x .* m)

    zeta0 = (pi / 6.0) * rhoN * sum(x .* m)
    zeta1 = (pi / 6.0) * rhoN * sum(x .* m .* d)
    zeta2 = (pi / 6.0) * rhoN * sum(x .* m .* d.^2)
    zeta3 = eta
    om = 1.0 - zeta3

    Zhs = zeta3 / om +
          3.0 * zeta1 * zeta2 / (zeta0 * om^2) +
          zeta2^3 * (3.0 - zeta3) / (zeta0 * om^3)

    gii = similar(x)
    rhodg = similar(x)
    for i in eachindex(x)
        q = d[i] / 2.0
        gii[i] = 1.0 / om +
                 q * 3.0 * zeta2 / om^2 +
                 q^2 * 2.0 * zeta2^2 / om^3
        rhodg[i] = zeta3 / om^2 +
                   q * (3.0 * zeta2 / om^2 +
                        6.0 * zeta2 * zeta3 / om^3) +
                   q^2 * (4.0 * zeta2^2 / om^3 +
                          6.0 * zeta2^2 * zeta3 / om^4)
    end

    Zhc = mbar * Zhs
    for i in eachindex(x)
        Zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    chain1 = (mbar - 1.0) / mbar
    chain2 = chain1 * (mbar - 2.0) / mbar
    ai = A_COEFF[:, 1] .+ chain1 .* A_COEFF[:, 2] .+
         chain2 .* A_COEFF[:, 3]
    bi = B_COEFF[:, 1] .+ chain1 .* B_COEFF[:, 2] .+
         chain2 .* B_COEFF[:, 3]

    I1 = 0.0
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0
    power = 1.0
    for j in 0:6
        I1 += ai[j + 1] * power
        I2 += bi[j + 1] * power
        detaI1 += ai[j + 1] * (j + 1.0) * power
        detaI2 += bi[j + 1] * (j + 1.0) * power
        power *= eta
    end

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4 +
           (1.0 - mbar) *
           (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
           ((1.0 - eta)^2 * (2.0 - eta)^2)
    C1 = 1.0 / cden
    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta)^3 * (2.0 - eta)^3)
    )

    mix1 = 0.0
    mix2 = 0.0
    for i in eachindex(x), j in eachindex(x)
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon_K[i] * epsilon_K[j]) * (1.0 - kij[i, j])
        prefactor = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        reduced_epsilon = epsilonij / T
        mix1 += prefactor * reduced_epsilon
        mix2 += prefactor * reduced_epsilon^2
    end

    Zdisp = -2.0 * pi * rhoN * detaI1 * mix1 -
            pi * rhoN * mbar *
            (C1 * detaI2 + C2 * eta * I2) * mix2
    Z = 1.0 + Zhc + Zdisp

    ahs = (
        3.0 * zeta1 * zeta2 / om +
        zeta2^3 / (zeta3 * om^2) +
        (zeta2^3 / zeta3^2 - zeta0) * log(om)
    ) / zeta0

    ahc = mbar * ahs
    for i in eachindex(x)
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * pi * rhoN * I1 * mix1 -
            pi * rhoN * mbar * C1 * I2 * mix2
    ares = ahc + adisp
    pressure = Z * R_GAS * T * rho_mol

    return (
        P=pressure,
        Z=Z,
        ares=ares,
        eta=eta,
        ahc=ahc,
        adisp=adisp
    )
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    _, scale = _density_scale(T, x, m, sigma, epsilon)
    eta / scale
end

function _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    _core(T, rho, x, m, sigma, epsilon, kij).P
end

function _bisect_eta(T, target, lo, hi, flo, fhi, x, m, sigma, epsilon, kij)
    if flo == 0.0
        return lo
    elseif fhi == 0.0
        return hi
    end

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _pressure_at_eta(T, mid, x, m, sigma, epsilon, kij) - target
        if abs(fm) <= max(1.0e-7, 1.0e-10 * target) ||
           abs(hi - lo) <= 1.0e-12 * max(mid, 1.0e-8)
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end
    return 0.5 * (lo + hi)
end

function _density_roots(T, target, x, m, sigma, epsilon, kij)
    etas = Float64[]
    append!(etas, exp.(range(log(1.0e-12), log(0.02), length=360)))
    scan_max = ETA_MAX * (1.0 - 1.0e-10)
    append!(etas, range(0.0205, scan_max, length=640))

    roots_eta = Float64[]
    previous_eta = etas[1]
    previous_f = _pressure_at_eta(
        T, previous_eta, x, m, sigma, epsilon, kij
    ) - target

    for eta in Iterators.drop(etas, 1)
        f = _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij) - target
        if isfinite(previous_f) && isfinite(f)
            if f == 0.0
                push!(roots_eta, eta)
            elseif signbit(f) != signbit(previous_f)
                root = _bisect_eta(
                    T, target, previous_eta, eta, previous_f, f,
                    x, m, sigma, epsilon, kij
                )
                if isempty(roots_eta) ||
                   abs(root - roots_eta[end]) > 1.0e-8 * max(root, 1.0e-8)
                    push!(roots_eta, root)
                end
            end
        end
        previous_eta = eta
        previous_f = f
    end

    roots = Float64[]
    for eta in roots_eta
        h = min(max(eta * 1.0e-5, 1.0e-11), eta / 3.0,
                (ETA_MAX - eta) / 3.0)
        if h > 0.0
            dp = _pressure_at_eta(T, eta + h, x, m, sigma, epsilon, kij) -
                 _pressure_at_eta(T, eta - h, x, m, sigma, epsilon, kij)
            if isfinite(dp) && dp > 0.0
                push!(roots, _rho_from_eta(T, eta, x, m, sigma, epsilon))
            end
        end
    end
    sort!(roots)
    return roots
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && throw(ErrorException(
        "no mechanically stable PC-SAFT density root was found"
    ))

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    best_rho = roots[1]
    best_g = Inf
    for rho in roots
        c = _core(T, rho, x, m, sigma, epsilon, kij)
        # At fixed T, P, and composition, the ideal contribution is common.
        gres = c.ares + c.Z - 1.0 - log(c.Z)
        if isfinite(gres) && gres < best_g
            best_g = gres
            best_rho = rho
        end
    end
    return best_rho
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    n = x .* rho
    ntotal = rho
    result = similar(x)

    function extensive_residual(ntrial)
        total = sum(ntrial)
        trial_x = ntrial ./ total
        return total * _core(T, total, trial_x, m, sigma, epsilon, kij).ares
    end

    f0 = ntotal * c.ares
    for i in eachindex(x)
        h = max(abs(n[i]) * 1.0e-5, ntotal * 1.0e-7)
        if n[i] > 2.1 * h
            np2 = copy(n)
            np1 = copy(n)
            nm1 = copy(n)
            nm2 = copy(n)
            np2[i] += 2.0 * h
            np1[i] += h
            nm1[i] -= h
            nm2[i] -= 2.0 * h
            mu_res = (
                -extensive_residual(np2) +
                8.0 * extensive_residual(np1) -
                8.0 * extensive_residual(nm1) +
                extensive_residual(nm2)
            ) / (12.0 * h)
        else
            np1 = copy(n)
            np2 = copy(n)
            np1[i] += h
            np2[i] += 2.0 * h
            mu_res = (
                -3.0 * f0 +
                4.0 * extensive_residual(np1) -
                extensive_residual(np2)
            ) / (2.0 * h)
        end
        result[i] = mu_res - log(c.Z)
    end
    return result
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = min(1.0e-4 * T, 0.2 * T)
    am2 = _core(T - 2.0 * h, rho, x, m, sigma, epsilon, kij).ares
    am1 = _core(T - h, rho, x, m, sigma, epsilon, kij).ares
    ap1 = _core(T + h, rho, x, m, sigma, epsilon, kij).ares
    ap2 = _core(T + 2.0 * h, rho, x, m, sigma, epsilon, kij).ares
    return (am2 - 8.0 * am1 + 8.0 * ap1 - ap2) / (12.0 * h)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Inputs and outputs
are SI except for `sigma_A`, which is in angstrom, and `epsilon_K`, which is
the segment energy divided by Boltzmann's constant in kelvin.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, mv, sv, ev, kv, _ = _validated_inputs(
        T_K, x, m, sigma_A, epsilon_K, kij; density=rho_mol_m3
    )
    rho = Float64(rho_mol_m3)
    c = _core(T, rho, xv, mv, sv, ev, kv)
    return (
        P_Pa=c.P,
        Z=c.Z,
        Ares_J_mol=R_GAS * T * c.ares,
        converged=isfinite(c.P) && isfinite(c.Z) && c.Z > 0.0
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous one- or two-component PC-SAFT state. `phase` is
`"stable"`, `"vapor"`, or `"liquid"`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, mv, sv, ev, kv, masses = _validated_inputs(
        T_K, x, m, sigma_A, epsilon_K, kij;
        pressure=P_Pa, molar_mass=molar_mass_g_mol
    )
    phase_s = lowercase(String(phase))
    phase_s in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    P = Float64(P_Pa)
    rho = _select_density(T, P, xv, mv, sv, ev, kv, phase_s)
    c = _core(T, rho, xv, mv, sv, ev, kv)
    lnphi = _lnphi(T, rho, xv, mv, sv, ev, kv)
    da_dT = _temperature_derivative(T, rho, xv, mv, sv, ev, kv)

    Ares = R_GAS * T * c.ares
    Hres = R_GAS * T * (-T * da_dT + c.Z - 1.0)
    # This is the residual entropy relative to the ideal gas at the
    # same temperature and molar density.
    Sres = R_GAS * (-T * da_dT - c.ares)
    mean_mass_kg_mol = sum(xv .* masses) * 1.0e-3

    return (
        rho_mol_m3=rho,
        rho_kg_m3=rho * mean_mass_kg_mol,
        Z=c.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=exp.(clamp.(lnphi, -700.0, 700.0)),
        converged=all(isfinite, lnphi) &&
                  all(isfinite, (rho, c.Z, Ares, Hres, Sres)) &&
                  c.Z > 0.0
    )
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

function _bubble_at_pressure(T, P, x, m, sigma, epsilon, kij, yseed)
    rhoL = try
        _select_density(T, P, x, m, sigma, epsilon, kij, "liquid")
    catch
        return nothing
    end
    lnphiL = _lnphi(T, rhoL, x, m, sigma, epsilon, kij)

    y = clamp.(copy(yseed), 1.0e-12, 1.0)
    y ./= sum(y)
    rhoV = NaN
    converged = false

    for _ in 1:80
        rhoV = try
            _select_density(T, P, y, m, sigma, epsilon, kij, "vapor")
        catch
            return nothing
        end
        rhoL / rhoV > 1.001 || return nothing

        lnphiV = _lnphi(T, rhoV, y, m, sigma, epsilon, kij)
        logK = clamp.(lnphiL .- lnphiV, -100.0, 100.0)
        weights = x .* exp.(logK)
        total = sum(weights)
        isfinite(total) && total > 0.0 || return nothing
        ynew = weights ./ total
        err = maximum(abs.(
            log.(max.(ynew, 1.0e-300)) .-
            log.(max.(y, 1.0e-300))
        ))
        if err < 2.0e-9
            y = ynew
            converged = true
            break
        end
        y .= 0.45 .* y .+ 0.55 .* ynew
        y ./= sum(y)
    end
    converged || return nothing

    rhoV = try
        _select_density(T, P, y, m, sigma, epsilon, kij, "vapor")
    catch
        return nothing
    end
    rhoL / rhoV > 1.001 || return nothing
    lnphiV = _lnphi(T, rhoV, y, m, sigma, epsilon, kij)
    logK = clamp.(lnphiL .- lnphiV, -100.0, 100.0)
    weights = x .* exp.(logK)
    residual = sum(weights) - 1.0
    yfinal = weights ./ sum(weights)
    return residual, yfinal, rhoL, rhoV
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point from equality of component
fugacities. A failed phase split is returned with `converged=false`.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mv, sv, ev, kv, _ = _validated_inputs(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol, binary_required=true
    )

    previous = nothing
    lower = nothing
    upper = nothing
    yseed = copy(x)

    for logP in range(log(1.0e-2), log(1.0e9), length=72)
        P = exp(logP)
        value = _bubble_at_pressure(T, P, x, mv, sv, ev, kv, yseed)
        value === nothing && continue
        f, y, rhoL, rhoV = value
        yseed = y

        if abs(f) < 1.0e-8
            return (
                P_Pa=P,
                y_vapor=y,
                rho_liquid_mol_m3=rhoL,
                rho_vapor_mol_m3=rhoV,
                converged=true
            )
        end

        if previous !== nothing
            p0, f0, y0 = previous
            if signbit(f) != signbit(f0)
                lower = (p0, f0, y0)
                upper = (P, f, y)
                break
            end
        end
        previous = (P, f, y)
    end

    lower === nothing && return _bubble_failure()

    plo, flo, ylo = lower
    phi, fhi, yhi = upper
    best = nothing

    for _ in 1:80
        pmid = sqrt(plo * phi)
        yguess = sqrt.(max.(ylo, 1.0e-300) .* max.(yhi, 1.0e-300))
        yguess ./= sum(yguess)
        value = _bubble_at_pressure(T, pmid, x, mv, sv, ev, kv, yguess)
        value === nothing && return _bubble_failure()

        fm, ym, rhoL, rhoV = value
        best = (pmid, fm, ym, rhoL, rhoV)
        if abs(fm) < 2.0e-8 || abs(log(phi / plo)) < 2.0e-9
            return (
                P_Pa=pmid,
                y_vapor=ym ./ sum(ym),
                rho_liquid_mol_m3=rhoL,
                rho_vapor_mol_m3=rhoV,
                converged=true
            )
        end

        if signbit(fm) == signbit(flo)
            plo, flo, ylo = pmid, fm, ym
        else
            phi, fhi, yhi = pmid, fm, ym
        end
    end

    best === nothing && return _bubble_failure()
    P, f, y, rhoL, rhoV = best
    return (
        P_Pa=P,
        y_vapor=y ./ sum(y),
        rho_liquid_mol_m3=rhoL,
        rho_vapor_mol_m3=rhoV,
        converged=abs(f) < 1.0e-6
    )
end

end