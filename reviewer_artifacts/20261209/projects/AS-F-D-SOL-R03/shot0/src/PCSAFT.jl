module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = 0.7404
const BUBBLE_P_MIN = 1.0
const BUBBLE_P_MAX = 1.0e10

# Rows correspond to powers 0:6. Columns correspond to the 0, 1, and 2
# chain-length contributions in equations A.18 and A.19.
const A_COEFF = [
     0.9105631445    -0.3084016918   -0.0906148351;
     0.6361281449     0.1860531159    0.4527842806;
     2.6861347891    -2.5030047259    0.5962700728;
   -26.547362491     21.419793629    -1.7241829131;
    97.759208784    -65.255885330    -4.1302112531;
  -159.59154087      83.318680481    13.776631870;
    91.297774084    -33.746922930    -8.6728470368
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

function _float_vector(v, name::String)
    local result
    try
        result = Float64.(collect(v))
    catch
        throw(ArgumentError("$name must be a finite numeric vector"))
    end
    isempty(result) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain only finite values"))
    return result
end

function _normalize_composition(x)
    z = _float_vector(x, "composition")
    any(v -> v < 0.0, z) &&
        throw(ArgumentError("composition entries must be nonnegative"))
    total = sum(z)
    (isfinite(total) && total > 0.0) ||
        throw(ArgumentError("composition must have a positive sum"))
    z ./= total
    return z
end

function _validate_model(x, m, sigma_A, epsilon_K, kij)
    xv = _normalize_composition(x)
    n = length(xv)
    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))

    mv = _float_vector(m, "m")
    sv = _float_vector(sigma_A, "sigma_A")
    ev = _float_vector(epsilon_K, "epsilon_K")
    (length(mv) == n && length(sv) == n && length(ev) == n) ||
        throw(ArgumentError("x, m, sigma_A, and epsilon_K must have equal lengths"))
    all(v -> v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers m must be positive"))
    all(v -> v > 0.0, sv) ||
        throw(ArgumentError("all sigma_A values must be positive"))
    all(v -> v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be positive"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a square matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij dimensions must match the component count"))
    local kv
    try
        kv = Float64.(Matrix(kij))
    catch
        throw(ArgumentError("kij must be a finite numeric matrix"))
    end
    all(isfinite, kv) ||
        throw(ArgumentError("kij must contain only finite values"))
    maximum(abs.(kv .- transpose(kv))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.([kv[i, i] for i in 1:n])) <= 1.0e-12 ||
        throw(ArgumentError("kij must have a zero diagonal"))

    return xv, mv, sv, ev, kv
end

function _validate_molar_mass(molar_mass_g_mol, n::Int)
    mw = _float_vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(mw) == n ||
        throw(ArgumentError("molar_mass_g_mol must match the component count"))
    all(v -> v > 0.0, mw) ||
        throw(ArgumentError("all molar masses must be positive"))
    return mw
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _chain_coefficients(mbar, table)
    f1 = (mbar - 1.0) / mbar
    f2 = (mbar - 1.0) * (mbar - 2.0) / (mbar * mbar)
    return table[:, 1] .+ f1 .* table[:, 2] .+ f2 .* table[:, 3]
end

function _nan_core()
    return (
        valid = false,
        ares = NaN,
        ahc = NaN,
        adisp = NaN,
        Z = NaN,
        Zhc = NaN,
        Zdisp = NaN,
        eta = NaN
    )
end

function _core(T, rho_mol, x, m, sigma, epsilon, kij)
    (isfinite(T) && T > 0.0 && isfinite(rho_mol) && rho_mol > 0.0) ||
        return _nan_core()

    rho_number = rho_mol * NUMBER_DENSITY_FACTOR
    d = _diameters(T, sigma, epsilon)
    xi = zeros(Float64, 4)
    for power in 0:3
        xi[power + 1] =
            (pi / 6.0) * rho_number *
            sum(x .* m .* (d .^ power))
    end

    xi0, xi1, xi2, eta = xi
    (isfinite(eta) && 0.0 < eta < ETA_MAX && xi0 > 0.0) ||
        return _nan_core()

    om = 1.0 - eta
    a_hs =
        3.0 * xi1 * xi2 / (xi0 * om) +
        xi2^3 / (xi0 * eta * om^2) +
        (xi2^3 / (xi0 * eta^2) - 1.0) * log1p(-eta)

    n = length(x)
    gii = zeros(Float64, n)
    rho_dgii = zeros(Float64, n)
    for i in 1:n
        q = 0.5 * d[i]
        gii[i] =
            1.0 / om +
            q * 3.0 * xi2 / om^2 +
            q^2 * 2.0 * xi2^2 / om^3
        rho_dgii[i] =
            eta / om^2 +
            q * (3.0 * xi2 / om^2 + 6.0 * xi2 * eta / om^3) +
            q^2 * (4.0 * xi2^2 / om^3 +
                   6.0 * xi2^2 * eta / om^4)
    end
    all(v -> isfinite(v) && v > 0.0, gii) || return _nan_core()

    mbar = sum(x .* m)
    ahc = mbar * a_hs -
          sum(x .* (m .- 1.0) .* log.(gii))

    Zhs =
        eta / om +
        3.0 * xi1 * xi2 / (xi0 * om^2) +
        xi2^3 * (3.0 - eta) / (xi0 * om^3)
    Zhc = mbar * Zhs -
          sum(x .* (m .- 1.0) .* rho_dgii ./ gii)

    ai = _chain_coefficients(mbar, A_COEFF)
    bi = _chain_coefficients(mbar, B_COEFF)
    I1 = 0.0
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0
    for j in 0:6
        ep = eta^j
        I1 += ai[j + 1] * ep
        I2 += bi[j + 1] * ep
        detaI1 += ai[j + 1] * (j + 1) * ep
        detaI2 += bi[j + 1] * (j + 1) * ep
    end

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        reduced_epsilon = epsilonij / T
        mix1 += weight * reduced_epsilon
        mix2 += weight * reduced_epsilon^2
    end

    q1 = (8.0 * eta - 2.0 * eta^2) / om^4
    q2 = (20.0 * eta - 27.0 * eta^2 +
          12.0 * eta^3 - 2.0 * eta^4) /
         ((1.0 - eta) * (2.0 - eta))^2
    C1 = 1.0 / (1.0 + mbar * q1 + (1.0 - mbar) * q2)

    c2inner =
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta) * (2.0 - eta))^3
    C2 = -C1^2 * c2inner

    adisp =
        -2.0 * pi * rho_number * I1 * mix1 -
        pi * rho_number * mbar * C1 * I2 * mix2

    Zdisp =
        -2.0 * pi * rho_number * detaI1 * mix1 -
        pi * rho_number * mbar *
        (C1 * detaI2 + C2 * eta * I2) * mix2

    ares = ahc + adisp
    Z = 1.0 + Zhc + Zdisp
    valid = all(isfinite, (ares, ahc, adisp, Z, Zhc, Zdisp)) && Z > 0.0
    return (
        valid = valid,
        ares = ares,
        ahc = ahc,
        adisp = adisp,
        Z = Z,
        Zhc = Zhc,
        Zdisp = Zdisp,
        eta = eta
    )
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-4 * T, 1.0e-4)
    fmm = _core(T - 2.0h, rho, x, m, sigma, epsilon, kij).ares
    fm  = _core(T - h, rho, x, m, sigma, epsilon, kij).ares
    fp  = _core(T + h, rho, x, m, sigma, epsilon, kij).ares
    fpp = _core(T + 2.0h, rho, x, m, sigma, epsilon, kij).ares
    all(isfinite, (fmm, fm, fp, fpp)) || return NaN
    return (fmm - 8.0 * fm + 8.0 * fp - fpp) / (12.0h)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, base)
    ncomp = length(x)
    result = fill(NaN, ncomp)
    (base.valid && base.Z > 0.0) || return result
    volume = 1.0 / rho

    function total_residual(nvec)
        ntotal = sum(nvec)
        (isfinite(ntotal) && ntotal > 0.0 &&
         all(v -> v >= 0.0 && isfinite(v), nvec)) || return NaN
        xx = nvec ./ ntotal
        rr = ntotal / volume
        c = _core(T, rr, xx, m, sigma, epsilon, kij)
        return c.valid ? ntotal * c.ares : NaN
    end

    nbase = copy(x)
    f0 = total_residual(nbase)
    isfinite(f0) || return result

    for k in 1:ncomp
        derivative = NaN
        if nbase[k] > 1.0e-6
            h = min(1.0e-5, 0.2 * nbase[k])
            nm2 = copy(nbase); nm2[k] -= 2.0h
            nm1 = copy(nbase); nm1[k] -= h
            np1 = copy(nbase); np1[k] += h
            np2 = copy(nbase); np2[k] += 2.0h
            fm2 = total_residual(nm2)
            fm1 = total_residual(nm1)
            fp1 = total_residual(np1)
            fp2 = total_residual(np2)
            if all(isfinite, (fm2, fm1, fp1, fp2))
                derivative =
                    (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0h)
            end
        else
            h = 1.0e-6
            values = zeros(Float64, 4)
            good = true
            for q in 1:4
                np = copy(nbase)
                np[k] += q * h
                values[q] = total_residual(np)
                good &= isfinite(values[q])
            end
            if good
                derivative =
                    (-25.0 * f0 + 48.0 * values[1] -
                     36.0 * values[2] + 16.0 * values[3] -
                     3.0 * values[4]) / (12.0h)
            end
        end
        result[k] = derivative - log(base.Z)
    end
    return result
end

function _eta_factor(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    return (pi / 6.0) * NUMBER_DENSITY_FACTOR *
           sum(x .* m .* d.^3)
end

function _pressure_value(T, rho, x, m, sigma, epsilon, kij)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    return c.valid ? rho * R * T * c.Z : NaN
end

function _bisect_density(T, target_P, lo, hi, x, m, sigma, epsilon, kij)
    flo = _pressure_value(T, lo, x, m, sigma, epsilon, kij) - target_P
    fhi = _pressure_value(T, hi, x, m, sigma, epsilon, kij) - target_P
    (isfinite(flo) && isfinite(fhi) && flo * fhi <= 0.0) || return NaN

    for _ in 1:120
        mid = 0.5 * (lo + hi)
        fm = _pressure_value(T, mid, x, m, sigma, epsilon, kij) - target_P
        isfinite(fm) || return NaN
        if abs(fm) <= max(1.0e-8 * target_P, 1.0e-4) ||
           abs(hi - lo) <= 1.0e-11 * max(mid, 1.0)
            return mid
        end
        if flo * fm <= 0.0
            hi = mid
            fhi = fm
        else
            lo = mid
            flo = fm
        end
    end
    return 0.5 * (lo + hi)
end

function _density_roots(T, target_P, x, m, sigma, epsilon, kij)
    factor = _eta_factor(T, x, m, sigma, epsilon)
    (isfinite(factor) && factor > 0.0) || return Float64[]

    eta_log = exp.(collect(range(log(1.0e-12), log(1.0e-2), length=180)))
    eta_linear = collect(range(1.0e-2, ETA_MAX, length=361))
    etas = sort!(unique(vcat(eta_log, eta_linear)))
    roots = Float64[]

    previous_rho = etas[1] / factor
    previous_f =
        _pressure_value(T, previous_rho, x, m, sigma, epsilon, kij) -
        target_P

    for q in 2:length(etas)
        rho = etas[q] / factor
        f = _pressure_value(T, rho, x, m, sigma, epsilon, kij) - target_P
        if isfinite(previous_f) && isfinite(f)
            root = NaN
            if previous_f == 0.0
                root = previous_rho
            elseif f == 0.0
                root = rho
            elseif previous_f * f < 0.0
                root = _bisect_density(
                    T, target_P, previous_rho, rho,
                    x, m, sigma, epsilon, kij
                )
            end
            if isfinite(root)
                if isempty(roots) ||
                   abs(root - roots[end]) >
                   1.0e-7 * max(root, roots[end], 1.0)
                    push!(roots, root)
                end
            end
        end
        previous_rho = rho
        previous_f = f
    end
    return roots
end

function _failed_state(n)
    return (
        rho_mol_m3 = NaN,
        rho_mass_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = fill(NaN, n),
        phi = fill(NaN, n),
        converged = false
    )
end

function _state_prevalidated(
    T, P, x, m, sigma, epsilon, mw, kij, phase::String
)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return _failed_state(length(x))

    index = 1
    if phase == "vapor"
        index = 1
    elseif phase == "liquid"
        index = length(roots)
    else
        scores = Float64[]
        for rho in roots
            c = _core(T, rho, x, m, sigma, epsilon, kij)
            if c.valid && c.Z > 0.0
                push!(scores, c.ares + c.Z - 1.0 - log(c.Z))
            else
                push!(scores, Inf)
            end
        end
        index = findmin(scores)[2]
    end

    rho = roots[index]
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    dadt = _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, c)
    Pcalc = rho * R * T * c.Z
    good =
        c.valid && isfinite(dadt) && all(isfinite, lnphi) &&
        abs(Pcalc - P) <= max(1.0e-6 * P, 1.0e-2)

    if !good
        return _failed_state(length(x))
    end

    Ares = R * T * c.ares
    Hres = R * T * (-T * dadt + c.Z - 1.0)
    Sres = R * (-T * dadt - c.ares + log(c.Z))
    rho_mass = rho * sum(x .* mw) / 1000.0
    phi = exp.(clamp.(lnphi, -700.0, 700.0))

    return (
        rho_mol_m3 = rho,
        rho_mass_kg_m3 = rho_mass,
        Z = c.Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lnphi,
        phi = phi,
        converged = true
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a specified molar density. External
units are K, mol/m^3, Pa, and J/mol. Segment diameters are supplied in Å.
"""
function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    (isfinite(T) && T > 0.0) ||
        throw(ArgumentError("T_K must be finite and positive"))
    (isfinite(rho) && rho > 0.0) ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    xv, mv, sv, ev, kv =
        _validate_model(x, m, sigma_A, epsilon_K, kij)
    c = _core(T, rho, xv, mv, sv, ev, kv)
    if !c.valid
        return (
            P_Pa = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            converged = false
        )
    end
    return (
        P_Pa = rho * R * T * c.Z,
        Z = c.Z,
        Ares_J_mol = R * T * c.ares,
        converged = true
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T = Float64(T_K)
    P = Float64(P_Pa)
    (isfinite(T) && T > 0.0) ||
        throw(ArgumentError("T_K must be finite and positive"))
    (isfinite(P) && P > 0.0) ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    xv, mv, sv, ev, kv =
        _validate_model(x, m, sigma_A, epsilon_K, kij)
    mw = _validate_molar_mass(molar_mass_g_mol, length(xv))
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    return _state_prevalidated(
        T, P, xv, mv, sv, ev, mw, kv, phase_name
    )
end

function _logistic(v)
    if v >= 0.0
        z = exp(-v)
        return 1.0 / (1.0 + z)
    else
        z = exp(v)
        return z / (1.0 + z)
    end
end

function _logit(p)
    q = clamp(p, 1.0e-12, 1.0 - 1.0e-12)
    return log(q / (1.0 - q))
end

function _bubble_residual(T, x, m, sigma, epsilon, mw, kij, u, v)
    if !(log(BUBBLE_P_MIN) <= u <= log(BUBBLE_P_MAX))
        return nothing
    end
    P = exp(u)
    y1 = _logistic(v)
    y = [y1, 1.0 - y1]

    liquid = _state_prevalidated(
        T, P, x, m, sigma, epsilon, mw, kij, "liquid"
    )
    vapor = _state_prevalidated(
        T, P, y, m, sigma, epsilon, mw, kij, "vapor"
    )
    (liquid.converged && vapor.converged) || return nothing
    liquid.rho_mol_m3 > vapor.rho_mol_m3 * (1.0 + 1.0e-6) ||
        return nothing

    r = [
        log(x[1]) + liquid.lnphi[1] -
        log(y[1]) - vapor.lnphi[1],
        log(x[2]) + liquid.lnphi[2] -
        log(y[2]) - vapor.lnphi[2]
    ]
    all(isfinite, r) || return nothing
    return (
        residual = r,
        P = P,
        y = y,
        liquid = liquid,
        vapor = vapor
    )
end

function _newton_bubble(
    T, x, m, sigma, epsilon, mw, kij, u0, v0
)
    u = clamp(u0, log(BUBBLE_P_MIN), log(BUBBLE_P_MAX))
    v = clamp(v0, -30.0, 30.0)

    for iteration in 1:60
        current =
            _bubble_residual(T, x, m, sigma, epsilon, mw, kij, u, v)
        current === nothing && return nothing
        r = current.residual
        rnorm = hypot(r[1], r[2])
        if rnorm < 1.0e-8
            return (
                state = current,
                iterations = iteration,
                norm = rnorm
            )
        end

        hu = 1.0e-4
        hv = 1.0e-4
        up = _bubble_residual(
            T, x, m, sigma, epsilon, mw, kij, u + hu, v
        )
        um = _bubble_residual(
            T, x, m, sigma, epsilon, mw, kij, u - hu, v
        )
        vp = _bubble_residual(
            T, x, m, sigma, epsilon, mw, kij, u, v + hv
        )
        vm = _bubble_residual(
            T, x, m, sigma, epsilon, mw, kij, u, v - hv
        )

        j11 = j21 = j12 = j22 = NaN
        if up !== nothing && um !== nothing
            j11 = (up.residual[1] - um.residual[1]) / (2.0hu)
            j21 = (up.residual[2] - um.residual[2]) / (2.0hu)
        elseif up !== nothing
            j11 = (up.residual[1] - r[1]) / hu
            j21 = (up.residual[2] - r[2]) / hu
        elseif um !== nothing
            j11 = (r[1] - um.residual[1]) / hu
            j21 = (r[2] - um.residual[2]) / hu
        end

        if vp !== nothing && vm !== nothing
            j12 = (vp.residual[1] - vm.residual[1]) / (2.0hv)
            j22 = (vp.residual[2] - vm.residual[2]) / (2.0hv)
        elseif vp !== nothing
            j12 = (vp.residual[1] - r[1]) / hv
            j22 = (vp.residual[2] - r[2]) / hv
        elseif vm !== nothing
            j12 = (r[1] - vm.residual[1]) / hv
            j22 = (r[2] - vm.residual[2]) / hv
        end

        all(isfinite, (j11, j12, j21, j22)) || return nothing
        det = j11 * j22 - j12 * j21
        abs(det) > 1.0e-12 || return nothing

        du = (-j22 * r[1] + j12 * r[2]) / det
        dv = (j21 * r[1] - j11 * r[2]) / det
        du = clamp(du, -2.0, 2.0)
        dv = clamp(dv, -3.0, 3.0)

        accepted = false
        alpha = 1.0
        for _ in 1:14
            unew = clamp(
                u + alpha * du,
                log(BUBBLE_P_MIN),
                log(BUBBLE_P_MAX)
            )
            vnew = clamp(v + alpha * dv, -30.0, 30.0)
            trial = _bubble_residual(
                T, x, m, sigma, epsilon, mw, kij, unew, vnew
            )
            if trial !== nothing
                trialnorm = hypot(
                    trial.residual[1], trial.residual[2]
                )
                if trialnorm < rnorm
                    u = unew
                    v = vnew
                    accepted = true
                    break
                end
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _pure_endpoint_bubble(
    T, x, m, sigma, epsilon, mw, kij, present
)
    previous = nothing
    log_pressures = range(
        log(BUBBLE_P_MIN), log(BUBBLE_P_MAX), length=121
    )

    function endpoint_value(u)
        P = exp(u)
        liquid = _state_prevalidated(
            T, P, x, m, sigma, epsilon, mw, kij, "liquid"
        )
        vapor = _state_prevalidated(
            T, P, x, m, sigma, epsilon, mw, kij, "vapor"
        )
        (liquid.converged && vapor.converged) || return nothing
        liquid.rho_mol_m3 > vapor.rho_mol_m3 * (1.0 + 1.0e-6) ||
            return nothing
        value = liquid.lnphi[present] - vapor.lnphi[present]
        isfinite(value) || return nothing
        return (value=value, liquid=liquid, vapor=vapor, P=P)
    end

    for u in log_pressures
        current = endpoint_value(u)
        if current === nothing
            previous = nothing
            continue
        end
        if abs(current.value) < 1.0e-8
            return current
        end
        if previous !== nothing &&
           previous.data.value * current.value < 0.0
            lo = previous.u
            hi = u
            flo = previous.data.value
            best = current
            for _ in 1:80
                mid = 0.5 * (lo + hi)
                data = endpoint_value(mid)
                data === nothing && break
                best = data
                if abs(data.value) < 1.0e-9 ||
                   abs(hi - lo) < 1.0e-10
                    return data
                end
                if flo * data.value <= 0.0
                    hi = mid
                else
                    lo = mid
                    flo = data.value
                end
            end
            return abs(best.value) < 1.0e-6 ? best : nothing
        end
        previous = (u=u, data=current)
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point from equality of component
fugacities. The returned vapor composition is normalized.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T = Float64(T_K)
    (isfinite(T) && T > 0.0) ||
        throw(ArgumentError("T_K must be finite and positive"))

    x, mv, sv, ev, kv =
        _validate_model(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    mw = _validate_molar_mass(molar_mass_g_mol, 2)

    if x[1] <= 1.0e-14 || x[2] <= 1.0e-14
        present = x[1] > x[2] ? 1 : 2
        endpoint = _pure_endpoint_bubble(
            T, x, mv, sv, ev, mw, kv, present
        )
        if endpoint === nothing
            return (
                P_Pa = NaN,
                y_vapor = copy(x),
                rho_liquid_mol_m3 = NaN,
                rho_vapor_mol_m3 = NaN,
                converged = false
            )
        end
        return (
            P_Pa = endpoint.P,
            y_vapor = copy(x),
            rho_liquid_mol_m3 = endpoint.liquid.rho_mol_m3,
            rho_vapor_mol_m3 = endpoint.vapor.rho_mol_m3,
            converged = true
        )
    end

    seeds = Tuple{Float64, Float64, Float64}[]
    base_v = _logit(x[1])
    vapor_guesses = unique([base_v, _logit(0.1), 0.0, _logit(0.9)])
    for u in range(log(10.0), log(1.0e9), length=33)
        for v in vapor_guesses
            data = _bubble_residual(
                T, x, mv, sv, ev, mw, kv, u, v
            )
            if data !== nothing
                nrm = hypot(data.residual[1], data.residual[2])
                push!(seeds, (u, v, nrm))
            end
        end
    end
    sort!(seeds, by=s -> s[3])

    best = nothing
    for q in 1:min(length(seeds), 20)
        candidate = _newton_bubble(
            T, x, mv, sv, ev, mw, kv,
            seeds[q][1], seeds[q][2]
        )
        if candidate !== nothing
            if best === nothing ||
               candidate.state.P < best.state.P
                best = candidate
            end
        end
    end

    if best === nothing
        return (
            P_Pa = NaN,
            y_vapor = copy(x),
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
    end

    y = best.state.y ./ sum(best.state.y)
    return (
        P_Pa = best.state.P,
        y_vapor = y,
        rho_liquid_mol_m3 = best.state.liquid.rho_mol_m3,
        rho_vapor_mol_m3 = best.state.vapor.rho_mol_m3,
        converged = true
    )
end

end