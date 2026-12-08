module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const ETA_MAX = 0.7404
const DERIVATIVE_STEP = 1.0e-20

# Universal Gross-Sadowski coefficients. Rows correspond to powers 0:6.
const A_COEFF = [
     0.91056314451539   -0.30840169182720   -0.09061483509767;
     0.63612814494991    0.18605311591713    0.45278428063920;
     2.68613478913903   -2.50300472586548    0.59627007280101;
   -26.5473624914884    21.4197936296668    -1.72418291311787;
    97.7592087835073   -65.2558853303492    -4.13021125311661;
  -159.591540865600     83.3186804808856    13.7766318697211;
    91.2977740839123   -33.7469229297323    -8.67284703679646
]

# The multipliers reproduce the full b coefficients printed in Table 1.
const B_COEFF = [
     0.72409469413165          -0.57554980753450          0.09768831158356;
     1.11913959304690 * 2.0     0.34975477607218 * 2.0   -0.12787874908050 * 2.0;
    -1.33419498282114 * 3.0     1.29752244631769 * 3.0   -3.05195205099107 * 3.0;
    -5.25089420371162 * 4.0    -4.30386791194303 * 4.0    5.16051899359931 * 4.0;
     5.37112827253230 * 5.0    38.5344528930499  * 5.0   -7.76088601041257 * 5.0;
    34.4252230677698  * 6.0   -26.9710769414608  * 6.0   15.6044623461691  * 6.0;
   -50.8003365888685  * 7.0   -23.6010990650801  * 7.0   -4.23812936930675 * 7.0
]

function _finite_positive(value, name)
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _prepare_inputs(x, m, sigma_A, epsilon_K, kij;
                         molar_mass_g_mol=nothing, required_n=nothing)
    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("PC-SAFT supports one or two components"))
    required_n === nothing || n == required_n ||
        throw(DimensionMismatch("this operation requires $required_n components"))
    length(mv) == n || throw(DimensionMismatch("m has the wrong length"))
    length(sv) == n || throw(DimensionMismatch("sigma_A has the wrong length"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K has the wrong length"))

    all(isfinite, xv) || throw(ArgumentError("composition must be finite"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx

    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError("all segment diameters must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be finite and positive"))

    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an $n by $n matrix"))
    kv = Float64.(Matrix(kij))
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-14 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kv[i, j], kv[j, i]; rtol=1.0e-12, atol=1.0e-14) ||
                throw(ArgumentError("kij must be symmetric"))
            q = (kv[i, j] + kv[j, i]) / 2.0
            kv[i, j] = q
            kv[j, i] = q
        end
    end

    masses = nothing
    if molar_mass_g_mol !== nothing
        masses = Float64.(collect(molar_mass_g_mol))
        length(masses) == n ||
            throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
        all(v -> isfinite(v) && v > 0.0, masses) ||
            throw(ArgumentError("molar masses must be finite and positive"))
    end

    return xv, mv, sv, ev, kv, masses
end

function _diameters(T, sigma, epsilon)
    return [sigma[i] * (one(T) - 0.12 * exp(-3.0 * epsilon[i] / T))
            for i in eachindex(sigma)]
end

function _chain_coefficients(mbar)
    a = Vector{typeof(mbar)}(undef, 7)
    b = Vector{typeof(mbar)}(undef, 7)
    q1 = one(mbar) - one(mbar) / mbar
    q2 = one(mbar) - 2.0 / mbar
    for i in 1:7
        a[i] = A_COEFF[i, 1] + q1 * A_COEFF[i, 2] +
               q1 * q2 * A_COEFF[i, 3]
        b[i] = B_COEFF[i, 1] + q1 * B_COEFF[i, 2] +
               q1 * q2 * B_COEFF[i, 3]
    end
    return a, b
end

"""
Dimensionless residual Helmholtz energy per molecule (equivalently per
mole divided by RT). Number density is expressed in inverse angstrom cubed.
This routine is analytic in its arguments so it can also be used for
complex-step derivatives.
"""
function _ares_core(T, rho_number_A3, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    d = _diameters(T, sigma, epsilon)
    seed = T + rho_number_A3 + x[1]
    s0 = zero(seed)
    s1 = zero(seed)
    s2 = zero(seed)
    s3 = zero(seed)
    mbar = zero(seed)

    for i in 1:ncomp
        xm = x[i] * m[i]
        mbar += xm
        s0 += xm
        s1 += xm * d[i]
        s2 += xm * d[i]^2
        s3 += xm * d[i]^3
    end

    factor = (pi / 6.0) * rho_number_A3
    z0 = factor * s0
    z1 = factor * s1
    z2 = factor * s2
    z3 = factor * s3
    om = one(z3) - z3

    ahs_segment =
        (3.0 * z1 * z2 / om +
         z2^3 / (z3 * om^2) +
         (z2^3 / z3^2 - z0) * log(om)) / z0

    ahc = mbar * ahs_segment
    for i in 1:ncomp
        dii = d[i] / 2.0
        gii = one(z3) / om +
              3.0 * dii * z2 / om^2 +
              2.0 * (dii * z2)^2 / om^3
        ahc -= x[i] * (m[i] - 1.0) * log(gii)
    end

    acoef, bcoef = _chain_coefficients(mbar)
    i1 = zero(seed)
    i2 = zero(seed)
    power = one(seed)
    for j in 1:7
        i1 += acoef[j] * power
        i2 += bcoef[j] * power
        power *= z3
    end

    order1 = zero(seed)
    order2 = zero(seed)
    for i in 1:ncomp, j in 1:ncomp
        sigma_ij = (sigma[i] + sigma[j]) / 2.0
        epsilon_ij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
        reduced_epsilon = epsilon_ij / T
        order1 += weight * reduced_epsilon
        order2 += weight * reduced_epsilon^2
    end

    c1den =
        one(seed) +
        mbar * (8.0 * z3 - 2.0 * z3^2) / om^4 +
        (one(seed) - mbar) *
        (20.0 * z3 - 27.0 * z3^2 + 12.0 * z3^3 - 2.0 * z3^4) /
        (om * (2.0 - z3))^2
    c1 = one(seed) / c1den

    adisp = -2.0 * pi * rho_number_A3 * i1 * order1 -
            pi * rho_number_A3 * mbar * c1 * i2 * order2
    return ahc + adisp
end

"""
Compressibility factor evaluated from the analytic density derivative of
the Gross-Sadowski residual Helmholtz energy.
"""
function _z_core(T::Float64, rho_number_A3::Float64, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    d = _diameters(T, sigma, epsilon)

    mbar = 0.0
    z0t = 0.0
    z1t = 0.0
    z2t = 0.0
    z3t = 0.0
    for i in 1:ncomp
        xm = x[i] * m[i]
        mbar += xm
        z0t += xm
        z1t += xm * d[i]
        z2t += xm * d[i]^2
        z3t += xm * d[i]^3
    end
    z0t *= pi / 6.0
    z1t *= pi / 6.0
    z2t *= pi / 6.0
    z3t *= pi / 6.0

    z0 = z0t * rho_number_A3
    z1 = z1t * rho_number_A3
    z2 = z2t * rho_number_A3
    eta = z3t * rho_number_A3
    om = 1.0 - eta

    zhs = mbar * (
        eta / om +
        3.0 * z1 * z2 / (z0 * om^2) +
        z2^3 * (3.0 - eta) / (z0 * om^3)
    )

    zhc = 0.0
    for i in 1:ncomp
        dii = d[i] / 2.0
        gii = 1.0 / om +
              3.0 * dii * z2 / om^2 +
              2.0 * (dii * z2)^2 / om^3
        dg_deta =
            1.0 / om^2 +
            3.0 * dii * z2 * (1.0 + eta) / (eta * om^3) +
            (dii * z2 / om^2)^2 * (4.0 + 2.0 * eta) / eta
        zhc += x[i] * (1.0 - m[i]) * eta * dg_deta / gii
    end

    acoef, bcoef = _chain_coefficients(mbar)
    i2 = 0.0
    derivative_eta_i1 = 0.0
    derivative_eta_i2 = 0.0
    power = 1.0
    for j in 0:6
        i2 += bcoef[j + 1] * power
        derivative_eta_i1 += acoef[j + 1] * (j + 1.0) * power
        derivative_eta_i2 += bcoef[j + 1] * (j + 1.0) * power
        power *= eta
    end

    c1 = 1.0 / (
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om * (2.0 - eta))^2
    )
    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om * (2.0 - eta))^3
    )

    order1 = 0.0
    order2 = 0.0
    for i in 1:ncomp, j in 1:ncomp
        sigma_ij = (sigma[i] + sigma[j]) / 2.0
        epsilon_ij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
        reduced_epsilon = epsilon_ij / T
        order1 += weight * reduced_epsilon
        order2 += weight * reduced_epsilon^2
    end

    zdisp =
        -2.0 * pi * rho_number_A3 * derivative_eta_i1 * order1 -
        pi * rho_number_A3 * order2 * mbar *
        (c2 * i2 * eta + c1 * derivative_eta_i2)

    return 1.0 + zhs + zhc + zdisp
end

function _packing_factor(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    value = 0.0
    for i in eachindex(x)
        value += x[i] * m[i] * d[i]^3
    end
    return (pi / 6.0) * value
end

function _lnphi(T, rho_number_A3, x, m, sigma, epsilon, kij, Z)
    ncomp = length(x)
    volume_A3 = 1.0 / rho_number_A3
    result = Vector{Float64}(undef, ncomp)
    h = DERIVATIVE_STEP

    for k in 1:ncomp
        nvec = ComplexF64.(x)
        nvec[k] += im * h
        ntotal = sum(nvec)
        xc = nvec ./ ntotal
        rhoc = ntotal / volume_A3
        extensive_ares =
            ntotal * _ares_core(T, rhoc, xc, m, sigma, epsilon, kij)
        mu_res_over_RT = imag(extensive_ares) / h
        result[k] = mu_res_over_RT - log(Z)
    end
    return result
end

function _failed_state(ncomp)
    return (
        rho_mol_m3 = NaN,
        rho_mass_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = fill(NaN, ncomp),
        phi = fill(NaN, ncomp),
        converged = false
    )
end

function _state_at_density(T, rho_mol_m3, x, m, sigma, epsilon, kij, masses)
    ncomp = length(x)
    rho_number_A3 = rho_mol_m3 * N_A * 1.0e-30
    eta = rho_number_A3 * _packing_factor(T, x, m, sigma, epsilon)

    if !(isfinite(eta) && eta > 0.0 && eta < ETA_MAX)
        return _failed_state(ncomp)
    end

    ares = Float64(real(_ares_core(T, rho_number_A3, x, m, sigma, epsilon, kij)))
    Z = _z_core(T, rho_number_A3, x, m, sigma, epsilon, kij)
    if !(isfinite(ares) && isfinite(Z) && Z > 0.0)
        return _failed_state(ncomp)
    end

    hT = DERIVATIVE_STEP * max(1.0, abs(T))
    d_ares_dT = imag(_ares_core(T + im * hT, rho_number_A3,
                                x, m, sigma, epsilon, kij)) / hT

    Ares = R * T * ares
    Hres = R * T * (-T * d_ares_dT + Z - 1.0)
    Sres = R * (-T * d_ares_dT - ares + log(Z))
    lnphi = _lnphi(T, rho_number_A3, x, m, sigma, epsilon, kij, Z)
    phi = exp.(lnphi)

    mass_density = NaN
    if masses !== nothing
        mixture_mass_kg_mol = dot(x, masses) / 1000.0
        mass_density = rho_mol_m3 * mixture_mass_kg_mol
    end

    ok = isfinite(Ares) && isfinite(Hres) && isfinite(Sres) &&
         all(isfinite, lnphi)
    return (
        rho_mol_m3 = rho_mol_m3,
        rho_mass_kg_m3 = mass_density,
        Z = Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lnphi,
        phi = phi,
        converged = ok
    )
end

function _pressure_at_eta(T, eta, z3t, x, m, sigma, epsilon, kij)
    rho_number_A3 = eta / z3t
    Z = _z_core(T, rho_number_A3, x, m, sigma, epsilon, kij)
    rho_mol_m3 = rho_number_A3 * 1.0e30 / N_A
    return Z * rho_mol_m3 * R * T
end

function _bisect_density_root(T, P, left, right, z3t,
                              x, m, sigma, epsilon, kij)
    fl = _pressure_at_eta(T, left, z3t, x, m, sigma, epsilon, kij) - P
    fr = _pressure_at_eta(T, right, z3t, x, m, sigma, epsilon, kij) - P
    if !isfinite(fl) || !isfinite(fr)
        return NaN
    end
    if fl == 0.0
        return left
    elseif fr == 0.0
        return right
    end

    for _ in 1:120
        middle = (left + right) / 2.0
        fm = _pressure_at_eta(T, middle, z3t, x, m, sigma, epsilon, kij) - P
        isfinite(fm) || return NaN
        if abs(fm) <= 1.0e-11 * max(P, 1.0) ||
           right - left <= 2.0e-13 * max(middle, 1.0e-6)
            return middle
        end
        if signbit(fl) == signbit(fm)
            left = middle
            fl = fm
        else
            right = middle
            fr = fm
        end
    end
    return (left + right) / 2.0
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    z3t = _packing_factor(T, x, m, sigma, epsilon)
    grid = Float64[]

    for q in range(log(1.0e-12), log(0.02); length=110)
        push!(grid, exp(q))
    end
    for eta in range(0.02, ETA_MAX; length=300)
        push!(grid, eta)
    end
    sort!(grid)
    unique!(grid)

    roots = Float64[]
    tolerance = 1.0e-9 * max(P, 1.0)
    previous_eta = grid[1]
    previous_f =
        _pressure_at_eta(T, previous_eta, z3t, x, m, sigma, epsilon, kij) - P

    if isfinite(previous_f) && abs(previous_f) <= tolerance
        push!(roots, previous_eta)
    end

    for eta in grid[2:end]
        f = _pressure_at_eta(T, eta, z3t, x, m, sigma, epsilon, kij) - P
        if isfinite(f) && abs(f) <= tolerance
            push!(roots, eta)
        end
        if isfinite(previous_f) && isfinite(f) &&
           signbit(previous_f) != signbit(f)
            root = _bisect_density_root(T, P, previous_eta, eta, z3t,
                                        x, m, sigma, epsilon, kij)
            isfinite(root) && push!(roots, root)
        end
        previous_eta = eta
        previous_f = f
    end

    sort!(roots)
    distinct = Float64[]
    for root in roots
        if isempty(distinct) ||
           abs(root - distinct[end]) > 1.0e-8 * max(root, 1.0)
            push!(distinct, root)
        end
    end
    return distinct, z3t
end

function _state_at_pressure(T, P, x, m, sigma, epsilon, kij, masses, phase)
    roots, z3t = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) &&
        return merge(_failed_state(length(x)), (P_Pa=P, phase=phase))

    candidates = NamedTuple[]
    candidate_etas = Float64[]
    for eta in roots
        rho_number_A3 = eta / z3t
        rho_mol_m3 = rho_number_A3 * 1.0e30 / N_A
        state = _state_at_density(T, rho_mol_m3, x, m, sigma,
                                  epsilon, kij, masses)
        if state.converged
            push!(candidates, state)
            push!(candidate_etas, eta)
        end
    end

    isempty(candidates) &&
        return merge(_failed_state(length(x)), (P_Pa=P, phase=phase))

    index = if phase == "vapor"
        argmin(candidate_etas)
    elseif phase == "liquid"
        argmax(candidate_etas)
    else
        gibbs = [
            candidates[i].Ares_J_mol / (R * T) +
            candidates[i].Z - 1.0 - log(candidates[i].Z)
            for i in eachindex(candidates)
        ]
        argmin(gibbs)
    end

    return merge(candidates[index], (P_Pa=P, phase=phase))
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a fixed molar density. Inputs and
outputs use SI units except `sigma_A`, which is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _finite_positive(T_K, "T_K")
    rho = _finite_positive(rho_mol_m3, "rho_mol_m3")
    xv, mv, sv, ev, kv, _ =
        _prepare_inputs(x, m, sigma_A, epsilon_K, kij)

    rho_number_A3 = rho * N_A * 1.0e-30
    eta = rho_number_A3 * _packing_factor(T, xv, mv, sv, ev)
    if !(isfinite(eta) && eta > 0.0 && eta < ETA_MAX)
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    end

    ares = Float64(real(_ares_core(T, rho_number_A3,
                                   xv, mv, sv, ev, kv)))
    Z = _z_core(T, rho_number_A3, xv, mv, sv, ev, kv)
    P = Z * rho * R * T
    ok = isfinite(P) && isfinite(Z) && isfinite(ares)
    return (
        P_Pa = P,
        Z = Z,
        Ares_J_mol = R * T * ares,
        converged = ok
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous one- or two-component PC-SAFT state. `phase` must be
`"stable"`, `"vapor"`, or `"liquid"`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _finite_positive(T_K, "T_K")
    P = _finite_positive(P_Pa, "P_Pa")
    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    xv, mv, sv, ev, kv, masses =
        _prepare_inputs(x, m, sigma_A, epsilon_K, kij;
                        molar_mass_g_mol=molar_mass_g_mol)

    return _state_at_pressure(T, P, xv, mv, sv, ev, kv, masses, phase_name)
end

function _failed_bubble()
    return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij, masses, ystart)
    liquid = _state_at_pressure(T, P, x, m, sigma, epsilon,
                                kij, masses, "liquid")
    liquid.converged || return NaN, copy(ystart), liquid, liquid, false

    y = max.(Float64.(ystart), 0.0)
    sy = sum(y)
    if !(isfinite(sy) && sy > 0.0)
        y = copy(x)
    else
        y ./= sy
    end

    vapor = _state_at_pressure(T, P, y, m, sigma, epsilon,
                               kij, masses, "vapor")
    logS = NaN

    for _ in 1:100
        vapor = _state_at_pressure(T, P, y, m, sigma, epsilon,
                                   kij, masses, "vapor")
        vapor.converged ||
            return NaN, y, liquid, vapor, false
        liquid.rho_mol_m3 > vapor.rho_mol_m3 * (1.0 + 1.0e-7) ||
            return NaN, y, liquid, vapor, false

        logterms = Vector{Float64}(undef, 2)
        for i in 1:2
            logterms[i] = x[i] == 0.0 ? -Inf :
                log(x[i]) + liquid.lnphi[i] - vapor.lnphi[i]
        end
        maximum_logterm = maximum(logterms)
        isfinite(maximum_logterm) ||
            return NaN, y, liquid, vapor, false

        scaled = exp.(logterms .- maximum_logterm)
        scaled_sum = sum(scaled)
        logS = maximum_logterm + log(scaled_sum)
        target = scaled ./ scaled_sum
        difference = maximum(abs.(target .- y))

        if difference < 2.0e-11
            y = target
            vapor = _state_at_pressure(T, P, y, m, sigma, epsilon,
                                       kij, masses, "vapor")
            vapor.converged ||
                return NaN, y, liquid, vapor, false
            liquid.rho_mol_m3 > vapor.rho_mol_m3 * (1.0 + 1.0e-7) ||
                return NaN, y, liquid, vapor, false

            for i in 1:2
                logterms[i] = x[i] == 0.0 ? -Inf :
                    log(x[i]) + liquid.lnphi[i] - vapor.lnphi[i]
            end
            maximum_logterm = maximum(logterms)
            scaled = exp.(logterms .- maximum_logterm)
            logS = maximum_logterm + log(sum(scaled))
            return logS, y, liquid, vapor, isfinite(logS)
        end

        y .= 0.5 .* y .+ 0.5 .* target
        y ./= sum(y)
    end

    return logS, y, liquid, vapor, false
end

function _bubble_result(P, y, liquid, vapor, residual)
    ok = liquid.converged && vapor.converged &&
         isfinite(P) && P > 0.0 &&
         all(isfinite, y) &&
         abs(sum(y) - 1.0) < 1.0e-9 &&
         isfinite(residual) && abs(residual) < 2.0e-7 &&
         liquid.rho_mol_m3 > vapor.rho_mol_m3 * (1.0 + 1.0e-7)

    return (
        P_Pa = P,
        y_vapor = y ./ sum(y),
        rho_liquid_mol_m3 = liquid.rho_mol_m3,
        rho_vapor_mol_m3 = vapor.rho_mol_m3,
        converged = ok
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by imposing component
fugacity equality between the highest-density liquid root and the
lowest-density vapor root.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _finite_positive(T_K, "T_K")
    x, mv, sv, ev, kv, masses =
        _prepare_inputs(x_liquid, m, sigma_A, epsilon_K, kij;
                        molar_mass_g_mol=molar_mass_g_mol,
                        required_n=2)

    pressure_scale =
        K_B * maximum(ev) / (minimum(sv) * 1.0e-10)^3
    if !(isfinite(pressure_scale) && pressure_scale > 0.0)
        return _failed_bubble()
    end

    pmin = max(1.0, pressure_scale * 1.0e-8)
    pmax = max(pmin * 100.0, pressure_scale * 20.0)
    log_pressures = range(log(pmin), log(pmax); length=100)

    have_previous = false
    previous_P = NaN
    previous_f = NaN
    previous_y = copy(x)
    previous_liquid = _failed_state(2)
    previous_vapor = _failed_state(2)

    bracket = nothing
    yguess = copy(x)

    for logP in log_pressures
        P = exp(logP)
        f, y, liquid, vapor, valid =
            _bubble_residual(T, P, x, mv, sv, ev, kv, masses, yguess)

        if !valid
            have_previous = false
            yguess = copy(x)
            continue
        end

        yguess = y
        if abs(f) < 1.0e-9
            return _bubble_result(P, y, liquid, vapor, f)
        end

        if have_previous && signbit(previous_f) != signbit(f)
            bracket = (
                previous_P, P, previous_f, f,
                previous_y, y, previous_liquid, liquid,
                previous_vapor, vapor
            )
            break
        end

        have_previous = true
        previous_P = P
        previous_f = f
        previous_y = copy(y)
        previous_liquid = liquid
        previous_vapor = vapor
    end

    bracket === nothing && return _failed_bubble()

    plo, phi, flo, fhi, ylo, yhi, llo, lhi, vlo, vhi = bracket
    best_P = abs(flo) < abs(fhi) ? plo : phi
    best_f = abs(flo) < abs(fhi) ? flo : fhi
    best_y = abs(flo) < abs(fhi) ? ylo : yhi
    best_liquid = abs(flo) < abs(fhi) ? llo : lhi
    best_vapor = abs(flo) < abs(fhi) ? vlo : vhi

    for _ in 1:90
        pmid = sqrt(plo * phi)
        ymid_guess = (ylo .+ yhi) ./ 2.0
        fmid, ymid, lmid, vmid, valid =
            _bubble_residual(T, pmid, x, mv, sv, ev, kv, masses, ymid_guess)

        if !valid
            fmid, ymid, lmid, vmid, valid =
                _bubble_residual(T, pmid, x, mv, sv, ev, kv, masses, ylo)
        end
        valid || return _failed_bubble()

        if abs(fmid) < abs(best_f)
            best_P = pmid
            best_f = fmid
            best_y = copy(ymid)
            best_liquid = lmid
            best_vapor = vmid
        end

        if abs(fmid) < 1.0e-10 ||
           abs(log(phi / plo)) < 1.0e-10
            return _bubble_result(pmid, ymid, lmid, vmid, fmid)
        end

        if signbit(flo) == signbit(fmid)
            plo = pmid
            flo = fmid
            ylo = copy(ymid)
            llo = lmid
            vlo = vmid
        else
            phi = pmid
            fhi = fmid
            yhi = copy(ymid)
            lhi = lmid
            vhi = vmid
        end
    end

    return _bubble_result(best_P, best_y, best_liquid, best_vapor, best_f)
end

end