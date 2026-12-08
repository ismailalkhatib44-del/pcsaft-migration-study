module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const N_AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_LIMIT = 0.7404804897
const ETA_SCAN_MAX = 0.7404

# Rows contain a0i, a1i, and a2i, respectively. Columns correspond
# to polynomial powers i = 0:6 from Gross and Sadowski (2001), Table 1.
const A_COEFF = Float64[
      0.9105631445     0.6361281449     2.6861347891   -26.547362491    97.759208784   -159.59154087    91.297774084;
     -0.3084016918     0.1860531159    -2.5030047259    21.419793629   -65.255885330     83.318680481  -33.746922930;
     -0.0906148351     0.4527842806     0.5962700728    -1.7241829131   -4.1302112531    13.776631870   -8.6728470368
]

const B_COEFF = Float64[
      0.7240946941     2.2382791861    -4.0025849485   -21.003576815     26.855641363    206.55133841   -355.60235612;
     -0.5755498075     0.6995095521     3.8925673390   -17.215471648    192.67226447    -161.82646165   -165.20769346;
      0.0976883116    -0.2557574982    -9.1558561530    20.642075974    -38.804430052     93.626774077   -29.666905585
]

const ETA_GRID = let
    logarithmic = 10.0 .^ range(-14.0, -2.7; length = 100)
    linear = collect(range(0.002, ETA_SCAN_MAX; length = 420))
    sort!(unique(vcat(logarithmic, linear)))
end

function _validated_common(T_K, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be finite and positive"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))

    n = length(xv)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(mv) == n ||
        throw(DimensionMismatch("m must have the same length as x"))
    length(sv) == n ||
        throw(DimensionMismatch("sigma_A must have the same length as x"))
    length(ev) == n ||
        throw(DimensionMismatch("epsilon_K must have the same length as x"))

    all(isfinite, xv) ||
        throw(ArgumentError("x must contain only finite values"))
    all(isfinite, mv) ||
        throw(ArgumentError("m must contain only finite values"))
    all(isfinite, sv) ||
        throw(ArgumentError("sigma_A must contain only finite values"))
    all(isfinite, ev) ||
        throw(ArgumentError("epsilon_K must contain only finite values"))

    any(v -> v < 0.0, xv) &&
        throw(ArgumentError("mole fractions must be nonnegative"))
    any(v -> v <= 0.0, mv) &&
        throw(ArgumentError("segment numbers must be positive"))
    any(v -> v <= 0.0, sv) &&
        throw(ArgumentError("segment diameters must be positive"))
    any(v -> v <= 0.0, ev) &&
        throw(ArgumentError("epsilon_K values must be positive"))

    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("composition must sum to one"))
    xv ./= sx

    K = Matrix{Float64}(kij)
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    all(isfinite, K) ||
        throw(ArgumentError("kij must contain only finite values"))

    scale = max(1.0, maximum(abs.(K)))
    maximum(abs.(K .- transpose(K))) <= 1.0e-12 * scale ||
        throw(ArgumentError("kij must be symmetric"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 * scale ||
            throw(ArgumentError("kij must have a zero diagonal"))
        K[i, i] = 0.0
    end

    return T, xv, mv, sv, ev, K
end

function _validated_molar_masses(molar_mass_g_mol, n)
    masses = Float64.(collect(molar_mass_g_mol))
    length(masses) == n ||
        throw(DimensionMismatch("molar_mass_g_mol must have the same length as x"))
    all(isfinite, masses) ||
        throw(ArgumentError("molar masses must contain only finite values"))
    any(v -> v <= 0.0, masses) &&
        throw(ArgumentError("molar masses must be positive"))
    return masses
end

"""
Evaluate all density-explicit PC-SAFT terms.

`rho_mol` is mol/m^3. The internal number density is molecules/A^3.
This routine deliberately does not normalize `x`: composition derivatives
in the residual chemical-potential identity are unconstrained derivatives.
"""
function _kernel(T, rho_mol, x, m, sigma, epsilon, kij)
    isfinite(rho_mol) && rho_mol > 0.0 || return nothing

    ncomp = length(x)
    rho_number = rho_mol * N_AVOGADRO / ANGSTROM3_PER_M3
    d = Vector{Float64}(undef, ncomp)

    for i in 1:ncomp
        d[i] = sigma[i] *
               (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    mbar = sum(x[i] * m[i] for i in 1:ncomp)
    isfinite(mbar) && mbar > 0.0 || return nothing

    moments = zeros(Float64, 4)
    for p in 0:3
        moments[p + 1] =
            sum(x[i] * m[i] * d[i]^p for i in 1:ncomp)
    end

    zeta = (pi / 6.0) .* rho_number .* moments
    z0, z1, z2, eta = zeta

    isfinite(eta) && 0.0 < eta < ETA_LIMIT || return nothing
    z0 > 0.0 || return nothing

    ometa = 1.0 - eta
    logometa = log1p(-eta)

    Z_hs = eta / ometa +
           3.0 * z1 * z2 / (z0 * ometa^2) +
           (3.0 - eta) * z2^3 / (z0 * ometa^3)

    gii = Vector{Float64}(undef, ncomp)
    rho_dgii = Vector{Float64}(undef, ncomp)

    for i in 1:ncomp
        halfd = 0.5 * d[i]
        gii[i] = 1.0 / ometa +
                 halfd * 3.0 * z2 / ometa^2 +
                 halfd^2 * 2.0 * z2^2 / ometa^3

        rho_dgii[i] =
            eta / ometa^2 +
            halfd * (3.0 * z2 / ometa^2 +
                     6.0 * z2 * eta / ometa^3) +
            halfd^2 * (4.0 * z2^2 / ometa^3 +
                       6.0 * z2^2 * eta / ometa^4)
    end

    all(v -> isfinite(v) && v > 0.0, gii) || return nothing

    Z_hc = mbar * Z_hs
    for i in 1:ncomp
        Z_hc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    q1 = (8.0 * eta - 2.0 * eta^2) / ometa^4
    q2 = (20.0 * eta - 27.0 * eta^2 +
          12.0 * eta^3 - 2.0 * eta^4) /
         (ometa^2 * (2.0 - eta)^2)

    C1 = 1.0 / (1.0 + mbar * q1 + (1.0 - mbar) * q2)

    ai = Vector{Float64}(undef, 7)
    bi = Vector{Float64}(undef, 7)
    chain1 = (mbar - 1.0) / mbar
    chain2 = chain1 * (mbar - 2.0) / mbar

    for j in 0:6
        ai[j + 1] = A_COEFF[1, j + 1] +
                    chain1 * A_COEFF[2, j + 1] +
                    chain2 * A_COEFF[3, j + 1]
        bi[j + 1] = B_COEFF[1, j + 1] +
                    chain1 * B_COEFF[2, j + 1] +
                    chain2 * B_COEFF[3, j + 1]
    end

    I1 = 0.0
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0
    for j in 0:6
        ep = eta^j
        I1 += ai[j + 1] * ep
        I2 += bi[j + 1] * ep
        detaI1 += ai[j + 1] * (j + 1.0) * ep
        detaI2 += bi[j + 1] * (j + 1.0) * ep
    end

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / ometa^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (ometa^3 * (2.0 - eta)^3)
    )

    mean_eps_sigma3 = 0.0
    mean_eps2_sigma3 = 0.0

    for i in 1:ncomp
        for j in 1:ncomp
            sigma_ij = 0.5 * (sigma[i] + sigma[j])
            epsilon_ij =
                sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            reduced_epsilon = epsilon_ij / T
            weight = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
            mean_eps_sigma3 += weight * reduced_epsilon
            mean_eps2_sigma3 += weight * reduced_epsilon^2
        end
    end

    Z_disp =
        -2.0 * pi * rho_number * detaI1 * mean_eps_sigma3 -
        pi * rho_number * mbar *
        (C1 * detaI2 + C2 * eta * I2) * mean_eps2_sigma3

    Z = 1.0 + Z_hc + Z_disp
    P = Z * R_GAS * T * rho_mol

    a_hs = (
        3.0 * z1 * z2 / ometa +
        z2^3 / (eta * ometa^2) +
        (z2^3 / eta^2 - z0) * logometa
    ) / z0

    a_hc = mbar * a_hs
    for i in 1:ncomp
        a_hc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    a_disp =
        -2.0 * pi * rho_number * I1 * mean_eps_sigma3 -
        pi * rho_number * mbar * C1 * I2 * mean_eps2_sigma3

    ares = a_hc + a_disp

    all(isfinite, (Z, P, ares, a_hc, a_disp)) || return nothing

    return (
        rho_mol = rho_mol,
        rho_number_A3 = rho_number,
        eta = eta,
        Z = Z,
        P = P,
        ares = ares,
        a_hc = a_hc,
        a_disp = a_disp
    )
end

function _pressure_value(T, eta, x, m, sigma, epsilon, kij)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    sum3 = sum(x .* m .* d.^3)
    isfinite(sum3) && sum3 > 0.0 || return NaN

    rho_number = 6.0 * eta / (pi * sum3)
    rho_mol = rho_number * ANGSTROM3_PER_M3 / N_AVOGADRO
    result = _kernel(T, rho_mol, x, m, sigma, epsilon, kij)
    return result === nothing ? NaN : result.P
end

function _bisect_eta(T, Ptarget, x, m, sigma, epsilon, kij,
                     lo, hi, flo, fhi)
    signbit(flo) != signbit(fhi) || return NaN

    mid = 0.5 * (lo + hi)
    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _pressure_value(T, mid, x, m, sigma, epsilon, kij) -
             Ptarget
        isfinite(fm) || return NaN

        if abs(fm) <= max(1.0e-8, 1.0e-11 * Ptarget)
            return mid
        end

        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end

        if hi - lo <= max(1.0e-14, 1.0e-11 * abs(mid))
            return 0.5 * (lo + hi)
        end
    end

    return mid
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    roots = Float64[]
    have_previous = false
    previous_eta = 0.0
    previous_f = 0.0

    exact_tolerance = max(1.0e-8, 1.0e-12 * Ptarget)

    for eta in ETA_GRID
        f = _pressure_value(T, eta, x, m, sigma, epsilon, kij) -
            Ptarget

        if !isfinite(f)
            have_previous = false
            continue
        end

        if abs(f) <= exact_tolerance
            push!(roots, eta)
        elseif have_previous && signbit(f) != signbit(previous_f)
            root = _bisect_eta(
                T, Ptarget, x, m, sigma, epsilon, kij,
                previous_eta, eta, previous_f, f
            )
            isfinite(root) && push!(roots, root)
        end

        previous_eta = eta
        previous_f = f
        have_previous = true
    end

    sort!(roots)
    clean = Float64[]
    for root in roots
        if isempty(clean) ||
           abs(root - clean[end]) >
           1.0e-7 * max(abs(root), abs(clean[end]), 1.0e-8)
            push!(clean, root)
        end
    end
    return clean
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    sum3 = sum(x .* m .* d.^3)
    rho_number = 6.0 * eta / (pi * sum3)
    return rho_number * ANGSTROM3_PER_M3 / N_AVOGADRO
end

function _mechanically_stable(T, eta, x, m, sigma, epsilon, kij)
    h = min(
        max(eta * 1.0e-5, 1.0e-12),
        0.25 * eta,
        0.25 * (ETA_LIMIT - eta)
    )
    h > 0.0 || return false

    pminus = _pressure_value(
        T, eta - h, x, m, sigma, epsilon, kij
    )
    pplus = _pressure_value(
        T, eta + h, x, m, sigma, epsilon, kij
    )
    return isfinite(pminus) && isfinite(pplus) && pplus > pminus
end

function _select_eta(T, roots, x, m, sigma, epsilon, kij, phase)
    isempty(roots) && return NaN

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    stable_roots = [
        root for root in roots
        if _mechanically_stable(T, root, x, m, sigma, epsilon, kij)
    ]
    pool = isempty(stable_roots) ? roots : stable_roots

    best_eta = first(pool)
    best_g = Inf
    for eta in pool
        rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
        result = _kernel(T, rho, x, m, sigma, epsilon, kij)
        result === nothing && continue
        result.Z > 0.0 || continue

        # Residual Gibbs energy divided by RT, Eq. A.50.
        gres = result.ares + (result.Z - 1.0) - log(result.Z)
        if isfinite(gres) && gres < best_g
            best_g = gres
            best_eta = eta
        end
    end
    return best_eta
end

function _ares_shift(T, rho, x, m, sigma, epsilon, kij, index, delta)
    shifted = copy(x)
    shifted[index] += delta
    result = _kernel(T, rho, shifted, m, sigma, epsilon, kij)
    return result === nothing ? NaN : result.ares
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, base)
    base.Z > 0.0 || return nothing
    n = length(x)
    derivatives = Vector{Float64}(undef, n)

    for k in 1:n
        h = 1.0e-5 * max(1.0, abs(x[k]))
        fm2 = _ares_shift(
            T, rho, x, m, sigma, epsilon, kij, k, -2.0 * h
        )
        fm1 = _ares_shift(
            T, rho, x, m, sigma, epsilon, kij, k, -h
        )
        fp1 = _ares_shift(
            T, rho, x, m, sigma, epsilon, kij, k, h
        )
        fp2 = _ares_shift(
            T, rho, x, m, sigma, epsilon, kij, k, 2.0 * h
        )
        all(isfinite, (fm2, fm1, fp1, fp2)) || return nothing
        derivatives[k] =
            (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
    end

    weighted = sum(x .* derivatives)
    mu_res_RT =
        base.ares .+ (base.Z - 1.0) .+ derivatives .- weighted
    values = mu_res_RT .- log(base.Z)
    all(isfinite, values) || return nothing
    return values
end

function _temperature_derivative_ares(T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-4 * T
    T - 2.0 * h > 0.0 || return NaN

    values = Vector{Float64}(undef, 4)
    offsets = (-2.0, -1.0, 1.0, 2.0)

    for q in 1:4
        shifted_T = T + offsets[q] * h
        result = _kernel(
            shifted_T, rho, x, m, sigma, epsilon, kij
        )
        result === nothing && return NaN
        values[q] = result.ares
    end

    return (
        values[1] - 8.0 * values[2] +
        8.0 * values[3] - values[4]
    ) / (12.0 * h)
end

function _properties_at(T, rho, x, m, sigma, epsilon, kij)
    base = _kernel(T, rho, x, m, sigma, epsilon, kij)
    base === nothing && return nothing
    base.Z > 0.0 || return nothing

    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, base)
    lnphi === nothing && return nothing

    dares_dT = _temperature_derivative_ares(
        T, rho, x, m, sigma, epsilon, kij
    )
    isfinite(dares_dT) || return nothing

    Ares = R_GAS * T * base.ares
    Hres = R_GAS * T *
           (-T * dares_dT + base.Z - 1.0)

    # Residual entropy in the natural Helmholtz variables (rho,T),
    # as given by the bracketed term of Gross and Sadowski Eq. A.48.
    # The additional R*ln(Z) converts this quantity to the alternate
    # pressure-based residual-entropy convention and is intentionally
    # not included in the evaluator-facing Sres value.
    Sres = R_GAS * (-T * dares_dT - base.ares)

    all(isfinite, (Ares, Hres, Sres)) || return nothing

    return (
        base = base,
        lnphi = lnphi,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres
    )
end

function _failure_pressure()
    return (
        P_Pa = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        converged = false
    )
end

function _failure_state(n)
    return (
        rho_mol_m3 = NaN,
        rho_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = fill(NaN, n),
        converged = false
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate nonassociating PC-SAFT at fixed temperature and molar density.
External units are K, mol/m^3, Pa, and J/mol; `sigma_A` is in angstrom.
"""
function evaluate_pressure(
    T_K,
    rho_mol_m3,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij
)
    T, xv, mv, sv, ev, K =
        _validated_common(T_K, x, m, sigma_A, epsilon_K, kij)

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    result = _kernel(T, rho, xv, mv, sv, ev, K)
    result === nothing && return _failure_pressure()

    return (
        P_Pa = result.P,
        Z = result.Z,
        Ares_J_mol = R_GAS * T * result.ares,
        converged = all(isfinite, (result.P, result.Z, result.ares))
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous one- or two-component PC-SAFT state. `phase` is
`"stable"`, `"vapor"`, or `"liquid"`. Molar masses are in g/mol.
"""
function evaluate_state(
    T_K,
    P_Pa,
    x,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
    phase
)
    T, xv, mv, sv, ev, K =
        _validated_common(T_K, x, m, sigma_A, epsilon_K, kij)
    masses = _validated_molar_masses(molar_mass_g_mol, length(xv))

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T, P, xv, mv, sv, ev, K)
    isempty(roots) && return _failure_state(length(xv))

    eta = _select_eta(
        T, roots, xv, mv, sv, ev, K, phase_name
    )
    isfinite(eta) || return _failure_state(length(xv))

    rho = _rho_from_eta(T, eta, xv, mv, sv, ev)
    properties = _properties_at(T, rho, xv, mv, sv, ev, K)
    properties === nothing && return _failure_state(length(xv))

    mean_molar_mass_kg_mol = sum(xv .* masses) / 1000.0
    rho_mass = rho * mean_molar_mass_kg_mol

    return (
        rho_mol_m3 = rho,
        rho_kg_m3 = rho_mass,
        Z = properties.base.Z,
        Ares_J_mol = properties.Ares_J_mol,
        Hres_J_mol = properties.Hres_J_mol,
        Sres_J_mol_K = properties.Sres_J_mol_K,
        lnphi = properties.lnphi,
        converged = true
    )
end

function _phase_fugacity(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    eta = _select_eta(
        T, roots, x, m, sigma, epsilon, kij, phase
    )
    isfinite(eta) || return nothing

    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    base = _kernel(T, rho, x, m, sigma, epsilon, kij)
    base === nothing && return nothing
    base.Z > 0.0 || return nothing

    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, base)
    lnphi === nothing && return nothing

    return (
        rho = rho,
        eta = eta,
        lnphi = lnphi,
        root_count = length(roots)
    )
end

function _bubble_at_pressure(
    T,
    P,
    x,
    m,
    sigma,
    epsilon,
    kij,
    initial_y
)
    liquid = _phase_fugacity(
        T, P, x, m, sigma, epsilon, kij, "liquid"
    )
    liquid === nothing && return nothing

    y = max.(copy(initial_y), 0.0)
    sy = sum(y)
    if !(isfinite(sy) && sy > 0.0)
        y = copy(x)
        sy = sum(y)
    end
    y ./= sy

    last_error = Inf
    for _ in 1:100
        vapor = _phase_fugacity(
            T, P, y, m, sigma, epsilon, kij, "vapor"
        )
        vapor === nothing && return nothing

        logK = clamp.(liquid.lnphi .- vapor.lnphi, -80.0, 80.0)
        unnormalized_y = x .* exp.(logK)
        S = sum(unnormalized_y)
        isfinite(S) && S > 0.0 || return nothing

        target_y = unnormalized_y ./ S
        last_error = maximum(abs.(target_y .- y))

        if last_error < 1.0e-10
            y = target_y
            vapor = _phase_fugacity(
                T, P, y, m, sigma, epsilon, kij, "vapor"
            )
            vapor === nothing && return nothing

            logK = clamp.(
                liquid.lnphi .- vapor.lnphi, -80.0, 80.0
            )
            unnormalized_y = x .* exp.(logK)
            S = sum(unnormalized_y)
            isfinite(S) && S > 0.0 || return nothing

            final_y = unnormalized_y ./ S
            liquid.rho > 1.01 * vapor.rho || return nothing

            fugacity_residual = maximum(abs.(
                logK .+ log.(max.(x, 1.0e-300)) .-
                log.(max.(final_y, 1.0e-300))
            ))

            return (
                F = log(S),
                y = final_y,
                liquid = liquid,
                vapor = vapor,
                fugacity_residual = fugacity_residual
            )
        end

        y .= 0.5 .* y .+ 0.5 .* target_y
        y ./= sum(y)
    end

    last_error < 1.0e-7 || return nothing
    return nothing
end

function _failure_bubble()
    return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

function _bubble_success(P, data)
    y = copy(data.y)
    y ./= sum(y)
    return (
        P_Pa = P,
        y_vapor = y,
        rho_liquid_mol_m3 = data.liquid.rho,
        rho_vapor_mol_m3 = data.vapor.rho,
        fugacity_residual = data.fugacity_residual,
        converged = true
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute an isothermal binary bubble point from equality of component
fugacities. The molar masses are validated for interface consistency;
the nonassociating PC-SAFT equations themselves use molar density.
"""
function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij
)
    T, x, mv, sv, ev, K =
        _validated_common(
            T_K, x_liquid, m, sigma_A, epsilon_K, kij
        )
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _validated_molar_masses(molar_mass_g_mol, 2)

    d = sv .* (1.0 .- 0.12 .* exp.(-3.0 .* ev ./ T))
    sum3 = sum(x .* mv .* d.^3)
    isfinite(sum3) && sum3 > 0.0 || return _failure_bubble()

    rho_characteristic =
        (6.0 / (pi * sum3)) * ANGSTROM3_PER_M3 / N_AVOGADRO
    pressure_characteristic = R_GAS * T * rho_characteristic
    isfinite(pressure_characteristic) &&
        pressure_characteristic > 0.0 ||
        return _failure_bubble()

    pmin = max(1.0e-6, pressure_characteristic * 1.0e-10)
    pmax = max(10.0 * pmin, pressure_characteristic * 1.0e3)
    isfinite(pmax) || return _failure_bubble()

    previous = nothing
    seed = copy(x)
    bracket = nothing

    for logP in range(log(pmin), log(pmax); length = 100)
        P = exp(logP)
        data = _bubble_at_pressure(
            T, P, x, mv, sv, ev, K, seed
        )

        if data === nothing
            previous = nothing
            seed = copy(x)
            continue
        end

        seed = data.y

        if abs(data.F) < 1.0e-9
            return _bubble_success(P, data)
        end

        if previous !== nothing &&
           signbit(previous.data.F) != signbit(data.F)
            bracket = (
                lo = previous.P,
                hi = P,
                lo_data = previous.data,
                hi_data = data
            )
            break
        end

        previous = (P = P, data = data)
    end

    bracket === nothing && return _failure_bubble()

    lo = bracket.lo
    hi = bracket.hi
    lo_data = bracket.lo_data
    hi_data = bracket.hi_data

    best_P = sqrt(lo * hi)
    best_data = nothing

    for _ in 1:80
        mid = sqrt(lo * hi)
        seed = 0.5 .* (lo_data.y .+ hi_data.y)
        mid_data = _bubble_at_pressure(
            T, mid, x, mv, sv, ev, K, seed
        )
        mid_data === nothing && return _failure_bubble()

        best_P = mid
        best_data = mid_data

        if abs(mid_data.F) < 1.0e-9 ||
           log(hi / lo) < 1.0e-10
            return _bubble_success(mid, mid_data)
        end

        if signbit(mid_data.F) == signbit(lo_data.F)
            lo = mid
            lo_data = mid_data
        else
            hi = mid
            hi_data = mid_data
        end
    end

    best_data === nothing && return _failure_bubble()
    return _bubble_success(best_P, best_data)
end

end