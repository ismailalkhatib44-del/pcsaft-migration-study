module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_LIMIT = 0.7405

# Gross and Sadowski (2001), Table 1. Rows correspond to i = 0:6.
const A_COEFFICIENTS = [
     0.9105631445   -0.3084016918   -0.0906148351;
     0.6361281449    0.1860531159    0.4527842806;
     2.6861347891   -2.5030047259    0.5962700728;
   -26.547362491    21.419793629    -1.7241829131;
    97.759208784   -65.255885330    -4.1302112531;
  -159.59154087     83.318680481    13.776631870;
    91.297774084   -33.746922930    -8.6728470368
]

const B_COEFFICIENTS = [
     0.7240946941   -0.5755498075    0.0976883116;
     2.2382791861    0.6995095521   -0.2557574982;
    -4.0025849485    3.8925673390   -9.1558561530;
   -21.003576815   -17.215471648    20.642075974;
    26.855641363   192.67226447    -38.804430052;
   206.55133841   -161.82646165     93.626774077;
  -355.60235612   -165.20769346    -29.666905585
]

_allfinite(v) = all(z -> isfinite(z), v)

function _prepare_inputs(x, m, sigma_A, epsilon_K, kij; molar_mass=nothing)
    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma_A))
    ee = Float64.(collect(epsilon_K))
    n = length(xx)

    1 <= n <= 2 ||
        throw(ArgumentError("PC-SAFT supports one or two components"))
    length(mm) == n || throw(DimensionMismatch("m must match x"))
    length(ss) == n || throw(DimensionMismatch("sigma_A must match x"))
    length(ee) == n || throw(DimensionMismatch("epsilon_K must match x"))

    _allfinite(xx) || throw(ArgumentError("composition must be finite"))
    _allfinite(mm) || throw(ArgumentError("m must be finite"))
    _allfinite(ss) || throw(ArgumentError("sigma_A must be finite"))
    _allfinite(ee) || throw(ArgumentError("epsilon_K must be finite"))

    all(z -> z >= 0.0, xx) ||
        throw(ArgumentError("composition entries must be nonnegative"))
    all(z -> z > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(z -> z > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(z -> z > 0.0, ee) ||
        throw(ArgumentError("energy parameters must be positive"))

    sx = sum(xx)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("composition must be normalized to one"))
    xx ./= sx

    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    kk = Matrix{Float64}(kij)
    _allfinite(kk) || throw(ArgumentError("kij must be finite"))

    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            1.0 - kk[i, j] > 0.0 ||
                throw(ArgumentError("kij gives a nonpositive unlike energy"))
            value = 0.5 * (kk[i, j] + kk[j, i])
            kk[i, j] = value
            kk[j, i] = value
        end
    end

    mass = nothing
    if molar_mass !== nothing
        mass = Float64.(collect(molar_mass))
        length(mass) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must match x"))
        _allfinite(mass) ||
            throw(ArgumentError("molar masses must be finite"))
        all(z -> z > 0.0, mass) ||
            throw(ArgumentError("molar masses must be positive"))
    end

    return xx, mm, ss, ee, kk, mass
end

function _chain_coefficients(mbar, table)
    c = Vector{Float64}(undef, 7)
    f1 = (mbar - 1.0) / mbar
    f2 = (mbar - 1.0) * (mbar - 2.0) / (mbar * mbar)
    for i in 1:7
        c[i] = table[i, 1] + f1 * table[i, 2] + f2 * table[i, 3]
    end
    return c
end

function _polynomial(c, z)
    value = c[end]
    for i in (length(c) - 1):-1:1
        value = muladd(value, z, c[i])
    end
    return value
end

# Derivative of z*sum(c[j+1]*z^j, j=0:6).
function _density_polynomial(c, z)
    value = 0.0
    power = 1.0
    for j in 0:6
        value += (j + 1.0) * c[j + 1] * power
        power *= z
    end
    return value
end

function _diameters(T, sigma_A, epsilon_K)
    return sigma_A .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon_K ./ T))
end

function _thermo_core(T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    if rho_mol_m3 == 0.0
        return (ares=0.0, Z=1.0, eta=0.0)
    end

    d = _diameters(T, sigma_A, epsilon_K)
    rho_number = rho_mol_m3 * AVOGADRO / ANGSTROM3_PER_M3

    xi = Vector{Float64}(undef, 4)
    prefactor = (pi / 6.0) * rho_number
    for order in 0:3
        moment = 0.0
        for i in eachindex(x)
            moment += x[i] * m[i] * d[i]^order
        end
        xi[order + 1] = prefactor * moment
    end

    xi0, xi1, xi2, xi3 = xi
    eta = xi3
    if !(0.0 < eta < ETA_LIMIT)
        return (ares=NaN, Z=NaN, eta=eta)
    end

    one_minus_eta = 1.0 - eta
    log_one_minus_eta = log1p(-eta)

    ahs = (
        3.0 * xi1 * xi2 / one_minus_eta +
        xi2^3 / (xi3 * one_minus_eta^2) +
        (xi2^3 / xi3^2 - xi0) * log_one_minus_eta
    ) / xi0

    n = length(x)
    gdiag = Vector{Float64}(undef, n)
    rho_dgdiag = Vector{Float64}(undef, n)
    for i in 1:n
        q = 0.5 * d[i]
        gdiag[i] =
            1.0 / one_minus_eta +
            q * 3.0 * xi2 / one_minus_eta^2 +
            q^2 * 2.0 * xi2^2 / one_minus_eta^3

        rho_dgdiag[i] =
            eta / one_minus_eta^2 +
            q * (
                3.0 * xi2 / one_minus_eta^2 +
                6.0 * xi2 * eta / one_minus_eta^3
            ) +
            q^2 * (
                4.0 * xi2^2 / one_minus_eta^3 +
                6.0 * xi2^2 * eta / one_minus_eta^4
            )
    end

    if any(z -> !(isfinite(z) && z > 0.0), gdiag)
        return (ares=NaN, Z=NaN, eta=eta)
    end

    mbar = sum(x .* m)
    ahc = mbar * ahs
    for i in 1:n
        ahc -= x[i] * (m[i] - 1.0) * log(gdiag[i])
    end

    acoef = _chain_coefficients(mbar, A_COEFFICIENTS)
    bcoef = _chain_coefficients(mbar, B_COEFFICIENTS)
    I1 = _polynomial(acoef, eta)
    I2 = _polynomial(bcoef, eta)

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:n, j in 1:n
        sigma_ij = 0.5 * (sigma_A[i] + sigma_A[j])
        epsilon_ij = sqrt(epsilon_K[i] * epsilon_K[j]) *
                     (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
        reduced_energy = epsilon_ij / T
        mix1 += weight * reduced_energy
        mix2 += weight * reduced_energy^2
    end

    c1den =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / one_minus_eta^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((one_minus_eta) * (2.0 - eta))^2

    if !(isfinite(c1den) && c1den != 0.0)
        return (ares=NaN, Z=NaN, eta=eta)
    end
    C1 = 1.0 / c1den

    adisp =
        -2.0 * pi * rho_number * I1 * mix1 -
        pi * rho_number * mbar * C1 * I2 * mix2
    ares = ahc + adisp

    Zhs =
        eta / one_minus_eta +
        3.0 * xi1 * xi2 / (xi0 * one_minus_eta^2) +
        (3.0 - eta) * xi2^3 / (xi0 * one_minus_eta^3)

    Zhc = mbar * Zhs
    for i in 1:n
        Zhc -= x[i] * (m[i] - 1.0) *
               rho_dgdiag[i] / gdiag[i]
    end

    detaI1 = _density_polynomial(acoef, eta)
    detaI2 = _density_polynomial(bcoef, eta)
    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) /
        one_minus_eta^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((one_minus_eta) * (2.0 - eta))^3
    )

    Zdisp =
        -2.0 * pi * rho_number * detaI1 * mix1 -
        pi * rho_number * mbar *
        (C1 * detaI2 + C2 * eta * I2) * mix2

    Z = 1.0 + Zhc + Zdisp
    return (ares=ares, Z=Z, eta=eta)
end

function _temperature_derivative(T, rho, x, m, sigma_A, epsilon_K, kij)
    h = min(max(1.0e-6, 1.0e-4 * T), 0.1 * T)
    fmm = _thermo_core(T - 2.0h, rho, x, m, sigma_A, epsilon_K, kij).ares
    fm  = _thermo_core(T - h,      rho, x, m, sigma_A, epsilon_K, kij).ares
    fp  = _thermo_core(T + h,      rho, x, m, sigma_A, epsilon_K, kij).ares
    fpp = _thermo_core(T + 2.0h, rho, x, m, sigma_A, epsilon_K, kij).ares
    return (fmm - 8.0 * fm + 8.0 * fp - fpp) / (12.0 * h)
end

function _ln_fugacity_coefficients(T, rho, x, m, sigma_A, epsilon_K, kij)
    base = _thermo_core(T, rho, x, m, sigma_A, epsilon_K, kij)
    ncomp = length(x)
    if !(isfinite(base.ares) && isfinite(base.Z) && base.Z > 0.0 &&
         rho > 0.0)
        return fill(NaN, ncomp)
    end

    # Use one mole as the reference amount. Perturbing one component at
    # fixed V,T directly differentiates N*ares and therefore gives
    # mu_i^res/(R*T), without imposing the mole-fraction sum constraint.
    volume = 1.0 / rho
    function total_reduced_residual(nvec)
        ntotal = sum(nvec)
        if !(isfinite(ntotal) && ntotal > 0.0) ||
           any(z -> z < 0.0 || !isfinite(z), nvec)
            return NaN
        end
        composition = nvec ./ ntotal
        density = ntotal / volume
        value = _thermo_core(
            T, density, composition, m, sigma_A, epsilon_K, kij
        ).ares
        return ntotal * value
    end

    lnphi = Vector{Float64}(undef, ncomp)
    h = 2.0e-5
    for k in 1:ncomp
        function shifted(delta)
            amounts = copy(x)
            amounts[k] += delta
            return total_reduced_residual(amounts)
        end

        chemical_potential = if x[k] > 2.0h
            (
                shifted(-2.0h) -
                8.0 * shifted(-h) +
                8.0 * shifted(h) -
                shifted(2.0h)
            ) / (12.0 * h)
        else
            f0 = shifted(0.0)
            f1 = shifted(h)
            f2 = shifted(2.0h)
            f3 = shifted(3.0h)
            f4 = shifted(4.0h)
            (-25.0 * f0 + 48.0 * f1 - 36.0 * f2 +
             16.0 * f3 - 3.0 * f4) / (12.0 * h)
        end

        lnphi[k] = chemical_potential - log(base.Z)
    end
    return lnphi
end

function _rho_from_eta(T, eta, x, m, sigma_A, epsilon_K)
    d = _diameters(T, sigma_A, epsilon_K)
    moment3 = sum(x .* m .* d.^3)
    rho_number = 6.0 * eta / (pi * moment3)
    return rho_number * ANGSTROM3_PER_M3 / AVOGADRO
end

function _pressure_at_eta(T, eta, x, m, sigma_A, epsilon_K, kij)
    rho = _rho_from_eta(T, eta, x, m, sigma_A, epsilon_K)
    core = _thermo_core(T, rho, x, m, sigma_A, epsilon_K, kij)
    if !isfinite(core.Z)
        return NaN
    end
    return core.Z * rho * R_GAS * T
end

function _bisect_density_root(
    T, target_pressure, eta_lo, eta_hi,
    x, m, sigma_A, epsilon_K, kij
)
    flo = _pressure_at_eta(
        T, eta_lo, x, m, sigma_A, epsilon_K, kij
    ) - target_pressure
    fhi = _pressure_at_eta(
        T, eta_hi, x, m, sigma_A, epsilon_K, kij
    ) - target_pressure

    if !isfinite(flo) || !isfinite(fhi) || signbit(flo) == signbit(fhi)
        return NaN
    end

    lo = eta_lo
    hi = eta_hi
    for _ in 1:120
        mid = 0.5 * (lo + hi)
        fmid = _pressure_at_eta(
            T, mid, x, m, sigma_A, epsilon_K, kij
        ) - target_pressure
        if !isfinite(fmid)
            return NaN
        end
        if abs(fmid) <= max(1.0e-6, 1.0e-11 * target_pressure) ||
           hi - lo <= 2.0e-13 * max(mid, 1.0e-8)
            return _rho_from_eta(
                T, mid, x, m, sigma_A, epsilon_K
            )
        end
        if signbit(fmid) == signbit(flo)
            lo = mid
            flo = fmid
        else
            hi = mid
            fhi = fmid
        end
    end

    return _rho_from_eta(
        T, 0.5 * (lo + hi), x, m, sigma_A, epsilon_K
    )
end

function _density_roots(T, pressure, x, m, sigma_A, epsilon_K, kij)
    eta_grid = Float64[]
    for i in 0:60
        push!(eta_grid, 10.0^(-14.0 + 11.0 * i / 60.0))
    end
    for i in 1:700
        push!(
            eta_grid,
            1.0e-3 + (0.7404 - 1.0e-3) * i / 700.0
        )
    end

    roots = Float64[]
    previous_eta = eta_grid[1]
    previous_f = _pressure_at_eta(
        T, previous_eta, x, m, sigma_A, epsilon_K, kij
    ) - pressure

    for index in 2:length(eta_grid)
        eta = eta_grid[index]
        current_f = _pressure_at_eta(
            T, eta, x, m, sigma_A, epsilon_K, kij
        ) - pressure

        if isfinite(previous_f) && isfinite(current_f)
            if current_f == 0.0
                push!(
                    roots,
                    _rho_from_eta(T, eta, x, m, sigma_A, epsilon_K)
                )
            elseif signbit(previous_f) != signbit(current_f)
                root = _bisect_density_root(
                    T, pressure, previous_eta, eta,
                    x, m, sigma_A, epsilon_K, kij
                )
                isfinite(root) && push!(roots, root)
            end
        end

        previous_eta = eta
        previous_f = current_f
    end

    sort!(roots)
    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) >
           1.0e-7 * max(root, unique_roots[end], 1.0)
            push!(unique_roots, root)
        end
    end
    return unique_roots
end

function _select_root(
    roots, phase, T, x, m, sigma_A, epsilon_K, kij
)
    isempty(roots) && return NaN

    if phase == :vapor
        return first(roots)
    elseif phase == :liquid
        return last(roots)
    end

    best_root = NaN
    best_gibbs = Inf
    for rho in roots
        core = _thermo_core(T, rho, x, m, sigma_A, epsilon_K, kij)
        if isfinite(core.ares) && isfinite(core.Z) && core.Z > 0.0
            # Residual Gibbs energy divided by R*T, eq. A.50.
            gibbs = core.ares + core.Z - 1.0 - log(core.Z)
            if gibbs < best_gibbs
                best_gibbs = gibbs
                best_root = rho
            end
        end
    end
    return best_root
end

function _state_failure(n)
    return (
        rho_mol_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        phi=fill(NaN, n),
        lnphi=fill(NaN, n),
        converged=false
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. External units
are K, mol/m^3, Pa, and J/mol; `sigma_A` is in angstrom.
"""
function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be positive and finite"))
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be positive and finite"))

    xx, mm, ss, ee, kk, _ =
        _prepare_inputs(x, m, sigma_A, epsilon_K, kij)
    core = _thermo_core(T, rho, xx, mm, ss, ee, kk)
    pressure = core.Z * rho * R_GAS * T
    ok = isfinite(core.ares) && isfinite(core.Z) &&
         isfinite(pressure) && core.eta < ETA_LIMIT

    return (
        P_Pa=ok ? pressure : NaN,
        Z=ok ? core.Z : NaN,
        Ares_J_mol=ok ? R_GAS * T * core.ares : NaN,
        converged=ok
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous one- or two-component PC-SAFT state. `phase` is
`"stable"`, `"vapor"`, or `"liquid"`.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T = Float64(T_K)
    pressure = Float64(P_Pa)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be positive and finite"))
    isfinite(pressure) && pressure > 0.0 ||
        throw(ArgumentError("P_Pa must be positive and finite"))

    xx, mm, ss, ee, kk, mass = _prepare_inputs(
        x, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol
    )
    phase_name = Symbol(lowercase(String(phase)))
    phase_name in (:stable, :vapor, :liquid) ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    roots = _density_roots(T, pressure, xx, mm, ss, ee, kk)
    rho = _select_root(
        roots, phase_name, T, xx, mm, ss, ee, kk
    )
    isfinite(rho) || return _state_failure(length(xx))

    core = _thermo_core(T, rho, xx, mm, ss, ee, kk)
    dadt = _temperature_derivative(
        T, rho, xx, mm, ss, ee, kk
    )
    lnphi = _ln_fugacity_coefficients(
        T, rho, xx, mm, ss, ee, kk
    )

    ok = isfinite(core.ares) && isfinite(core.Z) && core.Z > 0.0 &&
         isfinite(dadt) && _allfinite(lnphi)
    ok || return _state_failure(length(xx))

    ares = R_GAS * T * core.ares
    hres = R_GAS * T * (-T * dadt + core.Z - 1.0)

    # This is the fixed-density residual entropy,
    # -d(Ares)/dT|V,n, matching the supplied reference convention.
    sres = -R_GAS * (core.ares + T * dadt)
    phi = exp.(clamp.(lnphi, -700.0, 700.0))
    mean_mass_kg_mol = sum(xx .* mass) / 1000.0

    return (
        rho_mol_m3=rho,
        mass_density_kg_m3=rho * mean_mass_kg_mol,
        Z=core.Z,
        Ares_J_mol=ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        phi=phi,
        lnphi=lnphi,
        converged=true
    )
end

function _phase_fugacity(
    T, pressure, x, m, sigma_A, epsilon_K, kij, phase
)
    roots = _density_roots(
        T, pressure, x, m, sigma_A, epsilon_K, kij
    )
    rho = _select_root(
        roots, phase, T, x, m, sigma_A, epsilon_K, kij
    )
    if !isfinite(rho)
        return (ok=false, rho=NaN, lnphi=fill(NaN, length(x)))
    end

    lnphi = _ln_fugacity_coefficients(
        T, rho, x, m, sigma_A, epsilon_K, kij
    )
    ok = _allfinite(lnphi)
    return (ok=ok, rho=rho, lnphi=lnphi)
end

function _bubble_at_pressure(
    T, pressure, x, m, sigma_A, epsilon_K, kij
)
    liquid = _phase_fugacity(
        T, pressure, x, m, sigma_A, epsilon_K, kij, :liquid
    )
    if !liquid.ok
        return (
            ok=false, residual=NaN, y=fill(NaN, 2),
            rho_liquid=NaN, rho_vapor=NaN
        )
    end

    y = copy(x)
    vapor = (
        ok=false, rho=NaN, lnphi=fill(NaN, 2)
    )

    for _ in 1:100
        vapor = _phase_fugacity(
            T, pressure, y, m, sigma_A, epsilon_K, kij, :vapor
        )
        if !vapor.ok
            return (
                ok=false, residual=NaN, y=fill(NaN, 2),
                rho_liquid=NaN, rho_vapor=NaN
            )
        end

        logK = clamp.(liquid.lnphi .- vapor.lnphi, -100.0, 100.0)
        weights = x .* exp.(logK)
        total = sum(weights)
        if !(isfinite(total) && total > 0.0)
            return (
                ok=false, residual=NaN, y=fill(NaN, 2),
                rho_liquid=NaN, rho_vapor=NaN
            )
        end
        y_new = weights ./ total

        if maximum(abs.(y_new .- y)) < 2.0e-10
            y = y_new
            vapor = _phase_fugacity(
                T, pressure, y, m, sigma_A, epsilon_K, kij, :vapor
            )
            vapor.ok || return (
                ok=false, residual=NaN, y=fill(NaN, 2),
                rho_liquid=NaN, rho_vapor=NaN
            )

            logK = clamp.(
                liquid.lnphi .- vapor.lnphi, -100.0, 100.0
            )
            weights = x .* exp.(logK)
            total = sum(weights)
            y = weights ./ total

            separated = liquid.rho > 1.02 * vapor.rho
            return (
                ok=separated && isfinite(total) && total > 0.0,
                residual=log(total),
                y=y,
                rho_liquid=liquid.rho,
                rho_vapor=vapor.rho
            )
        end

        y .= 0.5 .* y .+ 0.5 .* y_new
        y ./= sum(y)
    end

    return (
        ok=false, residual=NaN, y=fill(NaN, 2),
        rho_liquid=NaN, rho_vapor=NaN
    )
end

function _bubble_failure()
    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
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
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be positive and finite"))

    xx, mm, ss, ee, kk, _ = _prepare_inputs(
        x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol
    )
    length(xx) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))

    log_pressures = range(log(1.0), log(5.0e9), length=160)
    have_previous = false
    previous_logp = NaN
    previous_result = nothing
    bracket = nothing
    best_result = nothing
    best_pressure = NaN
    best_abs_residual = Inf

    for logp in log_pressures
        pressure = exp(logp)
        result = _bubble_at_pressure(
            T, pressure, xx, mm, ss, ee, kk
        )

        if result.ok && isfinite(result.residual)
            absolute_residual = abs(result.residual)
            if absolute_residual < best_abs_residual
                best_abs_residual = absolute_residual
                best_result = result
                best_pressure = pressure
            end

            if absolute_residual < 1.0e-9
                return (
                    P_Pa=pressure,
                    y_vapor=result.y ./ sum(result.y),
                    rho_liquid_mol_m3=result.rho_liquid,
                    rho_vapor_mol_m3=result.rho_vapor,
                    converged=true
                )
            end

            if have_previous &&
               signbit(previous_result.residual) !=
               signbit(result.residual)
                bracket = (
                    previous_logp, logp,
                    previous_result, result
                )
                break
            end

            have_previous = true
            previous_logp = logp
            previous_result = result
        else
            # Do not form a bracket across a region lacking two phases.
            have_previous = false
            previous_result = nothing
        end
    end

    if bracket === nothing
        if best_result !== nothing && best_abs_residual < 1.0e-7
            return (
                P_Pa=best_pressure,
                y_vapor=best_result.y ./ sum(best_result.y),
                rho_liquid_mol_m3=best_result.rho_liquid,
                rho_vapor_mol_m3=best_result.rho_vapor,
                converged=true
            )
        end
        return _bubble_failure()
    end

    lo, hi, result_lo, result_hi = bracket
    final_pressure = NaN
    final_result = nothing

    for _ in 1:90
        mid = 0.5 * (lo + hi)
        pressure = exp(mid)
        result_mid = _bubble_at_pressure(
            T, pressure, xx, mm, ss, ee, kk
        )
        result_mid.ok || return _bubble_failure()

        final_pressure = pressure
        final_result = result_mid

        if abs(result_mid.residual) < 1.0e-9 ||
           hi - lo < 1.0e-11
            break
        end

        if signbit(result_mid.residual) ==
           signbit(result_lo.residual)
            lo = mid
            result_lo = result_mid
        else
            hi = mid
            result_hi = result_mid
        end
    end

    if final_result === nothing ||
       !final_result.ok ||
       abs(final_result.residual) > 1.0e-6
        return _bubble_failure()
    end

    return (
        P_Pa=final_pressure,
        y_vapor=final_result.y ./ sum(final_result.y),
        rho_liquid_mol_m3=final_result.rho_liquid,
        rho_vapor_mol_m3=final_result.rho_vapor,
        converged=true
    )
end

end # module