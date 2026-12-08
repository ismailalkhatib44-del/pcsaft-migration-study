module PCSAFTTitan

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const MAX_ETA = 0.7404

# Gross and Sadowski (2001), Table 1. Rows are the 0, 1, and 2
# chain-length contributions; columns correspond to powers 0:6.
const ACONST = [
     0.9105631445     0.6361281449     2.6861347891   -26.547362491    97.759208784   -159.59154087    91.297774084;
    -0.3084016918     0.1860531159    -2.5030047259    21.419793629   -65.255885330     83.318680481  -33.746922930;
    -0.0906148351     0.4527842806     0.5962700728    -1.7241829131   -4.1302112531    13.776631870   -8.6728470368
]

const BCONST = [
     0.7240946941     2.2382791861    -4.0025849485   -21.003576815    26.855641363    206.55133841   -355.60235612;
    -0.5755498075     0.6995095521     3.8925673390   -17.215471648   192.67226447    -161.82646165   -165.20769346;
     0.0976883116    -0.2557574982    -9.1558561530    20.642075974   -38.804430052     93.626774077   -29.666905585
]

function _common_inputs(T, x, m, sigma, epsilon, kij)
    T = Float64(T)
    T > 0 && isfinite(T) ||
        throw(DomainError(T, "temperature must be finite and positive"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    n = length(xv)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mv) == n ||
        throw(DimensionMismatch("m must have the same length as x"))
    length(sv) == n ||
        throw(DimensionMismatch("sigma_A must have the same length as x"))
    length(ev) == n ||
        throw(DimensionMismatch("epsilon_K must have the same length as x"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))

    all(isfinite, xv) ||
        throw(ArgumentError("composition contains a nonfinite value"))
    all(v -> v >= 0, xv) ||
        throw(DomainError(xv, "mole fractions must be nonnegative"))
    sx = sum(xv)
    sx > 0 || throw(DomainError(xv, "composition sum must be positive"))
    abs(sx - 1.0) <= 1e-8 ||
        throw(DomainError(sx, "mole fractions must sum to one"))
    xv ./= sx

    all(v -> isfinite(v) && v > 0, mv) ||
        throw(DomainError(mv, "segment numbers must be finite and positive"))
    all(v -> isfinite(v) && v > 0, sv) ||
        throw(DomainError(sv, "segment diameters must be finite and positive"))
    all(v -> isfinite(v) && v > 0, ev) ||
        throw(DomainError(ev, "segment energies must be finite and positive"))

    kv = Matrix{Float64}(kij)
    all(isfinite, kv) ||
        throw(ArgumentError("kij contains a nonfinite value"))
    for i in 1:n
        abs(kv[i, i]) <= 1e-12 ||
            throw(DomainError(kv[i, i], "kij diagonal must be zero"))
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <=
                1e-10 * max(1.0, abs(kv[i, j]), abs(kv[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return T, xv, mv, sv, ev, kv
end

function _molar_masses(values, n)
    mm = Float64.(collect(values))
    length(mm) == n ||
        throw(DimensionMismatch(
            "molar_mass_g_mol must have the same length as x"
        ))
    all(v -> isfinite(v) && v > 0, mm) ||
        throw(DomainError(mm, "molar masses must be finite and positive"))
    return mm
end

@inline function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

"""
Evaluate the non-associating PC-SAFT Helmholtz energy and pressure at a
specified packing fraction. Number densities and segment lengths are internally
expressed in molecules/angstrom^3 and angstrom, respectively.
"""
function _eos_eta(T, eta, x, m, sigma0, epsilon0, kij)
    0 < eta < MAX_ETA ||
        throw(DomainError(
            eta, "packing fraction is outside the physical domain"
        ))

    ncomp = length(x)
    d = _diameters(T, sigma0, epsilon0)
    mbar = sum(x .* m)

    s0 = mbar
    s1 = sum(x .* m .* d)
    s2 = sum(x .* m .* d .^ 2)
    s3 = sum(x .* m .* d .^ 3)
    s3 > 0 || throw(DomainError(s3, "invalid segment-volume sum"))

    rhoA = 6.0 * eta / (pi * s3)
    factor = pi * rhoA / 6.0
    z0 = factor * s0
    z1 = factor * s1
    z2 = factor * s2
    z3 = eta
    om = 1.0 - z3

    Zhs = z3 / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3.0 - z3) / (z0 * om^3)

    gii = Vector{Float64}(undef, ncomp)
    rhodg = Vector{Float64}(undef, ncomp)
    for i in 1:ncomp
        q = d[i] / 2.0
        gii[i] = 1.0 / om +
                 3.0 * q * z2 / om^2 +
                 2.0 * q^2 * z2^2 / om^3
        rhodg[i] = z3 / om^2 +
                    q * (
                        3.0 * z2 / om^2 +
                        6.0 * z2 * z3 / om^3
                    ) +
                    q^2 * (
                        4.0 * z2^2 / om^3 +
                        6.0 * z2^2 * z3 / om^4
                    )
    end

    Zhc = mbar * Zhs -
          sum(x .* (m .- 1.0) .* rhodg ./ gii)

    f1 = (8.0 * eta - 2.0 * eta^2) / om^4
    f2 = (
        20.0 * eta -
        27.0 * eta^2 +
        12.0 * eta^3 -
        2.0 * eta^4
    ) / (om^2 * (2.0 - eta)^2)
    C1 = 1.0 / (1.0 + mbar * f1 + (1.0 - mbar) * f2)

    acoef = Vector{Float64}(undef, 7)
    bcoef = Vector{Float64}(undef, 7)
    chain1 = (mbar - 1.0) / mbar
    chain2 = chain1 * (mbar - 2.0) / mbar
    for q in 1:7
        acoef[q] = ACONST[1, q] +
                   chain1 * ACONST[2, q] +
                   chain2 * ACONST[3, q]
        bcoef[q] = BCONST[1, q] +
                   chain1 * BCONST[2, q] +
                   chain2 * BCONST[3, q]
    end

    I1 = 0.0
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0
    for power in 0:6
        ep = eta^power
        I1 += acoef[power + 1] * ep
        I2 += bcoef[power + 1] * ep
        detaI1 += (power + 1) * acoef[power + 1] * ep
        detaI2 += (power + 1) * bcoef[power + 1] * ep
    end

    C2 = -C1^2 * (
        mbar *
        (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (
            2.0 * eta^3 +
            12.0 * eta^2 -
            48.0 * eta +
            40.0
        ) / (om^3 * (2.0 - eta)^3)
    )

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:ncomp, j in 1:ncomp
        sigmaij = (sigma0[i] + sigma0[j]) / 2.0
        epsilonij =
            sqrt(epsilon0[i] * epsilon0[j]) * (1.0 - kij[i, j])
        weight =
            x[i] * x[j] * m[i] * m[j] * sigmaij^3
        mix1 += weight * epsilonij / T
        mix2 += weight * (epsilonij / T)^2
    end

    Zdisp = -2.0 * pi * rhoA * detaI1 * mix1 -
            pi * rhoA * mbar *
            (C1 * detaI2 + C2 * eta * I2) * mix2
    Z = 1.0 + Zhc + Zdisp

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs -
          sum(x .* (m .- 1.0) .* log.(gii))
    adisp = -2.0 * pi * rhoA * I1 * mix1 -
            pi * rhoA * mbar * C1 * I2 * mix2
    ares = ahc + adisp

    rho_mol = rhoA / (N_A * 1e-30)
    P = Z * R * T * rho_mol

    return (
        eta = eta,
        rhoA = rhoA,
        rho_mol = rho_mol,
        P = P,
        Z = Z,
        ares = ares,
        ahc = ahc,
        adisp = adisp
    )
end

function _eos_rho(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_mol > 0 && isfinite(rho_mol) ||
        throw(DomainError(
            rho_mol, "molar density must be finite and positive"
        ))
    d = _diameters(T, sigma, epsilon)
    rhoA = rho_mol * N_A * 1e-30
    eta = pi * rhoA * sum(x .* m .* d .^ 3) / 6.0
    eta < MAX_ETA ||
        throw(DomainError(
            eta,
            "density implies a packing fraction above 0.7404"
        ))
    return _eos_eta(T, eta, x, m, sigma, epsilon, kij)
end

function _ares_at_rhoA(T, rhoA, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    eta = pi * rhoA * sum(x .* m .* d .^ 3) / 6.0
    0 < eta < MAX_ETA || return NaN
    return _eos_eta(T, eta, x, m, sigma, epsilon, kij).ares
end

# Composition derivatives in the Gross-Sadowski fugacity expression are
# unconstrained mole-fraction derivatives at constant T and molecular density.
function _lnphi(T, core, x, m, sigma, epsilon, kij)
    n = length(x)
    deriv = Vector{Float64}(undef, n)
    h = 2.0e-5

    for k in 1:n
        xm2 = copy(x)
        xm1 = copy(x)
        xp1 = copy(x)
        xp2 = copy(x)
        xm2[k] -= 2h
        xm1[k] -= h
        xp1[k] += h
        xp2[k] += 2h

        fm2 = _ares_at_rhoA(
            T, core.rhoA, xm2, m, sigma, epsilon, kij
        )
        fm1 = _ares_at_rhoA(
            T, core.rhoA, xm1, m, sigma, epsilon, kij
        )
        fp1 = _ares_at_rhoA(
            T, core.rhoA, xp1, m, sigma, epsilon, kij
        )
        fp2 = _ares_at_rhoA(
            T, core.rhoA, xp2, m, sigma, epsilon, kij
        )
        deriv[k] =
            (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
    end

    correction = sum(x .* deriv)
    mu_res =
        core.ares .+
        (core.Z - 1.0) .+
        deriv .-
        correction
    return mu_res .- log(core.Z)
end

function _temperature_derivative(
    T, rho_mol, x, m, sigma, epsilon, kij
)
    h = max(2.0e-4 * T, 1.0e-4)
    T - 2h > 0 || (h = T / 4.1)

    fm2 = _eos_rho(
        T - 2h, rho_mol, x, m, sigma, epsilon, kij
    ).ares
    fm1 = _eos_rho(
        T - h, rho_mol, x, m, sigma, epsilon, kij
    ).ares
    fp1 = _eos_rho(
        T + h, rho_mol, x, m, sigma, epsilon, kij
    ).ares
    fp2 = _eos_rho(
        T + 2h, rho_mol, x, m, sigma, epsilon, kij
    ).ares
    return (
        fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2
    ) / (12.0 * h)
end

function _bisect_eta(
    T, Ptarget, x, m, sigma, epsilon, kij, lo, hi
)
    flo =
        _eos_eta(T, lo, x, m, sigma, epsilon, kij).P -
        Ptarget
    fhi =
        _eos_eta(T, hi, x, m, sigma, epsilon, kij).P -
        Ptarget

    for _ in 1:100
        mid = (lo + hi) / 2.0
        fm =
            _eos_eta(T, mid, x, m, sigma, epsilon, kij).P -
            Ptarget

        if abs(fm) <= max(1e-7, 2e-11 * Ptarget) ||
           (hi - lo) <= 2e-13 * max(mid, 1e-8)
            return mid
        end

        if signbit(flo) == signbit(fm)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end
    return (lo + hi) / 2.0
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    grid = collect(
        exp.(range(log(1e-16), log(1e-3), length=125))
    )
    upper_eta = prevfloat(MAX_ETA)
    append!(
        grid,
        collect(range(1e-3, upper_eta, length=300))
    )
    grid = unique(sort(grid))

    roots = Float64[]
    previous_eta = grid[1]
    previous_f =
        _eos_eta(
            T, previous_eta, x, m, sigma, epsilon, kij
        ).P - Ptarget

    for q in 2:length(grid)
        eta = grid[q]
        f =
            _eos_eta(T, eta, x, m, sigma, epsilon, kij).P -
            Ptarget
        if isfinite(previous_f) &&
           isfinite(f) &&
           (
               f == 0.0 ||
               previous_f == 0.0 ||
               signbit(f) != signbit(previous_f)
           )
            root = _bisect_eta(
                T,
                Ptarget,
                x,
                m,
                sigma,
                epsilon,
                kij,
                previous_eta,
                eta
            )
            if isempty(roots) ||
               abs(root - roots[end]) >
               1e-8 * max(root, 1e-5)
                push!(roots, root)
            end
        end
        previous_eta = eta
        previous_f = f
    end

    return roots
end

function _select_root(
    T, P, x, m, sigma, epsilon, kij, phase
)
    roots = _density_roots(
        T, P, x, m, sigma, epsilon, kij
    )
    isempty(roots) && return nothing, roots

    index = if phase == "vapor"
        1
    elseif phase == "liquid"
        length(roots)
    else
        best_index = 1
        best_g = Inf
        for (q, eta) in pairs(roots)
            c = _eos_eta(
                T, eta, x, m, sigma, epsilon, kij
            )
            gres =
                c.ares +
                c.Z -
                1.0 -
                log(c.Z)
            if isfinite(gres) && gres < best_g
                best_g = gres
                best_index = q
            end
        end
        best_index
    end

    return _eos_eta(
        T, roots[index], x, m, sigma, epsilon, kij
    ), roots
end

function _failed_state(n)
    return (
        rho_mol_m3 = NaN,
        molar_density_mol_m3 = NaN,
        rho_mass_kg_m3 = NaN,
        mass_density_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = fill(NaN, n),
        phi = fill(NaN, n),
        packing_fraction = NaN,
        converged = false
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a fixed molar density. External units are
K, mol/m^3, Pa, and J/mol; `sigma_A` is in angstrom and `epsilon_K` is
epsilon/k_B in kelvin.
"""
function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T, xv, mv, sv, ev, kv =
        _common_inputs(
            T_K, x, m, sigma_A, epsilon_K, kij
        )
    rho = Float64(rho_mol_m3)
    core = _eos_rho(
        T, rho, xv, mv, sv, ev, kv
    )

    ok =
        all(isfinite, (core.P, core.Z, core.ares)) &&
        core.P > 0 &&
        core.Z > 0
    return (
        P_Pa = core.P,
        Z = core.Z,
        Ares_J_mol = R * T * core.ares,
        packing_fraction = core.eta,
        converged = ok
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"vapor"`,
`"liquid"`, or `"stable"`. The stable selection minimizes residual Gibbs
energy among the mechanically available roots.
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
    T, xv, mv, sv, ev, kv =
        _common_inputs(
            T_K, x, m, sigma_A, epsilon_K, kij
        )
    mm = _molar_masses(
        molar_mass_g_mol, length(xv)
    )

    P = Float64(P_Pa)
    P > 0 && isfinite(P) ||
        throw(DomainError(
            P, "pressure must be finite and positive"
        ))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    core, roots = _select_root(
        T, P, xv, mv, sv, ev, kv, ph
    )
    core === nothing &&
        return _failed_state(length(xv))

    da_dT = _temperature_derivative(
        T,
        core.rho_mol,
        xv,
        mv,
        sv,
        ev,
        kv
    )
    lnphi = _lnphi(
        T, core, xv, mv, sv, ev, kv
    )

    Ares = R * T * core.ares
    Hres =
        R * T *
        (-T * da_dT + core.Z - 1.0)
    # Isochoric residual entropy: -d(Ares)/dT at fixed V and composition.
    Sres = -R * (core.ares + T * da_dT)
    rho_mass =
        core.rho_mol * sum(xv .* mm) / 1000.0

    ok =
        core.Z > 0 &&
        all(
            isfinite,
            (
                core.rho_mol,
                core.Z,
                Ares,
                Hres,
                Sres,
                rho_mass
            )
        ) &&
        all(isfinite, lnphi)

    return (
        rho_mol_m3 = core.rho_mol,
        molar_density_mol_m3 = core.rho_mol,
        rho_mass_kg_m3 = rho_mass,
        mass_density_kg_m3 = rho_mass,
        Z = core.Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lnphi,
        phi = exp.(lnphi),
        packing_fraction = core.eta,
        root_count = length(roots),
        converged = ok
    )
end

function _bubble_residual(
    T,
    P,
    x,
    m,
    sigma,
    epsilon,
    kij;
    y0=x
)
    liquid, liquid_roots =
        _select_root(
            T, P, x, m, sigma, epsilon, kij, "liquid"
        )
    liquid === nothing &&
        return NaN, copy(x), nothing, nothing, false

    lnphi_l = _lnphi(
        T, liquid, x, m, sigma, epsilon, kij
    )
    y = max.(Float64.(y0), 1e-14)
    y ./= sum(y)

    vapor = nothing
    S = NaN
    converged = false

    for _ in 1:80
        vapor, vapor_roots =
            _select_root(
                T,
                P,
                y,
                m,
                sigma,
                epsilon,
                kij,
                "vapor"
            )
        vapor === nothing &&
            return NaN, y, liquid, nothing, false

        # A genuine two-phase calculation requires distinct density roots.
        if liquid.rho_mol / vapor.rho_mol < 1.0001
            return NaN, y, liquid, vapor, false
        end

        lnphi_v = _lnphi(
            T, vapor, y, m, sigma, epsilon, kij
        )
        K = exp.(
            clamp.(
                lnphi_l .- lnphi_v,
                -100.0,
                100.0
            )
        )
        unnormalized = x .* K
        S = sum(unnormalized)
        isfinite(S) && S > 0 ||
            return NaN, y, liquid, vapor, false

        yn = unnormalized ./ S
        change = maximum(abs.(yn .- y))
        y .= 0.55 .* yn .+ 0.45 .* y
        y ./= sum(y)

        if change < 3e-9
            converged = true
            break
        end
    end

    converged ||
        return NaN, y, liquid, vapor, false

    vapor, _ = _select_root(
        T, P, y, m, sigma, epsilon, kij, "vapor"
    )
    vapor === nothing &&
        return NaN, y, liquid, nothing, false
    lnphi_v = _lnphi(
        T, vapor, y, m, sigma, epsilon, kij
    )
    K = exp.(
        clamp.(
            lnphi_l .- lnphi_v,
            -100.0,
            100.0
        )
    )
    S = sum(x .* K)
    y = x .* K
    y ./= sum(y)

    return log(S), y, liquid, vapor, true
end

function _failed_bubble(x)
    return (
        P_Pa = NaN,
        y_vapor = copy(x),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equating component fugacities
in the liquid and vapor roots. Returned pressure and densities use SI units.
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
    T, x, mv, sv, ev, kv =
        _common_inputs(
            T_K,
            x_liquid,
            m,
            sigma_A,
            epsilon_K,
            kij
        )
    length(x) == 2 ||
        throw(ArgumentError(
            "bubble_point currently requires exactly two components"
        ))
    _molar_masses(molar_mass_g_mol, 2)

    logpressures = collect(
        range(log(1e-2), log(1e10), length=73)
    )
    previous_logP = NaN
    previous_f = NaN
    previous_y = copy(x)
    bracket = nothing

    for logP in logpressures
        P = exp(logP)
        f, y, liquid, vapor, ok =
            _bubble_residual(
                T,
                P,
                x,
                mv,
                sv,
                ev,
                kv;
                y0=previous_y
            )

        if ok && isfinite(f)
            if isfinite(previous_f) &&
               signbit(f) != signbit(previous_f)
                bracket = (
                    previous_logP,
                    logP,
                    previous_f,
                    f
                )
                break
            end
            previous_logP = logP
            previous_f = f
            previous_y = y
        end
    end

    bracket === nothing &&
        return _failed_bubble(x)

    lo, hi, flo, fhi = bracket
    final_y = copy(previous_y)
    final_liquid = nothing
    final_vapor = nothing
    solved = false

    for _ in 1:70
        mid = (lo + hi) / 2.0
        f, y, liquid, vapor, ok =
            _bubble_residual(
                T,
                exp(mid),
                x,
                mv,
                sv,
                ev,
                kv;
                y0=final_y
            )

        if !ok || !isfinite(f)
            hi = mid
            continue
        end

        final_y = y
        final_liquid = liquid
        final_vapor = vapor

        if abs(f) < 2e-8 || hi - lo < 2e-10
            lo = mid
            hi = mid
            solved = true
            break
        end

        if signbit(f) == signbit(flo)
            lo = mid
            flo = f
        else
            hi = mid
            fhi = f
        end
    end

    P = exp((lo + hi) / 2.0)
    f, y, liquid, vapor, ok =
        _bubble_residual(
            T,
            P,
            x,
            mv,
            sv,
            ev,
            kv;
            y0=final_y
        )
    ok || return _failed_bubble(x)

    return (
        P_Pa = P,
        y_vapor = y ./ sum(y),
        rho_liquid_mol_m3 = liquid.rho_mol,
        rho_vapor_mol_m3 = vapor.rho_mol,
        converged = solved || abs(f) < 1e-7
    )
end

end