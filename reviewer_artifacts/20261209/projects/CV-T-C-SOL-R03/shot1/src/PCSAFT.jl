module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.7404

# Rows are a0i/a1i/a2i or b0i/b1i/b2i; columns correspond to i = 0:6.
const A_COEFF = [
     0.9105631445    0.6361281449    2.6861347891  -26.547362491    97.759208784  -159.59154087    91.297774084;
    -0.3084016918    0.1860531159   -2.5030047259   21.419793629   -65.255885330    83.318680481  -33.746922930;
    -0.0906148351    0.4527842806    0.5962700728   -1.7241829131   -4.1302112531   13.776631870   -8.6728470368
]

const B_COEFF = [
     0.7240946941    2.2382791861   -4.0025849485  -21.003576815    26.855641363   206.55133841  -355.60235612;
    -0.5755498075    0.6995095521    3.8925673390  -17.215471648   192.67226447   -161.82646165  -165.20769346;
     0.0976883116   -0.2557574982   -9.1558561530   20.642075974   -38.804430052    93.626774077  -29.666905585
]

function _validated_inputs(T, x, m, sigma, epsilon, kij; molar_mass=nothing)
    Tf = Float64(T)
    isfinite(Tf) && Tf > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))
    any(v -> !isfinite(v), xv) &&
        throw(ArgumentError("composition contains a non-finite value"))
    any(v -> !isfinite(v) || v <= 0.0, mv) &&
        throw(ArgumentError("all segment numbers m must be finite and positive"))
    any(v -> !isfinite(v) || v <= 0.0, sv) &&
        throw(ArgumentError("all sigma_A values must be finite and positive"))
    any(v -> !isfinite(v) || v <= 0.0, ev) &&
        throw(ArgumentError("all epsilon_K values must be finite and positive"))
    any(v -> v < 0.0, xv) &&
        throw(ArgumentError("mole fractions cannot be negative"))

    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    K = Float64.(kij)
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    any(v -> !isfinite(v), K) &&
        throw(ArgumentError("kij contains a non-finite value"))

    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            abs(K[i, j] - K[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    if molar_mass !== nothing
        mm = Float64.(collect(molar_mass))
        length(mm) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must have one entry per component"))
        any(v -> !isfinite(v) || v <= 0.0, mm) &&
            throw(ArgumentError("all molar masses must be finite and positive"))
    end

    return Tf, xv, mv, sv, ev, K
end

function _core(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_mol > 0.0 ||
        throw(DomainError(rho_mol, "molar density must be positive"))

    # Molecular number density in inverse cubic angstrom.
    rho = rho_mol * N_A * 1.0e-30
    nc = length(x)

    d = similar(x)
    for i in 1:nc
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    moments = zeros(4)
    for q in 0:3
        moments[q + 1] = sum(x[i] * m[i] * d[i]^q for i in 1:nc)
    end

    zeta = (pi / 6.0) .* rho .* moments
    z0, z1, z2, eta = zeta
    0.0 < eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the physical range"))

    om = 1.0 - eta
    mbar = sum(x[i] * m[i] for i in 1:nc)

    Zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 * z2^3 - eta * z2^3) / (z0 * om^3)

    gii = similar(x)
    rhodg = similar(x)
    for i in 1:nc
        dij = d[i] / 2.0
        gii[i] = 1.0 / om +
                 dij * 3.0 * z2 / om^2 +
                 dij^2 * 2.0 * z2^2 / om^3

        rhodg[i] = eta / om^2 +
                   dij * (3.0 * z2 / om^2 +
                          6.0 * z2 * eta / om^3) +
                   dij^2 * (4.0 * z2^2 / om^3 +
                            6.0 * z2^2 * eta / om^4)
    end

    Zhc = mbar * Zhs -
          sum(x[i] * (m[i] - 1.0) * rhodg[i] / gii[i] for i in 1:nc)

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
           (1.0 - mbar) *
           (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
           (om^2 * (2.0 - eta)^2)
    C1 = inv(cden)

    ai = zeros(7)
    bi = zeros(7)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar

    for q in 1:7
        ai[q] = A_COEFF[1, q] +
                f1 * A_COEFF[2, q] +
                f2 * A_COEFF[3, q]
        bi[q] = B_COEFF[1, q] +
                f1 * B_COEFF[2, q] +
                f2 * B_COEFF[3, q]
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0

    for q in 0:6
        ep = eta^q
        I1 += ai[q + 1] * ep
        I2 += bi[q + 1] * ep
        d_eta_I1 += (q + 1.0) * ai[q + 1] * ep
        d_eta_I2 += (q + 1.0) * bi[q + 1] * ep
    end

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:nc, j in 1:nc
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        mix1 += weight * epsilonij / T
        mix2 += weight * (epsilonij / T)^2
    end

    Zdisp = -2.0 * pi * rho * d_eta_I1 * mix1 -
            pi * rho * mbar *
            (C1 * d_eta_I2 + C2 * eta * I2) * mix2

    Z = 1.0 + Zhc + Zdisp

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs -
          sum(x[i] * (m[i] - 1.0) * log(gii[i]) for i in 1:nc)

    adisp = -2.0 * pi * rho * I1 * mix1 -
            pi * rho * mbar * C1 * I2 * mix2

    ares = ahc + adisp
    P = rho_mol * R * T * Z

    return (; P, Z, ares, eta)
end

function _eta_to_density(T, eta, x, m, sigma, epsilon)
    d = [
        sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        for i in eachindex(x)
    ]
    s3 = sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    rho_number_A3 = 6.0 * eta / (pi * s3)
    return rho_number_A3 / (N_A * 1.0e-30)
end

function _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
    rho = _eta_to_density(T, eta, x, m, sigma, epsilon)
    return _core(T, rho, x, m, sigma, epsilon, kij).P
end

function _bisect_root(T, target, x, m, sigma, epsilon, kij, lo, hi)
    flo = _pressure_at_eta(T, lo, x, m, sigma, epsilon, kij) - target
    fhi = _pressure_at_eta(T, hi, x, m, sigma, epsilon, kij) - target

    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) == signbit(fhi) && return NaN

    for _ in 1:120
        mid = 0.5 * (lo + hi)
        fm = _pressure_at_eta(T, mid, x, m, sigma, epsilon, kij) - target

        if abs(fm) <= 1.0e-11 * max(target, 1.0) ||
           abs(hi - lo) <= 2.0e-13 * max(mid, 1.0e-12)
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

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    grid = vcat(
        10.0 .^ range(-12.0, -3.0; length=190),
        collect(range(0.00101, ETA_MAX - 1.0e-6; length=1100))
    )

    roots = Float64[]
    previous_eta = grid[1]
    previous_f =
        _pressure_at_eta(T, previous_eta, x, m, sigma, epsilon, kij) - P

    for eta in @view grid[2:end]
        f = _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij) - P

        if isfinite(previous_f) && isfinite(f) &&
           (f == 0.0 || signbit(f) != signbit(previous_f))
            root = f == 0.0 ? eta :
                   _bisect_root(
                       T, P, x, m, sigma, epsilon, kij,
                       previous_eta, eta
                   )

            if isfinite(root) &&
               (isempty(roots) || abs(root - roots[end]) > 1.0e-8)
                push!(roots, root)
            end
        end

        previous_eta = eta
        previous_f = f
    end

    return roots
end

function _select_root(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    best = NaN
    best_g = Inf

    for eta in roots
        rho = _eta_to_density(T, eta, x, m, sigma, epsilon)
        q = _core(T, rho, x, m, sigma, epsilon, kij)

        if q.Z > 0.0
            gres_RT = q.ares + q.Z - 1.0 - log(q.Z)
            if gres_RT < best_g
                best_g = gres_RT
                best = eta
            end
        end
    end

    return best
end

function _residual_chemical_potentials(T, rho, x, m, sigma, epsilon, kij)
    nc = length(x)
    mu = zeros(nc)
    h = 2.0e-6
    base = _core(T, rho, x, m, sigma, epsilon, kij).ares

    # Differentiate n*a_res with respect to n_k at fixed T, V, and other n_j.
    function extensive(delta, k)
        nvec = copy(x)
        nvec[k] += delta
        nt = sum(nvec)
        xp = nvec ./ nt
        rhop = rho * nt
        return nt * _core(T, rhop, xp, m, sigma, epsilon, kij).ares
    end

    for k in 1:nc
        if x[k] > h
            mu[k] = (
                extensive(h, k) - extensive(-h, k)
            ) / (2.0 * h)
        else
            f1 = extensive(h, k)
            f2 = extensive(2.0 * h, k)
            mu[k] = (-3.0 * base + 4.0 * f1 - f2) / (2.0 * h)
        end
    end

    return mu
end

function _state_at_density(T, rho, x, m, sigma, epsilon, kij)
    q = _core(T, rho, x, m, sigma, epsilon, kij)
    q.Z > 0.0 ||
        throw(DomainError(q.Z, "compressibility factor is not positive"))

    dt = min(max(1.0e-3, 1.0e-4 * T), 0.2 * T)
    ap = _core(T + dt, rho, x, m, sigma, epsilon, kij).ares
    am = _core(T - dt, rho, x, m, sigma, epsilon, kij).ares
    da_dT = (ap - am) / (2.0 * dt)

    Ares = R * T * q.ares
    Hres = R * T * (-T * da_dT + q.Z - 1.0)
    Sres = R * (-T * da_dT - q.ares + log(q.Z))

    mures_RT = _residual_chemical_potentials(
        T, rho, x, m, sigma, epsilon, kij
    )
    lnphi = mures_RT .- log(q.Z)

    return (
        P_Pa=q.P,
        rho_mol_m3=rho,
        Z=q.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=exp.(clamp.(lnphi, -700.0, 700.0)),
        eta=q.eta,
        converged=true
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed temperature and molar density.
External units are K, mol/m³, Pa, and J/mol. `sigma_A` is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, mv, sv, ev, K =
        _validated_inputs(T_K, x, m, sigma_A, epsilon_K, kij)

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    try
        q = _core(T, rho, xv, mv, sv, ev, K)
        return (
            P_Pa=q.P,
            Z=q.Z,
            Ares_J_mol=R * T * q.ares,
            converged=isfinite(q.P) && isfinite(q.Z) && q.Z > 0.0
        )
    catch err
        err isa DomainError || rethrow()
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            converged=false
        )
    end
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`. Density is returned in mol/m³.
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
    T, xv, mv, sv, ev, K = _validated_inputs(
        T_K, x, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol
    )

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    eta = _select_root(T, P, xv, mv, sv, ev, K, ph)

    if !isfinite(eta)
        return (
            rho_mol_m3=NaN,
            mass_density_kg_m3=NaN,
            rho_mass_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=fill(NaN, length(xv)),
            phi=fill(NaN, length(xv)),
            converged=false
        )
    end

    rho = _eta_to_density(T, eta, xv, mv, sv, ev)
    result = _state_at_density(T, rho, xv, mv, sv, ev, K)
    mm = Float64.(collect(molar_mass_g_mol))
    rho_mass = rho * sum(xv[i] * mm[i] for i in eachindex(xv)) / 1000.0

    return merge(
        result,
        (
            mass_density_kg_m3=rho_mass,
            rho_mass_kg_m3=rho_mass
        )
    )
end

function _phase_state(T, P, x, m, sigma, epsilon, kij, phase)
    eta = _select_root(T, P, x, m, sigma, epsilon, kij, phase)
    isfinite(eta) || return nothing

    rho = _eta_to_density(T, eta, x, m, sigma, epsilon)
    q = _core(T, rho, x, m, sigma, epsilon, kij)
    q.Z > 0.0 || return nothing

    mu = _residual_chemical_potentials(
        T, rho, x, m, sigma, epsilon, kij
    )

    return (
        rho=rho,
        lnphi=mu .- log(q.Z),
        eta=eta
    )
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij)
    y = copy(x)

    for _ in 1:220
        liquid = _phase_state(
            T, P, x, m, sigma, epsilon, kij, "liquid"
        )
        vapor = _phase_state(
            T, P, y, m, sigma, epsilon, kij, "vapor"
        )

        (liquid === nothing || vapor === nothing) && return nothing
        liquid.rho > 1.001 * vapor.rho || return nothing

        lnK = clamp.(liquid.lnphi .- vapor.lnphi, -60.0, 60.0)
        unnormalized = x .* exp.(lnK)
        S = sum(unnormalized)
        isfinite(S) && S > 0.0 || return nothing

        target = unnormalized ./ S

        if maximum(abs.(target .- y)) < 2.0e-9
            y = target
            vapor = _phase_state(
                T, P, y, m, sigma, epsilon, kij, "vapor"
            )
            vapor === nothing && return nothing

            lnK = clamp.(liquid.lnphi .- vapor.lnphi, -60.0, 60.0)
            S = sum(x .* exp.(lnK))

            return (
                residual=S - 1.0,
                y=y,
                liquid=liquid,
                vapor=vapor
            )
        end

        y .= 0.65 .* y .+ 0.35 .* target
        y ./= sum(y)
    end

    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute an isothermal binary bubble point from equality of component
fugacities. Pressure is returned in Pa and densities in mol/m³.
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
    T, x, mv, sv, ev, K = _validated_inputs(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol
    )

    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    pressures = 10.0 .^ range(-2.0, 9.0; length=230)
    bracket = nothing
    previous = nothing

    for P in pressures
        value = _bubble_residual(T, P, x, mv, sv, ev, K)
        value === nothing && continue

        f = value.residual
        if previous !== nothing && signbit(f) != signbit(previous.f)
            bracket = (previous.P, P, previous.f, f)
            break
        end
        previous = (P=P, f=f)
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

    lo, hi, flo, fhi = bracket
    best = nothing
    converged = false

    for _ in 1:90
        mid = sqrt(lo * hi)
        value = _bubble_residual(T, mid, x, mv, sv, ev, K)

        if value === nothing
            mid = 0.5 * (lo + hi)
            value = _bubble_residual(T, mid, x, mv, sv, ev, K)
            value === nothing && break
        end

        best = merge(value, (P=mid,))
        fm = value.residual

        if abs(fm) < 2.0e-8 || abs(log(hi / lo)) < 2.0e-9
            converged = true
            break
        end

        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end

    if best === nothing
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    y = max.(best.y, 0.0)
    y ./= sum(y)

    return (
        P_Pa=best.P,
        y_vapor=y,
        rho_liquid_mol_m3=best.liquid.rho,
        rho_vapor_mol_m3=best.vapor.rho,
        converged=converged
    )
end

end