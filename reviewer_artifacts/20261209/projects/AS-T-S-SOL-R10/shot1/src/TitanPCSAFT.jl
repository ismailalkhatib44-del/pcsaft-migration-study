module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const MAX_ETA = 0.7404

const ACOEF = [
      0.9105631445   -0.3084016918   -0.0906148351;
      0.6361281449    0.1860531159    0.4527842806;
      2.6861347891   -2.5030047259    0.5962700728;
    -26.547362491    21.419793629    -1.7241829131;
     97.759208784   -65.255885330    -4.1302112531;
   -159.59154087     83.318680481    13.776631870;
     91.297774084   -33.746922930    -8.6728470368
]

const BCOEF = [
      0.7240946941   -0.5755498075    0.0976883116;
      2.2382791861    0.6995095521   -0.2557574982;
     -4.0025849485    3.8925673390   -9.1558561530;
    -21.003576815   -17.215471648    20.642075974;
     26.855641363   192.67226447    -38.804430052;
    206.55133841   -161.82646165     93.626774077;
   -355.60235612   -165.20769346    -29.666905585
]

function _as_vector(values, name::String)
    result = Float64.(collect(values))
    isempty(result) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain only finite values"))
    return result
end

function _validate_common(T_K, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(DomainError(T_K, "temperature must be finite and positive"))

    xv = _as_vector(x, "x")
    mv = _as_vector(m, "m")
    sv = _as_vector(sigma_A, "sigma_A")
    ev = _as_vector(epsilon_K, "epsilon_K")
    n = length(xv)

    length(mv) == n ||
        throw(DimensionMismatch("m and x must have equal lengths"))
    length(sv) == n ||
        throw(DimensionMismatch("sigma_A and x must have equal lengths"))
    length(ev) == n ||
        throw(DimensionMismatch("epsilon_K and x must have equal lengths"))
    all(v -> v > 0.0, mv) ||
        throw(DomainError(m, "all segment numbers must be positive"))
    all(v -> v > 0.0, sv) ||
        throw(DomainError(sigma_A, "all segment diameters must be positive"))
    all(v -> v > 0.0, ev) ||
        throw(DomainError(epsilon_K, "all energy parameters must be positive"))
    all(v -> v >= 0.0, xv) ||
        throw(DomainError(x, "mole fractions must be nonnegative"))

    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("x must be sum-normalized; received sum(x) = $sx"))
    xv ./= sx

    kv = Matrix{Float64}(kij)
    size(kv) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, kv) ||
        throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(kv .- transpose(kv))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs(kv[i, i]) for i in 1:n) <= 1.0e-12 ||
        throw(ArgumentError("kij must have a zero diagonal"))

    return T, xv, mv, sv, ev, kv
end

function _segment_diameters(T, sigma, epsilon)
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

_number_density(rho_mol_m3) =
    rho_mol_m3 * N_A / ANGSTROM3_PER_M3

function _eta_to_molar_density(T, eta, x, m, sigma, epsilon)
    d = _segment_diameters(T, sigma, epsilon)
    s3 = sum(x .* m .* d.^3)
    number_density = 6.0 * eta / (pi * s3)
    number_density * ANGSTROM3_PER_M3 / N_A
end

function _core(T, rho_mol_m3, x, m, sigma, epsilon_K, kij)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0.0 ||
        throw(DomainError(
            rho_mol_m3,
            "molar density must be finite and positive",
        ))

    d = _segment_diameters(T, sigma, epsilon_K)
    rho = _number_density(rho_mol_m3)
    mbar = sum(x .* m)

    sums = ntuple(q -> sum(x .* m .* d.^(q - 1)), 4)
    zeta = (pi / 6.0) .* rho .* collect(sums)
    z0, z1, z2, eta = zeta

    eta > 0.0 && eta < MAX_ETA ||
        throw(DomainError(
            eta,
            "packing fraction must lie between zero and $MAX_ETA",
        ))

    om = 1.0 - eta

    zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 - eta) * z2^3 / (z0 * om^3)

    gii = similar(x)
    rhodg = similar(x)
    for i in eachindex(x)
        q = d[i] / 2.0
        gii[i] = 1.0 / om +
                 q * 3.0 * z2 / om^2 +
                 q^2 * 2.0 * z2^2 / om^3
        rhodg[i] = eta / om^2 +
                   q * (
                       3.0 * z2 / om^2 +
                       6.0 * z2 * eta / om^3
                   ) +
                   q^2 * (
                       4.0 * z2^2 / om^3 +
                       6.0 * z2^2 * eta / om^4
                   )
    end

    zhc = mbar * zhs
    for i in eachindex(x)
        zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    c1den = 1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (
            20.0 * eta -
            27.0 * eta^2 +
            12.0 * eta^3 -
            2.0 * eta^4
        ) / (om^2 * (2.0 - eta)^2)
    c1 = inv(c1den)

    c2 = -c1^2 * (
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

    chain1 = (mbar - 1.0) / mbar
    chain2 = chain1 * (mbar - 2.0) / mbar
    ai = ACOEF[:, 1] .+
         chain1 .* ACOEF[:, 2] .+
         chain2 .* ACOEF[:, 3]
    bi = BCOEF[:, 1] .+
         chain1 .* BCOEF[:, 2] .+
         chain2 .* BCOEF[:, 3]

    i1 = 0.0
    i2 = 0.0
    deta_i1 = 0.0
    deta_i2 = 0.0
    for j in 0:6
        ep = eta^j
        i1 += ai[j + 1] * ep
        i2 += bi[j + 1] * ep
        deta_i1 += (j + 1.0) * ai[j + 1] * ep
        deta_i2 += (j + 1.0) * bi[j + 1] * ep
    end

    mix1 = 0.0
    mix2 = 0.0
    for i in eachindex(x), j in eachindex(x)
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij =
            sqrt(epsilon_K[i] * epsilon_K[j]) *
            (1.0 - kij[i, j])
        prefactor =
            x[i] * x[j] * m[i] * m[j] * sigmaij^3
        reduced_epsilon = epsilonij / T
        mix1 += prefactor * reduced_epsilon
        mix2 += prefactor * reduced_epsilon^2
    end

    zdisp = -2.0 * pi * rho * deta_i1 * mix1 -
            pi * rho * mbar *
            (c1 * deta_i2 + c2 * eta * i2) * mix2
    Z = 1.0 + zhc + zdisp

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log1p(-eta)
    ) / z0

    ahc = mbar * ahs
    for i in eachindex(x)
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * pi * rho * i1 * mix1 -
            pi * rho * mbar * c1 * i2 * mix2
    ares = ahc + adisp

    return (
        ares = ares,
        Z = Z,
        eta = eta,
        ahc = ahc,
        adisp = adisp,
        zhc = zhc,
        zdisp = zdisp,
    )
end

function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    result = _core(T, rho, x, m, sigma, epsilon, kij)
    pressure = result.Z * R * T * rho
    return pressure, result
end

function _chemical_potentials(T, rho, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    volume = 1.0 / rho
    base_n = copy(x)
    h = 1.0e-6
    mu = zeros(ncomp)

    for k in 1:ncomp
        np = copy(base_n)
        nm = copy(base_n)
        np[k] += h
        nm[k] -= h

        if nm[k] <= 0.0
            f0 = _core(
                T, rho, x, m, sigma, epsilon, kij
            ).ares
            totalp = sum(np)
            xp = np ./ totalp
            rhop = totalp / volume
            fp = totalp * _core(
                T, rhop, xp, m, sigma, epsilon, kij
            ).ares
            mu[k] = (fp - f0) / h
        else
            totalp = sum(np)
            totalm = sum(nm)
            xp = np ./ totalp
            xm = nm ./ totalm
            rhop = totalp / volume
            rhom = totalm / volume
            fp = totalp * _core(
                T, rhop, xp, m, sigma, epsilon, kij
            ).ares
            fm = totalm * _core(
                T, rhom, xm, m, sigma, epsilon, kij
            ).ares
            mu[k] = (fp - fm) / (2.0 * h)
        end
    end
    mu
end

function _temperature_derivative(
    T, rho, x, m, sigma, epsilon, kij
)
    h = max(1.0e-4 * T, 1.0e-3)
    h = min(h, 0.2 * T)
    am2 = _core(
        T - 2.0h, rho, x, m, sigma, epsilon, kij
    ).ares
    am1 = _core(
        T - h, rho, x, m, sigma, epsilon, kij
    ).ares
    ap1 = _core(
        T + h, rho, x, m, sigma, epsilon, kij
    ).ares
    ap2 = _core(
        T + 2.0h, rho, x, m, sigma, epsilon, kij
    ).ares
    (am2 - 8.0am1 + 8.0ap1 - ap2) / (12.0h)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    grid = Float64[]
    append!(
        grid,
        10.0 .^ collect(range(-12.0, -3.0; length = 100)),
    )
    append!(
        grid,
        collect(
            range(
                0.00101,
                MAX_ETA - 1.0e-6;
                length = 700,
            ),
        ),
    )
    sort!(unique!(grid))

    values = Vector{Float64}(undef, length(grid))
    for q in eachindex(grid)
        rho = _eta_to_molar_density(
            T, grid[q], x, m, sigma, epsilon
        )
        pcalc, _ = _pressure_raw(
            T, rho, x, m, sigma, epsilon, kij
        )
        values[q] = pcalc - P
    end

    eta_roots = Float64[]
    scale = max(P, 1.0)
    for q in 1:(length(grid) - 1)
        f1 = values[q]
        f2 = values[q + 1]
        isfinite(f1) && isfinite(f2) || continue

        if abs(f1) <= 1.0e-11 * scale
            push!(eta_roots, grid[q])
            continue
        end

        if signbit(f1) != signbit(f2)
            lo = grid[q]
            hi = grid[q + 1]
            flo = f1
            for unused in 1:100
                mid = 0.5 * (lo + hi)
                rho = _eta_to_molar_density(
                    T, mid, x, m, sigma, epsilon
                )
                pmid, _ = _pressure_raw(
                    T, rho, x, m, sigma, epsilon, kij
                )
                fm = pmid - P
                if abs(fm) <= 2.0e-12 * scale ||
                   hi - lo <=
                   2.0e-13 * max(mid, 1.0e-12)
                    lo = mid
                    hi = mid
                    break
                elseif signbit(flo) != signbit(fm)
                    hi = mid
                else
                    lo = mid
                    flo = fm
                end
            end
            push!(eta_roots, 0.5 * (lo + hi))
        end
    end

    sort!(eta_roots)
    deduplicated = Float64[]
    for eta in eta_roots
        if isempty(deduplicated) ||
           abs(eta - deduplicated[end]) >
           1.0e-7 * max(eta, 1.0e-8)
            push!(deduplicated, eta)
        end
    end
    deduplicated
end

function _state_at(
    T, P, x, m, sigma, epsilon, kij, phase::String
)
    roots = _density_roots(
        T, P, x, m, sigma, epsilon, kij
    )
    isempty(roots) && return nothing

    candidates = NamedTuple[]
    for eta in roots
        rho = _eta_to_molar_density(
            T, eta, x, m, sigma, epsilon
        )
        result = _core(
            T, rho, x, m, sigma, epsilon, kij
        )
        if result.Z > 0.0 &&
           isfinite(result.Z) &&
           isfinite(result.ares)
            gres =
                result.ares +
                result.Z -
                1.0 -
                log(result.Z)
            push!(
                candidates,
                (rho = rho, core = result, gres = gres),
            )
        end
    end
    isempty(candidates) && return nothing

    selected = if phase == "vapor"
        first(candidates)
    elseif phase == "liquid"
        last(candidates)
    else
        candidates[argmin(
            [item.gres for item in candidates]
        )]
    end

    mu = _chemical_potentials(
        T,
        selected.rho,
        x,
        m,
        sigma,
        epsilon,
        kij,
    )
    lnphi = mu .- log(selected.core.Z)
    return (
        rho = selected.rho,
        core = selected.core,
        lnphi = lnphi,
        root_count = length(candidates),
    )
end

function evaluate_pressure(
    T_K,
    rho_mol_m3,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij,
)
    T, xv, mv, sv, ev, kv = _validate_common(
        T_K, x, m, sigma_A, epsilon_K, kij
    )
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(DomainError(
            rho_mol_m3,
            "molar density must be finite and positive",
        ))

    pressure, result = _pressure_raw(
        T, rho, xv, mv, sv, ev, kv
    )
    converged =
        isfinite(pressure) &&
        pressure > 0.0 &&
        isfinite(result.Z)
    return (
        P_Pa = pressure,
        Z = result.Z,
        Ares_J_mol = R * T * result.ares,
        converged = converged,
    )
end

function evaluate_state(
    T_K,
    P_Pa,
    x,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
    phase,
)
    T, xv, mv, sv, ev, kv = _validate_common(
        T_K, x, m, sigma_A, epsilon_K, kij
    )

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(DomainError(
            P_Pa,
            "pressure must be finite and positive",
        ))

    masses = _as_vector(
        molar_mass_g_mol,
        "molar_mass_g_mol",
    )
    length(masses) == length(xv) ||
        throw(DimensionMismatch(
            "molar_mass_g_mol and x must have equal lengths",
        ))
    all(v -> v > 0.0, masses) ||
        throw(DomainError(
            molar_mass_g_mol,
            "molar masses must be positive",
        ))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\"",
        ))

    state = _state_at(
        T, P, xv, mv, sv, ev, kv, ph
    )
    state === nothing && return (
        rho_mol_m3 = NaN,
        rho_kg_m3 = NaN,
        mass_density_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = fill(NaN, length(xv)),
        phi = fill(NaN, length(xv)),
        converged = false,
    )

    a = state.core.ares
    Z = state.core.Z
    dadt = _temperature_derivative(
        T, state.rho, xv, mv, sv, ev, kv
    )
    Ares = R * T * a
    Sres = -R * (a + T * dadt)
    Hres =
        -R * T^2 * dadt +
        (Z - 1.0) * R * T
    molar_mass_kg = sum(xv .* masses) / 1000.0
    rho_mass = state.rho * molar_mass_kg
    phi = exp.(
        clamp.(state.lnphi, -700.0, 700.0)
    )

    pcheck = Z * R * T * state.rho
    converged =
        all(isfinite, state.lnphi) &&
        isfinite(Ares) &&
        isfinite(Hres) &&
        isfinite(Sres) &&
        abs(pcheck - P) <=
        2.0e-7 * max(P, 1.0)

    return (
        rho_mol_m3 = state.rho,
        rho_kg_m3 = rho_mass,
        mass_density_kg_m3 = rho_mass,
        Z = Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = state.lnphi,
        phi = phi,
        converged = converged,
    )
end

function _bubble_trial(
    T,
    P,
    x,
    m,
    sigma,
    epsilon,
    kij;
    y0 = nothing,
)
    liquid = _state_at(
        T, P, x, m, sigma, epsilon, kij, "liquid"
    )
    liquid === nothing && return nothing

    y = y0 === nothing ? copy(x) : copy(y0)
    y .= max.(y, 1.0e-14)
    y ./= sum(y)
    inner_converged = false
    vapor = nothing
    K = ones(2)

    for unused in 1:80
        vapor = _state_at(
            T,
            P,
            y,
            m,
            sigma,
            epsilon,
            kij,
            "vapor",
        )
        vapor === nothing && return nothing
        logK = clamp.(
            liquid.lnphi .- vapor.lnphi,
            -50.0,
            50.0,
        )
        K = exp.(logK)
        ynew = x .* K
        total = sum(ynew)
        isfinite(total) && total > 0.0 ||
            return nothing
        ynew ./= total
        err = maximum(abs.(ynew .- y))
        y .= 0.35 .* y .+ 0.65 .* ynew
        y ./= sum(y)
        if err < 2.0e-10
            inner_converged = true
            break
        end
    end

    vapor = _state_at(
        T, P, y, m, sigma, epsilon, kij, "vapor"
    )
    vapor === nothing && return nothing
    K = exp.(
        clamp.(
            liquid.lnphi .- vapor.lnphi,
            -50.0,
            50.0,
        ),
    )
    sumK = sum(x .* K)
    separated = liquid.rho > 1.01 * vapor.rho

    return (
        f = log(sumK),
        y = y,
        rhoL = liquid.rho,
        rhoV = vapor.rho,
        valid =
            inner_converged &&
            separated &&
            isfinite(sumK),
    )
end

function _bubble_newton(
    T,
    x,
    m,
    sigma,
    epsilon,
    kij,
    P0,
    y0,
)
    u = log(clamp(P0, 1.0, 1.0e10))
    yfirst = clamp(
        y0[1], 1.0e-10, 1.0 - 1.0e-10
    )
    v = log(yfirst / (1.0 - yfirst))
    last = nothing

    function residual(uu, vv)
        pressure = exp(uu)
        y1 = inv(
            1.0 +
            exp(-clamp(vv, -30.0, 30.0)),
        )
        y = [y1, 1.0 - y1]
        liq = _state_at(
            T,
            pressure,
            x,
            m,
            sigma,
            epsilon,
            kij,
            "liquid",
        )
        vap = _state_at(
            T,
            pressure,
            y,
            m,
            sigma,
            epsilon,
            kij,
            "vapor",
        )
        if liq === nothing || vap === nothing
            return nothing
        end
        r1 =
            log(x[1]) +
            liq.lnphi[1] -
            log(y[1]) -
            vap.lnphi[1]
        r2 =
            log(x[2]) +
            liq.lnphi[2] -
            log(y[2]) -
            vap.lnphi[2]
        return (
            r = [r1, r2],
            P = pressure,
            y = y,
            rhoL = liq.rho,
            rhoV = vap.rho,
        )
    end

    for unused in 1:35
        current = residual(u, v)
        current === nothing && break
        last = current
        maximum(abs.(current.r)) < 2.0e-8 &&
            break

        h = 2.0e-5
        up = residual(u + h, v)
        um = residual(u - h, v)
        vp = residual(u, v + h)
        vm = residual(u, v - h)
        any(
            z -> z === nothing,
            (up, um, vp, vm),
        ) && break

        j11 =
            (up.r[1] - um.r[1]) / (2.0h)
        j21 =
            (up.r[2] - um.r[2]) / (2.0h)
        j12 =
            (vp.r[1] - vm.r[1]) / (2.0h)
        j22 =
            (vp.r[2] - vm.r[2]) / (2.0h)
        det = j11 * j22 - j12 * j21
        abs(det) > 1.0e-14 || break

        du =
            (-current.r[1] * j22 +
             current.r[2] * j12) / det
        dv =
            (-j11 * current.r[2] +
             j21 * current.r[1]) / det
        du = clamp(du, -1.5, 1.5)
        dv = clamp(dv, -3.0, 3.0)
        u = clamp(
            u + 0.7 * du,
            log(1.0),
            log(1.0e10),
        )
        v = clamp(
            v + 0.7 * dv,
            -25.0,
            25.0,
        )
    end

    last === nothing && return nothing
    ok =
        maximum(abs.(last.r)) < 2.0e-7 &&
        last.rhoL > 1.01 * last.rhoV
    return (
        P = last.P,
        y = last.y,
        rhoL = last.rhoL,
        rhoV = last.rhoV,
        converged = ok,
    )
end

function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
)
    T, x, mv, sv, ev, kv = _validate_common(
        T_K,
        x_liquid,
        m,
        sigma_A,
        epsilon_K,
        kij,
    )
    length(x) == 2 ||
        throw(ArgumentError(
            "bubble_point requires exactly two components",
        ))
    all(v -> v > 0.0, x) ||
        throw(DomainError(
            x_liquid,
            "binary bubble calculations require positive mole fractions",
        ))

    masses = _as_vector(
        molar_mass_g_mol,
        "molar_mass_g_mol",
    )
    length(masses) == 2 ||
        throw(DimensionMismatch(
            "molar_mass_g_mol must have two entries",
        ))
    all(v -> v > 0.0, masses) ||
        throw(DomainError(
            molar_mass_g_mol,
            "molar masses must be positive",
        ))

    pressures =
        10.0 .^ collect(
            range(0.0, 9.0; length = 145)
        )
    trials = Vector{Any}(undef, length(pressures))
    best_index = 0
    best_error = Inf

    for i in eachindex(pressures)
        trial = _bubble_trial(
            T,
            pressures[i],
            x,
            mv,
            sv,
            ev,
            kv,
        )
        trials[i] = trial
        if trial !== nothing &&
           trial.valid &&
           abs(trial.f) < best_error
            best_error = abs(trial.f)
            best_index = i
        end
    end

    bracket = nothing
    for i in 1:(length(pressures) - 1)
        left = trials[i]
        right = trials[i + 1]
        if left !== nothing &&
           right !== nothing &&
           left.valid &&
           right.valid
            if left.f == 0.0 ||
               signbit(left.f) != signbit(right.f)
                bracket = (i, i + 1)
                break
            end
        end
    end

    if bracket !== nothing
        ilo, ihi = bracket
        ulo = log(pressures[ilo])
        uhi = log(pressures[ihi])
        flo = trials[ilo].f
        final_trial = trials[ilo]
        final_pressure = pressures[ilo]

        for unused in 1:70
            umid = 0.5 * (ulo + uhi)
            pmid = exp(umid)
            trial = _bubble_trial(
                T,
                pmid,
                x,
                mv,
                sv,
                ev,
                kv;
                y0 = final_trial.y,
            )
            if trial === nothing || !trial.valid
                break
            end
            final_trial = trial
            final_pressure = pmid
            if abs(trial.f) < 2.0e-9 ||
               uhi - ulo < 2.0e-10
                return (
                    P_Pa = final_pressure,
                    y_vapor =
                        final_trial.y ./
                        sum(final_trial.y),
                    rho_liquid_mol_m3 =
                        final_trial.rhoL,
                    rho_vapor_mol_m3 =
                        final_trial.rhoV,
                    converged = true,
                )
            elseif signbit(flo) !=
                   signbit(trial.f)
                uhi = umid
            else
                ulo = umid
                flo = trial.f
            end
        end
    end

    if best_index > 0
        start = trials[best_index]
        solved = _bubble_newton(
            T,
            x,
            mv,
            sv,
            ev,
            kv,
            pressures[best_index],
            start.y,
        )
        if solved !== nothing
            return (
                P_Pa = solved.P,
                y_vapor =
                    solved.y ./ sum(solved.y),
                rho_liquid_mol_m3 = solved.rhoL,
                rho_vapor_mol_m3 = solved.rhoV,
                converged = solved.converged,
            )
        end
    end

    return (
        P_Pa = NaN,
        y_vapor = fill(NaN, 2),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false,
    )
end

end