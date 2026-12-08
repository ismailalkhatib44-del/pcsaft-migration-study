module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.74048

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
     0.7240946941    -0.5755498075      0.0976883116;
     2.2382791861     0.6995095521     -0.2557574982;
    -4.0025849485     3.8925673390     -9.1558561530;
   -21.003576815    -17.215471648      20.642075974;
    26.855641363    192.67226447      -38.804430052;
   206.55133841    -161.82646165       93.626774077;
  -355.60235612    -165.20769346      -29.666905585
]

_nan_core() = (
    P = NaN,
    Z = NaN,
    ares = NaN,
    eta = NaN,
    converged = false
)

function _validate(T, x, m, sigma_A, epsilon_K, kij;
                   pressure = nothing, molar_mass = nothing)
    isfinite(T) && T > 0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = Float64.(x)
    mv = Float64.(m)
    sv = Float64.(sigma_A)
    ev = Float64.(epsilon_K)
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch(
            "x, m, sigma_A, and epsilon_K must have equal lengths"
        ))

    all(isfinite, xv) && all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    abs(sum(xv) - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    all(isfinite, mv) && all(v -> v > 0.0, mv) ||
        throw(ArgumentError("segment numbers must be finite and positive"))
    all(isfinite, sv) && all(v -> v > 0.0, sv) ||
        throw(ArgumentError("segment diameters must be finite and positive"))
    all(isfinite, ev) && all(v -> v > 0.0, ev) ||
        throw(ArgumentError("segment energies must be finite and positive"))

    K = Matrix{Float64}(kij)
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    all(isfinite, K) ||
        throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(diag(K))) <= 1.0e-12 ||
        throw(ArgumentError("kij must have a zero diagonal"))
    maximum(abs.(K .- transpose(K))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))

    if pressure !== nothing
        isfinite(pressure) && pressure > 0 ||
            throw(ArgumentError("pressure must be finite and positive"))
    end

    M = nothing
    if molar_mass !== nothing
        M = Float64.(molar_mass)
        length(M) == n ||
            throw(DimensionMismatch(
                "molar_mass_g_mol must have one value per component"
            ))
        all(isfinite, M) && all(v -> v > 0.0, M) ||
            throw(ArgumentError("molar masses must be finite and positive"))
    end

    return xv, mv, sv, ev, K, M
end

function _core(T::Float64, rho_mol::Float64,
               x::Vector{Float64}, m::Vector{Float64},
               sigma::Vector{Float64}, epsilon::Vector{Float64},
               kij::Matrix{Float64})
    if !(isfinite(rho_mol) && rho_mol > 0.0)
        return _nan_core()
    end

    ncomp = length(x)
    rhoN = rho_mol * N_A / ANGSTROM3_PER_M3
    d = similar(sigma)

    @inbounds for i in 1:ncomp
        d[i] = sigma[i] *
               (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    mbar = dot(x, m)
    if !(isfinite(mbar) && mbar > 0.0)
        return _nan_core()
    end

    s0 = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0

    @inbounds for i in 1:ncomp
        xm = x[i] * m[i]
        s0 += xm
        s1 += xm * d[i]
        s2 += xm * d[i]^2
        s3 += xm * d[i]^3
    end

    if !(s0 > 0.0 && s3 > 0.0)
        return _nan_core()
    end

    fac = pi * rhoN / 6.0
    z0 = fac * s0
    z1 = fac * s1
    z2 = fac * s2
    z3 = fac * s3
    eta = z3

    if !(isfinite(eta) && 0.0 < eta < ETA_MAX)
        return _nan_core()
    end

    om = 1.0 - eta

    zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 * z2^3 - eta * z2^3) / (z0 * om^3)

    gii = zeros(Float64, ncomp)
    rhodg = zeros(Float64, ncomp)

    @inbounds for i in 1:ncomp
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

        if !(isfinite(gii[i]) && gii[i] > 0.0)
            return _nan_core()
        end
    end

    zhc = mbar * zhs
    @inbounds for i in 1:ncomp
        zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    chain1 = (mbar - 1.0) / mbar
    chain2 = chain1 * (mbar - 2.0) / mbar
    ai = zeros(Float64, 7)
    bi = zeros(Float64, 7)

    @inbounds for q in 1:7
        ai[q] = A_COEFF[q, 1] +
                chain1 * A_COEFF[q, 2] +
                chain2 * A_COEFF[q, 3]

        bi[q] = B_COEFF[q, 1] +
                chain1 * B_COEFF[q, 2] +
                chain2 * B_COEFF[q, 3]
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    etapow = 1.0

    @inbounds for q in 1:7
        j = q - 1
        I1 += ai[q] * etapow
        I2 += bi[q] * etapow
        d_eta_I1 += ai[q] * (j + 1.0) * etapow
        d_eta_I2 += bi[q] * (j + 1.0) * etapow
        etapow *= eta
    end

    c1den = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
            (1.0 - mbar) *
            (
                20.0 * eta - 27.0 * eta^2 +
                12.0 * eta^3 - 2.0 * eta^4
            ) / (om^2 * (2.0 - eta)^2)

    C1 = 1.0 / c1den

    C2 = -C1^2 * (
        mbar *
        (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (
            2.0 * eta^3 + 12.0 * eta^2 -
            48.0 * eta + 40.0
        ) / (om^3 * (2.0 - eta)^3)
    )

    e1 = 0.0
    e2 = 0.0

    @inbounds for i in 1:ncomp, j in 1:ncomp
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) *
              (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        red = eij / T
        e1 += weight * red
        e2 += weight * red^2
    end

    zdisp = -2.0 * pi * rhoN * d_eta_I1 * e1 -
            pi * rhoN * mbar *
            (C1 * d_eta_I2 + C2 * eta * I2) * e2

    Z = 1.0 + zhc + zdisp

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs
    @inbounds for i in 1:ncomp
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * pi * rhoN * I1 * e1 -
            pi * rhoN * mbar * C1 * I2 * e2

    ares = ahc + adisp
    P = Z * R * T * rho_mol

    ok = isfinite(P) && isfinite(Z) && isfinite(ares) &&
         P > 0.0 && Z > 0.0

    return (
        P = P,
        Z = Z,
        ares = ares,
        eta = eta,
        converged = ok
    )
end

function _rho_from_eta(T::Float64, eta::Float64,
                       x::Vector{Float64}, m::Vector{Float64},
                       sigma::Vector{Float64},
                       epsilon::Vector{Float64})
    d3sum = 0.0

    @inbounds for i in eachindex(x)
        di = sigma[i] *
             (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        d3sum += x[i] * m[i] * di^3
    end

    return 6.0 * eta / (pi * d3sum) *
           ANGSTROM3_PER_M3 / N_A
end

function _at_eta(T, eta, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    return rho, _core(T, rho, x, m, sigma, epsilon, kij)
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    grid = sort!(unique(vcat(
        collect(10.0 .^ range(
            -12.0, log10(0.02), length = 110
        )),
        collect(range(
            0.02, ETA_MAX - 1.0e-7, length = 560
        ))
    )))

    roots_eta = Float64[]
    last_eta = grid[1]
    _, last_e = _at_eta(
        T, last_eta, x, m, sigma, epsilon, kij
    )
    last_f = last_e.converged ? last_e.P - Ptarget : NaN

    for q in 2:length(grid)
        eta = grid[q]
        _, e = _at_eta(
            T, eta, x, m, sigma, epsilon, kij
        )
        f = e.converged ? e.P - Ptarget : NaN

        if isfinite(last_f) && isfinite(f)
            if f == 0.0
                push!(roots_eta, eta)
            elseif last_f == 0.0
                push!(roots_eta, last_eta)
            elseif signbit(last_f) != signbit(f)
                lo = last_eta
                hi = eta
                flo = last_f

                for _ in 1:90
                    mid = 0.5 * (lo + hi)
                    _, emid = _at_eta(
                        T, mid, x, m, sigma, epsilon, kij
                    )
                    fmid = emid.P - Ptarget

                    if signbit(flo) == signbit(fmid)
                        lo = mid
                        flo = fmid
                    else
                        hi = mid
                    end

                    abs(hi - lo) <=
                        2.0e-14 * max(mid, 1.0e-8) &&
                        break
                end

                push!(roots_eta, 0.5 * (lo + hi))
            end
        end

        last_eta = eta
        last_f = f
    end

    sort!(roots_eta)
    dedup = Float64[]

    for eta in roots_eta
        if isempty(dedup) ||
           abs(eta - dedup[end]) > 1.0e-8
            push!(dedup, eta)
        end
    end

    roots = NamedTuple[]
    for eta in dedup
        rho, e = _at_eta(
            T, eta, x, m, sigma, epsilon, kij
        )
        e.converged && push!(roots, (rho = rho, eos = e))
    end

    return roots
end

function _select_root(roots, phase::String)
    isempty(roots) && return nothing

    if phase == "vapor"
        return roots[1]
    elseif phase == "liquid"
        return roots[end]
    elseif phase == "stable"
        best = roots[1]
        bestg = best.eos.ares + best.eos.Z -
                1.0 - log(best.eos.Z)

        for root in roots[2:end]
            g = root.eos.ares + root.eos.Z -
                1.0 - log(root.eos.Z)

            if g < bestg
                best = root
                bestg = g
            end
        end

        return best
    end

    throw(ArgumentError(
        "phase must be \"stable\", \"vapor\", or \"liquid\""
    ))
end

function _ares_derivatives_x(T, rho, x, m,
                             sigma, epsilon, kij)
    n = length(x)
    da = zeros(Float64, n)

    for k in 1:n
        h = 2.0e-5 * max(1.0, abs(x[k]))
        xm2 = copy(x)
        xm1 = copy(x)
        xp1 = copy(x)
        xp2 = copy(x)

        xm2[k] -= 2.0 * h
        xm1[k] -= h
        xp1[k] += h
        xp2[k] += 2.0 * h

        fm2 = _core(
            T, rho, xm2, m, sigma, epsilon, kij
        ).ares
        fm1 = _core(
            T, rho, xm1, m, sigma, epsilon, kij
        ).ares
        fp1 = _core(
            T, rho, xp1, m, sigma, epsilon, kij
        ).ares
        fp2 = _core(
            T, rho, xp2, m, sigma, epsilon, kij
        ).ares

        da[k] = (
            fm2 - 8.0 * fm1 +
            8.0 * fp1 - fp2
        ) / (12.0 * h)
    end

    return da
end

function _lnphi(T, rho, x, m, sigma,
                epsilon, kij, eos)
    da = _ares_derivatives_x(
        T, rho, x, m, sigma, epsilon, kij
    )
    correction = dot(x, da)
    mu = similar(da)

    @inbounds for k in eachindex(da)
        mu[k] = eos.ares + eos.Z - 1.0 +
                da[k] - correction
    end

    return mu .- log(eos.Z)
end

function _caloric(T, rho, x, m, sigma,
                  epsilon, kij, eos)
    h = max(1.0e-3, 1.0e-4 * T)

    em2 = _core(
        T - 2.0 * h, rho, x, m, sigma, epsilon, kij
    )
    em1 = _core(
        T - h, rho, x, m, sigma, epsilon, kij
    )
    ep1 = _core(
        T + h, rho, x, m, sigma, epsilon, kij
    )
    ep2 = _core(
        T + 2.0 * h, rho, x, m, sigma, epsilon, kij
    )

    if !(em2.converged && em1.converged &&
         ep1.converged && ep2.converged)
        return NaN, NaN
    end

    dadt = (
        em2.ares - 8.0 * em1.ares +
        8.0 * ep1.ares - ep2.ares
    ) / (12.0 * h)

    Hres = R * T * (
        -T * dadt + eos.Z - 1.0
    )
    Sres = R * (
        -T * dadt - eos.ares
    )

    return Hres, Sres
end

function _failed_state(n)
    return (
        rho_mol_m3 = NaN,
        rho_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = fill(NaN, n),
        phi = fill(NaN, n),
        pressure_residual = NaN,
        converged = false
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m,
                           sigma_A, epsilon_K, kij)
    xv, mv, sv, ev, K, _ = _validate(
        T_K, x, m, sigma_A, epsilon_K, kij
    )

    isfinite(rho_mol_m3) && rho_mol_m3 > 0 ||
        throw(ArgumentError(
            "molar density must be finite and positive"
        ))

    e = _core(
        Float64(T_K), Float64(rho_mol_m3),
        xv, mv, sv, ev, K
    )

    return (
        P_Pa = e.P,
        Z = e.Z,
        Ares_J_mol = e.converged ?
            R * Float64(T_K) * e.ares : NaN,
        eta = e.eta,
        converged = e.converged
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A,
                        epsilon_K, molar_mass_g_mol,
                        kij, phase)
    xv, mv, sv, ev, K, M = _validate(
        T_K, x, m, sigma_A, epsilon_K, kij;
        pressure = P_Pa,
        molar_mass = molar_mass_g_mol
    )

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    T = Float64(T_K)
    P = Float64(P_Pa)
    roots = _density_roots(
        T, P, xv, mv, sv, ev, K
    )
    chosen = _select_root(roots, phase_name)

    chosen === nothing &&
        return _failed_state(length(xv))

    rho = chosen.rho
    e = chosen.eos
    lnphi = _lnphi(
        T, rho, xv, mv, sv, ev, K, e
    )
    Hres, Sres = _caloric(
        T, rho, xv, mv, sv, ev, K, e
    )
    phi = exp.(lnphi)
    rho_kg = rho * dot(xv, M) / 1000.0
    residual = abs(e.P - P) / P

    ok = e.converged &&
         all(isfinite, lnphi) &&
         isfinite(Hres) &&
         isfinite(Sres) &&
         residual <= 2.0e-8

    return (
        rho_mol_m3 = rho,
        rho_kg_m3 = rho_kg,
        Z = e.Z,
        Ares_J_mol = R * T * e.ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lnphi,
        phi = phi,
        eta = e.eta,
        pressure_residual = residual,
        converged = ok
    )
end

function _phase_state(T, P, x, m, sigma,
                      epsilon, kij, phase)
    roots = _density_roots(
        T, P, x, m, sigma, epsilon, kij
    )
    selected = _select_root(roots, phase)
    selected === nothing && return nothing

    lnphi = _lnphi(
        T, selected.rho, x, m,
        sigma, epsilon, kij, selected.eos
    )
    all(isfinite, lnphi) || return nothing

    return (
        rho = selected.rho,
        eos = selected.eos,
        lnphi = lnphi
    )
end

function _bubble_iteration(T, P, x, m, sigma,
                           epsilon, kij, seed)
    liquid = _phase_state(
        T, P, x, m, sigma, epsilon, kij, "liquid"
    )
    liquid === nothing && return nothing

    y = clamp.(copy(seed), 1.0e-12, 1.0)
    y ./= sum(y)
    converged_y = false

    for _ in 1:220
        vapor = _phase_state(
            T, P, y, m, sigma, epsilon, kij, "vapor"
        )
        vapor === nothing && return nothing

        logK = clamp.(
            liquid.lnphi .- vapor.lnphi,
            -80.0, 80.0
        )
        raw = x .* exp.(logK)
        S = sum(raw)

        isfinite(S) && S > 0.0 || return nothing
        ynew = raw ./ S

        if maximum(abs.(ynew .- y)) < 2.0e-11
            y = ynew
            converged_y = true
            break
        end

        y .= 0.35 .* y .+ 0.65 .* ynew
        y ./= sum(y)
    end

    vapor = _phase_state(
        T, P, y, m, sigma, epsilon, kij, "vapor"
    )
    vapor === nothing && return nothing

    logK = clamp.(
        liquid.lnphi .- vapor.lnphi,
        -80.0, 80.0
    )
    raw = x .* exp.(logK)
    S = sum(raw)

    isfinite(S) && S > 0.0 || return nothing

    yfinal = raw ./ S
    closure_error = maximum(abs.(yfinal .- y))

    if closure_error > 5.0e-9
        y = yfinal
        vapor = _phase_state(
            T, P, y, m, sigma, epsilon, kij, "vapor"
        )
        vapor === nothing && return nothing

        logK = clamp.(
            liquid.lnphi .- vapor.lnphi,
            -80.0, 80.0
        )
        raw = x .* exp.(logK)
        S = sum(raw)

        isfinite(S) && S > 0.0 || return nothing

        yfinal = raw ./ S
        closure_error = maximum(abs.(yfinal .- y))
    end

    distinct = liquid.rho >
               vapor.rho * (1.0 + 1.0e-5)

    return (
        residual = log(S),
        y = yfinal,
        liquid = liquid,
        vapor = vapor,
        inner_converged =
            converged_y || closure_error < 2.0e-7,
        distinct = distinct
    )
end

function _bubble_at(T, P, x, m, sigma,
                    epsilon, kij, preferred_seed)
    seeds = Vector{Vector{Float64}}()

    for seed in (
        preferred_seed,
        x,
        [0.999, 0.001],
        [0.98, 0.02],
        [0.90, 0.10],
        [0.75, 0.25],
        [0.50, 0.50],
        [0.25, 0.75],
        [0.10, 0.90],
        [0.02, 0.98],
        [0.001, 0.999]
    )
        candidate = clamp.(Float64.(seed), 1.0e-12, 1.0)
        candidate ./= sum(candidate)

        duplicate = any(
            maximum(abs.(candidate .- old)) < 1.0e-10
            for old in seeds
        )
        duplicate || push!(seeds, candidate)
    end

    candidates = Any[]

    for seed in seeds
        r = _bubble_iteration(
            T, P, x, m, sigma, epsilon, kij, seed
        )

        if r !== nothing &&
           r.distinct &&
           isfinite(r.residual) &&
           all(isfinite, r.y)
            push!(candidates, r)
        end
    end

    isempty(candidates) && return nothing

    converged_candidates = [
        r for r in candidates if r.inner_converged
    ]
    pool = isempty(converged_candidates) ?
           candidates : converged_candidates

    best = pool[1]
    best_separation = maximum(abs.(best.y .- x))
    best_density_ratio = best.liquid.rho / best.vapor.rho

    for r in pool[2:end]
        separation = maximum(abs.(r.y .- x))
        density_ratio = r.liquid.rho / r.vapor.rho

        if separation > best_separation + 1.0e-7 ||
           (
               abs(separation - best_separation) <= 1.0e-7 &&
               density_ratio > best_density_ratio
           )
            best = r
            best_separation = separation
            best_density_ratio = density_ratio
        end
    end

    return best
end

function _failed_bubble()
    return (
        P_Pa = NaN,
        y_vapor = fill(NaN, 2),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        fugacity_residual = fill(NaN, 2),
        converged = false
    )
end

function _bubble_result(T, P, x, y, m, sigma, epsilon, kij)
    yn = clamp.(Float64.(y), 1.0e-14, 1.0)
    yn ./= sum(yn)

    liquid = _phase_state(
        T, P, x, m, sigma, epsilon, kij, "liquid"
    )
    vapor = _phase_state(
        T, P, yn, m, sigma, epsilon, kij, "vapor"
    )

    if liquid === nothing || vapor === nothing
        return (
            P_Pa = P,
            y_vapor = yn,
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            fugacity_residual = fill(NaN, 2),
            converged = false
        )
    end

    fugres = log.(x) .+ liquid.lnphi .-
             log.(yn) .- vapor.lnphi

    pressure_error = max(
        abs(liquid.eos.P - P),
        abs(vapor.eos.P - P)
    ) / P

    ok = all(isfinite, fugres) &&
         maximum(abs.(fugres)) < 2.0e-6 &&
         pressure_error < 2.0e-8 &&
         liquid.rho > vapor.rho * (1.0 + 1.0e-5) &&
         all(v -> isfinite(v) && v > 0.0, yn) &&
         abs(sum(yn) - 1.0) < 1.0e-10

    return (
        P_Pa = P,
        y_vapor = yn,
        rho_liquid_mol_m3 = liquid.rho,
        rho_vapor_mol_m3 = vapor.rho,
        fugacity_residual = fugres,
        converged = ok
    )
end

function _bubble_point_fixed(T, x, m, sigma, epsilon, kij)
    pressures = 10.0 .^ range(
        2.0, log10(3.0e8), length = 181
    )

    seed = copy(x)
    valid = Tuple{Float64, Any}[]
    bracket = nothing

    for P in pressures
        result = _bubble_at(
            T, P, x, m, sigma, epsilon, kij, seed
        )

        if result !== nothing
            seed = result.y

            if !isempty(valid)
                P0, r0 = valid[end]

                if signbit(r0.residual) !=
                   signbit(result.residual)
                    bracket = (P0, r0, P, result)
                    break
                end
            end

            push!(valid, (P, result))
        end
    end

    bracket === nothing && return _failed_bubble()

    Plo, rlo, Phi, rhi = bracket
    llo = log(Plo)
    lhi = log(Phi)

    if abs(rlo.residual) < abs(rhi.residual)
        final = rlo
        Pfinal = Plo
    else
        final = rhi
        Pfinal = Phi
    end

    for _ in 1:90
        lmid = 0.5 * (llo + lhi)
        Pmid = exp(lmid)
        seedmid = 0.5 .* (rlo.y .+ rhi.y)

        rmid = _bubble_at(
            T, Pmid, x, m, sigma, epsilon, kij, seedmid
        )

        if rmid === nothing
            lmid = 0.5001 * llo + 0.4999 * lhi
            Pmid = exp(lmid)
            rmid = _bubble_at(
                T, Pmid, x, m, sigma, epsilon, kij, seedmid
            )
            rmid === nothing && break
        end

        final = rmid
        Pfinal = Pmid

        if abs(rmid.residual) < 2.0e-10
            break
        elseif signbit(rlo.residual) ==
               signbit(rmid.residual)
            llo = lmid
            Plo = Pmid
            rlo = rmid
        else
            lhi = lmid
            Phi = Pmid
            rhi = rmid
        end
    end

    result = _bubble_result(
        T, Pfinal, x, final.y,
        m, sigma, epsilon, kij
    )

    if !result.converged
        return result
    end

    closure_ok = final.inner_converged &&
                 final.distinct &&
                 abs(final.residual) < 2.0e-7

    return merge(result, (converged = closure_ok,))
end

_logistic(v) = v >= 0.0 ?
    1.0 / (1.0 + exp(-v)) :
    exp(v) / (1.0 + exp(v))

_logit(y) = log(y / (1.0 - y))

function _bubble_uv_state(T, u, v, x, m, sigma, epsilon, kij)
    if !(isfinite(u) && isfinite(v)) ||
       u < log(10.0) || u > log(1.0e9) ||
       v < -30.0 || v > 30.0
        return nothing
    end

    P = exp(u)
    y1 = _logistic(v)
    y = [y1, 1.0 - y1]

    liquid = _phase_state(
        T, P, x, m, sigma, epsilon, kij, "liquid"
    )
    liquid === nothing && return nothing

    vapor = _phase_state(
        T, P, y, m, sigma, epsilon, kij, "vapor"
    )
    vapor === nothing && return nothing

    F = log.(x) .+ liquid.lnphi .-
        log.(y) .- vapor.lnphi

    all(isfinite, F) || return nothing

    return (
        F = F,
        P = P,
        y = y,
        liquid = liquid,
        vapor = vapor
    )
end

function _newton_bubble_seed(T, x, m, sigma, epsilon, kij,
                             Pseed, yseed)
    isfinite(Pseed) && Pseed > 0.0 || return nothing
    isfinite(yseed) || return nothing

    u = log(clamp(Pseed, 10.0, 1.0e9))
    v = _logit(clamp(yseed, 1.0e-8, 1.0 - 1.0e-8))
    current = _bubble_uv_state(
        T, u, v, x, m, sigma, epsilon, kij
    )
    current === nothing && return nothing

    for _ in 1:60
        fnorm = maximum(abs.(current.F))

        if fnorm < 2.0e-8
            result = _bubble_result(
                T, current.P, x, current.y,
                m, sigma, epsilon, kij
            )
            result.converged && return result
        end

        hu = 7.5e-4
        hv = 7.5e-4

        up = _bubble_uv_state(
            T, u + hu, v, x, m, sigma, epsilon, kij
        )
        um = _bubble_uv_state(
            T, u - hu, v, x, m, sigma, epsilon, kij
        )
        vp = _bubble_uv_state(
            T, u, v + hv, x, m, sigma, epsilon, kij
        )
        vm = _bubble_uv_state(
            T, u, v - hv, x, m, sigma, epsilon, kij
        )

        if up === nothing || um === nothing ||
           vp === nothing || vm === nothing
            return nothing
        end

        j11 = (up.F[1] - um.F[1]) / (2.0 * hu)
        j21 = (up.F[2] - um.F[2]) / (2.0 * hu)
        j12 = (vp.F[1] - vm.F[1]) / (2.0 * hv)
        j22 = (vp.F[2] - vm.F[2]) / (2.0 * hv)

        det = j11 * j22 - j12 * j21
        if !(isfinite(det) && abs(det) > 1.0e-12)
            return nothing
        end

        du = (-current.F[1] * j22 +
              current.F[2] * j12) / det
        dv = (-j11 * current.F[2] +
              j21 * current.F[1]) / det

        du = clamp(du, -1.5, 1.5)
        dv = clamp(dv, -2.5, 2.5)

        accepted = false
        alpha = 1.0

        for _ in 1:20
            unew = clamp(
                u + alpha * du,
                log(10.0), log(1.0e9)
            )
            vnew = clamp(v + alpha * dv, -30.0, 30.0)

            trial = _bubble_uv_state(
                T, unew, vnew, x, m, sigma, epsilon, kij
            )

            if trial !== nothing &&
               maximum(abs.(trial.F)) < fnorm
                u = unew
                v = vnew
                current = trial
                accepted = true
                break
            end

            alpha *= 0.5
        end

        accepted || return nothing
    end

    if maximum(abs.(current.F)) < 2.0e-6
        result = _bubble_result(
            T, current.P, x, current.y,
            m, sigma, epsilon, kij
        )
        result.converged && return result
    end

    return nothing
end

function _bubble_point_newton(T, x, m, sigma, epsilon, kij)
    pressure_seeds = (
        3.0e5, 1.0e6, 3.0e6, 1.0e7,
        1.0e5, 3.0e4, 3.0e7, 1.0e4, 1.0e8
    )
    yseeds = (
        0.90, 0.80, 0.97, 0.50,
        0.20, 0.05, 0.995, 0.005
    )

    candidates = Any[]

    for Pseed in pressure_seeds
        for yseed in yseeds
            result = _newton_bubble_seed(
                T, x, m, sigma, epsilon, kij,
                Pseed, yseed
            )

            if result !== nothing && result.converged
                duplicate = any(
                    abs(log(result.P_Pa / old.P_Pa)) < 1.0e-7 &&
                    maximum(abs.(
                        result.y_vapor .- old.y_vapor
                    )) < 1.0e-7
                    for old in candidates
                )
                duplicate || push!(candidates, result)
            end
        end
    end

    isempty(candidates) && return _failed_bubble()

    sort!(candidates, by = r -> r.P_Pa)
    return candidates[1]
end

function _continuation_trial(T, trial_x, m, sigma, epsilon, kij,
                             current, previous, current_x1,
                             previous_x1)
    guesses = Tuple{Float64, Float64}[]

    if previous !== nothing &&
       abs(current_x1 - previous_x1) > 1.0e-14
        ratio = (trial_x[1] - current_x1) /
                (current_x1 - previous_x1)

        predicted_logP =
            log(current.P_Pa) +
            ratio * log(current.P_Pa / previous.P_Pa)

        current_v = _logit(clamp(
            current.y_vapor[1], 1.0e-8, 1.0 - 1.0e-8
        ))
        previous_v = _logit(clamp(
            previous.y_vapor[1], 1.0e-8, 1.0 - 1.0e-8
        ))
        predicted_v =
            current_v + ratio * (current_v - previous_v)

        push!(guesses, (
            exp(clamp(predicted_logP, log(10.0), log(1.0e9))),
            _logistic(clamp(predicted_v, -25.0, 25.0))
        ))
    end

    push!(guesses, (current.P_Pa, current.y_vapor[1]))
    push!(guesses, (current.P_Pa * 0.92, current.y_vapor[1]))
    push!(guesses, (current.P_Pa * 1.08, current.y_vapor[1]))
    push!(guesses, (
        current.P_Pa,
        clamp(current.y_vapor[1] + 0.02, 1.0e-6, 1.0 - 1.0e-6)
    ))
    push!(guesses, (
        current.P_Pa,
        clamp(current.y_vapor[1] - 0.02, 1.0e-6, 1.0 - 1.0e-6)
    ))

    for (Pseed, yseed) in guesses
        trial = _newton_bubble_seed(
            T, trial_x, m, sigma, epsilon, kij,
            Pseed, yseed
        )
        if trial !== nothing && trial.converged
            return trial
        end
    end

    return nothing
end

function _bubble_point_continuation(
    T, target_x, m, sigma, epsilon, kij
)
    anchor_x = [0.5, 0.5]
    base = _bubble_point_fixed(
        T, anchor_x, m, sigma, epsilon, kij
    )

    if !base.converged
        base = _bubble_point_newton(
            T, anchor_x, m, sigma, epsilon, kij
        )
    end

    base.converged || return _failed_bubble()

    target = target_x[1]
    current_x1 = 0.5
    current = base
    previous = nothing
    previous_x1 = current_x1

    abs(target - current_x1) <= 1.0e-14 &&
        return current

    direction = sign(target - current_x1)
    step = direction * min(0.005, abs(target - current_x1))
    minimum_step = 2.5e-7
    attempts = 0

    while direction * (target - current_x1) > 1.0e-13
        attempts += 1
        attempts > 5000 && return _failed_bubble()

        trial_x1 = current_x1 + step

        if direction * (trial_x1 - target) > 0.0
            trial_x1 = target
        end

        trial_x = [trial_x1, 1.0 - trial_x1]
        trial = _continuation_trial(
            T, trial_x, m, sigma, epsilon, kij,
            current, previous, current_x1, previous_x1
        )

        if trial !== nothing && trial.converged
            previous = current
            previous_x1 = current_x1
            current = trial
            current_x1 = trial_x1

            remaining = abs(target - current_x1)
            if remaining > 0.0
                step = direction * min(
                    max(abs(step) * 1.18, minimum_step),
                    0.01,
                    remaining
                )
            end
        else
            step *= 0.5
            abs(step) >= minimum_step ||
                return _failed_bubble()
        end
    end

    final = _bubble_result(
        T, current.P_Pa, target_x, current.y_vapor,
        m, sigma, epsilon, kij
    )
    return final.converged ? final : _failed_bubble()
end

function bubble_point(T_K, x_liquid, m, sigma_A,
                      epsilon_K, molar_mass_g_mol,
                      kij)
    x, mv, sv, ev, K, _ = _validate(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass = molar_mass_g_mol
    )

    length(x) == 2 ||
        throw(ArgumentError(
            "bubble_point requires exactly two components"
        ))
    all(v -> v > 0.0, x) ||
        throw(ArgumentError(
            "binary bubble compositions must be strictly positive"
        ))

    T = Float64(T_K)

    fixed = _bubble_point_fixed(
        T, x, mv, sv, ev, K
    )
    fixed.converged && return fixed

    continued = _bubble_point_continuation(
        T, x, mv, sv, ev, K
    )
    continued.converged && return continued

    return _bubble_point_newton(
        T, x, mv, sv, ev, K
    )
end

end