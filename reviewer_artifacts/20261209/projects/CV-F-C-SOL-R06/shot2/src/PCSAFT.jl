module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.7404

const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084
)
const A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930
)
const A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612
)
const B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585
)

function _vector(values, label)
    result = Float64.(collect(values))
    isempty(result) && throw(ArgumentError("$label must not be empty"))
    any(v -> !isfinite(v), result) &&
        throw(ArgumentError("$label contains a non-finite value"))
    return result
end

function _validate_inputs(
    T_K,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij;
    molar_mass=nothing
)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = _vector(x, "composition")
    mv = _vector(m, "m")
    sv = _vector(sigma_A, "sigma_A")
    ev = _vector(epsilon_K, "epsilon_K")
    n = length(xv)

    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch(
            "x, m, sigma_A, and epsilon_K must have equal lengths"
        ))

    any(v -> v < 0.0, xv) &&
        throw(ArgumentError("composition entries must be nonnegative"))

    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx

    all(v -> v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers must be positive"))
    all(v -> v > 0.0, sv) ||
        throw(ArgumentError("all sigma_A values must be positive"))
    all(v -> v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be positive"))

    ndims(kij) == 2 && size(kij, 1) == n && size(kij, 2) == n ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))

    kv = Float64.(Matrix(kij))

    any(v -> !isfinite(v), kv) &&
        throw(ArgumentError("kij contains a non-finite value"))

    maximum(abs.(kv .- transpose(kv))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))

    all(i -> abs(kv[i, i]) <= 1.0e-10, axes(kv, 1)) ||
        throw(ArgumentError("kij must have a zero diagonal"))

    mm = nothing

    if molar_mass !== nothing
        mm = _vector(molar_mass, "molar_mass_g_mol")
        length(mm) == n ||
            throw(DimensionMismatch(
                "molar_mass_g_mol must have one entry per component"
            ))
        all(v -> v > 0.0, mm) ||
            throw(ArgumentError("all molar masses must be positive"))
    end

    return T, xv, mv, sv, ev, kv, mm
end

function _diameters(T, sigma, epsilonK)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilonK ./ T))
end

function _coefficients(mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar

    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)

    for j in 1:7
        a[j] = A0[j] + f1 * A1[j] + f2 * A2[j]
        b[j] = B0[j] + f1 * B1[j] + f2 * B2[j]
    end

    return a, b
end

function _core(T, rho, x, m, sigma, epsilonK, kij)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError(
            "molar density must be finite and nonnegative"
        ))

    if rho == 0.0
        return (
            ares=0.0,
            Z=1.0,
            eta=0.0,
            ahc=0.0,
            adisp=0.0,
            Zhc=0.0,
            Zdisp=0.0
        )
    end

    d = _diameters(T, sigma, epsilonK)
    moments = [sum(x .* m .* (d .^ n)) for n in 0:3]

    rho_number = rho * N_A / 1.0e30
    c = (pi / 6.0) * rho_number
    eta = c * moments[4]

    eta < ETA_MAX ||
        throw(DomainError(
            eta,
            "packing fraction must be below $ETA_MAX"
        ))
    eta > 0.0 ||
        throw(DomainError(
            eta,
            "packing fraction must be positive"
        ))

    q = 1.0 - eta
    r0 = moments[1] / moments[4]
    r1 = moments[2] / moments[4]
    r2 = moments[3] / moments[4]
    zeta2 = r2 * eta

    ahs = (
        3.0 * r1 * r2 * eta / q +
        r2^3 * eta / q^2 +
        (r2^3 - r0) * log(q)
    ) / r0

    Zhs = (
        eta / q +
        3.0 * r1 * r2 * eta / (r0 * q^2) +
        r2^3 * eta^2 * (3.0 - eta) / (r0 * q^3)
    )

    mbar = sum(x .* m)
    ahc = mbar * ahs
    chain_pressure = 0.0

    for i in eachindex(x)
        ratio = d[i] / 2.0

        gii =
            1.0 / q +
            ratio * 3.0 * zeta2 / q^2 +
            ratio^2 * 2.0 * zeta2^2 / q^3

        gii > 0.0 ||
            throw(DomainError(
                gii,
                "nonpositive contact distribution"
            ))

        ahc -= x[i] * (m[i] - 1.0) * log(gii)

        rho_dg_drho =
            eta / q^2 +
            ratio * (
                3.0 * zeta2 / q^2 +
                6.0 * zeta2 * eta / q^3
            ) +
            ratio^2 * (
                4.0 * zeta2^2 / q^3 +
                6.0 * zeta2^2 * eta / q^4
            )

        chain_pressure +=
            x[i] * (m[i] - 1.0) * rho_dg_drho / gii
    end

    Zhc = mbar * Zhs - chain_pressure

    acoef, bcoef = _coefficients(mbar)

    I1 = 0.0
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0

    for j in 0:6
        ep = eta^j

        I1 += acoef[j + 1] * ep
        I2 += bcoef[j + 1] * ep

        detaI1 += (j + 1.0) * acoef[j + 1] * ep
        detaI2 += (j + 1.0) * bcoef[j + 1] * ep
    end

    C1den =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / q^4 +
        (1.0 - mbar) *
        (
            20.0 * eta -
            27.0 * eta^2 +
            12.0 * eta^3 -
            2.0 * eta^4
        ) / ((1.0 - eta) * (2.0 - eta))^2

    abs(C1den) > 1.0e-14 ||
        throw(DomainError(
            C1den,
            "singular PC-SAFT compressibility correction"
        ))

    C1 = 1.0 / C1den

    C2 = -C1^2 * (
        mbar *
        (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
        (1.0 - mbar) *
        (
            2.0 * eta^3 +
            12.0 * eta^2 -
            48.0 * eta +
            40.0
        ) / ((1.0 - eta) * (2.0 - eta))^3
    )

    sum1 = 0.0
    sum2 = 0.0

    for i in eachindex(x), j in eachindex(x)
        sigmaij = 0.5 * (sigma[i] + sigma[j])

        epsilonij_over_T =
            sqrt(epsilonK[i] * epsilonK[j]) *
            (1.0 - kij[i, j]) / T

        weight =
            x[i] * x[j] * m[i] * m[j] * sigmaij^3

        sum1 += weight * epsilonij_over_T
        sum2 += weight * epsilonij_over_T^2
    end

    adisp =
        -2.0 * pi * rho_number * I1 * sum1 -
        pi * rho_number * mbar * C1 * I2 * sum2

    Zdisp =
        -2.0 * pi * rho_number * detaI1 * sum1 -
        pi * rho_number * mbar *
        (C1 * detaI2 + C2 * eta * I2) * sum2

    ares = ahc + adisp
    Z = 1.0 + Zhc + Zdisp

    return (
        ares=ares,
        Z=Z,
        eta=eta,
        ahc=ahc,
        adisp=adisp,
        Zhc=Zhc,
        Zdisp=Zdisp
    )
end

function _temperature_derivative(
    T,
    rho,
    x,
    m,
    sigma,
    epsilonK,
    kij
)
    h = max(1.0e-4 * T, 1.0e-4)
    h = min(h, 0.2 * T)

    fm2 = _core(
        T - 2.0h,
        rho,
        x,
        m,
        sigma,
        epsilonK,
        kij
    ).ares

    fm1 = _core(
        T - h,
        rho,
        x,
        m,
        sigma,
        epsilonK,
        kij
    ).ares

    fp1 = _core(
        T + h,
        rho,
        x,
        m,
        sigma,
        epsilonK,
        kij
    ).ares

    fp2 = _core(
        T + 2.0h,
        rho,
        x,
        m,
        sigma,
        epsilonK,
        kij
    ).ares

    return (fm2 - 8.0fm1 + 8.0fp1 - fp2) / (12.0h)
end

function _lnphi(T, rho, x, m, sigma, epsilonK, kij)
    base = _core(T, rho, x, m, sigma, epsilonK, kij)

    base.Z > 0.0 ||
        throw(DomainError(
            base.Z,
            "fugacity requires positive Z"
        ))

    ncomp = length(x)
    result = Vector{Float64}(undef, ncomp)

    for k in 1:ncomp
        if x[k] > 2.0e-6
            h = min(1.0e-5, 0.2 * x[k])

            np = copy(x)
            nm = copy(x)
            np[k] += h
            nm[k] -= h

            xp = np ./ (1.0 + h)
            xm = nm ./ (1.0 - h)

            ap = _core(
                T,
                rho * (1.0 + h),
                xp,
                m,
                sigma,
                epsilonK,
                kij
            ).ares

            am = _core(
                T,
                rho * (1.0 - h),
                xm,
                m,
                sigma,
                epsilonK,
                kij
            ).ares

            mures =
                ((1.0 + h) * ap - (1.0 - h) * am) /
                (2.0h)
        else
            h = 1.0e-6
            np = copy(x)
            np[k] += h
            xp = np ./ (1.0 + h)

            ap = _core(
                T,
                rho * (1.0 + h),
                xp,
                m,
                sigma,
                epsilonK,
                kij
            ).ares

            mures = ((1.0 + h) * ap - base.ares) / h
        end

        result[k] = mures - log(base.Z)
    end

    return result
end

function _rho_from_eta(T, eta, x, m, sigma, epsilonK)
    d = _diameters(T, sigma, epsilonK)
    moment3 = sum(x .* m .* d.^3)
    rho_number = 6.0 * eta / (pi * moment3)
    return rho_number * 1.0e30 / N_A
end

function _density_roots(T, P, x, m, sigma, epsilonK, kij)
    grid = Float64[]

    for exponent in range(-12.0, -3.0, length=121)
        push!(grid, 10.0^exponent)
    end

    append!(
        grid,
        range(5.0e-4, ETA_MAX, length=1200)
    )

    sort!(grid)
    unique!(grid)

    function residual(eta)
        rho = _rho_from_eta(
            T,
            eta,
            x,
            m,
            sigma,
            epsilonK
        )

        core = _core(
            T,
            rho,
            x,
            m,
            sigma,
            epsilonK,
            kij
        )

        return rho * R * T * core.Z - P
    end

    roots = Float64[]
    have_previous = false
    previous_eta = 0.0
    previous_f = 0.0

    for eta in grid
        f = try
            residual(eta)
        catch
            NaN
        end

        if !isfinite(f)
            have_previous = false
            continue
        end

        if abs(f) <= 1.0e-11 * max(P, 1.0)
            push!(
                roots,
                _rho_from_eta(
                    T,
                    eta,
                    x,
                    m,
                    sigma,
                    epsilonK
                )
            )
        elseif have_previous && signbit(f) != signbit(previous_f)
            lo = previous_eta
            hi = eta
            flo = previous_f

            for _ in 1:100
                mid = 0.5 * (lo + hi)
                fm = residual(mid)

                if abs(fm) <= 1.0e-11 * max(P, 1.0) ||
                   hi - lo <=
                   1.0e-13 * max(mid, 1.0e-10)
                    lo = mid
                    hi = mid
                    break
                elseif signbit(fm) == signbit(flo)
                    lo = mid
                    flo = fm
                else
                    hi = mid
                end
            end

            eta_root = 0.5 * (lo + hi)

            push!(
                roots,
                _rho_from_eta(
                    T,
                    eta_root,
                    x,
                    m,
                    sigma,
                    epsilonK
                )
            )
        end

        previous_eta = eta
        previous_f = f
        have_previous = true
    end

    sort!(roots)
    distinct = Float64[]

    for rho in roots
        if isempty(distinct) ||
           abs(rho - distinct[end]) >
           1.0e-7 * max(rho, 1.0)
            push!(distinct, rho)
        end
    end

    return distinct
end

function _select_density(
    T,
    P,
    x,
    m,
    sigma,
    epsilonK,
    kij,
    phase
)
    roots = _density_roots(
        T,
        P,
        x,
        m,
        sigma,
        epsilonK,
        kij
    )

    isempty(roots) &&
        throw(ErrorException(
            "no physical density root was found"
        ))

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    elseif phase == "stable"
        best = roots[1]
        best_g = Inf

        for rho in roots
            core = _core(
                T,
                rho,
                x,
                m,
                sigma,
                epsilonK,
                kij
            )

            if core.Z > 0.0
                gres =
                    core.ares +
                    core.Z -
                    1.0 -
                    log(core.Z)

                if gres < best_g
                    best_g = gres
                    best = rho
                end
            end
        end

        isfinite(best_g) ||
            throw(ErrorException(
                "density roots did not have positive compressibility factors"
            ))

        return best
    else
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))
    end
end

function evaluate_pressure(
    T_K,
    rho_mol_m3,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij
)
    T, xv, mv, sv, ev, kv, _ =
        _validate_inputs(
            T_K,
            x,
            m,
            sigma_A,
            epsilon_K,
            kij
        )

    rho = Float64(rho_mol_m3)

    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError(
            "rho_mol_m3 must be finite and nonnegative"
        ))

    return try
        core = _core(
            T,
            rho,
            xv,
            mv,
            sv,
            ev,
            kv
        )

        pressure = rho * R * T * core.Z

        ok =
            isfinite(pressure) &&
            isfinite(core.ares) &&
            isfinite(core.Z)

        (
            P_Pa=pressure,
            Z=core.Z,
            Ares_J_mol=R * T * core.ares,
            converged=ok
        )
    catch
        (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            converged=false
        )
    end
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
    phase
)
    T, xv, mv, sv, ev, kv, mm =
        _validate_inputs(
            T_K,
            x,
            m,
            sigma_A,
            epsilon_K,
            kij;
            molar_mass=molar_mass_g_mol
        )

    P = Float64(P_Pa)

    isfinite(P) && P > 0.0 ||
        throw(ArgumentError(
            "P_Pa must be finite and positive"
        ))

    phase_name = lowercase(String(phase))

    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    rho = try
        _select_density(
            T,
            P,
            xv,
            mv,
            sv,
            ev,
            kv,
            phase_name
        )
    catch
        return (
            rho_mol_m3=NaN,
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

    try
        core = _core(
            T,
            rho,
            xv,
            mv,
            sv,
            ev,
            kv
        )

        dadt = _temperature_derivative(
            T,
            rho,
            xv,
            mv,
            sv,
            ev,
            kv
        )

        Ares = R * T * core.ares

        Hres =
            R * T *
            (-T * dadt + core.Z - 1.0)

        Sres =
            R *
            (-T * dadt - core.ares)

        lnphi = _lnphi(
            T,
            rho,
            xv,
            mv,
            sv,
            ev,
            kv
        )

        phi = exp.(clamp.(lnphi, -700.0, 700.0))

        molar_mass_mix =
            sum(xv .* mm) / 1000.0

        rho_mass = rho * molar_mass_mix
        calculated_pressure = rho * R * T * core.Z
        error = abs(calculated_pressure - P) / P

        ok =
            all(
                isfinite,
                (
                    rho,
                    core.Z,
                    Ares,
                    Hres,
                    Sres,
                    rho_mass
                )
            ) &&
            all(isfinite, lnphi) &&
            core.Z > 0.0 &&
            error < 1.0e-7

        return (
            rho_mol_m3=rho,
            rho_mass_kg_m3=rho_mass,
            Z=core.Z,
            Ares_J_mol=Ares,
            Hres_J_mol=Hres,
            Sres_J_mol_K=Sres,
            lnphi=lnphi,
            phi=phi,
            converged=ok
        )
    catch
        return (
            rho_mol_m3=NaN,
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
end

function _bubble_residual(
    T,
    P,
    x,
    m,
    sigma,
    epsilonK,
    kij
)
    rhoL = _select_density(
        T,
        P,
        x,
        m,
        sigma,
        epsilonK,
        kij,
        "liquid"
    )

    lnphiL = _lnphi(
        T,
        rhoL,
        x,
        m,
        sigma,
        epsilonK,
        kij
    )

    y = copy(x)
    rhoV = NaN
    S = NaN
    converged = false

    for _ in 1:80
        rhoV = _select_density(
            T,
            P,
            y,
            m,
            sigma,
            epsilonK,
            kij,
            "vapor"
        )

        lnphiV = _lnphi(
            T,
            rhoV,
            y,
            m,
            sigma,
            epsilonK,
            kij
        )

        K = exp.(
            clamp.(
                lnphiL .- lnphiV,
                -100.0,
                100.0
            )
        )

        terms = x .* K
        S = sum(terms)

        isfinite(S) && S > 0.0 ||
            return (
                NaN,
                y,
                rhoL,
                rhoV,
                false
            )

        target = terms ./ S
        difference = maximum(abs.(target .- y))

        y = 0.5 .* y .+ 0.5 .* target
        y ./= sum(y)

        if difference < 1.0e-9
            converged = true
            break
        end
    end

    rhoV = _select_density(
        T,
        P,
        y,
        m,
        sigma,
        epsilonK,
        kij,
        "vapor"
    )

    lnphiV = _lnphi(
        T,
        rhoV,
        y,
        m,
        sigma,
        epsilonK,
        kij
    )

    K = exp.(
        clamp.(
            lnphiL .- lnphiV,
            -100.0,
            100.0
        )
    )

    S = sum(x .* K)
    y = x .* K ./ S
    separated = rhoL > 1.05 * rhoV

    return (
        S - 1.0,
        y,
        rhoL,
        rhoV,
        converged && separated
    )
end

function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij
)
    T, xv, mv, sv, ev, kv, _ =
        _validate_inputs(
            T_K,
            x_liquid,
            m,
            sigma_A,
            epsilon_K,
            kij;
            molar_mass=molar_mass_g_mol
        )

    length(xv) == 2 ||
        throw(ArgumentError(
            "bubble_point supports exactly two components"
        ))

    all(v -> v > 0.0, xv) ||
        throw(ArgumentError(
            "binary bubble-point compositions must both be positive"
        ))

    pressures = 10.0 .^ range(
        0.0,
        9.0,
        length=64
    )

    previous = nothing
    bracket = nothing
    best = nothing
    best_abs = Inf

    for P in pressures
        result = try
            _bubble_residual(
                T,
                P,
                xv,
                mv,
                sv,
                ev,
                kv
            )
        catch
            nothing
        end

        result === nothing && continue

        f, y, rhoL, rhoV, valid = result

        valid && isfinite(f) || continue

        if abs(f) < best_abs
            best_abs = abs(f)
            best = (P, f, y, rhoL, rhoV)
        end

        if previous !== nothing
            P0, f0 = previous

            if signbit(f0) != signbit(f)
                bracket = (P0, P)
                break
            end
        end

        previous = (P, f)
    end

    if bracket === nothing
        if best !== nothing && best_abs < 1.0e-6
            P, _, y, rhoL, rhoV = best

            return (
                P_Pa=P,
                y_vapor=y,
                rho_liquid_mol_m3=rhoL,
                rho_vapor_mol_m3=rhoV,
                converged=true
            )
        end

        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    lo, hi = bracket

    flo_result = _bubble_residual(
        T,
        lo,
        xv,
        mv,
        sv,
        ev,
        kv
    )

    flo = flo_result[1]
    final = nothing

    for _ in 1:70
        mid = sqrt(lo * hi)

        current = try
            _bubble_residual(
                T,
                mid,
                xv,
                mv,
                sv,
                ev,
                kv
            )
        catch
            nothing
        end

        if current === nothing ||
           !current[5] ||
           !isfinite(current[1])
            mid = 0.5 * (lo + hi)

            current = try
                _bubble_residual(
                    T,
                    mid,
                    xv,
                    mv,
                    sv,
                    ev,
                    kv
                )
            catch
                nothing
            end
        end

        current === nothing && break

        fmid, y, rhoL, rhoV, valid = current
        valid || break

        final = (
            mid,
            fmid,
            y,
            rhoL,
            rhoV
        )

        if abs(fmid) < 1.0e-8 ||
           (hi - lo) / mid < 1.0e-9
            break
        elseif signbit(fmid) == signbit(flo)
            lo = mid
            flo = fmid
        else
            hi = mid
        end
    end

    if final === nothing
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    P, f, y, rhoL, rhoV = final
    y ./= sum(y)

    return (
        P_Pa=P,
        y_vapor=y,
        rho_liquid_mol_m3=rhoL,
        rho_vapor_mol_m3=rhoV,
        converged=
            abs(f) < 1.0e-6 &&
            rhoL > 1.05 * rhoV
    )
end

end