module PCSAFTTitan

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.7404

# Rows are a0/a1/a2 and b0/b1/b2; columns correspond to i = 0:6.
const ACOEF = [
     0.9105631445    0.6361281449    2.6861347891   -26.547362491    97.759208784   -159.59154087    91.297774084;
    -0.3084016918    0.1860531159   -2.5030047259    21.419793629   -65.255885330     83.318680481  -33.746922930;
    -0.0906148351    0.4527842806    0.5962700728    -1.7241829131   -4.1302112531    13.776631870   -8.6728470368
]

const BCOEF = [
     0.7240946941    2.2382791861   -4.0025849485   -21.003576815    26.855641363    206.55133841   -355.60235612;
    -0.5755498075    0.6995095521    3.8925673390   -17.215471648   192.67226447    -161.82646165   -165.20769346;
     0.0976883116   -0.2557574982   -9.1558561530    20.642075974   -38.804430052     93.626774077   -29.666905585
]

_floats(v) = Float64.(collect(v))

diag_values(a) = [a[i, i] for i in 1:min(size(a)...)]

function _validate_common(T, x, m, sigma, epsilon, kij)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(m) == n && length(sigma) == n && length(epsilon) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))

    all(isfinite, x) && all(z -> z >= 0.0, x) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    abs(sum(x) - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    all(z -> isfinite(z) && z > 0.0, m) ||
        throw(ArgumentError("segment numbers must be finite and positive"))
    all(z -> isfinite(z) && z > 0.0, sigma) ||
        throw(ArgumentError("segment diameters must be finite and positive"))
    all(z -> isfinite(z) && z > 0.0, epsilon) ||
        throw(ArgumentError("segment energies must be finite and positive"))

    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    all(isfinite, kij) ||
        throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(kij .- transpose(kij))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag_values(kij))) <= 1.0e-12 ||
        throw(ArgumentError("kij must have a zero diagonal"))

    for i in 1:n, j in 1:n
        i == j && continue
        kij[i, j] < 1.0 ||
            throw(ArgumentError("valid dispersion mixing requires kij < 1"))
    end
    return nothing
end

function _residual(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_mol > 0.0 ||
        throw(ArgumentError("molar density must be positive"))

    n = length(x)
    rho = rho_mol * N_A * 1.0e-30

    d = similar(sigma)
    for i in 1:n
        d[i] = sigma[i] *
               (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    mbar = sum(x[i] * m[i] for i in 1:n)
    s0 = sum(x[i] * m[i] for i in 1:n)
    s1 = sum(x[i] * m[i] * d[i] for i in 1:n)
    s2 = sum(x[i] * m[i] * d[i]^2 for i in 1:n)
    s3 = sum(x[i] * m[i] * d[i]^3 for i in 1:n)

    z0 = (pi / 6.0) * rho * s0
    z1 = (pi / 6.0) * rho * s1
    z2 = (pi / 6.0) * rho * s2
    z3 = (pi / 6.0) * rho * s3
    eta = z3

    0.0 < eta < 0.999 ||
        throw(DomainError(eta, "packing fraction lies outside the EOS domain"))

    om = 1.0 - eta

    Zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 - eta) * z2^3 / (z0 * om^3)

    gii = zeros(Float64, n)
    rho_dgii = zeros(Float64, n)

    for i in 1:n
        q = d[i] / 2.0
        gii[i] = 1.0 / om +
                 q * 3.0 * z2 / om^2 +
                 q^2 * 2.0 * z2^2 / om^3

        rho_dgii[i] = eta / om^2 +
                      q * (
                          3.0 * z2 / om^2 +
                          6.0 * z2 * eta / om^3
                      ) +
                      q^2 * (
                          4.0 * z2^2 / om^3 +
                          6.0 * z2^2 * eta / om^4
                      )
    end

    Zhc = mbar * Zhs
    for i in 1:n
        Zhc -= x[i] * (m[i] - 1.0) *
               rho_dgii[i] / gii[i]
    end

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
           (1.0 - mbar) *
           (20.0 * eta - 27.0 * eta^2 +
            12.0 * eta^3 - 2.0 * eta^4) /
           (om^2 * (2.0 - eta)^2)

    C1 = inv(cden)

    C2 = -C1^2 * (
        mbar *
        (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 -
         48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar

    ai = zeros(Float64, 7)
    bi = zeros(Float64, 7)

    for j in 1:7
        ai[j] = ACOEF[1, j] +
                f1 * ACOEF[2, j] +
                f2 * ACOEF[3, j]
        bi[j] = BCOEF[1, j] +
                f1 * BCOEF[2, j] +
                f2 * BCOEF[3, j]
    end

    I1 = 0.0
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0
    epow = 1.0

    for j in 1:7
        I1 += ai[j] * epow
        I2 += bi[j] * epow
        detaI1 += j * ai[j] * epow
        detaI2 += j * bi[j] * epow
        epow *= eta
    end

    mix1 = 0.0
    mix2 = 0.0

    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) *
              (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sij^3

        mix1 += weight * eij / T
        mix2 += weight * (eij / T)^2
    end

    Zdisp = -2.0 * pi * rho * detaI1 * mix1 -
            pi * rho * mbar *
            (C1 * detaI2 + C2 * eta * I2) * mix2

    Z = 1.0 + Zhc + Zdisp
    P = Z * rho_mol * R * T

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs
    for i in 1:n
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * pi * rho * I1 * mix1 -
            pi * rho * mbar * C1 * I2 * mix2

    a = ahc + adisp

    return (a=a, Z=Z, P=P, eta=eta)
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d3sum = 0.0

    for i in eachindex(x)
        di = sigma[i] *
             (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        d3sum += x[i] * m[i] * di^3
    end

    rho_number = 6.0 * eta / (pi * d3sum)
    return rho_number * 1.0e30 / N_A
end

function _all_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    samples = vcat(
        10.0 .^ collect(range(-14.0, -2.0, length=100)),
        collect(range(0.0101, ETA_MAX, length=260))
    )

    roots = Float64[]
    last_eta = NaN
    last_f = NaN
    have_last = false

    for eta in samples
        rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)

        f = try
            _residual(
                T, rho, x, m, sigma, epsilon, kij
            ).P - Ptarget
        catch
            NaN
        end

        if !isfinite(f)
            have_last = false
            continue
        end

        if have_last && signbit(f) != signbit(last_f)
            lo = last_eta
            hi = eta
            flo = last_f

            for _ in 1:90
                mid = 0.5 * (lo + hi)
                rhom = _rho_from_eta(
                    T, mid, x, m, sigma, epsilon
                )
                fm = _residual(
                    T, rhom, x, m, sigma, epsilon, kij
                ).P - Ptarget

                if signbit(fm) == signbit(flo)
                    lo = mid
                    flo = fm
                else
                    hi = mid
                end
            end

            root = 0.5 * (lo + hi)

            if isempty(roots) ||
               abs(root - roots[end]) >
               1.0e-8 * max(root, 1.0e-8)
                push!(roots, root)
            end
        elseif f == 0.0
            push!(roots, eta)
        end

        last_eta = eta
        last_f = f
        have_last = true
    end

    return roots
end

function _composition_derivatives(
    T, rho, x, m, sigma, epsilon, kij
)
    n = length(x)
    da = zeros(Float64, n)
    h = 1.0e-5

    for k in 1:n
        xm2 = copy(x)
        xm1 = copy(x)
        xp1 = copy(x)
        xp2 = copy(x)

        xm2[k] -= 2.0h
        xm1[k] -= h
        xp1[k] += h
        xp2[k] += 2.0h

        fm2 = _residual(
            T, rho, xm2, m, sigma, epsilon, kij
        ).a
        fm1 = _residual(
            T, rho, xm1, m, sigma, epsilon, kij
        ).a
        fp1 = _residual(
            T, rho, xp1, m, sigma, epsilon, kij
        ).a
        fp2 = _residual(
            T, rho, xp2, m, sigma, epsilon, kij
        ).a

        da[k] = (
            fm2 - 8.0fm1 + 8.0fp1 - fp2
        ) / (12.0h)
    end

    return da
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, base)
    da = _composition_derivatives(
        T, rho, x, m, sigma, epsilon, kij
    )
    correction = sum(x .* da)
    mu_res = base.a .+ (base.Z - 1.0) .+
             da .- correction
    return mu_res .- log(base.Z)
end

function _root_evaluation(
    T, P, x, m, sigma, epsilon, kij, phase
)
    roots = _all_roots(
        T, P, x, m, sigma, epsilon, kij
    )
    isempty(roots) && return nothing

    idx = if phase == :vapor
        1
    elseif phase == :liquid
        length(roots)
    else
        gs = Float64[]

        for eta in roots
            rho = _rho_from_eta(
                T, eta, x, m, sigma, epsilon
            )
            q = _residual(
                T, rho, x, m, sigma, epsilon, kij
            )
            push!(gs, log(rho) + q.a + q.Z)
        end

        argmin(gs)
    end

    eta = roots[idx]
    rho = _rho_from_eta(
        T, eta, x, m, sigma, epsilon
    )
    base = _residual(
        T, rho, x, m, sigma, epsilon, kij
    )
    lnphi = _lnphi(
        T, rho, x, m, sigma, epsilon, kij, base
    )

    return (
        rho=rho,
        base=base,
        lnphi=lnphi,
        roots=roots
    )
end

function _temperature_derivative(
    T, rho, x, m, sigma, epsilon, kij
)
    h = max(1.0e-3 * T, 1.0e-5)

    fm2 = _residual(
        T - 2.0h, rho, x, m, sigma, epsilon, kij
    ).a
    fm1 = _residual(
        T - h, rho, x, m, sigma, epsilon, kij
    ).a
    fp1 = _residual(
        T + h, rho, x, m, sigma, epsilon, kij
    ).a
    fp2 = _residual(
        T + 2.0h, rho, x, m, sigma, epsilon, kij
    ).a

    return (
        fm2 - 8.0fm1 + 8.0fp1 - fp2
    ) / (12.0h)
end

function _failed_state(n)
    return (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        converged=false
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous non-associating PC-SAFT state. `phase` is
`"stable"`, `"vapor"`, or `"liquid"`. External units are SI except
for `sigma_A`, which is in angstrom.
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
    T = Float64(T_K)
    P = Float64(P_Pa)
    xx = _floats(x)
    mm = _floats(m)
    ss = _floats(sigma_A)
    ee = _floats(epsilon_K)
    mw = _floats(molar_mass_g_mol)
    kk = Float64.(kij)

    _validate_common(T, xx, mm, ss, ee, kk)

    isfinite(P) && P > 0.0 ||
        throw(ArgumentError(
            "pressure must be finite and positive"
        ))

    length(mw) == length(xx) ||
        throw(DimensionMismatch(
            "molar_mass_g_mol must match the component count"
        ))

    all(z -> isfinite(z) && z > 0.0, mw) ||
        throw(ArgumentError(
            "molar masses must be finite and positive"
        ))

    p = lowercase(String(phase))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be stable, vapor, or liquid"
        ))

    psym = p == "vapor" ? :vapor :
           p == "liquid" ? :liquid : :stable

    state = _root_evaluation(
        T, P, xx, mm, ss, ee, kk, psym
    )

    state === nothing &&
        return _failed_state(length(xx))

    rho = state.rho
    base = state.base

    dadt = _temperature_derivative(
        T, rho, xx, mm, ss, ee, kk
    )

    Ares = R * T * base.a
    Hres = R * T * (
        -T * dadt + base.Z - 1.0
    )
    Sres = -R * (base.a + T * dadt)
    rhomass = rho * sum(xx .* mw) / 1000.0

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rhomass,
        Z=base.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=state.lnphi,
        phi=exp.(state.lnphi),
        converged=true
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m,
                      sigma_A, epsilon_K, kij)

Evaluate pressure and residual Helmholtz energy at fixed molar
density.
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
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    xx = _floats(x)
    mm = _floats(m)
    ss = _floats(sigma_A)
    ee = _floats(epsilon_K)
    kk = Float64.(kij)

    _validate_common(T, xx, mm, ss, ee, kk)

    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError(
            "molar density must be finite and positive"
        ))

    result = try
        _residual(
            T, rho, xx, mm, ss, ee, kk
        )
    catch
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            converged=false
        )
    end

    valid = isfinite(result.P) &&
            isfinite(result.Z) &&
            isfinite(result.a) &&
            result.P > 0.0 &&
            result.eta < ETA_MAX

    return (
        P_Pa=result.P,
        Z=result.Z,
        Ares_J_mol=R * T * result.a,
        converged=valid
    )
end

function _logsumexp2(a, b)
    q = max(a, b)
    return q + log(exp(a - q) + exp(b - q))
end

function _normalized_binary_logs(a, b)
    s = _logsumexp2(a, b)
    return [exp(a - s), exp(b - s)], s
end

function _bubble_at_pressure(
    T, P, x, m, sigma, epsilon, kij
)
    liq = _root_evaluation(
        T, P, x, m, sigma, epsilon, kij, :liquid
    )
    liq === nothing && return nothing

    # Estimate the first vapor composition from liquid fugacity
    # coefficients and ideal-vapor fugacity coefficients. Starting
    # directly at y=x creates a spurious equal-composition fixed point
    # when the liquid composition has only one EOS density root.
    y, _ = _normalized_binary_logs(
        log(x[1]) + liq.lnphi[1],
        log(x[2]) + liq.lnphi[2]
    )

    if maximum(abs.(y .- x)) < 1.0e-8
        if liq.lnphi[1] >= liq.lnphi[2]
            y = [min(0.999999, x[1] + 0.25 * x[2]),
                 max(0.000001, 0.75 * x[2])]
        else
            y = [max(0.000001, 0.75 * x[1]),
                 min(0.999999, x[2] + 0.25 * x[1])]
        end
        y ./= sum(y)
    end

    converged = false
    vap = nothing
    logsum = NaN

    for _ in 1:200
        vap = _root_evaluation(
            T, P, y, m, sigma, epsilon, kij, :vapor
        )
        vap === nothing && return nothing

        v1 = log(x[1]) +
             liq.lnphi[1] -
             vap.lnphi[1]
        v2 = log(x[2]) +
             liq.lnphi[2] -
             vap.lnphi[2]

        target, logsum = _normalized_binary_logs(v1, v2)

        # Damping improves robustness near critical endpoints while
        # preserving the fugacity fixed point.
        ynew = 0.5 .* y .+ 0.5 .* target
        ynew ./= sum(ynew)

        if maximum(abs.(ynew .- y)) < 2.0e-10
            y = ynew
            converged = true
            break
        end

        y = ynew
    end

    converged || return nothing

    vap = _root_evaluation(
        T, P, y, m, sigma, epsilon, kij, :vapor
    )
    vap === nothing && return nothing

    liq.rho > vap.rho * (1.0 + 1.0e-6) ||
        return nothing

    v1 = log(x[1]) +
         liq.lnphi[1] -
         vap.lnphi[1]
    v2 = log(x[2]) +
         liq.lnphi[2] -
         vap.lnphi[2]

    y, logsum = _normalized_binary_logs(v1, v2)

    return (
        F=logsum,
        y=y,
        liquid=liq,
        vapor=vap
    )
end

function _failed_bubble()
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve an isothermal binary bubble point by enforcing equality of
component fugacities. The liquid uses the largest-density EOS root and
the vapor uses the smallest-density root.

The vapor iteration is initialized from the liquid fugacity
coefficients rather than from `y=x`. This permits valid asymmetric
two-phase solutions even when one phase composition has only a single
EOS density root.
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
    T = Float64(T_K)
    x = _floats(x_liquid)
    mm = _floats(m)
    ss = _floats(sigma_A)
    ee = _floats(epsilon_K)
    mw = _floats(molar_mass_g_mol)
    kk = Float64.(kij)

    _validate_common(T, x, mm, ss, ee, kk)

    length(x) == 2 ||
        throw(ArgumentError(
            "bubble_point requires two components"
        ))

    all(z -> z > 0.0, x) ||
        throw(ArgumentError(
            "binary bubble compositions must be strictly positive"
        ))

    length(mw) == 2 ||
        throw(DimensionMismatch(
            "molar_mass_g_mol must contain two values"
        ))

    all(z -> isfinite(z) && z > 0.0, mw) ||
        throw(ArgumentError(
            "molar masses must be finite and positive"
        ))

    bracket = nothing
    previous = nothing

    for logP in range(0.0, 9.0, length=72)
        P = 10.0^logP

        result = _bubble_at_pressure(
            T, P, x, mm, ss, ee, kk
        )

        if result === nothing || !isfinite(result.F)
            previous = nothing
            continue
        end

        if previous !== nothing
            P0, F0 = previous

            if signbit(F0) != signbit(result.F)
                bracket = (P0, P, F0, result.F)
                break
            end
        end

        previous = (P, result.F)
    end

    bracket === nothing &&
        return _failed_bubble()

    Plo, Phi, Flo, Fhi = bracket
    Pmid = sqrt(Plo * Phi)

    for _ in 1:60
        Pmid = sqrt(Plo * Phi)

        result = _bubble_at_pressure(
            T, Pmid, x, mm, ss, ee, kk
        )
        result === nothing &&
            return _failed_bubble()

        if signbit(result.F) == signbit(Flo)
            Plo = Pmid
            Flo = result.F
        else
            Phi = Pmid
            Fhi = result.F
        end

        abs(log(Phi / Plo)) < 2.0e-10 &&
            break
    end

    Pmid = sqrt(Plo * Phi)

    final = _bubble_at_pressure(
        T, Pmid, x, mm, ss, ee, kk
    )
    final === nothing &&
        return _failed_bubble()

    y = final.y ./ sum(final.y)

    distinct = final.liquid.rho >
               final.vapor.rho * (1.0 + 1.0e-6)

    ok = distinct &&
         all(isfinite, y) &&
         all(z -> z > 0.0, y) &&
         abs(sum(y) - 1.0) <= 1.0e-12 &&
         isfinite(Pmid) &&
         Pmid > 0.0

    return (
        P_Pa=Pmid,
        y_vapor=y,
        rho_liquid_mol_m3=final.liquid.rho,
        rho_vapor_mol_m3=final.vapor.rho,
        converged=ok
    )
end

end # module