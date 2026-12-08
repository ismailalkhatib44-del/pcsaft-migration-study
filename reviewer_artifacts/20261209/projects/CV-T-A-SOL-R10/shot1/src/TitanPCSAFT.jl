module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.7404

const ACOEF = [
     0.9105631445    0.6361281449    2.6861347891  -26.547362491   97.759208784  -159.59154087    91.297774084;
    -0.3084016918    0.1860531159   -2.5030047259   21.419793629  -65.255885330    83.318680481  -33.746922930;
    -0.0906148351    0.4527842806    0.5962700728   -1.7241829131  -4.1302112531   13.776631870   -8.6728470368
]

const BCOEF = [
     0.7240946941    2.2382791861   -4.0025849485  -21.003576815    26.855641363   206.55133841   -355.60235612;
    -0.5755498075    0.6995095521    3.8925673390  -17.215471648   192.67226447   -161.82646165   -165.20769346;
     0.0976883116   -0.2557574982   -9.1558561530   20.642075974   -38.804430052    93.626774077   -29.666905585
]

function _vectors(x, m, sigma_A, epsilon_K)
    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mv) == n || throw(DimensionMismatch("m and x must have equal lengths"))
    length(sv) == n || throw(DimensionMismatch("sigma_A and x must have equal lengths"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K and x must have equal lengths"))

    all(isfinite, xv) ||
        throw(ArgumentError("composition contains a non-finite value"))
    all(v -> v >= 0.0, xv) ||
        throw(DomainError(x, "mole fractions must be nonnegative"))

    sx = sum(xv)
    sx > 0.0 || throw(DomainError(x, "composition sum must be positive"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(DomainError(sx, "mole fractions must sum to one"))
    xv ./= sx

    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(DomainError(m, "segment numbers must be positive and finite"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(DomainError(sigma_A, "segment diameters must be positive and finite"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(DomainError(epsilon_K, "segment energies must be positive and finite"))

    return xv, mv, sv, ev
end

function _kij_matrix(kij, n)
    K = Matrix{Float64}(kij)
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    all(isfinite, K) ||
        throw(ArgumentError("kij contains a non-finite value"))

    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(DomainError(K[i, i], "kij diagonal must be zero"))
        for j in (i + 1):n
            abs(K[i, j] - K[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return K
end

function _validate(T, x, m, sigma_A, epsilon_K, kij)
    Tf = Float64(T)
    isfinite(Tf) && Tf > 0.0 ||
        throw(DomainError(T, "temperature must be positive and finite"))

    xv, mv, sv, ev = _vectors(x, m, sigma_A, epsilon_K)
    K = _kij_matrix(kij, length(xv))
    return Tf, xv, mv, sv, ev, K
end

_segment_diameters(T, sigma, epsilon) =
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))

function _eta_to_density(eta, T, x, m, sigma, epsilon)
    d = _segment_diameters(T, sigma, epsilon)
    s3 = sum(x .* m .* d.^3)
    rho_number_A3 = 6.0 * eta / (pi * s3)
    return rho_number_A3 * ANGSTROM3_PER_M3 / N_A
end

function _core(T, rho_mol, x, m, sigma0, eps0, kij)
    ncomp = length(x)
    if !(isfinite(rho_mol) && rho_mol > 0.0)
        return (P=NaN, Z=NaN, ares=NaN, eta=NaN)
    end

    d = _segment_diameters(T, sigma0, eps0)
    rho = rho_mol * N_A / ANGSTROM3_PER_M3
    mbar = sum(x .* m)

    zeta = zeros(Float64, 4)
    for p in 0:3
        zeta[p + 1] = (pi / 6.0) * rho * sum(x .* m .* d.^p)
    end
    z0, z1, z2, eta = zeta

    if !(eta > 0.0 && eta < 0.999)
        return (P=NaN, Z=NaN, ares=NaN, eta=eta)
    end

    om = 1.0 - eta

    zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 - eta) * z2^3 / (z0 * om^3)

    gii = zeros(Float64, ncomp)
    rhodg = zeros(Float64, ncomp)
    for i in 1:ncomp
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
    for i in 1:ncomp
        zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
           (1.0 - mbar) *
           (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
           ((om * (2.0 - eta))^2)
    C1 = 1.0 / cden

    ai = zeros(Float64, 7)
    bi = zeros(Float64, 7)
    q1 = (mbar - 1.0) / mbar
    q2 = q1 * (mbar - 2.0) / mbar

    for j in 1:7
        ai[j] = ACOEF[1, j] +
                q1 * ACOEF[2, j] +
                q2 * ACOEF[3, j]
        bi[j] = BCOEF[1, j] +
                q1 * BCOEF[2, j] +
                q2 * BCOEF[3, j]
    end

    I1 = 0.0
    I2 = 0.0
    d_etaI1 = 0.0
    d_etaI2 = 0.0
    epow = 1.0

    for j in 1:7
        I1 += ai[j] * epow
        I2 += bi[j] * epow
        d_etaI1 += ai[j] * j * epow
        d_etaI2 += bi[j] * j * epow
        epow *= eta
    end

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:ncomp, j in 1:ncomp
        sij = 0.5 * (sigma0[i] + sigma0[j])
        eij = sqrt(eps0[i] * eps0[j]) * (1.0 - kij[i, j])
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        mix1 += w * eij / T
        mix2 += w * (eij / T)^2
    end

    zdisp = -2.0 * pi * rho * d_etaI1 * mix1 -
            pi * rho * mbar *
            (C1 * d_etaI2 + C2 * eta * I2) * mix2

    Z = 1.0 + zhc + zdisp

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs
    for i in 1:ncomp
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * pi * rho * I1 * mix1 -
            pi * rho * mbar * C1 * I2 * mix2

    ares = ahc + adisp
    P = Z * R * T * rho_mol

    return (P=P, Z=Z, ares=ares, eta=eta)
end

function _pressure_eta(eta, T, x, m, sigma, epsilon, kij)
    rho = _eta_to_density(eta, T, x, m, sigma, epsilon)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    return c.P, rho, c
end

function _bisect_eta(lo, hi, target, T, x, m, sigma, epsilon, kij)
    flo = _pressure_eta(lo, T, x, m, sigma, epsilon, kij)[1] - target

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _pressure_eta(mid, T, x, m, sigma, epsilon, kij)[1] - target

        if !isfinite(fm)
            hi = mid
            continue
        end

        if abs(fm) <= max(1.0e-7, 1.0e-12 * target) ||
           abs(hi - lo) <= 2.0e-13 * max(mid, 1.0e-8)
            return mid
        end

        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end

    return 0.5 * (lo + hi)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    lowgrid = exp.(range(log(1.0e-12), log(0.02), length=180))
    highgrid = collect(range(0.0201, ETA_MAX, length=520))
    grid = vcat(lowgrid, highgrid)
    roots = Float64[]

    eprev = grid[1]
    fprev = _pressure_eta(
        eprev, T, x, m, sigma, epsilon, kij
    )[1] - P

    for q in 2:length(grid)
        enow = grid[q]
        fnow = _pressure_eta(
            enow, T, x, m, sigma, epsilon, kij
        )[1] - P

        if isfinite(fprev) && isfinite(fnow)
            if fnow == 0.0
                push!(roots, enow)
            elseif signbit(fprev) != signbit(fnow)
                eroot = _bisect_eta(
                    eprev, enow, P, T, x, m, sigma, epsilon, kij
                )
                if isempty(roots) ||
                   abs(eroot - roots[end]) >
                   1.0e-8 * max(eroot, 1.0e-8)
                    push!(roots, eroot)
                end
            end
        end

        eprev = enow
        fprev = fnow
    end

    data = NamedTuple[]
    for eta in roots
        _, rho, c = _pressure_eta(
            eta, T, x, m, sigma, epsilon, kij
        )
        if isfinite(c.Z) && c.Z > 0.0 && isfinite(c.ares)
            push!(data, (eta=eta, rho=rho, core=c))
        end
    end

    sort!(data, by=d -> d.rho)
    return data
end

function _select_root(roots, phase)
    isempty(roots) && return nothing
    p = lowercase(String(phase))

    if p == "vapor"
        return first(roots)
    elseif p == "liquid"
        return last(roots)
    elseif p == "stable"
        scores = [
            r.core.ares + r.core.Z - 1.0 - log(r.core.Z)
            for r in roots
        ]
        return roots[argmin(scores)]
    end

    throw(ArgumentError(
        "phase must be \"stable\", \"vapor\", or \"liquid\""
    ))
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    ncomp = length(x)
    V = 1.0 / rho
    n0 = copy(x)

    function extensive_a(nvec)
        nt = sum(nvec)
        if !(nt > 0.0) || any(v -> v < 0.0, nvec)
            return NaN
        end
        xx = nvec ./ nt
        rr = nt / V
        return nt * _core(
            T, rr, xx, m, sigma, epsilon, kij
        ).ares
    end

    mu = zeros(Float64, ncomp)
    for k in 1:ncomp
        if n0[k] > 2.0e-6
            h = min(1.0e-5, 0.2 * n0[k])
            np = copy(n0)
            nm = copy(n0)
            np[k] += h
            nm[k] -= h
            mu[k] = (
                extensive_a(np) - extensive_a(nm)
            ) / (2.0 * h)
        else
            h = 1.0e-7
            n1 = copy(n0)
            n2 = copy(n0)
            n1[k] += h
            n2[k] += 2.0 * h
            f0 = extensive_a(n0)
            f1 = extensive_a(n1)
            f2 = extensive_a(n2)
            mu[k] = (-3.0 * f0 + 4.0 * f1 - f2) / (2.0 * h)
        end
    end

    return mu .- log(Z)
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-4, 1.0e-3 * T)
    h = min(h, 0.2 * T)

    fm2 = _core(
        T - 2.0h, rho, x, m, sigma, epsilon, kij
    ).ares
    fm1 = _core(
        T - h, rho, x, m, sigma, epsilon, kij
    ).ares
    fp1 = _core(
        T + h, rho, x, m, sigma, epsilon, kij
    ).ares
    fp2 = _core(
        T + 2.0h, rho, x, m, sigma, epsilon, kij
    ).ares

    return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
end

function _failed_state(n)
    return (
        rho_mol_m3=NaN,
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
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. External units are
K, mol/m³, Pa, and J/mol; `sigma_A` is in angstrom.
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
    T, xv, mv, sv, ev, K = _validate(
        T_K, x, m, sigma_A, epsilon_K, kij
    )

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(DomainError(
            rho_mol_m3,
            "molar density must be positive and finite"
        ))

    c = _core(T, rho, xv, mv, sv, ev, K)
    ok = isfinite(c.P) &&
         isfinite(c.Z) &&
         c.Z > 0.0 &&
         isfinite(c.ares) &&
         c.eta < ETA_MAX

    return (
        P_Pa=c.P,
        Z=c.Z,
        Ares_J_mol=R * T * c.ares,
        converged=ok
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is `"stable"`, `"vapor"`, or `"liquid"`.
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
    T, xv, mv, sv, ev, K = _validate(
        T_K, x, m, sigma_A, epsilon_K, kij
    )

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(DomainError(
            P_Pa,
            "pressure must be positive and finite"
        ))

    mw = Float64.(collect(molar_mass_g_mol))
    length(mw) == length(xv) ||
        throw(DimensionMismatch(
            "molar_mass_g_mol and x must have equal lengths"
        ))
    all(v -> isfinite(v) && v > 0.0, mw) ||
        throw(DomainError(
            molar_mass_g_mol,
            "molar masses must be positive and finite"
        ))

    roots = _density_roots(T, P, xv, mv, sv, ev, K)
    root = _select_root(roots, phase)
    root === nothing && return _failed_state(length(xv))

    rho = root.rho
    c = root.core
    lphi = _lnphi(T, rho, xv, mv, sv, ev, K, c.Z)
    da_dT = _temperature_derivative(
        T, rho, xv, mv, sv, ev, K
    )

    Ares = R * T * c.ares
    Hres = R * T * (-T * da_dT + c.Z - 1.0)

    # Residual entropy is reported using the fixed-(T,V) ideal-gas
    # reference convention of the supplied state table:
    # Sres/R = -T*(∂a_res/∂T)_rho,x - a_res.
    Sres = R * (-T * da_dT - c.ares)

    residual = abs(c.P - P) / P
    ok = residual <= 1.0e-8 &&
         all(isfinite, lphi) &&
         isfinite(Hres) &&
         isfinite(Sres)

    return (
        rho_mol_m3=rho,
        Z=c.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lphi,
        phi=exp.(lphi),
        converged=ok
    )
end

function _phase_record(
    T,
    P,
    x,
    m,
    sigma,
    epsilon,
    kij,
    which
)
    roots = _density_roots(
        T, P, x, m, sigma, epsilon, kij
    )
    isempty(roots) && return nothing

    r = which === :vapor ? first(roots) : last(roots)
    lp = _lnphi(
        T,
        r.rho,
        x,
        m,
        sigma,
        epsilon,
        kij,
        r.core.Z
    )

    return (
        rho=r.rho,
        lnphi=lp,
        Z=r.core.Z,
        count=length(roots)
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equality of component
fugacities in the liquid and vapor phases.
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
    T, x, mv, sv, ev, K = _validate(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij
    )

    length(x) == 2 ||
        throw(ArgumentError(
            "bubble_point supports exactly two components"
        ))
    all(v -> v > 0.0, x) ||
        throw(DomainError(
            x_liquid,
            "binary bubble-point mole fractions must be positive"
        ))

    mw = Float64.(collect(molar_mass_g_mol))
    length(mw) == 2 ||
        throw(DimensionMismatch(
            "molar_mass_g_mol must contain two values"
        ))
    all(v -> isfinite(v) && v > 0.0, mw) ||
        throw(DomainError(
            molar_mass_g_mol,
            "molar masses must be positive and finite"
        ))

    P = 1.0e5
    y = copy(x)
    last_liq = nothing
    last_vap = nothing
    converged = false

    for _ in 1:240
        liq = _phase_record(
            T, P, x, mv, sv, ev, K, :liquid
        )
        vap = _phase_record(
            T, P, y, mv, sv, ev, K, :vapor
        )

        # A vapor composition may be supercritical as a homogeneous
        # mixture and therefore possess only one density root. Such a
        # root is still the correct vapor state when it is distinct
        # from the dense liquid root.
        if liq === nothing ||
           vap === nothing ||
           !(liq.rho > vap.rho * 1.0001)
            P *= 0.75
            P = max(P, 10.0)
            continue
        end

        logK = clamp.(
            liq.lnphi .- vap.lnphi,
            -40.0,
            40.0
        )
        kval = exp.(logK)
        terms = x .* kval
        S = sum(terms)

        if !(isfinite(S) && S > 0.0)
            break
        end

        ynew = terms ./ S
        dy = maximum(abs.(ynew .- y))
        err = abs(log(S))

        last_liq = liq
        last_vap = vap

        if err < 2.0e-10 && dy < 2.0e-10
            y = ynew
            converged = true
            break
        end

        logstep = clamp(log(S), -0.70, 0.70)
        P *= exp(0.70 * logstep)
        P = clamp(P, 10.0, 1.0e9)

        y .= 0.35 .* y .+ 0.65 .* ynew
        y ./= sum(y)
    end

    if converged
        last_liq = _phase_record(
            T, P, x, mv, sv, ev, K, :liquid
        )
        last_vap = _phase_record(
            T, P, y, mv, sv, ev, K, :vapor
        )

        if last_liq === nothing || last_vap === nothing
            converged = false
        else
            lres = log.(x) .+
                   last_liq.lnphi .-
                   log.(y) .-
                   last_vap.lnphi

            converged =
                maximum(abs.(lres)) < 2.0e-7 &&
                last_liq.rho > last_vap.rho * 1.0001
        end
    end

    rhoL = last_liq === nothing ? NaN : last_liq.rho
    rhoV = last_vap === nothing ? NaN : last_vap.rho

    return (
        P_Pa=P,
        y_vapor=y ./ sum(y),
        rho_liquid_mol_m3=rhoL,
        rho_vapor_mol_m3=rhoV,
        converged=converged
    )
end

end