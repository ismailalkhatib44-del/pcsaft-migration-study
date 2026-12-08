module PCSAFTTitan

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.74048

const A0 = (
     0.9105631445,   0.6361281449,   2.6861347891,
   -26.547362491,   97.759208784, -159.59154087,
    91.297774084
)
const A1 = (
    -0.3084016918,   0.1860531159,  -2.5030047259,
    21.419793629,  -65.255885330,   83.318680481,
   -33.746922930
)
const A2 = (
    -0.0906148351,   0.4527842806,   0.5962700728,
    -1.7241829131,  -4.1302112531,  13.776631870,
    -8.6728470368
)
const B0 = (
     0.7240946941,   2.2382791861,  -4.0025849485,
   -21.003576815,   26.855641363,  206.55133841,
  -355.60235612
)
const B1 = (
    -0.5755498075,   0.6995095521,   3.8925673390,
   -17.215471648,  192.67226447,  -161.82646165,
  -165.20769346
)
const B2 = (
     0.0976883116,  -0.2557574982,  -9.1558561530,
    20.642075974,  -38.804430052,   93.626774077,
   -29.666905585
)

function _vectors(x, m, sigma_A, epsilon_K)
    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mv) == n || throw(DimensionMismatch("m must have the same length as x"))
    length(sv) == n || throw(DimensionMismatch("sigma_A must have the same length as x"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K must have the same length as x"))

    all(isfinite, xv) || throw(ArgumentError("x must contain finite values"))
    all(isfinite, mv) || throw(ArgumentError("m must contain finite values"))
    all(isfinite, sv) || throw(ArgumentError("sigma_A must contain finite values"))
    all(isfinite, ev) || throw(ArgumentError("epsilon_K must contain finite values"))
    all(v -> v >= 0.0, xv) || throw(DomainError(x, "mole fractions must be nonnegative"))
    all(v -> v > 0.0, mv) || throw(DomainError(m, "segment numbers must be positive"))
    all(v -> v > 0.0, sv) || throw(DomainError(sigma_A, "segment diameters must be positive"))
    all(v -> v > 0.0, ev) || throw(DomainError(epsilon_K, "segment energies must be positive"))

    sx = sum(xv)
    isfinite(sx) && sx > 0.0 || throw(ArgumentError("composition has zero or invalid sum"))
    isapprox(sx, 1.0; atol=1.0e-8, rtol=1.0e-8) ||
        throw(ArgumentError("x must be sum-normalized"))
    xv ./= sx
    return xv, mv, sv, ev
end

function _matrix(kij, n)
    K = Float64.(Array(kij))
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be a square matrix matching x"))
    all(isfinite, K) || throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(K .- transpose(K))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(K))) <= 1.0e-12 ||
        throw(ArgumentError("kij must have a zero diagonal"))
    return K
end

function _validated(T_K, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(DomainError(T_K, "temperature must be finite and positive"))
    xv, mv, sv, ev = _vectors(x, m, sigma_A, epsilon_K)
    K = _matrix(kij, length(xv))
    return T, xv, mv, sv, ev, K
end

@inline function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _ares_z(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_mol > 0.0 || throw(DomainError(rho_mol, "molar density must be positive"))

    nc = length(x)
    d = _diameters(T, sigma, epsilon)
    rho = rho_mol * N_A / ANGSTROM3_PER_M3
    mbar = dot(x, m)

    s0 = mbar
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    @inbounds for i in 1:nc
        xm = x[i] * m[i]
        s1 += xm * d[i]
        s2 += xm * d[i]^2
        s3 += xm * d[i]^3
    end

    pref = pi * rho / 6.0
    z0 = pref * s0
    z1 = pref * s1
    z2 = pref * s2
    z3 = pref * s3
    eta = z3

    eta < ETA_MAX ||
        throw(DomainError(rho_mol, "density exceeds the hard-sphere close-packing domain"))

    om = 1.0 - eta
    gii = Vector{Float64}(undef, nc)
    rhodg = Vector{Float64}(undef, nc)

    @inbounds for i in 1:nc
        q = d[i] / 2.0
        gii[i] = 1.0 / om + q * 3.0 * z2 / om^2 +
                 q^2 * 2.0 * z2^2 / om^3
        rhodg[i] = eta / om^2 +
                   q * (3.0 * z2 / om^2 + 6.0 * z2 * eta / om^3) +
                   q^2 * (4.0 * z2^2 / om^3 +
                          6.0 * z2^2 * eta / om^4)
    end

    Zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3.0 - eta) / (z0 * om^3)

    Zhc = mbar * Zhs
    @inbounds for i in 1:nc
        Zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log1p(-eta)
    ) / z0

    ahc = mbar * ahs
    @inbounds for i in 1:nc
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    c1den = 1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om^2 * (2.0 - eta)^2)
    C1 = 1.0 / c1den

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    ai = Vector{Float64}(undef, 7)
    bi = Vector{Float64}(undef, 7)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    @inbounds for j in 1:7
        ai[j] = A0[j] + f1 * A1[j] + f2 * A2[j]
        bi[j] = B0[j] + f1 * B1[j] + f2 * B2[j]
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    epow = 1.0
    @inbounds for j in 1:7
        order = j - 1
        I1 += ai[j] * epow
        I2 += bi[j] * epow
        d_eta_I1 += ai[j] * j * epow
        d_eta_I2 += bi[j] * j * epow
        epow *= eta
    end

    mix1 = 0.0
    mix2 = 0.0
    @inbounds for i in 1:nc
        for j in 1:nc
            sij = 0.5 * (sigma[i] + sigma[j])
            eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            weight = x[i] * x[j] * m[i] * m[j] * sij^3
            mix1 += weight * eij / T
            mix2 += weight * (eij / T)^2
        end
    end

    adisp = -2.0 * pi * rho * I1 * mix1 -
            pi * rho * mbar * C1 * I2 * mix2

    Zdisp = -2.0 * pi * rho * d_eta_I1 * mix1 -
            pi * rho * mbar *
            (C1 * d_eta_I2 + C2 * eta * I2) * mix2

    ar = ahc + adisp
    Z = 1.0 + Zhc + Zdisp
    return ar, Z, eta
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-4, 1.0e-5 * T)
    if T > 2.0h
        ap = _ares_z(T + h, rho, x, m, sigma, epsilon, kij)[1]
        am = _ares_z(T - h, rho, x, m, sigma, epsilon, kij)[1]
        return (ap - am) / (2.0h)
    else
        a0 = _ares_z(T, rho, x, m, sigma, epsilon, kij)[1]
        a1 = _ares_z(T + h, rho, x, m, sigma, epsilon, kij)[1]
        a2 = _ares_z(T + 2.0h, rho, x, m, sigma, epsilon, kij)[1]
        return (-3.0a0 + 4.0a1 - a2) / (2.0h)
    end
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    nc = length(x)
    volume = 1.0 / rho
    nbase = copy(x)

    function total_reduced_ares(nvec)
        nt = sum(nvec)
        xx = nvec ./ nt
        rr = nt / volume
        return nt * _ares_z(T, rr, xx, m, sigma, epsilon, kij)[1]
    end

    f0 = total_reduced_ares(nbase)
    mu = Vector{Float64}(undef, nc)

    @inbounds for k in 1:nc
        nk = nbase[k]
        if nk > 1.0e-6
            h = min(1.0e-6, 0.25 * nk)
            np = copy(nbase)
            nm = copy(nbase)
            np[k] += h
            nm[k] -= h
            mu[k] = (total_reduced_ares(np) -
                     total_reduced_ares(nm)) / (2.0h)
        else
            h = 1.0e-7
            n1 = copy(nbase)
            n2 = copy(nbase)
            n1[k] += h
            n2[k] += 2.0h
            mu[k] = (-3.0f0 + 4.0 * total_reduced_ares(n1) -
                     total_reduced_ares(n2)) / (2.0h)
        end
    end

    return mu .- log(Z)
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    s3 = sum(x .* m .* d.^3)
    rho_number = 6.0 * eta / (pi * s3)
    return rho_number * ANGSTROM3_PER_M3 / N_A
end

function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    ar, Z, eta = _ares_z(T, rho, x, m, sigma, epsilon, kij)
    return rho * R * T * Z, ar, Z, eta
end

function _bisect_density(T, Ptarget, lo, hi, x, m, sigma, epsilon, kij)
    flo = _pressure_raw(T, lo, x, m, sigma, epsilon, kij)[1] - Ptarget
    fhi = _pressure_raw(T, hi, x, m, sigma, epsilon, kij)[1] - Ptarget

    if flo == 0.0
        return lo
    elseif fhi == 0.0
        return hi
    end

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _pressure_raw(T, mid, x, m, sigma, epsilon, kij)[1] - Ptarget
        if abs(fm) <= max(1.0e-8 * Ptarget, 1.0e-5) ||
           abs(hi - lo) <= 1.0e-11 * max(mid, 1.0)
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
    return 0.5 * (lo + hi)
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    eta_log = exp.(range(log(1.0e-14), log(1.0e-4), length=150))
    eta_lin = collect(range(1.0e-4, 0.735, length=1000))
    etas = vcat(eta_log, eta_lin[2:end])

    roots = Float64[]
    prev_eta = etas[1]
    prev_rho = _rho_from_eta(T, prev_eta, x, m, sigma, epsilon)
    prev_f = _pressure_raw(T, prev_rho, x, m, sigma, epsilon, kij)[1] - Ptarget

    for q in 2:length(etas)
        eta = etas[q]
        rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
        f = _pressure_raw(T, rho, x, m, sigma, epsilon, kij)[1] - Ptarget

        bracket = isfinite(prev_f) && isfinite(f) &&
                  (f == 0.0 || prev_f == 0.0 ||
                   signbit(prev_f) != signbit(f))
        if bracket
            root = _bisect_density(
                T, Ptarget, prev_rho, rho, x, m, sigma, epsilon, kij
            )
            if isempty(roots) ||
               abs(root - roots[end]) > 1.0e-7 * max(root, roots[end], 1.0)
                push!(roots, root)
            end
        end

        prev_eta = eta
        prev_rho = rho
        prev_f = f
    end

    sort!(roots)
    return roots
end

function _phase_state(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) &&
        return (ok=false, rho=NaN, ar=NaN, Z=NaN,
                lnphi=fill(NaN, length(x)), root_count=0)

    index = if phase == "vapor"
        1
    elseif phase == "liquid"
        length(roots)
    else
        gs = Vector{Float64}(undef, length(roots))
        @inbounds for i in eachindex(roots)
            ar, Z, _ = _ares_z(T, roots[i], x, m, sigma, epsilon, kij)
            gs[i] = Z > 0.0 ? ar + Z - 1.0 - log(Z) : Inf
        end
        argmin(gs)
    end

    rho = roots[index]
    ar, Z, _ = _ares_z(T, rho, x, m, sigma, epsilon, kij)
    if !isfinite(Z) || Z <= 0.0
        return (ok=false, rho=NaN, ar=NaN, Z=NaN,
                lnphi=fill(NaN, length(x)), root_count=length(roots))
    end
    lp = _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    return (ok=all(isfinite, lp), rho=rho, ar=ar, Z=Z,
            lnphi=lp, root_count=length(roots))
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed temperature and molar density.
External units are K, mol/m³, Pa, and J/mol. Segment diameters are supplied
in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, mv, sv, ev, K = _validated(
        T_K, x, m, sigma_A, epsilon_K, kij
    )
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(DomainError(rho_mol_m3, "molar density must be finite and positive"))

    try
        P, ar, Z, eta = _pressure_raw(T, rho, xv, mv, sv, ev, K)
        ok = all(isfinite, (P, ar, Z, eta))
        return (
            P_Pa=P,
            Z=Z,
            Ares_J_mol=R * T * ar,
            converged=ok
        )
    catch err
        if err isa DomainError
            return (
                P_Pa=NaN,
                Z=NaN,
                Ares_J_mol=NaN,
                converged=false
            )
        end
        rethrow()
    end
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`. The forced phase choices select the lowest- or
highest-density root; `"stable"` selects the root of minimum residual
Gibbs energy.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, mv, sv, ev, K = _validated(
        T_K, x, m, sigma_A, epsilon_K, kij
    )
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(DomainError(P_Pa, "pressure must be finite and positive"))

    mm = Float64.(collect(molar_mass_g_mol))
    length(mm) == length(xv) ||
        throw(DimensionMismatch("molar_mass_g_mol must match x"))
    all(v -> isfinite(v) && v > 0.0, mm) ||
        throw(DomainError(molar_mass_g_mol, "molar masses must be positive"))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    st = _phase_state(T, P, xv, mv, sv, ev, K, phase_name)
    if !st.ok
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

    dadt = _temperature_derivative(T, st.rho, xv, mv, sv, ev, K)
    Ares = R * T * st.ar
    Hres = R * T * (-T * dadt + st.Z - 1.0)
    Sres = R * (-T * dadt - st.ar)
    rho_mass = st.rho * dot(xv, mm) / 1000.0
    phi = exp.(clamp.(st.lnphi, -700.0, 700.0))
    ok = all(isfinite, (st.rho, rho_mass, st.Z, Ares, Hres, Sres)) &&
         all(isfinite, st.lnphi)

    return (
        rho_mol_m3=st.rho,
        rho_mass_kg_m3=rho_mass,
        Z=st.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=st.lnphi,
        phi=phi,
        converged=ok
    )
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij, yguess)
    liquid = _phase_state(T, P, x, m, sigma, epsilon, kij, "liquid")
    liquid.ok ||
        return (ok=false, f=NaN, y=copy(yguess), rhoL=NaN, rhoV=NaN)

    y = clamp.(copy(yguess), 1.0e-12, 1.0 - 1.0e-12)
    y ./= sum(y)
    converged = false

    for _ in 1:100
        vapor = _phase_state(T, P, y, m, sigma, epsilon, kij, "vapor")
        vapor.ok ||
            return (ok=false, f=NaN, y=y, rhoL=NaN, rhoV=NaN)

        logK = clamp.(liquid.lnphi .- vapor.lnphi, -700.0, 700.0)
        Kval = exp.(logK)
        S = dot(x, Kval)
        isfinite(S) && S > 0.0 ||
            return (ok=false, f=NaN, y=y, rhoL=NaN, rhoV=NaN)

        target = x .* Kval ./ S
        if maximum(abs.(target .- y)) < 2.0e-9
            y = target
            converged = true
            break
        end
        y .= 0.30 .* y .+ 0.70 .* target
        y .= clamp.(y, 1.0e-14, 1.0)
        y ./= sum(y)
    end

    converged ||
        return (ok=false, f=NaN, y=y, rhoL=NaN, rhoV=NaN)

    vapor = _phase_state(T, P, y, m, sigma, epsilon, kij, "vapor")
    vapor.ok ||
        return (ok=false, f=NaN, y=y, rhoL=NaN, rhoV=NaN)

    logK = clamp.(liquid.lnphi .- vapor.lnphi, -700.0, 700.0)
    S = dot(x, exp.(logK))
    separated = liquid.rho > 1.001 * vapor.rho
    return (
        ok=isfinite(S) && S > 0.0 && separated,
        f=log(S),
        y=y,
        rhoL=liquid.rho,
        rhoV=vapor.rho
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point from equality of component
fugacities in the liquid and vapor phases.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mv, sv, ev, K = _validated(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij
    )
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    mm = Float64.(collect(molar_mass_g_mol))
    length(mm) == 2 ||
        throw(DimensionMismatch("molar_mass_g_mol must contain two values"))
    all(v -> isfinite(v) && v > 0.0, mm) ||
        throw(DomainError(molar_mass_g_mol, "molar masses must be positive"))
    all(v -> v > 0.0, x) ||
        throw(DomainError(x_liquid, "binary bubble compositions must be positive"))

    pressures = exp.(range(log(0.1), log(1.0e10), length=180))
    yseed = copy(x)
    previous = nothing
    bracket = nothing

    for P in pressures
        result = _bubble_residual(T, P, x, mv, sv, ev, K, yseed)
        if !result.ok
            previous = nothing
            continue
        end
        yseed = result.y

        if abs(result.f) < 1.0e-8
            return (
                P_Pa=P,
                y_vapor=result.y ./ sum(result.y),
                rho_liquid_mol_m3=result.rhoL,
                rho_vapor_mol_m3=result.rhoV,
                converged=true
            )
        end

        if previous !== nothing &&
           signbit(previous.result.f) != signbit(result.f)
            bracket = (previous.P, P, previous.result, result)
            break
        end
        previous = (P=P, result=result)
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

    Plo, Phi, rlo, rhi = bracket
    finalP = NaN
    final = rlo

    for _ in 1:80
        Pmid = exp(0.5 * (log(Plo) + log(Phi)))
        ymid = 0.5 .* (rlo.y .+ rhi.y)
        ymid ./= sum(ymid)
        rmid = _bubble_residual(T, Pmid, x, mv, sv, ev, K, ymid)

        if !rmid.ok
            return (
                P_Pa=NaN,
                y_vapor=fill(NaN, 2),
                rho_liquid_mol_m3=NaN,
                rho_vapor_mol_m3=NaN,
                converged=false
            )
        end

        finalP = Pmid
        final = rmid
        if abs(rmid.f) < 1.0e-9 ||
           abs(log(Phi / Plo)) < 1.0e-10
            break
        end

        if signbit(rlo.f) == signbit(rmid.f)
            Plo = Pmid
            rlo = rmid
        else
            Phi = Pmid
            rhi = rmid
        end
    end

    ok = isfinite(finalP) && final.ok &&
         all(isfinite, final.y) &&
         isfinite(final.rhoL) && isfinite(final.rhoV)

    return (
        P_Pa=finalP,
        y_vapor=final.y ./ sum(final.y),
        rho_liquid_mol_m3=final.rhoL,
        rho_vapor_mol_m3=final.rhoV,
        converged=ok
    )
end

end