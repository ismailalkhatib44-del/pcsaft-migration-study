module PCSAFTTitan

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.74045

# Rows are the 0, 1, and 2 chain-length contributions.
# Columns are polynomial powers 0:6.
const ACOEFF = [
     0.9105631445    0.6361281449    2.6861347891  -26.547362491    97.759208784  -159.59154087    91.297774084;
    -0.3084016918    0.1860531159   -2.5030047259   21.419793629   -65.255885330    83.318680481  -33.746922930;
    -0.0906148351    0.4527842806    0.5962700728   -1.7241829131   -4.1302112531    13.776631870   -8.6728470368
]

const BCOEFF = [
     0.7240946941    2.2382791861   -4.0025849485  -21.003576815    26.855641363   206.55133841   -355.60235612;
    -0.5755498075    0.6995095521    3.8925673390  -17.215471648   192.67226447   -161.82646165   -165.20769346;
     0.0976883116   -0.2557574982   -9.1558561530   20.642075974   -38.804430052    93.626774077   -29.666905585
]

function _vector(v, name)
    w = Float64.(collect(v))
    isempty(w) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, w) || throw(ArgumentError("$name must contain finite values"))
    return w
end

function _validate(T, x, m, sigma, epsilon, kij)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive and finite"))

    xv = _vector(x, "x")
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    n = length(xv)

    length(mv) == n || throw(DimensionMismatch("m and x lengths differ"))
    length(sv) == n || throw(DimensionMismatch("sigma_A and x lengths differ"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K and x lengths differ"))
    all(xv .>= 0.0) || throw(ArgumentError("mole fractions must be nonnegative"))
    all(mv .> 0.0) || throw(ArgumentError("segment numbers must be positive"))
    all(sv .> 0.0) || throw(ArgumentError("segment diameters must be positive"))
    all(ev .> 0.0) || throw(ArgumentError("segment energies must be positive"))

    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    kv = Float64.(Matrix(kij))
    all(isfinite, kv) || throw(ArgumentError("kij must contain finite values"))

    maxdiag = 0.0
    for i in 1:n
        maxdiag = max(maxdiag, abs(kv[i, i]))
    end
    maxdiag <= 1.0e-12 ||
        throw(ArgumentError("kij diagonal must be zero"))
    maximum(abs.(kv .- transpose(kv))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))

    return T, xv, mv, sv, ev, kv
end

_diameters(T, sigma, epsilon) =
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))

function _ares_z(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_mol > 0.0 || throw(ArgumentError("molar density must be positive"))

    d = _diameters(T, sigma, epsilon)
    rhoN = rho_mol * N_A / ANGSTROM3_PER_M3
    mbar = sum(x .* m)

    zeta = zeros(Float64, 4)
    for p in 0:3
        zeta[p + 1] = (pi / 6.0) * rhoN * sum(x .* m .* d.^p)
    end
    z0, z1, z2, z3 = zeta
    eta = z3

    if !(isfinite(eta) && 0.0 < eta < ETA_MAX)
        throw(DomainError(eta, "packing fraction is outside the physical domain"))
    end

    om = 1.0 - eta
    zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3.0 - eta) / (z0 * om^3)

    gii = similar(x)
    rhodg = similar(x)
    for i in eachindex(x)
        q = d[i] / 2.0
        gii[i] = 1.0 / om +
                 q * 3.0 * z2 / om^2 +
                 q^2 * 2.0 * z2^2 / om^3
        rhodg[i] = eta / om^2 +
                   q * (3.0 * z2 / om^2 +
                        6.0 * z2 * eta / om^3) +
                   q^2 * (4.0 * z2^2 / om^3 +
                          6.0 * z2^2 * eta / om^4)
    end

    zhc = mbar * zhs -
          sum(x .* (m .- 1.0) .* rhodg ./ gii)

    f1 = (8.0 * eta - 2.0 * eta^2) / om^4
    f2 = (20.0 * eta - 27.0 * eta^2 +
          12.0 * eta^3 - 2.0 * eta^4) /
         (om^2 * (2.0 - eta)^2)
    C1 = 1.0 / (1.0 + mbar * f1 + (1.0 - mbar) * f2)

    ai = zeros(Float64, 7)
    bi = zeros(Float64, 7)
    chain1 = (mbar - 1.0) / mbar
    chain2 = chain1 * (mbar - 2.0) / mbar
    for j in 1:7
        ai[j] = ACOEFF[1, j] +
                chain1 * ACOEFF[2, j] +
                chain2 * ACOEFF[3, j]
        bi[j] = BCOEFF[1, j] +
                chain1 * BCOEFF[2, j] +
                chain2 * BCOEFF[3, j]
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

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    s1 = 0.0
    s2 = 0.0
    for i in eachindex(x), j in eachindex(x)
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) *
                    (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        eT = epsilonij / T
        s1 += weight * eT
        s2 += weight * eT^2
    end

    zdisp = -2.0 * pi * rhoN * detaI1 * s1 -
            pi * rhoN * mbar *
            (C1 * detaI2 + C2 * eta * I2) * s2
    Z = 1.0 + zhc + zdisp

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs -
          sum(x .* (m .- 1.0) .* log.(gii))
    adisp = -2.0 * pi * rhoN * I1 * s1 -
            pi * rhoN * mbar * C1 * I2 * s2
    ares = ahc + adisp

    return (
        ares=ares,
        Z=Z,
        eta=eta,
        rhoN=rhoN,
        ahc=ahc,
        adisp=adisp,
        zhc=zhc,
        zdisp=zdisp
    )
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    denom = sum(x .* m .* d.^3)
    rhoN = 6.0 * eta / (pi * denom)
    return rhoN * ANGSTROM3_PER_M3 / N_A
end

function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    c = _ares_z(T, rho, x, m, sigma, epsilon, kij)
    return c.Z * R * T * rho, c
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A,
                           epsilon_K, kij)
    T, x, m, sigma, epsilon, kij =
        _validate(T_K, x, m, sigma_A, epsilon_K, kij)

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be positive and finite"))

    try
        P, c = _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
        ok = isfinite(P) && isfinite(c.Z) &&
             isfinite(c.ares) && P > 0.0
        return (
            P_Pa=P,
            Z=c.Z,
            Ares_J_mol=R * T * c.ares,
            converged=ok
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

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    etas = vcat(
        10.0 .^ collect(range(-12.0, -3.0, length=260)),
        collect(range(1.0e-3, ETA_MAX, length=720))
    )

    roots = Float64[]
    lasteta = etas[1]
    lastrho = _rho_from_eta(T, lasteta, x, m, sigma, epsilon)
    lastf = try
        first(_pressure_raw(T, lastrho, x, m, sigma,
                            epsilon, kij)) - P
    catch
        NaN
    end

    for eta in etas[2:end]
        rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
        f = try
            first(_pressure_raw(T, rho, x, m, sigma,
                                epsilon, kij)) - P
        catch
            NaN
        end

        if isfinite(lastf) && isfinite(f) &&
           (f == 0.0 || lastf == 0.0 ||
            signbit(f) != signbit(lastf))
            lo = lasteta
            hi = eta
            flo = lastf

            for _ in 1:90
                mid = 0.5 * (lo + hi)
                rmid = _rho_from_eta(T, mid, x, m, sigma, epsilon)
                fm = first(_pressure_raw(T, rmid, x, m, sigma,
                                         epsilon, kij)) - P

                if abs(fm) <= max(1.0e-9 * P, 1.0e-5)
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

            eroot = 0.5 * (lo + hi)
            rroot = _rho_from_eta(T, eroot, x, m, sigma, epsilon)
            if all(abs(rroot - q) >
                   1.0e-7 * max(rroot, q) for q in roots)
                push!(roots, rroot)
            end
        end

        lasteta = eta
        lastrho = rho
        lastf = f
    end

    sort!(roots)
    return roots
end

function _select_root(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false

    if phase == "vapor"
        return first(roots), true
    elseif phase == "liquid"
        return last(roots), true
    end

    gres = Float64[]
    for rho in roots
        c = _ares_z(T, rho, x, m, sigma, epsilon, kij)
        push!(gres, c.ares + c.Z - 1.0 - log(c.Z))
    end
    return roots[argmin(gres)], true
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    base = _ares_z(T, rho, x, m, sigma, epsilon, kij)
    volume = 1.0 / rho
    n0 = copy(x)
    F0 = base.ares
    mu = zeros(Float64, length(x))

    for k in eachindex(x)
        h = max(2.0e-7, 2.0e-6 * max(x[k], 0.1))

        np = copy(n0)
        np[k] += h
        Np = sum(np)
        ap = _ares_z(
            T, Np / volume, np ./ Np,
            m, sigma, epsilon, kij
        ).ares
        Fp = Np * ap

        if n0[k] > h
            nm = copy(n0)
            nm[k] -= h
            Nm = sum(nm)
            am = _ares_z(
                T, Nm / volume, nm ./ Nm,
                m, sigma, epsilon, kij
            ).ares
            Fm = Nm * am
            mu[k] = (Fp - Fm) / (2.0 * h)
        else
            mu[k] = (Fp - F0) / h
        end
    end

    return mu .- log(base.Z)
end

function _caloric(T, rho, x, m, sigma, epsilon, kij)
    c = _ares_z(T, rho, x, m, sigma, epsilon, kij)
    hT = max(1.0e-4 * T, 1.0e-4)

    ap = _ares_z(T + hT, rho, x, m, sigma, epsilon, kij).ares
    am = _ares_z(T - hT, rho, x, m, sigma, epsilon, kij).ares
    da_dT = (ap - am) / (2.0 * hT)

    Ares = R * T * c.ares
    Hres = R * T * (-T * da_dT + c.Z - 1.0)
    Sres = -R * (c.ares + T * da_dT)
    return c, Ares, Hres, Sres
end

function _failed_state(n)
    nanvec = fill(NaN, n)
    return (
        rho_mol_m3=NaN,
        molar_density_mol_m3=NaN,
        rho_kg_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=copy(nanvec),
        phi=copy(nanvec),
        converged=false
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, x, m, sigma, epsilon, kij =
        _validate(T_K, x, m, sigma_A, epsilon_K, kij)

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be positive and finite"))

    mm = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(mm) == length(x) ||
        throw(DimensionMismatch(
            "molar-mass and composition lengths differ"
        ))
    all(mm .> 0.0) ||
        throw(ArgumentError("molar masses must be positive"))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be stable, vapor, or liquid"
        ))

    rho, ok = _select_root(
        T, P, x, m, sigma, epsilon, kij, ph
    )
    ok || return _failed_state(length(x))

    c, Ares, Hres, Sres =
        _caloric(T, rho, x, m, sigma, epsilon, kij)
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij)
    rho_mass = rho * sum(x .* mm) / 1000.0
    Pcalc = c.Z * R * T * rho

    converged =
        all(isfinite, lnphi) &&
        isfinite(Ares) &&
        isfinite(Hres) &&
        isfinite(Sres) &&
        abs(Pcalc - P) <= max(2.0e-7 * P, 1.0e-3)

    return (
        rho_mol_m3=rho,
        molar_density_mol_m3=rho,
        rho_kg_m3=rho_mass,
        mass_density_kg_m3=rho_mass,
        Z=c.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=exp.(lnphi),
        converged=converged
    )
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij)
    rootsL = _density_roots(T, P, x, m, sigma, epsilon, kij)
    length(rootsL) >= 2 || return nothing

    rhoL = last(rootsL)
    lnphiL = _lnphi(T, rhoL, x, m, sigma, epsilon, kij)

    y = max.(copy(x), 1.0e-14)
    y ./= sum(y)
    S = NaN
    rhoV = NaN

    for _ in 1:60
        rootsV = _density_roots(
            T, P, y, m, sigma, epsilon, kij
        )
        isempty(rootsV) && return nothing

        rhoV = first(rootsV)
        rhoL > 1.0001 * rhoV || return nothing

        lnphiV = _lnphi(
            T, rhoV, y, m, sigma, epsilon, kij
        )
        K = exp.(clamp.(lnphiL .- lnphiV, -100.0, 100.0))
        raw = x .* K
        S = sum(raw)
        isfinite(S) && S > 0.0 || return nothing
        ynew = raw ./ S

        if maximum(abs.(ynew .- y)) < 2.0e-10
            y = ynew
            rootsV = _density_roots(
                T, P, y, m, sigma, epsilon, kij
            )
            isempty(rootsV) && return nothing

            rhoV = first(rootsV)
            lnphiV = _lnphi(
                T, rhoV, y, m, sigma, epsilon, kij
            )
            K = exp.(clamp.(lnphiL .- lnphiV, -100.0, 100.0))
            S = sum(x .* K)

            return (
                residual=S - 1.0,
                y=y,
                rhoL=rhoL,
                rhoV=rhoV,
                inner_converged=true
            )
        end

        y .= 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)
    end

    return nothing
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, m, sigma, epsilon, kij =
        _validate(T_K, x_liquid, m, sigma_A, epsilon_K, kij)

    length(x) == 2 ||
        throw(ArgumentError(
            "bubble_point requires exactly two components"
        ))

    mm = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(mm) == 2 ||
        throw(DimensionMismatch(
            "molar-mass and composition lengths differ"
        ))
    all(mm .> 0.0) ||
        throw(ArgumentError("molar masses must be positive"))

    pressures = 10.0 .^ collect(range(0.0, 9.0, length=100))
    previous = nothing
    bracket = nothing

    for P in pressures
        current = _bubble_residual(
            T, P, x, m, sigma, epsilon, kij
        )
        if current !== nothing
            if abs(current.residual) < 1.0e-8
                return (
                    P_Pa=P,
                    y_vapor=current.y,
                    rho_liquid_mol_m3=current.rhoL,
                    rho_vapor_mol_m3=current.rhoV,
                    converged=true
                )
            end

            if previous !== nothing &&
               signbit(previous[2].residual) !=
               signbit(current.residual)
                bracket = (
                    previous[1], P, previous[2], current
                )
                break
            end
            previous = (P, current)
        end
    end

    if bracket === nothing
        return (
            P_Pa=NaN,
            y_vapor=copy(x),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    Plo, Phi, vlo, vhi = bracket
    flo = vlo.residual
    best = abs(flo) < abs(vhi.residual) ?
           (Plo, vlo) : (Phi, vhi)

    for _ in 1:70
        Pmid = sqrt(Plo * Phi)
        vmid = _bubble_residual(
            T, Pmid, x, m, sigma, epsilon, kij
        )

        if vmid === nothing
            Pmid = 0.5 * (Plo + Phi)
            vmid = _bubble_residual(
                T, Pmid, x, m, sigma, epsilon, kij
            )
            vmid === nothing && break
        end

        if abs(vmid.residual) < abs(best[2].residual)
            best = (Pmid, vmid)
        end

        if abs(vmid.residual) < 2.0e-8 ||
           abs(Phi - Plo) < 2.0e-8 * Pmid
            return (
                P_Pa=Pmid,
                y_vapor=vmid.y,
                rho_liquid_mol_m3=vmid.rhoL,
                rho_vapor_mol_m3=vmid.rhoV,
                converged=true
            )
        elseif signbit(vmid.residual) == signbit(flo)
            Plo = Pmid
            flo = vmid.residual
        else
            Phi = Pmid
        end
    end

    Pbest, value = best
    ok = abs(value.residual) < 2.0e-6
    return (
        P_Pa=Pbest,
        y_vapor=value.y,
        rho_liquid_mol_m3=value.rhoL,
        rho_vapor_mol_m3=value.rhoV,
        converged=ok
    )
end

end