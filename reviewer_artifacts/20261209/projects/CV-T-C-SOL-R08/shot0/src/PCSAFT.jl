module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.7404

# Rows are a0/a1/a2 and b0/b1/b2; columns correspond to i = 0:6.
const ACOEF = [
     0.9105631445     0.6361281449     2.6861347891   -26.547362491    97.759208784   -159.59154087     91.297774084;
    -0.3084016918     0.1860531159    -2.5030047259    21.419793629   -65.255885330     83.318680481   -33.746922930;
    -0.0906148351     0.4527842806     0.5962700728    -1.7241829131   -4.1302112531    13.776631870    -8.6728470368
]

const BCOEF = [
     0.7240946941     2.2382791861    -4.0025849485   -21.003576815    26.855641363    206.55133841   -355.60235612;
    -0.5755498075     0.6995095521     3.8925673390   -17.215471648   192.67226447    -161.82646165   -165.20769346;
     0.0976883116    -0.2557574982    -9.1558561530    20.642075974   -38.804430052     93.626774077   -29.666905585
]

function _vectors(x, m, sigma_A, epsilon_K)
    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    return xv, mv, sv, ev
end

function _validate(T, x, m, sigma_A, epsilon_K, kij; pressure=nothing,
                   molar_mass=nothing, binary=false)
    isfinite(T) && T > 0 || throw(ArgumentError("temperature must be finite and positive"))
    pressure === nothing ||
        (isfinite(pressure) && pressure > 0 ||
         throw(ArgumentError("pressure must be finite and positive")))

    xv, mv, sv, ev = _vectors(x, m, sigma_A, epsilon_K)
    n = length(xv)
    (n == 1 || n == 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    binary && n != 2 &&
        throw(ArgumentError("bubble_point requires exactly two components"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))
    all(isfinite, xv) && all(v -> v >= 0, xv) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    abs(sum(xv) - 1.0) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    all(v -> isfinite(v) && v > 0, mv) ||
        throw(ArgumentError("segment numbers must be finite and positive"))
    all(v -> isfinite(v) && v > 0, sv) ||
        throw(ArgumentError("segment diameters must be finite and positive"))
    all(v -> isfinite(v) && v > 0, ev) ||
        throw(ArgumentError("epsilon/k values must be finite and positive"))

    K = Float64.(Matrix(kij))
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(K[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in i+1:n
            abs(K[i, j] - K[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    masses = nothing
    if molar_mass !== nothing
        masses = Float64.(collect(molar_mass))
        length(masses) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must have length n"))
        all(v -> isfinite(v) && v > 0, masses) ||
            throw(ArgumentError("molar masses must be finite and positive"))
    end
    return xv, mv, sv, ev, K, masses
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _chain_coefficients(mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    a = Vector{Float64}(undef, 7)
    b = similar(a)
    for q in 1:7
        a[q] = ACOEF[1, q] + f1 * ACOEF[2, q] + f2 * ACOEF[3, q]
        b[q] = BCOEF[1, q] + f1 * BCOEF[2, q] + f2 * BCOEF[3, q]
    end
    return a, b
end

"""
Return dimensionless residual Helmholtz energy and compressibility data.

`rho_mol` is molecular amount density in mol/m^3. The composition is deliberately
not normalized inside this function because unconstrained composition derivatives
are required for residual chemical potentials.
"""
function _eos_raw(T, rho_mol, x, m, sigma, epsilon, kij)
    n = length(x)
    rhoN = rho_mol * N_A * 1e-30             # molecules / angstrom^3
    d = _diameters(T, sigma, epsilon)
    mbar = sum(x .* m)

    sums = Vector{Float64}(undef, 4)
    for p in 0:3
        sums[p + 1] = sum(x .* m .* (d .^ p))
    end
    zeta = (pi / 6.0) .* rhoN .* sums
    z0, z1, z2, z3 = zeta
    om = 1.0 - z3

    if !(rho_mol > 0 && z0 > 0 && z3 > 0 && z3 < 1 && om > 0)
        return (a=NaN, Z=NaN, eta=z3, rhoN=rhoN)
    end

    gii = Vector{Float64}(undef, n)
    rhodg = similar(gii)
    for i in 1:n
        q = d[i] / 2.0
        gii[i] = 1.0 / om + q * 3.0 * z2 / om^2 +
                 q^2 * 2.0 * z2^2 / om^3
        rhodg[i] = z3 / om^2 +
                   q * (3.0 * z2 / om^2 + 6.0 * z2 * z3 / om^3) +
                   q^2 * (4.0 * z2^2 / om^3 +
                          6.0 * z2^2 * z3 / om^4)
    end

    Zhs = z3 / om + 3.0 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3.0 - z3) / (z0 * om^3)
    Zhc = mbar * Zhs
    for i in 1:n
        Zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    C1den = 1.0 +
            mbar * (8.0 * z3 - 2.0 * z3^2) / om^4 +
            (1.0 - mbar) *
            (20.0 * z3 - 27.0 * z3^2 + 12.0 * z3^3 - 2.0 * z3^4) /
            (om^2 * (2.0 - z3)^2)
    C1 = 1.0 / C1den
    C2 = -C1^2 * (
        mbar * (-4.0 * z3^2 + 20.0 * z3 + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * z3^3 + 12.0 * z3^2 - 48.0 * z3 + 40.0) /
        (om^3 * (2.0 - z3)^3)
    )

    ai, bi = _chain_coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    for q in 0:6
        ep = z3^q
        I1 += ai[q + 1] * ep
        I2 += bi[q + 1] * ep
        d_eta_I1 += ai[q + 1] * (q + 1.0) * ep
        d_eta_I2 += bi[q + 1] * (q + 1.0) * ep
    end

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        mix1 += weight * epsilonij / T
        mix2 += weight * (epsilonij / T)^2
    end

    Zdisp = -2.0 * pi * rhoN * d_eta_I1 * mix1 -
            pi * rhoN * mbar *
            (C1 * d_eta_I2 + C2 * z3 * I2) * mix2
    Z = 1.0 + Zhc + Zdisp

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs
    for i in 1:n
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end
    adisp = -2.0 * pi * rhoN * I1 * mix1 -
            pi * rhoN * mbar * C1 * I2 * mix2
    return (a=ahc + adisp, Z=Z, eta=z3, rhoN=rhoN)
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    s3 = sum(x .* m .* d.^3)
    rhoN = 6.0 * eta / (pi * s3)
    return rhoN * 1e30 / N_A
end

function _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    e = _eos_raw(T, rho, x, m, sigma, epsilon, kij)
    return e.Z * R * T * rho
end

function _bisect_eta(T, P, lo, hi, flo, fhi, x, m, sigma, epsilon, kij)
    a = lo
    b = hi
    fa = flo
    for _ in 1:100
        c = 0.5 * (a + b)
        fc = _pressure_at_eta(T, c, x, m, sigma, epsilon, kij) - P
        if !isfinite(fc)
            b = c
            continue
        end
        if abs(fc) <= max(1e-8 * P, 1e-4) || abs(b - a) <= 1e-12
            return c
        end
        if signbit(fa) != signbit(fc)
            b = c
        else
            a = c
            fa = fc
        end
    end
    return 0.5 * (a + b)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    grid = vcat(
        collect(10.0 .^ range(-12.0, -2.0, length=100)),
        collect(range(0.0101, ETA_MAX, length=500))
    )
    roots_eta = Float64[]
    ep = grid[1]
    fp = _pressure_at_eta(T, ep, x, m, sigma, epsilon, kij) - P

    for q in 2:length(grid)
        ec = grid[q]
        fc = _pressure_at_eta(T, ec, x, m, sigma, epsilon, kij) - P
        if isfinite(fp) && isfinite(fc)
            if fp == 0.0
                push!(roots_eta, ep)
            elseif fc == 0.0
                push!(roots_eta, ec)
            elseif signbit(fp) != signbit(fc)
                push!(roots_eta,
                      _bisect_eta(T, P, ep, ec, fp, fc,
                                  x, m, sigma, epsilon, kij))
            end
        end
        ep = ec
        fp = fc
    end

    sort!(roots_eta)
    dedup = Float64[]
    for eta in roots_eta
        if isempty(dedup) || abs(eta - dedup[end]) > 1e-8 * max(eta, 1e-8)
            push!(dedup, eta)
        end
    end
    return [_rho_from_eta(T, eta, x, m, sigma, epsilon) for eta in dedup]
end

function _choose_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    elseif phase == "stable"
        best_rho = first(roots)
        best_g = Inf
        for rho in roots
            e = _eos_raw(T, rho, x, m, sigma, epsilon, kij)
            if isfinite(e.a) && isfinite(e.Z) && e.Z > 0
                gres = e.a + e.Z - 1.0 - log(e.Z)
                if gres < best_g
                    best_g = gres
                    best_rho = rho
                end
            end
        end
        return best_rho
    end
    throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
end

function _composition_derivatives(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    deriv = Vector{Float64}(undef, n)
    base = _eos_raw(T, rho, x, m, sigma, epsilon, kij).a
    h = 2e-6
    for k in 1:n
        xp = copy(x)
        if x[k] > h
            xm = copy(x)
            xp[k] += h
            xm[k] -= h
            ap = _eos_raw(T, rho, xp, m, sigma, epsilon, kij).a
            am = _eos_raw(T, rho, xm, m, sigma, epsilon, kij).a
            deriv[k] = (ap - am) / (2.0 * h)
        else
            xp[k] += h
            ap = _eos_raw(T, rho, xp, m, sigma, epsilon, kij).a
            deriv[k] = (ap - base) / h
        end
    end
    return deriv
end

function _state_at_density(T, rho, x, m, sigma, epsilon, kij)
    e = _eos_raw(T, rho, x, m, sigma, epsilon, kij)
    if !(isfinite(e.a) && isfinite(e.Z) && e.Z > 0)
        return nothing
    end

    hT = max(1e-4, 1e-5 * T)
    ap = _eos_raw(T + hT, rho, x, m, sigma, epsilon, kij).a
    am = _eos_raw(T - hT, rho, x, m, sigma, epsilon, kij).a
    da_dT = (ap - am) / (2.0 * hT)

    d_adx = _composition_derivatives(T, rho, x, m, sigma, epsilon, kij)
    correction = sum(x .* d_adx)
    mu_res_RT = e.a .+ (e.Z - 1.0) .+ d_adx .- correction
    lnphi = mu_res_RT .- log(e.Z)

    Ares = R * T * e.a
    Hres = R * T * (-T * da_dT + e.Z - 1.0)
    # Residual entropy at the same T and molar volume, consistent with
    # Ures = Ares + T*Sres and the supplied public reference convention.
    Sres = -R * (e.a + T * da_dT)
    Pcalc = e.Z * R * T * rho

    return (
        rho_mol_m3=rho,
        P_Pa=Pcalc,
        Z=e.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=exp.(clamp.(lnphi, -700.0, 700.0)),
        eta=e.eta
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. SI units are used
except for `sigma_A`, which is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0 ||
        throw(ArgumentError("molar density must be finite and positive"))
    xv, mv, sv, ev, K, _ =
        _validate(T_K, x, m, sigma_A, epsilon_K, kij)

    e = _eos_raw(Float64(T_K), Float64(rho_mol_m3), xv, mv, sv, ev, K)
    ok = isfinite(e.a) && isfinite(e.Z) && e.Z > 0 &&
         e.eta > 0 && e.eta <= ETA_MAX
    if !ok
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    end
    P = e.Z * R * Float64(T_K) * Float64(rho_mol_m3)
    return (
        P_Pa=P,
        Z=e.Z,
        Ares_J_mol=R * Float64(T_K) * e.a,
        converged=isfinite(P) && P > 0
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the PC-SAFT density equation and return the requested homogeneous root.
`phase` is `"stable"`, `"vapor"`, or `"liquid"`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    xv, mv, sv, ev, K, masses =
        _validate(T_K, x, m, sigma_A, epsilon_K, kij;
                  pressure=P_Pa, molar_mass=molar_mass_g_mol)
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    T = Float64(T_K)
    P = Float64(P_Pa)
    rho = _choose_density(T, P, xv, mv, sv, ev, K, ph)
    if rho === nothing
        n = length(xv)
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

    st = _state_at_density(T, rho, xv, mv, sv, ev, K)
    if st === nothing
        n = length(xv)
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

    mean_mass_kg_mol = sum(xv .* masses) * 1e-3
    relerr = abs(st.P_Pa - P) / P
    return (
        rho_mol_m3=st.rho_mol_m3,
        rho_mass_kg_m3=st.rho_mol_m3 * mean_mass_kg_mol,
        Z=st.Z,
        Ares_J_mol=st.Ares_J_mol,
        Hres_J_mol=st.Hres_J_mol,
        Sres_J_mol_K=st.Sres_J_mol_K,
        lnphi=st.lnphi,
        phi=st.phi,
        converged=isfinite(relerr) && relerr <= 2e-7
    )
end

function _phase_state(T, P, x, m, sigma, epsilon, kij, phase)
    rho = _choose_density(T, P, x, m, sigma, epsilon, kij, phase)
    rho === nothing && return nothing
    return _state_at_density(T, rho, x, m, sigma, epsilon, kij)
end

# At a trial pressure, solve y_i proportional to x_i*phi_i^L/phi_i^V.
function _bubble_residual(T, P, x, m, sigma, epsilon, kij; y0=nothing)
    liquid = _phase_state(T, P, x, m, sigma, epsilon, kij, "liquid")
    liquid === nothing && return nothing
    y = y0 === nothing ? copy(x) : copy(y0)
    y .= max.(y, 1e-14)
    y ./= sum(y)

    residual = NaN
    vapor = nothing
    inner_ok = false
    for _ in 1:100
        vapor = _phase_state(T, P, y, m, sigma, epsilon, kij, "vapor")
        vapor === nothing && return nothing
        lnK = clamp.(liquid.lnphi .- vapor.lnphi, -60.0, 60.0)
        Kval = exp.(lnK)
        S = sum(x .* Kval)
        isfinite(S) && S > 0 || return nothing
        ynew = x .* Kval ./ S
        residual = S - 1.0
        if maximum(abs.(ynew .- y)) < 2e-10
            y = ynew
            inner_ok = true
            break
        end
        y .= 0.45 .* y .+ 0.55 .* ynew
        y ./= sum(y)
    end

    vapor = _phase_state(T, P, y, m, sigma, epsilon, kij, "vapor")
    vapor === nothing && return nothing
    liquid.rho_mol_m3 > 1.02 * vapor.rho_mol_m3 || return nothing
    return (
        f=residual,
        y=y ./ sum(y),
        liquid=liquid,
        vapor=vapor,
        inner_converged=inner_ok
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equality of component
fugacities. The pressure is returned in Pa and densities in mol/m^3.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    x, mv, sv, ev, K, _ =
        _validate(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                  molar_mass=molar_mass_g_mol, binary=true)
    all(v -> v > 0, x) ||
        throw(ArgumentError("binary bubble_point requires positive mole fractions"))

    T = Float64(T_K)
    pressures = collect(10.0 .^ range(-2.0, 10.0, length=121))
    samples = Tuple{Float64,Float64,Any}[]
    best = nothing
    bestabs = Inf
    yguess = copy(x)

    for P in pressures
        r = _bubble_residual(T, P, x, mv, sv, ev, K; y0=yguess)
        if r !== nothing && isfinite(r.f)
            push!(samples, (P, r.f, r))
            yguess = r.y
            if abs(r.f) < bestabs
                bestabs = abs(r.f)
                best = (P, r)
            end
        end
    end

    bracket = nothing
    for q in 2:length(samples)
        P1, f1, _ = samples[q - 1]
        P2, f2, _ = samples[q]
        if signbit(f1) != signbit(f2) || f1 == 0.0 || f2 == 0.0
            bracket = (P1, P2, f1, f2)
            break
        end
    end

    if bracket === nothing
        if best !== nothing && bestabs < 2e-6
            P, r = best
            return (
                P_Pa=P,
                y_vapor=r.y,
                rho_liquid_mol_m3=r.liquid.rho_mol_m3,
                rho_vapor_mol_m3=r.vapor.rho_mol_m3,
                converged=r.inner_converged
            )
        end
        return (
            P_Pa=NaN,
            y_vapor=copy(x),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    Plo, Phi, flo, fhi = bracket
    final = nothing
    for _ in 1:90
        Pmid = sqrt(Plo * Phi)
        r = _bubble_residual(T, Pmid, x, mv, sv, ev, K)
        if r === nothing
            Pmid = 0.5 * (Plo + Phi)
            r = _bubble_residual(T, Pmid, x, mv, sv, ev, K)
            r === nothing && break
        end
        final = (Pmid, r)
        if abs(r.f) < 2e-9 || abs(log(Phi / Plo)) < 2e-9
            break
        end
        if signbit(flo) != signbit(r.f)
            Phi = Pmid
            fhi = r.f
        else
            Plo = Pmid
            flo = r.f
        end
    end

    if final === nothing
        return (
            P_Pa=NaN,
            y_vapor=copy(x),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    P, r = final
    converged = r.inner_converged && abs(r.f) < 2e-6 &&
                isfinite(P) && P > 0
    return (
        P_Pa=P,
        y_vapor=r.y ./ sum(r.y),
        rho_liquid_mol_m3=r.liquid.rho_mol_m3,
        rho_vapor_mol_m3=r.vapor.rho_mol_m3,
        converged=converged
    )
end

end # module