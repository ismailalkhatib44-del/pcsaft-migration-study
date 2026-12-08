module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_AV = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_LIMIT = 0.740499
const CS_STEP = 1.0e-20

# Universal Gross-Sadowski coefficients, Table 1, rows i = 0:6.
const A0 = [
    0.9105631445,
    0.6361281449,
    2.6861347891,
   -26.547362491,
    97.759208784,
   -159.59154087,
    91.297774084,
]
const A1 = [
   -0.3084016918,
    0.1860531159,
   -2.5030047259,
    21.419793629,
   -65.255885330,
    83.318680481,
   -33.746922930,
]
const A2 = [
   -0.0906148351,
    0.4527842806,
    0.5962700728,
   -1.7241829131,
   -4.1302112531,
    13.776631870,
   -8.6728470368,
]
const B0 = [
    0.7240946941,
    2.2382791861,
   -4.0025849485,
   -21.003576815,
    26.855641363,
    206.55133841,
   -355.60235612,
]
const B1 = [
   -0.5755498075,
    0.6995095521,
    3.8925673390,
   -17.215471648,
    192.67226447,
   -161.82646165,
   -165.20769346,
]
const B2 = [
    0.0976883116,
   -0.2557574982,
   -9.1558561530,
    20.642075974,
   -38.804430052,
    93.626774077,
   -29.666905585,
]

function _float_vector(value, name)
    result = try
        Float64.(collect(value))
    catch
        throw(ArgumentError("$name must be a numeric vector"))
    end
    isempty(result) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, result) || throw(ArgumentError("$name must contain only finite values"))
    return result
end

function _prepare(T, x, m, sigma, epsilon, kij;
                  molar_mass=nothing, pressure=nothing, density=nothing)
    T0 = try
        Float64(T)
    catch
        throw(ArgumentError("temperature must be a real scalar"))
    end
    isfinite(T0) && T0 > 0.0 ||
        throw(ArgumentError("T_K must be finite and positive"))

    x0 = _float_vector(x, "x")
    m0 = _float_vector(m, "m")
    sigma0 = _float_vector(sigma, "sigma_A")
    epsilon0 = _float_vector(epsilon, "epsilon_K")
    n = length(x0)
    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(m0) == n || throw(DimensionMismatch("m has the wrong length"))
    length(sigma0) == n || throw(DimensionMismatch("sigma_A has the wrong length"))
    length(epsilon0) == n || throw(DimensionMismatch("epsilon_K has the wrong length"))

    all(v -> v >= 0.0, x0) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(x0)
    sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    x0 ./= sx

    all(v -> v > 0.0, m0) ||
        throw(ArgumentError("all segment numbers must be positive"))
    all(v -> v > 0.0, sigma0) ||
        throw(ArgumentError("all segment diameters must be positive"))
    all(v -> v > 0.0, epsilon0) ||
        throw(ArgumentError("all epsilon_K values must be positive"))

    K = try
        Float64.(kij)
    catch
        throw(ArgumentError("kij must be a numeric matrix"))
    end
    ndims(K) == 2 || throw(DimensionMismatch("kij must be a matrix"))
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-component square matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must contain only finite values"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            abs(K[i, j] - K[j, i]) <=
                1.0e-12 * max(1.0, abs(K[i, j]), abs(K[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            1.0 - K[i, j] > 0.0 ||
                throw(ArgumentError("kij gives a nonpositive unlike energy"))
        end
    end

    M = nothing
    if molar_mass !== nothing
        M = _float_vector(molar_mass, "molar_mass_g_mol")
        length(M) == n ||
            throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
        all(v -> v > 0.0, M) ||
            throw(ArgumentError("all molar masses must be positive"))
    end

    if pressure !== nothing
        p = try
            Float64(pressure)
        catch
            throw(ArgumentError("pressure must be a real scalar"))
        end
        isfinite(p) && p > 0.0 ||
            throw(ArgumentError("P_Pa must be finite and positive"))
    end
    if density !== nothing
        r = try
            Float64(density)
        catch
            throw(ArgumentError("density must be a real scalar"))
        end
        isfinite(r) && r > 0.0 ||
            throw(ArgumentError("rho_mol_m3 must be finite and positive"))
    end

    return (T=T0, x=x0, m=m0, sigma=sigma0, epsilon=epsilon0,
            kij=K, M=M)
end

_diameters(T, sigma, epsilon) =
    [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
     for i in eachindex(sigma)]

function _ares_reduced(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    rho_number = rho_mol_m3 * N_AV / ANGSTROM3_PER_M3

    xi = ntuple(4) do q
        power = q - 1
        (pi / 6.0) * rho_number *
            sum(x[i] * m[i] * d[i]^power for i in eachindex(x))
    end
    xi0, xi1, xi2, eta = xi
    one_minus_eta = 1.0 - eta

    ahs = (
        3.0 * xi1 * xi2 / one_minus_eta +
        xi2^3 / (eta * one_minus_eta^2) +
        (xi2^3 / eta^2 - xi0) * log(one_minus_eta)
    ) / xi0

    mbar = sum(x[i] * m[i] for i in eachindex(x))
    ahc = mbar * ahs
    for i in eachindex(x)
        half_d = d[i] / 2.0
        gii = 1.0 / one_minus_eta +
              half_d * 3.0 * xi2 / one_minus_eta^2 +
              half_d^2 * 2.0 * xi2^2 / one_minus_eta^3
        ahc -= x[i] * (m[i] - 1.0) * log(gii)
    end

    chain1 = (mbar - 1.0) / mbar
    chain2 = (mbar - 1.0) * (mbar - 2.0) / mbar^2
    I1 = zero(T + rho_mol_m3 + mbar)
    I2 = zero(T + rho_mol_m3 + mbar)
    for j in 0:6
        aj = A0[j + 1] + chain1 * A1[j + 1] + chain2 * A2[j + 1]
        bj = B0[j + 1] + chain1 * B1[j + 1] + chain2 * B2[j + 1]
        I1 += aj * eta^j
        I2 += bj * eta^j
    end

    cden = 1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / one_minus_eta^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((1.0 - eta) * (2.0 - eta))^2
    C1 = inv(cden)

    mix1 = zero(T + rho_mol_m3 + mbar)
    mix2 = zero(T + rho_mol_m3 + mbar)
    for i in eachindex(x), j in eachindex(x)
        sigma_ij = (sigma[i] + sigma[j]) / 2.0
        epsilon_ij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
        reduced_energy = epsilon_ij / T
        mix1 += weight * reduced_energy
        mix2 += weight * reduced_energy^2
    end

    adisp = -2.0 * pi * rho_number * I1 * mix1 -
            pi * rho_number * mbar * C1 * I2 * mix2
    return ahc + adisp
end

function _eta_value(T, rho, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    q = (pi / 6.0) * N_AV / ANGSTROM3_PER_M3 *
        sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    return rho * q
end

function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    ares = _ares_reduced(T, rho, x, m, sigma, epsilon, kij)
    h = CS_STEP * max(rho, 1.0)
    da_drho = imag(_ares_reduced(T, complex(rho, h), x, m,
                                sigma, epsilon, kij)) / h
    Z = 1.0 + rho * da_drho
    P = rho * R * T * Z
    return P, Z, ares
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    n = length(x)
    result = Vector{Float64}(undef, n)
    volume = 1.0 / rho
    h = CS_STEP
    for k in 1:n
        amounts = ComplexF64.(x)
        amounts[k] += im * h
        ntotal = sum(amounts)
        xc = amounts ./ ntotal
        rhoc = ntotal / volume
        total_ares = ntotal *
            _ares_reduced(T, rhoc, xc, m, sigma, epsilon, kij)
        mu_res_RT = imag(total_ares) / h
        result[k] = mu_res_RT - log(Z)
    end
    return result
end

function _failed_pressure()
    return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed temperature, composition, and molar
density. External units are K, mol/m^3, Pa, and J/mol; `sigma_A` is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    p = _prepare(T_K, x, m, sigma_A, epsilon_K, kij;
                 density=rho_mol_m3)
    rho = Float64(rho_mol_m3)
    eta = _eta_value(p.T, rho, p.x, p.m, p.sigma, p.epsilon)
    eta > 0.0 && eta < ETA_LIMIT || return _failed_pressure()

    P, Z, ares = _pressure_raw(p.T, rho, p.x, p.m, p.sigma,
                               p.epsilon, p.kij)
    ok = isfinite(P) && isfinite(Z) && isfinite(ares) && Z > 0.0
    ok || return _failed_pressure()
    return (P_Pa=P, Z=Z, Ares_J_mol=R * p.T * ares, converged=true)
end

function _bisect_density(T, target, x, m, sigma, epsilon, kij,
                         lo, hi, flo, fhi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) || return NaN

    for _ in 1:100
        mid = (lo + hi) / 2.0
        Pmid, _, _ = _pressure_raw(T, mid, x, m, sigma, epsilon, kij)
        fmid = Pmid - target
        if !isfinite(fmid)
            return NaN
        end
        if abs(fmid) <= max(1.0e-5, 1.0e-10 * target) ||
           hi - lo <= 1.0e-11 * max(mid, 1.0)
            return mid
        end
        if signbit(fmid) == signbit(flo)
            lo = mid
            flo = fmid
        else
            hi = mid
            fhi = fmid
        end
    end
    return (lo + hi) / 2.0
end

function _add_root!(roots, root)
    isfinite(root) && root > 0.0 || return
    if isempty(roots) ||
       abs(root - roots[end]) > 1.0e-7 * max(root, roots[end], 1.0)
        push!(roots, root)
    end
end

function _density_roots(T, target, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    q = (pi / 6.0) * N_AV / ANGSTROM3_PER_M3 *
        sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    rho_max = ETA_LIMIT / q

    etas = vcat(
        exp.(range(log(1.0e-12), log(ETA_LIMIT), length=360)),
        collect(range(1.0e-4, ETA_LIMIT, length=480)),
    )
    sort!(etas)
    unique!(etas)

    roots = Float64[]
    have_previous = false
    previous_rho = 0.0
    previous_f = 0.0

    for eta in etas
        rho = eta / q
        Pcalc, _, _ = _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
        f = Pcalc - target
        isfinite(f) || continue

        if f == 0.0
            _add_root!(roots, rho)
        elseif have_previous && signbit(f) != signbit(previous_f)
            root = _bisect_density(T, target, x, m, sigma, epsilon,
                                   kij, previous_rho, rho,
                                   previous_f, f)
            _add_root!(roots, root)
        end
        previous_rho = rho
        previous_f = f
        have_previous = true
    end

    sort!(roots)
    filter!(r -> r > 0.0 && r <= rho_max, roots)
    return roots
end

function _failed_state(n)
    nanvec = fill(NaN, n)
    return (
        rho_mol_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=nanvec,
        phi=copy(nanvec),
        converged=false,
    )
end

function _state_at_density(T, rho, x, m, sigma, epsilon, kij, M)
    P, Z, ares = _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    hT = CS_STEP * max(T, 1.0)
    da_dT = imag(_ares_reduced(complex(T, hT), rho, x, m,
                               sigma, epsilon, kij)) / hT

    Ares = R * T * ares
    Hres = R * T * (Z - 1.0) - R * T^2 * da_dT
    # Residual entropy at the evaluated T and density:
    # S^res = -(d A^res/dT)_V,N.
    Sres = -R * (ares + T * da_dT)
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    phi = exp.(clamp.(lnphi, -700.0, 700.0))
    mass_density = M === nothing ? NaN :
        rho * sum(x .* M) / 1000.0
    gres_RT = ares + (Z - 1.0) - log(Z)

    return (
        P_Pa=P,
        rho_mol_m3=rho,
        mass_density_kg_m3=mass_density,
        Z=Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=phi,
        gres_RT=gres_RT,
        converged=all(isfinite, lnphi) &&
                  all(isfinite, (P, rho, Z, Ares, Hres, Sres)) &&
                  Z > 0.0,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous one- or two-component PC-SAFT state. `phase` is
`"vapor"`, `"liquid"`, or `"stable"`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    p = _prepare(T_K, x, m, sigma_A, epsilon_K, kij;
                 molar_mass=molar_mass_g_mol, pressure=P_Pa)
    target = Float64(P_Pa)
    phase_name = lowercase(string(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    roots = _density_roots(p.T, target, p.x, p.m, p.sigma,
                           p.epsilon, p.kij)
    isempty(roots) && return _failed_state(length(p.x))

    chosen = if phase_name == "vapor"
        roots[1]
    elseif phase_name == "liquid"
        roots[end]
    elseif length(roots) == 1
        roots[1]
    else
        # Only the outer roots are mechanically stable when three roots exist.
        candidates = (roots[1], roots[end])
        states = [
            _state_at_density(p.T, r, p.x, p.m, p.sigma,
                              p.epsilon, p.kij, p.M)
            for r in candidates
        ]
        candidates[argmin([s.gres_RT for s in states])]
    end

    state = _state_at_density(p.T, chosen, p.x, p.m, p.sigma,
                              p.epsilon, p.kij, p.M)
    state.converged || return _failed_state(length(p.x))
    return (
        rho_mol_m3=state.rho_mol_m3,
        mass_density_kg_m3=state.mass_density_kg_m3,
        Z=state.Z,
        Ares_J_mol=state.Ares_J_mol,
        Hres_J_mol=state.Hres_J_mol,
        Sres_J_mol_K=state.Sres_J_mol_K,
        lnphi=state.lnphi,
        phi=state.phi,
        converged=true,
    )
end

function _bubble_failure()
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
    )
end

function _bubble_trial(T, pressure, x, m, sigma, epsilon, kij;
                       yseed=nothing)
    liquid_roots = _density_roots(T, pressure, x, m, sigma, epsilon, kij)
    isempty(liquid_roots) && return nothing
    rhoL = liquid_roots[end]
    _, ZL, _ = _pressure_raw(T, rhoL, x, m, sigma, epsilon, kij)
    isfinite(ZL) && ZL > 0.0 || return nothing
    lnphiL = _lnphi(T, rhoL, x, m, sigma, epsilon, kij, ZL)

    y = yseed === nothing ? copy(x) : copy(yseed)
    y .= max.(y, 0.0)
    sum(y) > 0.0 || (y .= 0.5)
    y ./= sum(y)

    for _ in 1:100
        vapor_roots = _density_roots(T, pressure, y, m, sigma,
                                     epsilon, kij)
        isempty(vapor_roots) && return nothing
        rhoV = vapor_roots[1]
        _, ZV, _ = _pressure_raw(T, rhoV, y, m, sigma, epsilon, kij)
        isfinite(ZV) && ZV > 0.0 || return nothing
        lnphiV = _lnphi(T, rhoV, y, m, sigma, epsilon, kij, ZV)

        logK = clamp.(lnphiL .- lnphiV, -100.0, 100.0)
        weights = x .* exp.(logK)
        S = sum(weights)
        isfinite(S) && S > 0.0 || return nothing
        ynew = weights ./ S

        if maximum(abs.(ynew .- y)) < 2.0e-10
            y = ynew
            vapor_roots = _density_roots(T, pressure, y, m, sigma,
                                         epsilon, kij)
            isempty(vapor_roots) && return nothing
            rhoV = vapor_roots[1]
            _, ZV, _ = _pressure_raw(T, rhoV, y, m, sigma,
                                     epsilon, kij)
            isfinite(ZV) && ZV > 0.0 || return nothing
            lnphiV = _lnphi(T, rhoV, y, m, sigma, epsilon, kij, ZV)
            logK = clamp.(lnphiL .- lnphiV, -100.0, 100.0)
            weights = x .* exp.(logK)
            S = sum(weights)
            isfinite(S) && S > 0.0 || return nothing

            if abs(rhoL - rhoV) <=
                   1.0e-8 * max(rhoL, rhoV, 1.0) &&
               maximum(abs.(y .- x)) <= 1.0e-8
                return nothing
            end
            return (f=log(S), y=y, rhoL=rhoL, rhoV=rhoV)
        end

        y .= 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)
    end
    return nothing
end

function _bubble_result(pressure, data)
    return (
        P_Pa=pressure,
        y_vapor=data.y ./ sum(data.y),
        rho_liquid_mol_m3=data.rhoL,
        rho_vapor_mol_m3=data.rhoV,
        converged=true,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equality of component
fugacities. The returned pressure is in Pa and densities are in mol/m^3.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    p = _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                 molar_mass=molar_mass_g_mol)
    length(p.x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    bracket = nothing
    previous = nothing
    yseed = nothing
    pressure_grid = 10.0 .^
        collect(range(-3.0, 11.0, length=84))

    for pressure in pressure_grid
        data = _bubble_trial(p.T, pressure, p.x, p.m, p.sigma,
                             p.epsilon, p.kij; yseed=yseed)
        data === nothing && continue
        yseed = data.y
        if abs(data.f) < 1.0e-8
            return _bubble_result(pressure, data)
        end
        current = (log(pressure), data.f, data)
        if previous !== nothing
            lp0, f0, d0 = previous
            if signbit(f0) != signbit(data.f)
                bracket = (lp0, f0, d0, log(pressure), data.f, data)
                break
            end
        end
        previous = current
    end

    bracket === nothing && return _bubble_failure()
    lo, flo, dlo, hi, fhi, dhi = bracket

    for _ in 1:80
        mid = (lo + hi) / 2.0
        pressure = exp(mid)
        seed = abs(mid - lo) < abs(hi - mid) ? dlo.y : dhi.y
        data = _bubble_trial(p.T, pressure, p.x, p.m, p.sigma,
                             p.epsilon, p.kij; yseed=seed)
        data === nothing && return _bubble_failure()

        if abs(data.f) < 1.0e-8 || hi - lo < 1.0e-10
            return _bubble_result(pressure, data)
        end
        if signbit(data.f) == signbit(flo)
            lo, flo, dlo = mid, data.f, data
        else
            hi, fhi, dhi = mid, data.f, data
        end
    end

    return _bubble_failure()
end

end