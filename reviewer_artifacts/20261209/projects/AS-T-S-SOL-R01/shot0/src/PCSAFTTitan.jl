module PCSAFTTitan

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30

# Rows are a0/a1/a2 and b0/b1/b2; columns correspond to powers 0:6.
const A_COEFF = [
     0.9105631445     0.6361281449     2.6861347891   -26.547362491    97.759208784   -159.59154087    91.297774084;
    -0.3084016918     0.1860531159    -2.5030047259    21.419793629   -65.255885330     83.318680481  -33.746922930;
    -0.0906148351     0.4527842806     0.5962700728    -1.7241829131   -4.1302112531    13.776631870   -8.6728470368
]

const B_COEFF = [
     0.7240946941     2.2382791861    -4.0025849485   -21.003576815    26.855641363    206.55133841   -355.60235612;
    -0.5755498075     0.6995095521     3.8925673390   -17.215471648   192.67226447    -161.82646165   -165.20769346;
     0.0976883116    -0.2557574982    -9.1558561530    20.642075974   -38.804430052     93.626774077   -29.666905585
]

function _vector(values, name)
    result = Float64.(collect(values))
    isempty(result) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, result) || throw(ArgumentError("$name must contain finite values"))
    return result
end

function _matrix(values, name)
    result = Matrix{Float64}(values)
    all(isfinite, result) || throw(ArgumentError("$name must contain finite values"))
    return result
end

function _validate_model(T, x_input, m_input, sigma_input, epsilon_input, kij_input;
                         molar_mass_input=nothing, normalized=true)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive and finite"))

    x = _vector(x_input, "x")
    m = _vector(m_input, "m")
    sigma = _vector(sigma_input, "sigma_A")
    epsilon_K = _vector(epsilon_input, "epsilon_K")
    n = length(x)

    n in (1, 2) || throw(ArgumentError("this implementation supports one or two components"))
    length(m) == n || throw(DimensionMismatch("m and x must have the same length"))
    length(sigma) == n || throw(DimensionMismatch("sigma_A and x must have the same length"))
    length(epsilon_K) == n || throw(DimensionMismatch("epsilon_K and x must have the same length"))
    all(v -> v > 0.0, m) || throw(ArgumentError("all segment numbers must be positive"))
    all(v -> v > 0.0, sigma) || throw(ArgumentError("all segment diameters must be positive"))
    all(v -> v > 0.0, epsilon_K) || throw(ArgumentError("all epsilon/k values must be positive"))
    all(v -> v >= 0.0, x) || throw(ArgumentError("mole fractions must be nonnegative"))

    sx = sum(x)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    if normalized
        abs(sx - 1.0) <= 1.0e-8 ||
            throw(ArgumentError("mole fractions must sum to one"))
        x ./= sx
    end

    kij = _matrix(kij_input, "kij")
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be an n by n matrix"))
    maximum(abs, kij .- transpose(kij)) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs, diag_elements(kij)) <= 1.0e-12 ||
        throw(ArgumentError("kij diagonal must be zero"))

    molar_mass = nothing
    if molar_mass_input !== nothing
        molar_mass = _vector(molar_mass_input, "molar_mass_g_mol")
        length(molar_mass) == n ||
            throw(DimensionMismatch("molar_mass_g_mol and x must have the same length"))
        all(v -> v > 0.0, molar_mass) ||
            throw(ArgumentError("all molar masses must be positive"))
    end

    return x, m, sigma, epsilon_K, molar_mass, kij
end

diag_elements(A) = [A[i, i] for i in axes(A, 1)]

function _diameters(T, sigma, epsilon_K)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon_K ./ T))
end

"""
Internal non-associating PC-SAFT calculation at fixed molar density.

`rho_mol` is mol/m^3. Segment diameters are in angstrom internally, so
the molecular number density is converted to molecules/angstrom^3.
The composition is intentionally not normalized here: this permits the
unconstrained composition derivatives required by the residual chemical
potential expression.
"""
function _core(T, rho_mol, x, m, sigma, epsilon_K, kij)
    isfinite(rho_mol) && rho_mol > 0.0 ||
        throw(ArgumentError("molar density must be positive and finite"))

    ncomp = length(x)
    d = _diameters(T, sigma, epsilon_K)
    rho_num = rho_mol * N_A / ANGSTROM3_PER_M3
    mbar = sum(x .* m)
    mbar > 0.0 || throw(DomainError(mbar, "mean segment number must be positive"))

    sums = [sum(x .* m .* (d .^ p)) for p in 0:3]
    zeta = [(pi / 6.0) * rho_num * sums[p + 1] for p in 0:3]
    eta = zeta[4]

    isfinite(eta) && eta > 0.0 && eta < 0.7405 ||
        throw(DomainError(eta, "packing fraction lies outside (0, 0.7405)"))

    om = 1.0 - eta
    z0, z1, z2, z3 = zeta

    Zhs = z3 / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 * z2^3 - z3 * z2^3) / (z0 * om^3)

    gii = Vector{Float64}(undef, ncomp)
    rho_dgii = Vector{Float64}(undef, ncomp)
    for i in 1:ncomp
        q = d[i] / 2.0
        gii[i] = 1.0 / om + q * 3.0 * z2 / om^2 + q^2 * 2.0 * z2^2 / om^3
        rho_dgii[i] = z3 / om^2 +
                       q * (3.0 * z2 / om^2 + 6.0 * z2 * z3 / om^3) +
                       q^2 * (4.0 * z2^2 / om^3 + 6.0 * z2^2 * z3 / om^4)
    end

    Zhc = mbar * Zhs
    for i in 1:ncomp
        Zhc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    C1den = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
            (1.0 - mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            (om^2 * (2.0 - eta)^2)
    C1 = 1.0 / C1den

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
    for j in 1:7
        ai[j] = A_COEFF[1, j] + f1 * A_COEFF[2, j] + f2 * A_COEFF[3, j]
        bi[j] = B_COEFF[1, j] + f1 * B_COEFF[2, j] + f2 * B_COEFF[3, j]
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    for j in 1:7
        p = j - 1
        ep = eta^p
        I1 += ai[j] * ep
        I2 += bi[j] * ep
        d_eta_I1 += ai[j] * j * ep
        d_eta_I2 += bi[j] * j * ep
    end

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:ncomp, j in 1:ncomp
        sigma_ij = 0.5 * (sigma[i] + sigma[j])
        epsilon_ij = sqrt(epsilon_K[i] * epsilon_K[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
        mix1 += weight * epsilon_ij / T
        mix2 += weight * (epsilon_ij / T)^2
    end

    Zdisp = -2.0 * pi * rho_num * d_eta_I1 * mix1 -
            pi * rho_num * mbar *
            (C1 * d_eta_I2 + C2 * eta * I2) * mix2
    Z = 1.0 + Zhc + Zdisp

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs
    for i in 1:ncomp
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * pi * rho_num * I1 * mix1 -
            pi * rho_num * mbar * C1 * I2 * mix2
    ares = ahc + adisp
    pressure = Z * R * T * rho_mol

    return (
        P=pressure,
        Z=Z,
        ares=ares,
        eta=eta,
        rho_num=rho_num,
        ahc=ahc,
        adisp=adisp,
        Zhc=Zhc,
        Zdisp=Zdisp
    )
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon_K)
    d = _diameters(T, sigma, epsilon_K)
    s3 = sum(x .* m .* d.^3)
    rho_num = 6.0 * eta / (pi * s3)
    return rho_num * ANGSTROM3_PER_M3 / N_A
end

function _bisect_density(T, Ptarget, x, m, sigma, epsilon_K, kij, eta_lo, eta_hi)
    flo = _core(T, _rho_from_eta(T, eta_lo, x, m, sigma, epsilon_K),
                x, m, sigma, epsilon_K, kij).P - Ptarget
    fhi = _core(T, _rho_from_eta(T, eta_hi, x, m, sigma, epsilon_K),
                x, m, sigma, epsilon_K, kij).P - Ptarget

    flo == 0.0 && return _rho_from_eta(T, eta_lo, x, m, sigma, epsilon_K)
    fhi == 0.0 && return _rho_from_eta(T, eta_hi, x, m, sigma, epsilon_K)
    flo * fhi <= 0.0 || throw(ArgumentError("density bracket does not contain a root"))

    lo = eta_lo
    hi = eta_hi
    mid = 0.5 * (lo + hi)
    for _ in 1:100
        mid = 0.5 * (lo + hi)
        rho_mid = _rho_from_eta(T, mid, x, m, sigma, epsilon_K)
        fm = _core(T, rho_mid, x, m, sigma, epsilon_K, kij).P - Ptarget
        if abs(fm) <= max(1.0e-9 * Ptarget, 1.0e-4) ||
           abs(hi - lo) <= 2.0e-13 * max(mid, 1.0e-8)
            return rho_mid
        end
        if flo * fm <= 0.0
            hi = mid
            fhi = fm
        else
            lo = mid
            flo = fm
        end
    end
    return _rho_from_eta(T, mid, x, m, sigma, epsilon_K)
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon_K, kij)
    loggrid = 10.0 .^ collect(range(-11.0, -3.0; length=110))
    lineargrid = collect(range(0.00105, 0.739; length=720))
    grid = vcat(loggrid, lineargrid)

    roots = Float64[]
    previous_eta = grid[1]
    previous_rho = _rho_from_eta(T, previous_eta, x, m, sigma, epsilon_K)
    previous_f = _core(T, previous_rho, x, m, sigma, epsilon_K, kij).P - Ptarget

    for index in 2:length(grid)
        eta = grid[index]
        rho = _rho_from_eta(T, eta, x, m, sigma, epsilon_K)
        current_f = _core(T, rho, x, m, sigma, epsilon_K, kij).P - Ptarget

        if isfinite(previous_f) && isfinite(current_f)
            if current_f == 0.0
                push!(roots, rho)
            elseif previous_f * current_f < 0.0
                push!(roots, _bisect_density(
                    T, Ptarget, x, m, sigma, epsilon_K, kij, previous_eta, eta
                ))
            end
        end
        previous_eta = eta
        previous_f = current_f
    end

    sort!(roots)
    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) > 1.0e-7 * max(root, unique_roots[end], 1.0)
            push!(unique_roots, root)
        end
    end
    return unique_roots
end

function _select_density(T, Ptarget, x, m, sigma, epsilon_K, kij, phase)
    roots = _density_roots(T, Ptarget, x, m, sigma, epsilon_K, kij)
    isempty(roots) && return NaN, false

    if phase == "vapor"
        return first(roots), true
    elseif phase == "liquid"
        return last(roots), true
    end

    best_rho = roots[1]
    best_gres = Inf
    for rho in roots
        c = _core(T, rho, x, m, sigma, epsilon_K, kij)
        if c.Z > 0.0
            gres = c.ares + c.Z - 1.0 - log(c.Z)
            if gres < best_gres
                best_gres = gres
                best_rho = rho
            end
        end
    end
    return best_rho, isfinite(best_gres)
end

function _lnphi(T, rho, x, m, sigma, epsilon_K, kij)
    base = _core(T, rho, x, m, sigma, epsilon_K, kij)
    base.Z > 0.0 || throw(DomainError(base.Z, "fugacity requires positive Z"))

    n = length(x)
    derivatives = Vector{Float64}(undef, n)
    for k in 1:n
        h = 2.0e-6 * max(1.0, abs(x[k]))
        xp = copy(x)
        xm = copy(x)
        xp[k] += h
        xm[k] -= h
        ap = _core(T, rho, xp, m, sigma, epsilon_K, kij).ares
        am = _core(T, rho, xm, m, sigma, epsilon_K, kij).ares
        derivatives[k] = (ap - am) / (2.0 * h)
    end

    weighted = sum(x .* derivatives)
    mu_res_RT = base.ares .+ (base.Z - 1.0) .+ derivatives .- weighted
    return mu_res_RT .- log(base.Z)
end

function _caloric_outputs(T, rho, x, m, sigma, epsilon_K, kij)
    center = _core(T, rho, x, m, sigma, epsilon_K, kij)
    hT = max(1.0e-4 * T, 1.0e-3)
    lowerT = T - hT
    lowerT > 0.0 || (lowerT = 0.5 * T)
    upperT = T + hT

    aminus = _core(lowerT, rho, x, m, sigma, epsilon_K, kij).ares
    aplus = _core(upperT, rho, x, m, sigma, epsilon_K, kij).ares
    da_dT = (aplus - aminus) / (upperT - lowerT)

    Ares = R * T * center.ares
    Hres = R * T * (-T * da_dT + center.Z - 1.0)

    # Residual entropy at the specified volume/density, consistent with
    # Ares/(RT) and the supplied Gross-Sadowski thermodynamic convention.
    Sres = -R * (center.ares + T * da_dT)
    return center, Ares, Hres, Sres
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. External units
are K, mol/m^3, Pa, and J/mol; `sigma_A` is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be positive and finite"))
    xx, mm, ss, ee, _, kk = _validate_model(
        T_K, x, m, sigma_A, epsilon_K, kij
    )

    c = _core(Float64(T_K), Float64(rho_mol_m3), xx, mm, ss, ee, kk)
    valid = isfinite(c.P) && isfinite(c.Z) && isfinite(c.ares) && c.P > 0.0
    return (
        P_Pa=c.P,
        Z=c.Z,
        Ares_J_mol=R * Float64(T_K) * c.ares,
        converged=valid
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous one- or two-component PC-SAFT state. `phase` is
`"stable"`, `"vapor"`, or `"liquid"`. The stable root minimizes the
residual Gibbs energy among the positive-pressure density roots.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    isfinite(P_Pa) && P_Pa > 0.0 ||
        throw(ArgumentError("P_Pa must be positive and finite"))
    phase_string = String(phase)
    phase_string in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    xx, mm, ss, ee, masses, kk = _validate_model(
        T_K, x, m, sigma_A, epsilon_K, kij;
        molar_mass_input=molar_mass_g_mol
    )

    rho, solved = _select_density(
        Float64(T_K), Float64(P_Pa), xx, mm, ss, ee, kk, phase_string
    )
    if !solved
        nanvec = fill(NaN, length(xx))
        return (
            rho_mol_m3=NaN,
            rho_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=nanvec,
            phi=nanvec,
            converged=false
        )
    end

    c, Ares, Hres, Sres = _caloric_outputs(
        Float64(T_K), rho, xx, mm, ss, ee, kk
    )
    lnphi = _lnphi(Float64(T_K), rho, xx, mm, ss, ee, kk)
    phi = exp.(lnphi)
    rho_mass = rho * sum(xx .* masses) / 1000.0

    valid = all(isfinite, lnphi) && all(isfinite, phi) &&
            isfinite(Ares) && isfinite(Hres) && isfinite(Sres) &&
            c.Z > 0.0 && abs(c.P / Float64(P_Pa) - 1.0) <= 2.0e-7

    return (
        rho_mol_m3=rho,
        rho_kg_m3=rho_mass,
        Z=c.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=phi,
        converged=valid
    )
end

function _phase_with_fugacity(T, P, composition, m, sigma, epsilon_K, kij, phase)
    rho, ok = _select_density(T, P, composition, m, sigma, epsilon_K, kij, phase)
    ok || throw(ErrorException("no $phase density root"))
    c = _core(T, rho, composition, m, sigma, epsilon_K, kij)
    lnphi = _lnphi(T, rho, composition, m, sigma, epsilon_K, kij)
    return rho, c, lnphi
end

_logistic(v) = v >= 0.0 ? 1.0 / (1.0 + exp(-v)) : exp(v) / (1.0 + exp(v))
_logit(y) = log(y / (1.0 - y))

function _bubble_residual(T, u, v, x, m, sigma, epsilon_K, kij)
    P = exp(u)
    y1 = _logistic(v)
    y = [y1, 1.0 - y1]

    rhoL, cL, lnphiL = _phase_with_fugacity(
        T, P, x, m, sigma, epsilon_K, kij, "liquid"
    )
    rhoV, cV, lnphiV = _phase_with_fugacity(
        T, P, y, m, sigma, epsilon_K, kij, "vapor"
    )

    residual = [
        log(x[1]) + lnphiL[1] - log(y[1]) - lnphiV[1],
        log(x[2]) + lnphiL[2] - log(y[2]) - lnphiV[2]
    ]
    return residual, P, y, rhoL, rhoV, cL, cV
end

function _try_bubble_newton(T, x, m, sigma, epsilon_K, kij, P0, y0)
    u = log(P0)
    v = _logit(clamp(y0, 1.0e-8, 1.0 - 1.0e-8))

    for _ in 1:45
        local r, P, y, rhoL, rhoV, cL, cV
        try
            r, P, y, rhoL, rhoV, cL, cV =
                _bubble_residual(T, u, v, x, m, sigma, epsilon_K, kij)
        catch
            return nothing
        end

        normr = maximum(abs, r)
        if normr < 2.0e-8 && rhoL > 1.05 * rhoV
            return (P=P, y=y, rhoL=rhoL, rhoV=rhoV)
        end

        h = 2.0e-4
        local ru, rv
        try
            ru = _bubble_residual(T, u + h, v, x, m, sigma, epsilon_K, kij)[1]
            rv = _bubble_residual(T, u, v + h, x, m, sigma, epsilon_K, kij)[1]
        catch
            return nothing
        end

        j11 = (ru[1] - r[1]) / h
        j21 = (ru[2] - r[2]) / h
        j12 = (rv[1] - r[1]) / h
        j22 = (rv[2] - r[2]) / h
        determinant = j11 * j22 - j12 * j21

        if !isfinite(determinant) || abs(determinant) < 1.0e-12
            return nothing
        end

        du = (-r[1] * j22 + r[2] * j12) / determinant
        dv = (-j11 * r[2] + j21 * r[1]) / determinant
        du = clamp(du, -2.0, 2.0)
        dv = clamp(dv, -4.0, 4.0)

        accepted = false
        step = 1.0
        for _ in 1:12
            unew = clamp(u + step * du, log(10.0), log(1.0e9))
            vnew = clamp(v + step * dv, -25.0, 25.0)
            try
                rnew = _bubble_residual(
                    T, unew, vnew, x, m, sigma, epsilon_K, kij
                )[1]
                if maximum(abs, rnew) < normr
                    u = unew
                    v = vnew
                    accepted = true
                    break
                end
            catch
            end
            step *= 0.5
        end

        accepted || return nothing
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by enforcing equality of
component fugacities in distinct liquid and vapor density roots.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    x, mm, ss, ee, _, kk = _validate_model(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass_input=molar_mass_g_mol
    )
    length(x) == 2 || throw(ArgumentError("bubble_point requires a binary system"))
    all(v -> v > 0.0, x) ||
        throw(ArgumentError("binary bubble-point mole fractions must be strictly positive"))

    pressure_starts = [
        1.0e3, 3.0e3, 1.0e4, 3.0e4, 1.0e5, 3.0e5,
        1.0e6, 3.0e6, 1.0e7, 3.0e7, 1.0e8
    ]
    vapor_starts = unique([
        clamp(x[1], 1.0e-4, 1.0 - 1.0e-4),
        0.05, 0.2, 0.5, 0.8, 0.95
    ])

    candidates = NamedTuple[]
    for P0 in pressure_starts
        for y0 in vapor_starts
            candidate = _try_bubble_newton(
                Float64(T_K), x, mm, ss, ee, kk, P0, y0
            )
            candidate === nothing || push!(candidates, candidate)
        end
    end

    if isempty(candidates)
        return (
            P_Pa=NaN,
            y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    sort!(candidates; by=c -> c.P)
    best = candidates[1]
    return (
        P_Pa=best.P,
        y_vapor=best.y ./ sum(best.y),
        rho_liquid_mol_m3=best.rhoL,
        rho_vapor_mol_m3=best.rhoV,
        converged=true
    )
end

end