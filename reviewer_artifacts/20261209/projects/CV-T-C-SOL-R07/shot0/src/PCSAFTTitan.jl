module PCSAFTTitan

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.74045

# Rows correspond to polynomial powers 0:6; columns to the
# a0/a1/a2 and b0/b1/b2 chain-length coefficients.
const A_COEFF = [
      0.9105631445    -0.3084016918    -0.0906148351
      0.6361281449     0.1860531159     0.4527842806
      2.6861347891    -2.5030047259     0.5962700728
    -26.547362491     21.419793629     -1.7241829131
     97.759208784    -65.255885330     -4.1302112531
   -159.59154087      83.318680481     13.776631870
     91.297774084    -33.746922930     -8.6728470368
]

const B_COEFF = [
      0.7240946941    -0.5755498075     0.0976883116
      2.2382791861     0.6995095521    -0.2557574982
     -4.0025849485     3.8925673390    -9.1558561530
    -21.003576815    -17.215471648     20.642075974
     26.855641363    192.67226447     -38.804430052
    206.55133841    -161.82646165      93.626774077
   -355.60235612    -165.20769346     -29.666905585
]

function _inputs(x, m, sigma_A, epsilon_K, kij;
                 molar_mass_g_mol=nothing, require_binary=false)
    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mv) == n || throw(DimensionMismatch("m must match x"))
    length(sv) == n || throw(DimensionMismatch("sigma_A must match x"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K must match x"))
    require_binary && n != 2 &&
        throw(ArgumentError("bubble_point requires exactly two components"))

    all(isfinite, xv) || throw(ArgumentError("composition must be finite"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition has a nonpositive sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError("segment energies must be positive"))

    K = Matrix{Float64}(kij)
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(K .- transpose(K))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag_values(K))) <= 1.0e-12 ||
        throw(ArgumentError("kij must have a zero diagonal"))

    masses = nothing
    if molar_mass_g_mol !== nothing
        masses = Float64.(collect(molar_mass_g_mol))
        length(masses) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must match x"))
        all(v -> isfinite(v) && v > 0.0, masses) ||
            throw(ArgumentError("molar masses must be positive"))
    end
    return xv, mv, sv, ev, masses, K
end

diag_values(A) = [A[i, i] for i in axes(A, 1)]

"""
Internal non-associating PC-SAFT calculation at fixed molar density.

The density is in mol/m^3, segment diameters are in angstrom, and epsilon
parameters are epsilon/k_B in kelvin. `x` is deliberately not normalized
inside this routine so it can also represent the unconstrained composition
derivatives used in the residual chemical potential.
"""
function _core(T, rho_mol, x, m, sigma, epsilonK, kij)
    ncomp = length(x)
    rho_number = rho_mol * N_A * 1.0e-30  # molecules/angstrom^3
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilonK ./ T))

    s0 = sum(x .* m)
    s1 = sum(x .* m .* d)
    s2 = sum(x .* m .* d.^2)
    s3 = sum(x .* m .* d.^3)
    mbar = s0

    factor = (pi / 6.0) * rho_number
    z0 = factor * s0
    z1 = factor * s1
    z2 = factor * s2
    z3 = factor * s3
    eta = z3

    if !(isfinite(eta) && eta > 0.0 && eta < ETA_MAX &&
         isfinite(mbar) && mbar > 0.0 && z0 > 0.0 && z3 > 0.0)
        return (valid=false, P=NaN, Z=NaN, ares=NaN, eta=eta)
    end

    om = 1.0 - eta
    zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 - eta) * z2^3 / (z0 * om^3)

    gii = Vector{Float64}(undef, ncomp)
    rhodg = Vector{Float64}(undef, ncomp)
    for i in 1:ncomp
        q = d[i] / 2.0
        gii[i] = 1.0 / om + q * 3.0 * z2 / om^2 +
                 q^2 * 2.0 * z2^2 / om^3
        rhodg[i] = eta / om^2 +
                   q * (3.0 * z2 / om^2 + 6.0 * z2 * eta / om^3) +
                   q^2 * (4.0 * z2^2 / om^3 +
                          6.0 * z2^2 * eta / om^4)
    end

    zhc = mbar * zhs
    for i in 1:ncomp
        zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    c1den = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
            (1.0 - mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            (om^2 * (2.0 - eta)^2)
    c1 = 1.0 / c1den

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    chain1 = (mbar - 1.0) / mbar
    chain2 = chain1 * (mbar - 2.0) / mbar
    ai = A_COEFF[:, 1] .+ chain1 .* A_COEFF[:, 2] .+
         chain2 .* A_COEFF[:, 3]
    bi = B_COEFF[:, 1] .+ chain1 .* B_COEFF[:, 2] .+
         chain2 .* B_COEFF[:, 3]

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    power = 1.0
    for j in 0:6
        I1 += ai[j + 1] * power
        I2 += bi[j + 1] * power
        d_eta_I1 += ai[j + 1] * (j + 1.0) * power
        d_eta_I2 += bi[j + 1] * (j + 1.0) * power
        power *= eta
    end

    e1 = 0.0
    e2 = 0.0
    for i in 1:ncomp, j in 1:ncomp
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilonK[i] * epsilonK[j]) * (1.0 - kij[i, j])
        common = x[i] * x[j] * m[i] * m[j] * sij^3
        reduced_e = eij / T
        e1 += common * reduced_e
        e2 += common * reduced_e^2
    end

    zdisp = -2.0 * pi * rho_number * d_eta_I1 * e1 -
            pi * rho_number * mbar *
            (c1 * d_eta_I2 + c2 * eta * I2) * e2
    Z = 1.0 + zhc + zdisp
    P = Z * R * T * rho_mol

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * log1p(-z3)
    ) / z0

    ahc = mbar * ahs
    for i in 1:ncomp
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * pi * rho_number * I1 * e1 -
            pi * rho_number * mbar * c1 * I2 * e2
    ares = ahc + adisp

    valid = isfinite(P) && isfinite(Z) && isfinite(ares)
    return (valid=valid, P=P, Z=Z, ares=ares, eta=eta)
end

function _rho_from_eta(T, eta, x, m, sigma, epsilonK)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilonK ./ T))
    s3 = sum(x .* m .* d.^3)
    rho_number = 6.0 * eta / (pi * s3)
    return rho_number / (N_A * 1.0e-30)
end

function _pressure_eta(T, eta, x, m, sigma, epsilonK, kij)
    rho = _rho_from_eta(T, eta, x, m, sigma, epsilonK)
    c = _core(T, rho, x, m, sigma, epsilonK, kij)
    return c.valid ? c.P : NaN
end

function _bisect_eta(T, Ptarget, lo, hi, x, m, sigma, epsilonK, kij)
    flo = _pressure_eta(T, lo, x, m, sigma, epsilonK, kij) - Ptarget
    fhi = _pressure_eta(T, hi, x, m, sigma, epsilonK, kij) - Ptarget
    if !isfinite(flo) || !isfinite(fhi) || signbit(flo) == signbit(fhi)
        return NaN
    end
    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _pressure_eta(T, mid, x, m, sigma, epsilonK, kij) - Ptarget
        if !isfinite(fm)
            hi = mid
            continue
        end
        if abs(fm) <= max(1.0e-9 * Ptarget, 1.0e-5)
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
        if abs(hi - lo) <= 2.0e-13 * max(mid, 1.0e-8)
            return 0.5 * (lo + hi)
        end
    end
    return 0.5 * (lo + hi)
end

function _density_roots(T, Ptarget, x, m, sigma, epsilonK, kij)
    grid = vcat(
        collect(10.0 .^ range(-16.0, -2.0, length=150)),
        collect(range(0.01005, ETA_MAX - 1.0e-6, length=500))
    )

    roots_eta = Float64[]
    ep = grid[1]
    gp = _pressure_eta(T, ep, x, m, sigma, epsilonK, kij) - Ptarget

    for q in 2:length(grid)
        ec = grid[q]
        gc = _pressure_eta(T, ec, x, m, sigma, epsilonK, kij) - Ptarget
        if isfinite(gp) && isfinite(gc)
            if gc == 0.0
                push!(roots_eta, ec)
            elseif gp == 0.0
                push!(roots_eta, ep)
            elseif signbit(gp) != signbit(gc)
                r = _bisect_eta(T, Ptarget, ep, ec,
                                x, m, sigma, epsilonK, kij)
                isfinite(r) && push!(roots_eta, r)
            end
        end
        ep, gp = ec, gc
    end

    sort!(roots_eta)
    unique_eta = Float64[]
    for e in roots_eta
        if isempty(unique_eta) ||
           abs(e - unique_eta[end]) > 1.0e-8 * max(e, 1.0e-6)
            push!(unique_eta, e)
        end
    end

    candidates = NamedTuple[]
    for e in unique_eta
        rho = _rho_from_eta(T, e, x, m, sigma, epsilonK)
        c = _core(T, rho, x, m, sigma, epsilonK, kij)
        c.valid || continue

        h = max(1.0e-7, e * 1.0e-5)
        elo = max(e - h, e * 0.5)
        ehi = min(e + h, ETA_MAX - 2.0e-7)
        plo = _pressure_eta(T, elo, x, m, sigma, epsilonK, kij)
        phi = _pressure_eta(T, ehi, x, m, sigma, epsilonK, kij)
        stable = isfinite(plo) && isfinite(phi) && phi > plo
        push!(candidates, (eta=e, rho=rho, core=c, mechanical=stable))
    end

    stable = [v for v in candidates if v.mechanical]
    return isempty(stable) ? candidates : stable
end

function _select_root(T, P, x, m, sigma, epsilonK, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilonK, kij)
    isempty(roots) && return nothing

    if phase == "vapor"
        return roots[1]
    elseif phase == "liquid"
        return roots[end]
    else
        best = roots[1]
        bestg = Inf
        for r in roots
            Z = r.core.Z
            if Z > 0.0
                gres = r.core.ares + Z - 1.0 - log(Z)
                if gres < bestg
                    bestg = gres
                    best = r
                end
            end
        end
        return best
    end
end

function _lnphi(T, rho, x, m, sigma, epsilonK, kij, base)
    n = length(x)
    deriv = zeros(n)
    for k in 1:n
        h = 1.0e-6 * max(1.0, abs(x[k]))
        xp = copy(x)
        xm = copy(x)
        xp[k] += h
        xm[k] -= h
        ap = _core(T, rho, xp, m, sigma, epsilonK, kij)
        am = _core(T, rho, xm, m, sigma, epsilonK, kij)
        if !(ap.valid && am.valid)
            return fill(NaN, n)
        end
        deriv[k] = (ap.ares - am.ares) / (2.0 * h)
    end

    correction = sum(x .* deriv)
    mu_res = base.ares .+ (base.Z - 1.0) .+ deriv .- correction
    return mu_res .- log(base.Z)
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
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. External units are
kelvin, mol/m^3, pascal, and J/mol; `sigma_A` is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive"))
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be positive"))

    xv, mv, sv, ev, _, K = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _core(T, rho, xv, mv, sv, ev, K)
    if !c.valid || !(c.Z > 0.0)
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    end
    return (
        P_Pa=c.P,
        Z=c.Z,
        Ares_J_mol=R * T * c.ares,
        converged=true
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`. For multiple mechanically stable density roots,
the stable root minimizes residual Gibbs energy; explicit vapor and liquid
requests select the lowest and highest roots respectively.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive"))
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be positive"))

    phase_name = lowercase(string(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    xv, mv, sv, ev, masses, K =
        _inputs(x, m, sigma_A, epsilon_K, kij;
                molar_mass_g_mol=molar_mass_g_mol)

    root = _select_root(T, P, xv, mv, sv, ev, K, phase_name)
    root === nothing && return _failed_state(length(xv))
    c = root.core
    c.Z > 0.0 || return _failed_state(length(xv))

    rho = root.rho
    lnphi = _lnphi(T, rho, xv, mv, sv, ev, K, c)
    all(isfinite, lnphi) || return _failed_state(length(xv))

    hT = max(1.0e-4, T * 1.0e-4)
    cm = _core(T - hT, rho, xv, mv, sv, ev, K)
    cp = _core(T + hT, rho, xv, mv, sv, ev, K)
    (cm.valid && cp.valid) || return _failed_state(length(xv))
    da_dT = (cp.ares - cm.ares) / (2.0 * hT)

    Ares = R * T * c.ares
    Hres = R * T * (-T * da_dT + c.Z - 1.0)
    Sres = R * (-T * da_dT - c.ares + log(c.Z))
    mean_mass_kg_mol = sum(xv .* masses) / 1000.0

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * mean_mass_kg_mol,
        Z=c.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=exp.(lnphi),
        converged=true
    )
end

function _phase_fugacity(T, P, composition, m, sigma, epsilonK, kij, phase)
    root = _select_root(T, P, composition, m, sigma, epsilonK, kij, phase)
    root === nothing && return nothing
    root.core.Z > 0.0 || return nothing
    lp = _lnphi(T, root.rho, composition, m, sigma, epsilonK,
                kij, root.core)
    all(isfinite, lp) || return nothing
    return (rho=root.rho, lnphi=lp)
end

function _bubble_at_pressure(T, P, x, y_initial, m, sigma, epsilonK, kij)
    liquid = _phase_fugacity(T, P, x, m, sigma, epsilonK, kij, "liquid")
    liquid === nothing && return nothing

    y = max.(Float64.(y_initial), 1.0e-14)
    y ./= sum(y)
    converged = false

    for _ in 1:80
        vapor = _phase_fugacity(T, P, y, m, sigma, epsilonK, kij, "vapor")
        vapor === nothing && return nothing
        liquid.rho > vapor.rho * (1.0 + 1.0e-4) || return nothing

        lw = log.(x) .+ liquid.lnphi .- vapor.lnphi
        shift = maximum(lw)
        weights = exp.(lw .- shift)
        ynew = weights ./ sum(weights)
        err = maximum(abs.(log.(ynew ./ y)))
        y = 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)
        if err < 2.0e-9
            converged = true
            break
        end
    end
    converged || return nothing

    vapor = _phase_fugacity(T, P, y, m, sigma, epsilonK, kij, "vapor")
    vapor === nothing && return nothing
    liquid.rho > vapor.rho * (1.0 + 1.0e-4) || return nothing

    lw = log.(x) .+ liquid.lnphi .- vapor.lnphi
    shift = maximum(lw)
    weights = exp.(lw .- shift)
    logS = shift + log(sum(weights))
    yfinal = weights ./ sum(weights)

    vapor_final =
        _phase_fugacity(T, P, yfinal, m, sigma, epsilonK, kij, "vapor")
    vapor_final === nothing && return nothing

    return (
        residual=logS,
        y=yfinal,
        rhoL=liquid.rho,
        rhoV=vapor_final.rho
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

Calculate an isothermal binary bubble point by equality of component
fugacities. Both liquid mole fractions must be strictly positive.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive"))

    x, mv, sv, ev, _, K =
        _inputs(x_liquid, m, sigma_A, epsilon_K, kij;
                molar_mass_g_mol=molar_mass_g_mol,
                require_binary=true)
    all(v -> v > 0.0, x) ||
        throw(ArgumentError("binary bubble-point mole fractions must be positive"))

    pressures = collect(10.0 .^ range(0.0, 9.0, length=82))
    previous = nothing
    yguess = copy(x)
    best = nothing
    bestabs = Inf

    for P in pressures
        current = _bubble_at_pressure(T, P, x, yguess, mv, sv, ev, K)
        current === nothing && continue
        yguess = current.y

        ar = abs(current.residual)
        if ar < bestabs
            bestabs = ar
            best = (P=P, result=current)
        end
        if ar < 2.0e-8
            return (
                P_Pa=P,
                y_vapor=current.y,
                rho_liquid_mol_m3=current.rhoL,
                rho_vapor_mol_m3=current.rhoV,
                converged=true
            )
        end

        if previous !== nothing &&
           signbit(previous.result.residual) != signbit(current.residual)
            loP = previous.P
            hiP = P
            lo = previous.result
            hi = current

            finalP = sqrt(loP * hiP)
            final = current
            for _ in 1:70
                midP = sqrt(loP * hiP)
                midguess = 0.5 .* (lo.y .+ hi.y)
                mid = _bubble_at_pressure(T, midP, x, midguess,
                                          mv, sv, ev, K)
                if mid === nothing
                    midP = 0.5 * (loP + hiP)
                    mid = _bubble_at_pressure(T, midP, x, midguess,
                                              mv, sv, ev, K)
                    mid === nothing && return _failed_bubble()
                end
                finalP, final = midP, mid
                if abs(mid.residual) < 2.0e-9 ||
                   abs(log(hiP / loP)) < 2.0e-10
                    break
                end
                if signbit(mid.residual) == signbit(lo.residual)
                    loP, lo = midP, mid
                else
                    hiP, hi = midP, mid
                end
            end

            return (
                P_Pa=finalP,
                y_vapor=final.y,
                rho_liquid_mol_m3=final.rhoL,
                rho_vapor_mol_m3=final.rhoV,
                converged=abs(final.residual) < 2.0e-7
            )
        end
        previous = (P=P, result=current)
    end

    return _failed_bubble()
end

end