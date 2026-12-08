module PCSAFTModern

export evaluate_state, evaluate_pressure, bubble_point, R_GAS, AVOGADRO

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const MAX_PACKING_FRACTION = 0.7404

# Rows correspond to polynomial powers 0:6; columns correspond to
# the 0, 1, and 2 chain-length coefficients of Gross and Sadowski.
const ACOEFF = [
      0.9105631445    -0.3084016918    -0.0906148351;
      0.6361281449     0.1860531159     0.4527842806;
      2.6861347891    -2.5030047259     0.5962700728;
    -26.547362491     21.419793629     -1.7241829131;
     97.759208784    -65.255885330     -4.1302112531;
   -159.59154087      83.318680481     13.776631870;
     91.297774084    -33.746922930     -8.6728470368
]

const BCOEFF = [
      0.7240946941    -0.5755498075     0.0976883116;
      2.2382791861     0.6995095521    -0.2557574982;
     -4.0025849485     3.8925673390    -9.1558561530;
    -21.003576815    -17.215471648     20.642075974;
     26.855641363    192.67226447     -38.804430052;
    206.55133841    -161.82646165      93.626774077;
   -355.60235612    -165.20769346     -29.666905585
]

_asfloatvector(v) = Float64.(collect(v))

function _validate_inputs(T, x, m, sigma, epsilon, kij;
                          pressure=nothing, density=nothing,
                          molar_mass=nothing, binary=false)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = _asfloatvector(x)
    mv = _asfloatvector(m)
    sv = _asfloatvector(sigma)
    ev = _asfloatvector(epsilon)
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    binary && n != 2 &&
        throw(ArgumentError("bubble_point requires exactly two components"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))

    all(isfinite, xv) && all(z -> z >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition sum must be positive"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    all(isfinite, mv) && all(z -> z > 0.0, mv) ||
        throw(ArgumentError("segment numbers m must be finite and positive"))
    all(isfinite, sv) && all(z -> z > 0.0, sv) ||
        throw(ArgumentError("segment diameters must be finite and positive"))
    all(isfinite, ev) && all(z -> z > 0.0, ev) ||
        throw(ArgumentError("epsilon_K values must be finite and positive"))

    kv = Matrix{Float64}(kij)
    size(kv) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    all(isfinite, kv) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    if pressure !== nothing
        isfinite(pressure) && pressure > 0.0 ||
            throw(ArgumentError("pressure must be finite and positive"))
    end
    if density !== nothing
        isfinite(density) && density > 0.0 ||
            throw(ArgumentError("molar density must be finite and positive"))
    end

    mm = nothing
    if molar_mass !== nothing
        mm = _asfloatvector(molar_mass)
        length(mm) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must have length n"))
        all(isfinite, mm) && all(z -> z > 0.0, mm) ||
            throw(ArgumentError("molar masses must be finite and positive"))
    end

    return xv, mv, sv, ev, mm, kv
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _packing_data(T, rho_mol, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    rho_number_A3 = rho_mol * AVOGADRO / ANGSTROM3_PER_M3
    sums = ntuple(p -> sum(x .* m .* (d .^ (p - 1))), 4)
    zeta = (pi / 6.0) .* rho_number_A3 .* collect(sums)
    return d, rho_number_A3, zeta
end

"""
Internal non-associating PC-SAFT calculation at fixed temperature and
molar density. `ares` is the dimensionless residual Helmholtz energy
Ares/(nRT).
"""
function _eos(T, rho_mol, x, m, sigma, epsilon, kij)
    d, rho, zeta = _packing_data(T, rho_mol, x, m, sigma, epsilon)
    z0, z1, z2, eta = zeta

    if !(rho_mol > 0.0 && eta > 0.0 && eta < 0.999 &&
         all(isfinite, zeta))
        return (Z=NaN, ares=NaN, eta=eta)
    end

    om = 1.0 - eta
    mbar = sum(x .* m)

    Zhs = eta / om +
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

    Zhc = mbar * Zhs
    for i in eachindex(x)
        Zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    fchain = (mbar - 1.0) / mbar
    fchain2 = fchain * (mbar - 2.0) / mbar
    ai = ACOEFF[:, 1] .+ fchain .* ACOEFF[:, 2] .+
         fchain2 .* ACOEFF[:, 3]
    bi = BCOEFF[:, 1] .+ fchain .* BCOEFF[:, 2] .+
         fchain2 .* BCOEFF[:, 3]

    I1 = 0.0
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0
    for row in 1:7
        p = row - 1
        ep = eta^p
        I1 += ai[row] * ep
        I2 += bi[row] * ep
        detaI1 += ai[row] * (p + 1.0) * ep
        detaI2 += bi[row] * (p + 1.0) * ep
    end

    C1den = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
            (1.0 - mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            (om^2 * (2.0 - eta)^2)
    C1 = inv(C1den)

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    moment1 = 0.0
    moment2 = 0.0
    for i in eachindex(x), j in eachindex(x)
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        reduced_epsilon = epsilonij / T
        moment1 += weight * reduced_epsilon
        moment2 += weight * reduced_epsilon^2
    end

    Zdisp = -2.0 * pi * rho * detaI1 * moment1 -
            pi * rho * mbar *
            (C1 * detaI2 + C2 * eta * I2) * moment2
    Z = 1.0 + Zhc + Zdisp

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log1p(-eta)
    ) / z0

    ahc = mbar * ahs
    for i in eachindex(x)
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * pi * rho * I1 * moment1 -
            pi * rho * mbar * C1 * I2 * moment2
    ares = ahc + adisp

    return (Z=Z, ares=ares, eta=eta)
end

function _composition_derivatives(T, rho, x, m, sigma, epsilon, kij)
    derivatives = similar(x)
    for k in eachindex(x)
        h = 1.0e-6 * (1.0 + abs(x[k]))
        xp = copy(x)
        xm = copy(x)
        xp[k] += h
        xm[k] -= h
        ap = _eos(T, rho, xp, m, sigma, epsilon, kij).ares
        am = _eos(T, rho, xm, m, sigma, epsilon, kij).ares
        derivatives[k] = (ap - am) / (2.0 * h)
    end
    return derivatives
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-4, 1.0e-5 * T)
    ap = _eos(T + h, rho, x, m, sigma, epsilon, kij).ares
    am = _eos(T - h, rho, x, m, sigma, epsilon, kij).ares
    return (ap - am) / (2.0 * h)
end

function _state_at_density(T, rho, x, m, sigma, epsilon, kij)
    eos = _eos(T, rho, x, m, sigma, epsilon, kij)
    Z = eos.Z
    ares = eos.ares

    if !(isfinite(Z) && isfinite(ares) && Z > 0.0)
        return (
            rho_mol_m3=rho, Z=Z, Ares_J_mol=NaN,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            lnphi=fill(NaN, length(x)), phi=fill(NaN, length(x)),
            converged=false
        )
    end

    dax = _composition_derivatives(T, rho, x, m, sigma, epsilon, kij)
    projection = sum(x .* dax)
    mu_res_RT = ares .+ (Z - 1.0) .+ dax .- projection
    lnphi = mu_res_RT .- log(Z)

    da_dT = _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    Ares = R_GAS * T * ares
    Hres = R_GAS * T * (-T * da_dT + Z - 1.0)
    Sres = -R_GAS * (ares + T * da_dT)

    good = isfinite(Ares) && isfinite(Hres) && isfinite(Sres) &&
           all(isfinite, lnphi)
    return (
        rho_mol_m3=rho,
        Z=Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=exp.(lnphi),
        converged=good
    )
end

function _eta_scale(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    s3 = sum(x .* m .* d.^3)
    return (pi / 6.0) * AVOGADRO * 1.0e-30 * s3
end

function _pressure_from_eta(T, eta, x, m, sigma, epsilon, kij, scale)
    rho = eta / scale
    eos = _eos(T, rho, x, m, sigma, epsilon, kij)
    return eos.Z * R_GAS * T * rho, rho, eos
end

function _bisect_eta(T, target, lo, hi, x, m, sigma, epsilon, kij, scale)
    flo = _pressure_from_eta(T, lo, x, m, sigma, epsilon, kij, scale)[1] - target
    fhi = _pressure_from_eta(T, hi, x, m, sigma, epsilon, kij, scale)[1] - target
    if !(isfinite(flo) && isfinite(fhi) && flo * fhi <= 0.0)
        return NaN
    end

    mid = 0.5 * (lo + hi)
    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _pressure_from_eta(T, mid, x, m, sigma, epsilon, kij, scale)[1] - target
        if !isfinite(fm)
            hi = mid
            continue
        end
        if abs(fm) <= max(1.0e-5, 1.0e-10 * target) ||
           abs(hi - lo) <= 1.0e-12 * max(mid, 1.0e-8)
            return mid
        end
        if flo * fm <= 0.0
            hi = mid
            fhi = fm
        else
            lo = mid
            flo = fm
        end
    end
    return mid
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    scale = _eta_scale(T, x, m, sigma, epsilon)
    loggrid = exp.(range(log(1.0e-12), log(0.03), length=260))
    lineargrid = collect(range(0.0301, MAX_PACKING_FRACTION, length=500))
    grid = vcat(loggrid, lineargrid)

    roots_eta = Float64[]
    previous_eta = grid[1]
    previous_f = _pressure_from_eta(
        T, previous_eta, x, m, sigma, epsilon, kij, scale
    )[1] - P

    for index in 2:length(grid)
        eta = grid[index]
        f = _pressure_from_eta(T, eta, x, m, sigma, epsilon, kij, scale)[1] - P
        if isfinite(previous_f) && isfinite(f)
            if f == 0.0
                push!(roots_eta, eta)
            elseif previous_f == 0.0
                push!(roots_eta, previous_eta)
            elseif signbit(previous_f) != signbit(f)
                root = _bisect_eta(
                    T, P, previous_eta, eta,
                    x, m, sigma, epsilon, kij, scale
                )
                isfinite(root) && push!(roots_eta, root)
            end
        end
        previous_eta = eta
        previous_f = f
    end

    sort!(roots_eta)
    unique_eta = Float64[]
    for eta in roots_eta
        if isempty(unique_eta) ||
           abs(eta - unique_eta[end]) > 1.0e-8 * max(eta, 1.0e-8)
            push!(unique_eta, eta)
        end
    end
    return unique_eta ./ scale
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false

    if phase == "vapor"
        return first(roots), true
    elseif phase == "liquid"
        return last(roots), true
    end

    candidates = length(roots) == 1 ? roots : [first(roots), last(roots)]
    best_density = candidates[1]
    best_gres = Inf
    for rho in candidates
        eos = _eos(T, rho, x, m, sigma, epsilon, kij)
        if isfinite(eos.Z) && eos.Z > 0.0 && isfinite(eos.ares)
            gres = eos.ares + eos.Z - 1.0 - log(eos.Z)
            if gres < best_gres
                best_gres = gres
                best_density = rho
            end
        end
    end
    return best_density, isfinite(best_gres)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. External units are
kelvin, mol/m³, pascal, and joule/mol; `sigma_A` is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    xv, mv, sv, ev, _, kv = _validate_inputs(
        T_K, x, m, sigma_A, epsilon_K, kij; density=rho_mol_m3
    )
    eos = _eos(
        Float64(T_K), Float64(rho_mol_m3), xv, mv, sv, ev, kv
    )
    P = eos.Z * R_GAS * Float64(T_K) * Float64(rho_mol_m3)
    good = isfinite(P) && P > 0.0 && isfinite(eos.Z) &&
           isfinite(eos.ares) && eos.Z > 0.0
    return (
        P_Pa=P,
        Z=eos.Z,
        Ares_J_mol=R_GAS * Float64(T_K) * eos.ares,
        converged=good
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    xv, mv, sv, ev, mm, kv = _validate_inputs(
        T_K, x, m, sigma_A, epsilon_K, kij;
        pressure=P_Pa, molar_mass=molar_mass_g_mol
    )

    T = Float64(T_K)
    P = Float64(P_Pa)
    rho, found = _select_density(T, P, xv, mv, sv, ev, kv, ph)

    if !found
        return (
            rho_mol_m3=NaN,
            mass_density_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=fill(NaN, length(xv)),
            phi=fill(NaN, length(xv)),
            phase=ph,
            converged=false
        )
    end

    state = _state_at_density(T, rho, xv, mv, sv, ev, kv)
    mean_molar_mass_kg_mol = sum(xv .* mm) / 1000.0
    return (
        rho_mol_m3=state.rho_mol_m3,
        mass_density_kg_m3=state.rho_mol_m3 * mean_molar_mass_kg_mol,
        Z=state.Z,
        Ares_J_mol=state.Ares_J_mol,
        Hres_J_mol=state.Hres_J_mol,
        Sres_J_mol_K=state.Sres_J_mol_K,
        lnphi=state.lnphi,
        phi=state.phi,
        phase=ph,
        converged=state.converged
    )
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij, y_initial)
    liquid_roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    length(liquid_roots) >= 2 || return nothing
    rhoL = last(liquid_roots)
    stateL = _state_at_density(T, rhoL, x, m, sigma, epsilon, kij)
    stateL.converged || return nothing

    y = clamp.(copy(y_initial), 1.0e-12, 1.0)
    y ./= sum(y)
    rhoV = NaN
    S = NaN
    converged_y = false

    for _ in 1:60
        vapor_roots = _density_roots(T, P, y, m, sigma, epsilon, kij)
        isempty(vapor_roots) && return nothing
        rhoV = first(vapor_roots)
        rhoL / rhoV > 1.00001 || return nothing

        stateV = _state_at_density(T, rhoV, y, m, sigma, epsilon, kij)
        stateV.converged || return nothing

        logK = clamp.(stateL.lnphi .- stateV.lnphi, -80.0, 80.0)
        K = exp.(logK)
        unnormalized = x .* K
        S = sum(unnormalized)
        isfinite(S) && S > 0.0 || return nothing
        calculated = unnormalized ./ S
        calculated = clamp.(calculated, 1.0e-12, 1.0)
        calculated ./= sum(calculated)

        error = maximum(abs.(calculated .- y))
        y .= 0.5 .* y .+ 0.5 .* calculated
        y ./= sum(y)
        if error < 1.0e-10
            converged_y = true
            break
        end
    end

    converged_y || return nothing

    vapor_roots = _density_roots(T, P, y, m, sigma, epsilon, kij)
    isempty(vapor_roots) && return nothing
    rhoV = first(vapor_roots)
    stateV = _state_at_density(T, rhoV, y, m, sigma, epsilon, kij)
    stateV.converged || return nothing

    K = exp.(clamp.(stateL.lnphi .- stateV.lnphi, -80.0, 80.0))
    S = sum(x .* K)
    return (
        residual=S - 1.0,
        y=y,
        rhoL=rhoL,
        rhoV=rhoV
    )
end

function _bubble_failure()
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

Calculate an isothermal binary bubble point from equality of component
fugacities. The molar masses are validated for interface consistency but do
not enter the molar PC-SAFT equations.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    x, mv, sv, ev, _, kv = _validate_inputs(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol, binary=true
    )
    all(z -> z > 0.0, x) ||
        throw(ArgumentError("binary bubble-point mole fractions must be positive"))

    T = Float64(T_K)
    pressure_grid = exp.(range(log(1.0), log(1.0e9), length=110))
    yguess = copy(x)
    previous = nothing
    best = nothing
    bracket = nothing

    for P in pressure_grid
        result = _bubble_residual(T, P, x, mv, sv, ev, kv, yguess)
        result === nothing && continue
        yguess = result.y

        if best === nothing || abs(result.residual) < abs(best.result.residual)
            best = (P=P, result=result)
        end

        if previous !== nothing &&
           previous.result.residual * result.residual <= 0.0
            bracket = (low=previous, high=(P=P, result=result))
            break
        end
        previous = (P=P, result=result)
    end

    if bracket === nothing
        if best !== nothing && abs(best.result.residual) < 1.0e-6
            r = best.result
            return (
                P_Pa=best.P,
                y_vapor=r.y ./ sum(r.y),
                rho_liquid_mol_m3=r.rhoL,
                rho_vapor_mol_m3=r.rhoV,
                converged=true
            )
        end
        return _bubble_failure()
    end

    lo = bracket.low
    hi = bracket.high
    final = abs(lo.result.residual) < abs(hi.result.residual) ? lo : hi

    for _ in 1:70
        Pmid = sqrt(lo.P * hi.P)
        y0 = 0.5 .* (lo.result.y .+ hi.result.y)
        y0 ./= sum(y0)
        midresult = _bubble_residual(T, Pmid, x, mv, sv, ev, kv, y0)
        midresult === nothing && break
        mid = (P=Pmid, result=midresult)

        if abs(midresult.residual) < abs(final.result.residual)
            final = mid
        end
        if abs(midresult.residual) < 1.0e-9 ||
           abs(log(hi.P / lo.P)) < 1.0e-10
            final = mid
            break
        end

        if lo.result.residual * midresult.residual <= 0.0
            hi = mid
        else
            lo = mid
        end
    end

    r = final.result
    successful = abs(r.residual) < 1.0e-7 &&
                 isfinite(final.P) && final.P > 0.0 &&
                 all(isfinite, r.y) &&
                 isfinite(r.rhoL) && isfinite(r.rhoV)

    return (
        P_Pa=final.P,
        y_vapor=r.y ./ sum(r.y),
        rho_liquid_mol_m3=r.rhoL,
        rho_vapor_mol_m3=r.rhoV,
        converged=successful
    )
end

end