module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_LIMIT = 0.74045

# Rows contain a0i, a1i, a2i; columns correspond to i = 0:6.
const A_COEFF = [
     0.9105631445    0.6361281449    2.6861347891   -26.547362491    97.759208784   -159.59154087    91.297774084;
    -0.3084016918    0.1860531159   -2.5030047259    21.419793629   -65.255885330     83.318680481  -33.746922930;
    -0.0906148351    0.4527842806    0.5962700728    -1.7241829131   -4.1302112531    13.776631870   -8.6728470368
]

# Rows contain b0i, b1i, b2i; columns correspond to i = 0:6.
const B_COEFF = [
     0.7240946941    2.2382791861   -4.0025849485   -21.003576815    26.855641363    206.55133841   -355.60235612;
    -0.5755498075    0.6995095521    3.8925673390   -17.215471648   192.67226447    -161.82646165   -165.20769346;
     0.0976883116   -0.2557574982   -9.1558561530    20.642075974   -38.804430052     93.626774077   -29.666905585
]

function _validated_inputs(T, x, m, sigma, epsilon, kij)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))

    all(isfinite, xv) && all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    all(isfinite, mv) && all(v -> v > 0.0, mv) ||
        throw(ArgumentError("segment numbers m must be finite and positive"))
    all(isfinite, sv) && all(v -> v > 0.0, sv) ||
        throw(ArgumentError("segment diameters sigma_A must be finite and positive"))
    all(isfinite, ev) && all(v -> v > 0.0, ev) ||
        throw(ArgumentError("epsilon_K values must be finite and positive"))

    kv = Float64.(Matrix(kij))
    all(isfinite, kv) || throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return T, xv, mv, sv, ev, kv
end

function _validate_molar_mass(mm, n)
    v = Float64.(collect(mm))
    length(v) == n ||
        throw(DimensionMismatch("molar_mass_g_mol must have one value per component"))
    all(isfinite, v) && all(z -> z > 0.0, v) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    return v
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _eta_density_factor(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    s3 = sum(x .* m .* d.^3)
    return 6.0 / (pi * N_A * 1.0e-30 * s3)
end

"""
Internal non-associating PC-SAFT calculation at fixed molar density.

Density is in mol/m^3. Segment diameters are in angstrom and epsilon values
are epsilon/k_B in kelvin. The dimensionless residual Helmholtz energy is
returned as `ares`.
"""
function _core(T, rho_mol, x, m, sigma_pure, epsilon_pure, kij)
    if !(isfinite(rho_mol) && rho_mol > 0.0)
        return nothing
    end

    ncomp = length(x)
    d = _diameters(T, sigma_pure, epsilon_pure)
    rhoN = rho_mol * N_A * 1.0e-30  # molecules / angstrom^3
    mbar = sum(x .* m)

    z0 = (pi / 6.0) * rhoN * sum(x .* m)
    z1 = (pi / 6.0) * rhoN * sum(x .* m .* d)
    z2 = (pi / 6.0) * rhoN * sum(x .* m .* d.^2)
    z3 = (pi / 6.0) * rhoN * sum(x .* m .* d.^3)
    eta = z3

    if !(isfinite(eta) && eta > 0.0 && eta < ETA_LIMIT)
        return nothing
    end

    om = 1.0 - eta

    Zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 - eta) * z2^3 / (z0 * om^3)

    gii = similar(x)
    rho_dgii = similar(x)
    for i in eachindex(x)
        q = d[i] / 2.0
        gii[i] = 1.0 / om +
                 q * 3.0 * z2 / om^2 +
                 q^2 * 2.0 * z2^2 / om^3
        rho_dgii[i] = eta / om^2 +
                       q * (3.0 * z2 / om^2 +
                            6.0 * z2 * eta / om^3) +
                       q^2 * (4.0 * z2^2 / om^3 +
                              6.0 * z2^2 * eta / om^4)
    end

    Zhc = mbar * Zhs
    for i in eachindex(x)
        Zhc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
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

    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    ai = Vector{Float64}(undef, 7)
    bi = Vector{Float64}(undef, 7)
    for j in 1:7
        ai[j] = A_COEFF[1, j] + f1 * A_COEFF[2, j] + f2 * A_COEFF[3, j]
        bi[j] = B_COEFF[1, j] + f1 * B_COEFF[2, j] + f2 * B_COEFF[3, j]
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    eta_power = 1.0
    for j in 1:7
        order = j - 1
        I1 += ai[j] * eta_power
        I2 += bi[j] * eta_power
        d_eta_I1 += ai[j] * j * eta_power
        d_eta_I2 += bi[j] * j * eta_power
        eta_power *= eta
    end

    s1 = 0.0
    s2 = 0.0
    for i in 1:ncomp
        for j in 1:ncomp
            sij = 0.5 * (sigma_pure[i] + sigma_pure[j])
            eij = sqrt(epsilon_pure[i] * epsilon_pure[j]) * (1.0 - kij[i, j])
            weight = x[i] * x[j] * m[i] * m[j] * sij^3
            s1 += weight * eij / T
            s2 += weight * (eij / T)^2
        end
    end

    Zdisp = -2.0 * pi * rhoN * d_eta_I1 * s1 -
            pi * rhoN * mbar *
            (C1 * d_eta_I2 + C2 * eta * I2) * s2

    Z = 1.0 + Zhc + Zdisp
    P = Z * R * T * rho_mol

    # Gross and Sadowski (2001), eqs. A.4, A.6, and A.10.
    ahs = 3.0 * z1 * z2 / (z0 * om) +
          z2^3 / (z0 * eta * om^2) +
          (z2^3 / (z0 * eta^2) - 1.0) * log1p(-eta)

    ahc = mbar * ahs
    for i in eachindex(x)
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * pi * rhoN * I1 * s1 -
            pi * rhoN * mbar * C1 * I2 * s2
    ares = ahc + adisp

    ok = isfinite(P) && isfinite(Z) && isfinite(ares)
    return (
        P=P,
        Z=Z,
        ares=ares,
        eta=eta,
        ahc=ahc,
        adisp=adisp,
        Zhc=Zhc,
        Zdisp=Zdisp,
        converged=ok
    )
end

function _pressure_at_eta(T, eta, targetP, x, m, sigma, epsilon, kij)
    factor = _eta_density_factor(T, x, m, sigma, epsilon)
    rho = eta * factor
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    c === nothing && return NaN
    return c.P - targetP
end

function _bisect_eta(T, targetP, x, m, sigma, epsilon, kij, lo, hi)
    flo = _pressure_at_eta(T, lo, targetP, x, m, sigma, epsilon, kij)
    fhi = _pressure_at_eta(T, hi, targetP, x, m, sigma, epsilon, kij)
    if !(isfinite(flo) && isfinite(fhi)) || flo * fhi > 0.0
        return nothing
    end

    for _ in 1:110
        mid = 0.5 * (lo + hi)
        fm = _pressure_at_eta(T, mid, targetP, x, m, sigma, epsilon, kij)
        isfinite(fm) || return nothing

        if abs(fm) <= max(1.0e-8 * targetP, 1.0e-5) ||
           (hi - lo) <= 2.0e-12 * max(mid, 1.0e-8)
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
    return 0.5 * (lo + hi)
end

function _density_root(T, P, x, m, sigma, epsilon, kij, branch)
    factor = _eta_density_factor(T, x, m, sigma, epsilon)

    if branch === :vapor
        previous_eta = 1.0e-14
        previous_f = _pressure_at_eta(
            T, previous_eta, P, x, m, sigma, epsilon, kij
        )
        eta = previous_eta
        while eta < ETA_LIMIT
            eta = min(eta * 1.32, ETA_LIMIT - 1.0e-8)
            f = _pressure_at_eta(T, eta, P, x, m, sigma, epsilon, kij)
            if isfinite(previous_f) && isfinite(f) && previous_f * f <= 0.0
                root = _bisect_eta(
                    T, P, x, m, sigma, epsilon, kij, previous_eta, eta
                )
                return root === nothing ? nothing : root * factor
            end
            eta >= ETA_LIMIT - 1.0e-8 && break
            previous_eta = eta
            previous_f = f
        end
    elseif branch === :liquid
        previous_eta = ETA_LIMIT - 1.0e-8
        previous_f = _pressure_at_eta(
            T, previous_eta, P, x, m, sigma, epsilon, kij
        )
        eta = previous_eta
        while eta > 1.0e-14
            eta = max(eta / 1.08, 1.0e-14)
            f = _pressure_at_eta(T, eta, P, x, m, sigma, epsilon, kij)
            if isfinite(previous_f) && isfinite(f) && previous_f * f <= 0.0
                root = _bisect_eta(
                    T, P, x, m, sigma, epsilon, kij, eta, previous_eta
                )
                return root === nothing ? nothing : root * factor
            end
            eta <= 1.0e-14 && break
            previous_eta = eta
            previous_f = f
        end
    else
        throw(ArgumentError("unknown density branch"))
    end

    return nothing
end

function _failed_state(n)
    return (
        rho_mol_m3=NaN,
        rho_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        converged=false
    )
end

function _dimensionless_extensive_ares(T, volume, amounts, m, sigma, epsilon, kij)
    nt = sum(amounts)
    nt > 0.0 || return NaN
    xx = amounts ./ nt
    rho = nt / volume
    c = _core(T, rho, xx, m, sigma, epsilon, kij)
    c === nothing && return NaN
    return nt * c.ares
end

function _chemical_potentials(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    volume = 1.0 / rho
    base_amounts = copy(x)
    base = _dimensionless_extensive_ares(
        T, volume, base_amounts, m, sigma, epsilon, kij
    )
    mu = Vector{Float64}(undef, n)

    for k in 1:n
        h = 1.0e-6
        if base_amounts[k] > 2.0h
            np = copy(base_amounts)
            nm = copy(base_amounts)
            np[k] += h
            nm[k] -= h
            fp = _dimensionless_extensive_ares(
                T, volume, np, m, sigma, epsilon, kij
            )
            fm = _dimensionless_extensive_ares(
                T, volume, nm, m, sigma, epsilon, kij
            )
            mu[k] = (fp - fm) / (2.0h)
        else
            n1 = copy(base_amounts)
            n2 = copy(base_amounts)
            n1[k] += h
            n2[k] += 2.0h
            f1 = _dimensionless_extensive_ares(
                T, volume, n1, m, sigma, epsilon, kij
            )
            f2 = _dimensionless_extensive_ares(
                T, volume, n2, m, sigma, epsilon, kij
            )
            mu[k] = (-3.0 * base + 4.0 * f1 - f2) / (2.0h)
        end
    end
    return mu
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-3, 1.0e-4 * T)
    Tlo = T - h
    Tlo > 0.0 || (Tlo = 0.5 * T)
    Thi = T + h
    clo = _core(Tlo, rho, x, m, sigma, epsilon, kij)
    chi = _core(Thi, rho, x, m, sigma, epsilon, kij)
    if clo === nothing || chi === nothing
        return NaN
    end
    return (chi.ares - clo.ares) / (Thi - Tlo)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed temperature and molar density.
External units are K, mol/m^3, Pa, and J/mol. `sigma_A` is in angstrom and
`epsilon_K` is epsilon/k_B in kelvin.
"""
function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T, xv, mv, sv, ev, kv =
        _validated_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    c = _core(T, rho, xv, mv, sv, ev, kv)
    if c === nothing
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            converged=false
        )
    end

    return (
        P_Pa=c.P,
        Z=c.Z,
        Ares_J_mol=R * T * c.ares,
        converged=c.converged
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the PC-SAFT density at specified temperature, pressure, and composition.
`phase` is `"vapor"`, `"liquid"`, or `"stable"`. The stable selection compares
the residual Gibbs energy when distinct vapor and liquid roots exist.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T, xv, mv, sv, ev, kv =
        _validated_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    mm = _validate_molar_mass(molar_mass_g_mol, length(xv))
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    rho_v = _density_root(T, P, xv, mv, sv, ev, kv, :vapor)
    rho_l = _density_root(T, P, xv, mv, sv, ev, kv, :liquid)

    rho = nothing
    if phase_name == "vapor"
        rho = rho_v
    elseif phase_name == "liquid"
        rho = rho_l
    else
        if rho_v === nothing
            rho = rho_l
        elseif rho_l === nothing
            rho = rho_v
        elseif abs(rho_l - rho_v) <= 1.0e-7 * max(rho_l, rho_v)
            rho = rho_v
        else
            cv = _core(T, rho_v, xv, mv, sv, ev, kv)
            cl = _core(T, rho_l, xv, mv, sv, ev, kv)
            if cv === nothing
                rho = rho_l
            elseif cl === nothing
                rho = rho_v
            else
                gv = cv.ares + cv.Z - 1.0 - log(cv.Z)
                gl = cl.ares + cl.Z - 1.0 - log(cl.Z)
                rho = gl < gv ? rho_l : rho_v
            end
        end
    end

    rho === nothing && return _failed_state(length(xv))
    c = _core(T, rho, xv, mv, sv, ev, kv)
    c === nothing && return _failed_state(length(xv))
    c.Z > 0.0 || return _failed_state(length(xv))

    da_dT = _temperature_derivative(T, rho, xv, mv, sv, ev, kv)
    mu_res_RT = _chemical_potentials(T, rho, xv, mv, sv, ev, kv)
    lnphi = mu_res_RT .- log(c.Z)
    phi = exp.(lnphi)

    ares_J = R * T * c.ares
    hres_J = R * T * (-T * da_dT + c.Z - 1.0)
    # This is the residual molar entropy at the same T and molar volume,
    # consistent with Ares = Ures - T*Sres and the supplied reference data.
    sres_JK = -R * (c.ares + T * da_dT)
    mean_mm_kg_mol = sum(xv .* mm) / 1000.0

    ok = c.converged && isfinite(da_dT) &&
         all(isfinite, lnphi) && all(isfinite, phi)

    return (
        rho_mol_m3=rho,
        rho_kg_m3=rho * mean_mm_kg_mol,
        Z=c.Z,
        Ares_J_mol=ares_J,
        Hres_J_mol=hres_J,
        Sres_J_mol_K=sres_JK,
        lnphi=lnphi,
        phi=phi,
        converged=ok
    )
end

function _bubble_objective(
    T, P, x, m, sigma, epsilon, mm, kij, yseed
)
    y = max.(Float64.(yseed), 1.0e-14)
    y ./= sum(y)
    last_liq = nothing
    last_vap = nothing
    last_f = NaN

    for _ in 1:60
        liq = evaluate_state(
            T, P, x, m, sigma, epsilon, mm, kij, "liquid"
        )
        vap = evaluate_state(
            T, P, y, m, sigma, epsilon, mm, kij, "vapor"
        )
        if !liq.converged || !vap.converged
            return nothing
        end

        # A two-phase bubble calculation requires distinguishable roots.
        if liq.rho_mol_m3 <= 1.02 * vap.rho_mol_m3
            return nothing
        end

        K = liq.phi ./ vap.phi
        if !all(isfinite, K) || any(v -> v <= 0.0, K)
            return nothing
        end
        s = sum(x .* K)
        isfinite(s) && s > 0.0 || return nothing

        ynew = max.(x .* K ./ s, 1.0e-14)
        ynew ./= sum(ynew)
        error = maximum(abs.(log.(ynew ./ y)))
        y .= 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)

        last_liq = liq
        last_vap = vap
        last_f = log(s)
        if error < 2.0e-9
            # Refresh the vapor state at the returned composition.
            vap = evaluate_state(
                T, P, ynew, m, sigma, epsilon, mm, kij, "vapor"
            )
            vap.converged || return nothing
            return (
                f=last_f,
                y=ynew,
                liquid=liq,
                vapor=vap
            )
        end
    end

    if last_liq === nothing || last_vap === nothing
        return nothing
    end
    return (
        f=last_f,
        y=y,
        liquid=last_liq,
        vapor=last_vap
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
fugacities. The returned vapor composition is normalized. Failure to locate
a distinct two-phase solution is reported with `converged=false`.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T, x, mv, sv, ev, kv =
        _validated_inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    mm = _validate_molar_mass(molar_mass_g_mol, 2)

    sigma_scale_m = minimum(sv) * 1.0e-10
    pressure_scale = R * T / (N_A * sigma_scale_m^3)
    Pmin = max(1.0e-2, pressure_scale * 1.0e-9)
    Pmax = max(Pmin * 10.0, pressure_scale * 20.0)

    log_grid = range(log(Pmin), log(Pmax), length=90)
    yseed = max.(copy(x), 1.0e-8)
    yseed ./= sum(yseed)

    previous = nothing
    bracket = nothing

    for lp in log_grid
        P = exp(lp)
        current = _bubble_objective(
            T, P, x, mv, sv, ev, mm, kv, yseed
        )
        current === nothing && continue
        yseed = current.y

        if abs(current.f) < 1.0e-8
            return (
                P_Pa=P,
                y_vapor=current.y ./ sum(current.y),
                rho_liquid_mol_m3=current.liquid.rho_mol_m3,
                rho_vapor_mol_m3=current.vapor.rho_mol_m3,
                converged=true
            )
        end

        if previous !== nothing && previous.result.f * current.f < 0.0
            bracket = (
                lo=previous.logP,
                hi=lp,
                rlo=previous.result,
                rhi=current
            )
            break
        end
        previous = (logP=lp, result=current)
    end

    bracket === nothing && return _failed_bubble()

    lo = bracket.lo
    hi = bracket.hi
    rlo = bracket.rlo
    rhi = bracket.rhi
    result = abs(rlo.f) < abs(rhi.f) ? rlo : rhi
    logP_result = abs(rlo.f) < abs(rhi.f) ? lo : hi

    for _ in 1:70
        mid = 0.5 * (lo + hi)
        seed = 0.5 .* (rlo.y .+ rhi.y)
        rm = _bubble_objective(
            T, exp(mid), x, mv, sv, ev, mm, kv, seed
        )
        if rm === nothing
            mid = 0.5 * (mid + lo)
            rm = _bubble_objective(
                T, exp(mid), x, mv, sv, ev, mm, kv, rlo.y
            )
            rm === nothing && return _failed_bubble()
        end

        if abs(rm.f) < abs(result.f)
            result = rm
            logP_result = mid
        end

        if abs(rm.f) < 2.0e-9 || abs(hi - lo) < 2.0e-10
            result = rm
            logP_result = mid
            break
        end

        if rlo.f * rm.f <= 0.0
            hi = mid
            rhi = rm
        else
            lo = mid
            rlo = rm
        end
    end

    ok = isfinite(logP_result) &&
         result.liquid.converged &&
         result.vapor.converged &&
         abs(result.f) < 2.0e-6

    return (
        P_Pa=exp(logP_result),
        y_vapor=result.y ./ sum(result.y),
        rho_liquid_mol_m3=result.liquid.rho_mol_m3,
        rho_vapor_mol_m3=result.vapor.rho_mol_m3,
        converged=ok
    )
end

end