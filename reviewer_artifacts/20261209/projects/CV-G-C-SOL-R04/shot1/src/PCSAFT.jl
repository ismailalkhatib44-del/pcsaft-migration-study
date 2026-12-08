module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.7404

const ACOEFF = [
     0.91056314451539   -0.30840169182720   -0.09061483509767;
     0.63612814494991    0.18605311591713    0.45278428063920;
     2.68613478913903   -2.50300472586548    0.59627007280101;
   -26.5473624914884    21.4197936296668    -1.72418291311787;
    97.7592087835073   -65.2558853303492    -4.13021125311661;
  -159.591540865600     83.3186804808856    13.7766318697211;
    91.2977740839123   -33.7469229297323    -8.67284703679646
]

const BCOEFF = [
     0.72409469413165    -0.57554980753450     0.09768831158356;
     2.23827918609380     0.69950955214436    -0.25575749816100;
    -4.00258494846342     3.89256733995307    -9.15585615297321;
   -21.0035768148465    -17.2154716477721     20.6420759743972;
    26.8556413626615    192.672264465250     -38.8044300520629;
   206.551338406619    -161.826461648765      93.6267740770156;
  -355.602356122080    -165.207693455561     -29.6669055851473
]

function _validated_inputs(T, x, m, sigma, epsilon, kij; masses=nothing)
    T isa Real || throw(ArgumentError("temperature must be a real scalar"))
    isfinite(T) && T > 0 || throw(ArgumentError("temperature must be positive and finite"))

    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))
    n = length(xx)

    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))
    all(isfinite, xx) && all(v -> v >= 0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    sx = sum(xx)
    sx > 0 || throw(ArgumentError("composition must have a positive sum"))
    xx ./= sx
    all(v -> isfinite(v) && v > 0, mm) ||
        throw(ArgumentError("segment numbers must be positive and finite"))
    all(v -> isfinite(v) && v > 0, ss) ||
        throw(ArgumentError("segment diameters must be positive and finite"))
    all(v -> isfinite(v) && v > 0, ee) ||
        throw(ArgumentError("epsilon_K values must be positive and finite"))

    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(kk .- transpose(kk))) <= 1e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
    end

    mass = nothing
    if masses !== nothing
        mass = Float64.(collect(masses))
        length(mass) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must have one value per component"))
        all(v -> isfinite(v) && v > 0, mass) ||
            throw(ArgumentError("molar masses must be positive and finite"))
    end

    return xx, mm, ss, ee, kk, mass
end

function _temperature_diameters(T, sigma, epsilon)
    sigma .* (1 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _eta_coefficient(T, x, m, sigma, epsilon)
    d = _temperature_diameters(T, sigma, epsilon)
    (pi / 6.0) * N_A * 1e-30 * sum(x .* m .* d .^ 3)
end

function _model_coefficients(mbar)
    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    for q in 1:7
        a[q] = ACOEFF[q, 1] + f1 * ACOEFF[q, 2] + f2 * ACOEFF[q, 3]
        b[q] = BCOEFF[q, 1] + f1 * BCOEFF[q, 2] + f2 * BCOEFF[q, 3]
    end
    return a, b
end

"""
Internal PC-SAFT Helmholtz and pressure evaluation.

`rho` is molar molecular density in mol/m^3. The returned `ares` is
Ares/(nRT), and `Z` includes the ideal-gas contribution.
"""
function _core(T, rho, x, m, sigma, epsilon, kij)
    d = _temperature_diameters(T, sigma, epsilon)
    rhoN = rho * N_A * 1e-30
    mbar = sum(x .* m)

    z0 = (pi / 6.0) * rhoN * mbar
    z1 = (pi / 6.0) * rhoN * sum(x .* m .* d)
    z2 = (pi / 6.0) * rhoN * sum(x .* m .* d .^ 2)
    eta = (pi / 6.0) * rhoN * sum(x .* m .* d .^ 3)

    if !(isfinite(eta) && eta > 0.0 && eta < 1.0)
        return (ares=NaN, Z=NaN, eta=eta)
    end

    om = 1.0 - eta
    lnom = log1p(-eta)

    ahs_segment = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * lnom
    ) / z0

    ahc = mbar * ahs_segment
    zhc_chain = 0.0
    for i in eachindex(x)
        dij = d[i] / 2.0
        gii = 1.0 / om +
              3.0 * dij * z2 / om^2 +
              2.0 * (dij * z2)^2 / om^3
        ahc += x[i] * (1.0 - m[i]) * log(gii)

        dg_deta = 1.0 / om^2 +
                  3.0 * dij * z2 * (1.0 + eta) / (eta * om^3) +
                  (dij * z2 / om^2)^2 * (4.0 + 2.0 * eta) / eta
        zhc_chain += x[i] * (1.0 - m[i]) * eta * dg_deta / gii
    end

    acoef, bcoef = _model_coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    edI1 = 0.0
    edI2 = 0.0
    for q in 1:7
        power = eta^(q - 1)
        I1 += acoef[q] * power
        I2 += bcoef[q] * power
        edI1 += q * acoef[q] * power
        edI2 += q * bcoef[q] * power
    end

    order1 = 0.0
    order2 = 0.0
    n = length(x)
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        prefactor = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        order1 += prefactor * epsilonij / T
        order2 += prefactor * (epsilonij / T)^2
    end

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
           (1.0 - mbar) *
           (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
           ((om * (2.0 - eta))^2)
    C1 = 1.0 / cden
    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((om * (2.0 - eta))^3)
    )

    adisp = -2.0 * pi * rhoN * I1 * order1 -
            pi * rhoN * mbar * C1 * I2 * order2

    zhs = mbar * (
        eta / om +
        3.0 * z1 * z2 / (z0 * om^2) +
        z2^3 * (3.0 - eta) / (z0 * om^3)
    )
    zdisp = -2.0 * pi * rhoN * edI1 * order1 -
            pi * rhoN * order2 * mbar *
            (C2 * I2 * eta + C1 * edI2)

    return (ares=ahc + adisp, Z=1.0 + zhs + zhc_chain + zdisp, eta=eta)
end

function _pressure(T, rho, x, m, sigma, epsilon, kij)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    return c.Z * rho * R * T, c
end

function _density_roots(T, targetP, x, m, sigma, epsilon, kij)
    ecoef = _eta_coefficient(T, x, m, sigma, epsilon)
    lowgrid = exp.(range(log(1e-14), log(1e-2), length=260))
    highgrid = collect(range(1e-2, ETA_MAX, length=700))
    grid = sort!(unique(vcat(lowgrid, highgrid)))

    roots_eta = Float64[]
    previous_eta = grid[1]
    previous_P, _ = _pressure(T, previous_eta / ecoef, x, m, sigma, epsilon, kij)
    previous_f = previous_P - targetP

    for q in 2:length(grid)
        eta = grid[q]
        current_P, _ = _pressure(T, eta / ecoef, x, m, sigma, epsilon, kij)
        current_f = current_P - targetP

        if isfinite(previous_f) && isfinite(current_f)
            found = current_f == 0.0 ||
                    (signbit(previous_f) != signbit(current_f))
            if found
                lo = previous_eta
                hi = eta
                flo = previous_f
                if current_f == 0.0
                    lo = eta
                    hi = eta
                else
                    for iteration in 1:100
                        mid = 0.5 * (lo + hi)
                        pmid, _ = _pressure(T, mid / ecoef, x, m, sigma, epsilon, kij)
                        fm = pmid - targetP
                        if abs(fm) <= max(1e-6, 1e-11 * targetP)
                            lo = mid
                            hi = mid
                            break
                        elseif signbit(flo) != signbit(fm)
                            hi = mid
                        else
                            lo = mid
                            flo = fm
                        end
                    end
                end
                root = 0.5 * (lo + hi)
                if isempty(roots_eta) ||
                   abs(root - roots_eta[end]) > 1e-8 * max(1.0, root)
                    push!(roots_eta, root)
                end
            end
        end

        previous_eta = eta
        previous_f = current_f
    end

    return roots_eta ./ ecoef
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false

    rho = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        values = map(roots) do r
            c = _core(T, r, x, m, sigma, epsilon, kij)
            c.ares + c.Z - 1.0 - log(c.Z)
        end
        roots[argmin(values)]
    end

    pcalc, c = _pressure(T, rho, x, m, sigma, epsilon, kij)
    ok = isfinite(rho) && isfinite(pcalc) && isfinite(c.Z) &&
         c.Z > 0.0 &&
         abs(pcalc - P) <= max(1e-3, 2e-8 * P)
    return rho, ok
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    base = _core(T, rho, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    result = fill(NaN, ncomp)
    if !(isfinite(base.Z) && base.Z > 0.0)
        return result
    end

    volume = 1.0 / rho
    h = 1e-5

    function extensive_ares(k, delta)
        amounts = copy(x)
        amounts[k] += delta
        ntotal = sum(amounts)
        composition = amounts ./ ntotal
        density = ntotal / volume
        c = _core(T, density, composition, m, sigma, epsilon, kij)
        ntotal * c.ares
    end

    for k in 1:ncomp
        fm2 = extensive_ares(k, -2.0h)
        fm1 = extensive_ares(k, -h)
        fp1 = extensive_ares(k, h)
        fp2 = extensive_ares(k, 2.0h)
        mures = (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0h)
        result[k] = mures - log(base.Z)
    end
    return result
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1e-4, 2e-5 * T)
    fm2 = _core(T - 2.0h, rho, x, m, sigma, epsilon, kij).ares
    fm1 = _core(T - h, rho, x, m, sigma, epsilon, kij).ares
    fp1 = _core(T + h, rho, x, m, sigma, epsilon, kij).ares
    fp2 = _core(T + 2.0h, rho, x, m, sigma, epsilon, kij).ares
    (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0h)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. External units
are kelvin, mol/m^3, pascal, and J/mol; `sigma_A` is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    xx, mm, ss, ee, kk, _ =
        _validated_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be a real scalar"))
    isfinite(rho_mol_m3) && rho_mol_m3 > 0 ||
        throw(ArgumentError("rho_mol_m3 must be positive and finite"))

    P, c = _pressure(
        Float64(T_K), Float64(rho_mol_m3), xx, mm, ss, ee, kk
    )
    ok = isfinite(P) && isfinite(c.Z) && isfinite(c.ares) &&
         c.eta > 0.0 && c.eta < ETA_MAX
    return (
        P_Pa=P,
        Z=c.Z,
        Ares_J_mol=c.ares * R * T_K,
        converged=ok
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve density and return residual thermodynamic properties and fugacity
coefficients. `phase` is `"stable"`, `"vapor"`, or `"liquid"`.

`Sres_J_mol_K` is the residual entropy at the solved molar density,
consistent with the supplied reference convention.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    xx, mm, ss, ee, kk, masses = _validated_inputs(
        T_K, x, m, sigma_A, epsilon_K, kij; masses=molar_mass_g_mol
    )
    P_Pa isa Real || throw(ArgumentError("P_Pa must be a real scalar"))
    isfinite(P_Pa) && P_Pa > 0 ||
        throw(ArgumentError("P_Pa must be positive and finite"))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    T = Float64(T_K)
    P = Float64(P_Pa)
    rho, density_ok = _select_density(
        T, P, xx, mm, ss, ee, kk, phase_name
    )

    if !density_ok
        nanvec = fill(NaN, length(xx))
        return (
            rho_mol_m3=NaN,
            rho_mass_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=nanvec,
            phi=nanvec,
            converged=false
        )
    end

    c = _core(T, rho, xx, mm, ss, ee, kk)
    dadt = _temperature_derivative(T, rho, xx, mm, ss, ee, kk)
    ares = c.ares * R * T
    hres = R * T * (-T * dadt + c.Z - 1.0)
    sres = R * (-T * dadt - c.ares)
    lnphi = _lnphi(T, rho, xx, mm, ss, ee, kk)
    phi = exp.(clamp.(lnphi, -700.0, 700.0))
    mean_mass_kg_mol = sum(xx .* masses) / 1000.0

    ok = density_ok && all(isfinite, lnphi) &&
         isfinite(ares) && isfinite(hres) && isfinite(sres)
    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * mean_mass_kg_mol,
        Z=c.Z,
        Ares_J_mol=ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        lnphi=lnphi,
        phi=phi,
        converged=ok
    )
end

function _bubble_at_pressure(T, P, x, m, sigma, epsilon, kij)
    liquid_roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(liquid_roots) && return (
        ok=false, residual=NaN, y=copy(x), rhoL=NaN, rhoV=NaN
    )
    rhoL = last(liquid_roots)
    lnphiL = _lnphi(T, rhoL, x, m, sigma, epsilon, kij)
    all(isfinite, lnphiL) || return (
        ok=false, residual=NaN, y=copy(x), rhoL=NaN, rhoV=NaN
    )

    y = copy(x)
    converged_y = false
    for iteration in 1:100
        vapor_roots = _density_roots(T, P, y, m, sigma, epsilon, kij)
        isempty(vapor_roots) && return (
            ok=false, residual=NaN, y=y, rhoL=rhoL, rhoV=NaN
        )
        rhoV = first(vapor_roots)
        lnphiV = _lnphi(T, rhoV, y, m, sigma, epsilon, kij)
        all(isfinite, lnphiV) || return (
            ok=false, residual=NaN, y=y, rhoL=rhoL, rhoV=rhoV
        )

        K = exp.(clamp.(lnphiL .- lnphiV, -700.0, 700.0))
        S = sum(x .* K)
        isfinite(S) && S > 0 || return (
            ok=false, residual=NaN, y=y, rhoL=rhoL, rhoV=rhoV
        )
        ynew = x .* K ./ S
        delta = maximum(abs.(ynew .- y))
        if delta < 2e-10
            y = ynew
            converged_y = true
            break
        end
        y = 0.7 .* ynew .+ 0.3 .* y
        y ./= sum(y)
    end

    converged_y || return (
        ok=false, residual=NaN, y=y, rhoL=rhoL, rhoV=NaN
    )

    vapor_roots = _density_roots(T, P, y, m, sigma, epsilon, kij)
    isempty(vapor_roots) && return (
        ok=false, residual=NaN, y=y, rhoL=rhoL, rhoV=NaN
    )
    rhoV = first(vapor_roots)
    rhoL > 1.0001 * rhoV || return (
        ok=false, residual=NaN, y=y, rhoL=rhoL, rhoV=rhoV
    )

    lnphiV = _lnphi(T, rhoV, y, m, sigma, epsilon, kij)
    K = exp.(clamp.(lnphiL .- lnphiV, -700.0, 700.0))
    S = sum(x .* K)
    return (
        ok=isfinite(S) && S > 0,
        residual=log(S),
        y=y,
        rhoL=rhoL,
        rhoV=rhoV
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equality of component
fugacities. A nonconverged result contains NaNs and `converged=false`.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    x, mm, ss, ee, kk, _ = _validated_inputs(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        masses=molar_mass_g_mol
    )
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    T = Float64(T_K)

    pressure_grid = exp.(range(log(1e-2), log(1e9), length=125))
    have_previous = false
    previous_P = NaN
    previous_r = NaN
    bracket = nothing

    for P in pressure_grid
        trial = _bubble_at_pressure(T, P, x, mm, ss, ee, kk)
        if trial.ok
            if abs(trial.residual) < 1e-9
                return (
                    P_Pa=P,
                    y_vapor=trial.y ./ sum(trial.y),
                    rho_liquid_mol_m3=trial.rhoL,
                    rho_vapor_mol_m3=trial.rhoV,
                    converged=true
                )
            end
            if have_previous &&
               signbit(previous_r) != signbit(trial.residual)
                bracket = (previous_P, P, previous_r, trial.residual)
                break
            end
            previous_P = P
            previous_r = trial.residual
            have_previous = true
        else
            have_previous = false
        end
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

    lo, hi, flo, fhi = bracket
    final = nothing
    Pmid = sqrt(lo * hi)
    for iteration in 1:80
        Pmid = sqrt(lo * hi)
        trial = _bubble_at_pressure(T, Pmid, x, mm, ss, ee, kk)
        if !trial.ok
            final = nothing
            break
        end
        final = trial
        if abs(trial.residual) < 2e-9 ||
           abs(log(hi / lo)) < 2e-10
            break
        elseif signbit(flo) != signbit(trial.residual)
            hi = Pmid
            fhi = trial.residual
        else
            lo = Pmid
            flo = trial.residual
        end
    end

    if final === nothing
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    return (
        P_Pa=Pmid,
        y_vapor=final.y ./ sum(final.y),
        rho_liquid_mol_m3=final.rhoL,
        rho_vapor_mol_m3=final.rhoV,
        converged=final.ok && abs(final.residual) < 1e-6
    )
end

end