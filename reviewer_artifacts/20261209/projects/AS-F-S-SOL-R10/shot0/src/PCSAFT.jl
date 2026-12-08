module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.7405

const A0 = (
    0.9105631445,
    0.6361281449,
    2.6861347891,
   -26.547362491,
    97.759208784,
   -159.59154087,
    91.297774084
)
const A1 = (
   -0.3084016918,
    0.1860531159,
   -2.5030047259,
    21.419793629,
   -65.255885330,
    83.318680481,
   -33.746922930
)
const A2 = (
   -0.0906148351,
    0.4527842806,
    0.5962700728,
   -1.7241829131,
   -4.1302112531,
    13.776631870,
   -8.6728470368
)
const B0 = (
    0.7240946941,
    2.2382791861,
   -4.0025849485,
   -21.003576815,
    26.855641363,
    206.55133841,
   -355.60235612
)
const B1 = (
   -0.5755498075,
    0.6995095521,
    3.8925673390,
   -17.215471648,
    192.67226447,
   -161.82646165,
   -165.20769346
)
const B2 = (
    0.0976883116,
   -0.2557574982,
   -9.1558561530,
    20.642075974,
   -38.804430052,
    93.626774077,
   -29.666905585
)

function _float_vector(value, name::String)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    result = Float64.(value)
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain only finite values"))
    return result
end

function _validate_inputs(T, x, m, sigma, epsilon, kij; pressure=nothing,
                          density=nothing, molar_mass=nothing)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = _float_vector(x, "composition")
    mv = _float_vector(m, "m")
    sv = _float_vector(sigma, "sigma_A")
    ev = _float_vector(epsilon, "epsilon_K")
    n = length(xv)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))
    all(v -> v > 0.0, mv) || throw(ArgumentError("all m values must be positive"))
    all(v -> v > 0.0, sv) || throw(ArgumentError("all sigma_A values must be positive"))
    all(v -> v > 0.0, ev) || throw(ArgumentError("all epsilon_K values must be positive"))
    all(v -> v >= 0.0, xv) || throw(ArgumentError("mole fractions cannot be negative"))

    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    kv = Float64.(kij)
    size(kv) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, kv) || throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(kv .- transpose(kv))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag_values(kv))) <= 1.0e-10 ||
        throw(ArgumentError("the diagonal of kij must be zero"))
    for i in 1:n, j in 1:n
        1.0 - kv[i, j] > 0.0 ||
            throw(ArgumentError("kij must give positive unlike interaction energies"))
    end

    if pressure !== nothing
        p = Float64(pressure)
        isfinite(p) && p > 0.0 ||
            throw(ArgumentError("pressure must be finite and positive"))
    end
    if density !== nothing
        rho = Float64(density)
        isfinite(rho) && rho > 0.0 ||
            throw(ArgumentError("molar density must be finite and positive"))
    end
    if molar_mass !== nothing
        mm = _float_vector(molar_mass, "molar_mass_g_mol")
        length(mm) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must have one value per component"))
        all(v -> v > 0.0, mm) ||
            throw(ArgumentError("all molar masses must be positive"))
    end

    return xv, mv, sv, ev, kv
end

diag_values(a) = [a[i, i] for i in 1:min(size(a)...)]

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _coefficients(mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    aa = Vector{Float64}(undef, 7)
    bb = Vector{Float64}(undef, 7)
    for i in 1:7
        aa[i] = A0[i] + f1 * A1[i] + f2 * A2[i]
        bb[i] = B0[i] + f1 * B1[i] + f2 * B2[i]
    end
    return aa, bb
end

function _core(T, rho_mol, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    rho_num = rho_mol * N_A * 1.0e-30
    zeta = zeros(Float64, 4)
    for q in 0:3
        zeta[q + 1] = (pi / 6.0) * rho_num *
                      sum(x .* m .* (d .^ q))
    end
    z0, z1, z2, eta = zeta
    if !(isfinite(eta) && eta > 0.0 && eta < ETA_MAX)
        return nothing
    end

    om = 1.0 - eta
    logom = log1p(-eta)
    ahs = (3.0 * z1 * z2 / om +
           z2^3 / (eta * om^2) +
           (z2^3 / eta^2 - z0) * logom) / z0

    n = length(x)
    gii = Vector{Float64}(undef, n)
    rho_dgii = Vector{Float64}(undef, n)
    for i in 1:n
        q = d[i] / 2.0
        gii[i] = 1.0 / om + q * 3.0 * z2 / om^2 +
                 q^2 * 2.0 * z2^2 / om^3
        rho_dgii[i] = eta / om^2 +
                      q * (3.0 * z2 / om^2 +
                           6.0 * z2 * eta / om^3) +
                      q^2 * (4.0 * z2^2 / om^3 +
                             6.0 * z2^2 * eta / om^4)
    end
    all(v -> isfinite(v) && v > 0.0, gii) || return nothing

    mbar = sum(x .* m)
    ahc = mbar * ahs - sum(x .* (m .- 1.0) .* log.(gii))

    aa, bb = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    eta_power = 1.0
    for j in 0:6
        I1 += aa[j + 1] * eta_power
        I2 += bb[j + 1] * eta_power
        d_eta_I1 += aa[j + 1] * (j + 1) * eta_power
        d_eta_I2 += bb[j + 1] * (j + 1) * eta_power
        eta_power *= eta
    end

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsij_T = sqrt(epsilon[i] * epsilon[j]) *
                  (1.0 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        mix1 += weight * epsij_T
        mix2 += weight * epsij_T^2
    end

    qcomp = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
            (1.0 - mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            ((om * (2.0 - eta))^2)
    isfinite(qcomp) && qcomp != 0.0 || return nothing
    C1 = 1.0 / qcomp

    adisp = -2.0 * pi * rho_num * I1 * mix1 -
            pi * rho_num * mbar * C1 * I2 * mix2
    ares = ahc + adisp

    Zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3.0 - eta) / (z0 * om^3)
    Zhc = mbar * Zhs -
          sum(x .* (m .- 1.0) .* rho_dgii ./ gii)

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((om * (2.0 - eta))^3)
    )
    Zdisp = -2.0 * pi * rho_num * d_eta_I1 * mix1 -
            pi * rho_num * mbar *
            (C1 * d_eta_I2 + C2 * eta * I2) * mix2
    Z = 1.0 + Zhc + Zdisp

    if !(isfinite(ares) && isfinite(Z))
        return nothing
    end
    return (ares=ares, Z=Z, eta=eta, ahc=ahc, adisp=adisp)
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    segment_volume = sum(x .* m .* d.^3)
    return 6.0 * eta / (pi * segment_volume) * 1.0e30 / N_A
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    eta_grid = vcat(
        exp.(range(log(1.0e-14), log(0.02), length=150)),
        collect(range(0.02001, 0.7404, length=620))
    )

    roots = Float64[]
    previous_eta = eta_grid[1]
    previous_rho = _rho_from_eta(T, previous_eta, x, m, sigma, epsilon)
    previous_core = _core(T, previous_rho, x, m, sigma, epsilon, kij)
    previous_f = previous_core === nothing ? NaN :
                 previous_rho * R * T * previous_core.Z - P

    for index in 2:length(eta_grid)
        current_eta = eta_grid[index]
        current_rho = _rho_from_eta(T, current_eta, x, m, sigma, epsilon)
        current_core = _core(T, current_rho, x, m, sigma, epsilon, kij)
        current_f = current_core === nothing ? NaN :
                    current_rho * R * T * current_core.Z - P

        if isfinite(previous_f) && isfinite(current_f)
            if previous_f == 0.0
                push!(roots, previous_rho)
            elseif current_f == 0.0 || signbit(previous_f) != signbit(current_f)
                lo = previous_eta
                hi = current_eta
                flo = previous_f
                for iteration in 1:100
                    mid = 0.5 * (lo + hi)
                    rho_mid = _rho_from_eta(T, mid, x, m, sigma, epsilon)
                    core_mid = _core(T, rho_mid, x, m, sigma, epsilon, kij)
                    core_mid === nothing && break
                    fm = rho_mid * R * T * core_mid.Z - P
                    if abs(fm) <= max(1.0e-7 * P, 1.0e-5) ||
                       abs(hi - lo) <= 1.0e-13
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
                eta_root = 0.5 * (lo + hi)
                rho_root = _rho_from_eta(T, eta_root, x, m, sigma, epsilon)
                if isempty(roots) ||
                   abs(rho_root - roots[end]) > 1.0e-7 * max(rho_root, roots[end])
                    push!(roots, rho_root)
                end
            end
        end

        previous_eta = current_eta
        previous_rho = current_rho
        previous_f = current_f
    end
    return roots
end

function _choose_root(T, roots, x, m, sigma, epsilon, kij, phase)
    isempty(roots) && return nothing
    if phase == "vapor"
        return minimum(roots)
    elseif phase == "liquid"
        return maximum(roots)
    elseif phase == "stable"
        best_rho = roots[1]
        best_g = Inf
        for rho in roots
            c = _core(T, rho, x, m, sigma, epsilon, kij)
            c === nothing && continue
            criterion = c.ares + c.Z - 1.0 + log(rho)
            if criterion < best_g
                best_g = criterion
                best_rho = rho
            end
        end
        return best_rho
    end
    throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, base_core)
    ncomp = length(x)
    result = Vector{Float64}(undef, ncomp)
    base_extensive = base_core.ares

    for k in 1:ncomp
        h = 1.0e-6
        np = copy(x)
        np[k] += h
        ntp = sum(np)
        xp = np ./ ntp
        cp = _core(T, rho * ntp, xp, m, sigma, epsilon, kij)
        cp === nothing && return fill(NaN, ncomp)
        fp = ntp * cp.ares

        if x[k] > 1.1h
            nm = copy(x)
            nm[k] -= h
            ntm = sum(nm)
            xm = nm ./ ntm
            cm = _core(T, rho * ntm, xm, m, sigma, epsilon, kij)
            cm === nothing && return fill(NaN, ncomp)
            fm = ntm * cm.ares
            mu_res = (fp - fm) / (2.0 * h)
        else
            mu_res = (fp - base_extensive) / h
        end
        result[k] = mu_res - log(base_core.Z)
    end
    return result
end

function _state_at(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    rho = _choose_root(T, roots, x, m, sigma, epsilon, kij, phase)
    rho === nothing && return nothing
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    c === nothing && return nothing
    c.Z > 0.0 || return nothing
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, c)
    all(isfinite, lnphi) || return nothing
    return (rho=rho, core=c, lnphi=lnphi, roots=roots)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed temperature and molar density.
All outputs are SI. `sigma_A` is supplied in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    xv, mv, sv, ev, kv = _validate_inputs(
        T_K, x, m, sigma_A, epsilon_K, kij; density=rho_mol_m3
    )
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    c = _core(T, rho, xv, mv, sv, ev, kv)
    if c === nothing
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    end
    return (
        P_Pa=rho * R * T * c.Z,
        Z=c.Z,
        Ares_J_mol=R * T * c.ares,
        converged=true
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`. Residual entropy follows the constant-density
Helmholtz departure convention used by the supplied reference results.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    xv, mv, sv, ev, kv = _validate_inputs(
        T_K, x, m, sigma_A, epsilon_K, kij;
        pressure=P_Pa, molar_mass=molar_mass_g_mol
    )
    T = Float64(T_K)
    P = Float64(P_Pa)
    phase_name = lowercase(string(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    state = _state_at(T, P, xv, mv, sv, ev, kv, phase_name)
    if state === nothing
        return (
            rho_mol_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=fill(NaN, length(xv)),
            converged=false
        )
    end

    rho = state.rho
    c = state.core
    dT = max(1.0e-3, 1.0e-4 * T)
    dT = min(dT, 0.25 * T)
    cp = _core(T + dT, rho, xv, mv, sv, ev, kv)
    cm = _core(T - dT, rho, xv, mv, sv, ev, kv)
    if cp === nothing || cm === nothing
        return (
            rho_mol_m3=rho,
            Z=c.Z,
            Ares_J_mol=R * T * c.ares,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=state.lnphi,
            converged=false
        )
    end

    da_dT = (cp.ares - cm.ares) / (2.0 * dT)
    minus_T_da = -T * da_dT
    Hres = R * T * (minus_T_da + c.Z - 1.0)
    Sres = R * (minus_T_da - c.ares)

    return (
        rho_mol_m3=rho,
        Z=c.Z,
        Ares_J_mol=R * T * c.ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=state.lnphi,
        converged=all(isfinite, (rho, c.Z, Hres, Sres))
    )
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij)
    liquid = _state_at(T, P, x, m, sigma, epsilon, kij, "liquid")
    liquid === nothing && return nothing

    y = copy(x)
    vapor = nothing
    converged_y = false
    S = NaN
    for iteration in 1:100
        vapor = _state_at(T, P, y, m, sigma, epsilon, kij, "vapor")
        vapor === nothing && return nothing
        delta = clamp.(liquid.lnphi .- vapor.lnphi, -700.0, 700.0)
        raw = x .* exp.(delta)
        S = sum(raw)
        isfinite(S) && S > 0.0 || return nothing
        ynew = raw ./ S
        if maximum(abs.(ynew .- y)) < 2.0e-9
            y = ynew
            converged_y = true
            vapor = _state_at(T, P, y, m, sigma, epsilon, kij, "vapor")
            vapor === nothing && return nothing
            delta = clamp.(liquid.lnphi .- vapor.lnphi, -700.0, 700.0)
            S = sum(x .* exp.(delta))
            break
        end
        y = 0.5 .* y .+ 0.5 .* ynew
    end
    converged_y || return nothing
    vapor === nothing && return nothing

    # Reject the trivial one-phase solution produced when liquid and vapor
    # selectors collapse onto the same homogeneous root.
    liquid.rho > 1.001 * vapor.rho || return nothing
    return (
        residual=log(S),
        y=y,
        rho_liquid=liquid.rho,
        rho_vapor=vapor.rho
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equality of component
fugacities. The returned pressure and densities are SI.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    xv, mv, sv, ev, kv = _validate_inputs(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol
    )
    length(xv) == 2 ||
        throw(ArgumentError("bubble_point supports exactly two components"))
    T = Float64(T_K)

    log_pressures = collect(range(log(0.1), log(1.0e10), length=100))
    previous_logP = NaN
    previous_value = nothing
    bracket = nothing
    exact = nothing

    for logP in log_pressures
        value = _bubble_residual(T, exp(logP), xv, mv, sv, ev, kv)
        if value !== nothing
            if abs(value.residual) < 1.0e-7
                exact = (logP=logP, value=value)
                break
            end
            if previous_value !== nothing &&
               signbit(previous_value.residual) != signbit(value.residual)
                bracket = (
                    lo=previous_logP,
                    hi=logP,
                    flo=previous_value.residual,
                    fhi=value.residual
                )
                break
            end
            previous_logP = logP
            previous_value = value
        end
    end

    final_value = nothing
    final_logP = NaN
    if exact !== nothing
        final_logP = exact.logP
        final_value = exact.value
    elseif bracket !== nothing
        lo = bracket.lo
        hi = bracket.hi
        flo = bracket.flo
        for iteration in 1:80
            mid = 0.5 * (lo + hi)
            value = _bubble_residual(T, exp(mid), xv, mv, sv, ev, kv)
            if value === nothing
                # A small displacement usually avoids a spinodal endpoint.
                mid = 0.5001 * lo + 0.4999 * hi
                value = _bubble_residual(T, exp(mid), xv, mv, sv, ev, kv)
                value === nothing && break
            end
            final_logP = mid
            final_value = value
            if abs(value.residual) < 2.0e-8 || abs(hi - lo) < 1.0e-10
                break
            elseif signbit(flo) != signbit(value.residual)
                hi = mid
            else
                lo = mid
                flo = value.residual
            end
        end
    end

    if final_value === nothing ||
       abs(final_value.residual) > 2.0e-5
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    return (
        P_Pa=exp(final_logP),
        y_vapor=final_value.y ./ sum(final_value.y),
        rho_liquid_mol_m3=final_value.rho_liquid,
        rho_vapor_mol_m3=final_value.rho_vapor,
        converged=true
    )
end

end