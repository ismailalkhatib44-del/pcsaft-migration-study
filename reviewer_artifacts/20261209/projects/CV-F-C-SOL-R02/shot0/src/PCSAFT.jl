module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R_GAS, AVOGADRO

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30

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

function _prepare(T, x, m, sigma, epsilon, kij; pressure=nothing,
                  density=nothing, molar_mass=nothing)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    n = length(xv)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mv) == n || throw(DimensionMismatch("m has the wrong length"))
    length(sv) == n || throw(DimensionMismatch("sigma_A has the wrong length"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K has the wrong length"))

    all(isfinite, xv) || throw(ArgumentError("composition must be finite"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx

    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError("all segment diameters must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError("all epsilon/k values must be finite and positive"))

    K = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must be convertible to a numeric matrix"))
    end
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))

    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        for j in (i + 1):n
            isapprox(K[i, j], K[j, i]; atol=1.0e-12, rtol=1.0e-10) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    if pressure !== nothing
        p = Float64(pressure)
        isfinite(p) && p > 0.0 ||
            throw(ArgumentError("pressure must be finite and positive"))
    end
    if density !== nothing
        r = Float64(density)
        isfinite(r) && r >= 0.0 ||
            throw(ArgumentError("molar density must be finite and nonnegative"))
    end

    MM = nothing
    if molar_mass !== nothing
        MM = Float64.(collect(molar_mass))
        length(MM) == n ||
            throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
        all(v -> isfinite(v) && v > 0.0, MM) ||
            throw(ArgumentError("molar masses must be finite and positive"))
    end

    return T, xv, mv, sv, ev, K, MM
end

@inline function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _coefficients(mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = (mbar - 1.0) * (mbar - 2.0) / (mbar * mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    @inbounds for q in 1:7
        a[q] = A0[q] + f1 * A1[q] + f2 * A2[q]
        b[q] = B0[q] + f1 * B1[q] + f2 * B2[q]
    end
    return a, b
end

"""
Internal PC-SAFT calculation at fixed temperature, molar density, and
composition. `a` is Ares/(nRT), and `Z` includes the ideal contribution.
"""
function _core(T, rho, x, m, sigma, epsilon, kij)
    if rho == 0.0
        return (a=0.0, Z=1.0, eta=0.0)
    end

    d = _diameters(T, sigma, epsilon)
    rhoN = rho * AVOGADRO / ANGSTROM3_PER_M3
    pref = (pi / 6.0) * rhoN

    xi0 = pref * sum(x .* m)
    xi1 = pref * sum(x .* m .* d)
    xi2 = pref * sum(x .* m .* d.^2)
    xi3 = pref * sum(x .* m .* d.^3)
    eta = xi3

    if !(0.0 < eta < 1.0)
        return (a=Inf, Z=Inf, eta=eta)
    end

    om = 1.0 - eta
    mbar = sum(x .* m)

    ahs = (
        3.0 * xi1 * xi2 / om +
        xi2^3 / (xi3 * om^2) +
        (xi2^3 / xi3^2 - xi0) * log(om)
    ) / xi0

    chain_sum = 0.0
    chain_zsum = 0.0
    @inbounds for i in eachindex(x)
        q = 0.5 * d[i]
        gii = 1.0 / om +
              q * 3.0 * xi2 / om^2 +
              q^2 * 2.0 * xi2^2 / om^3

        rhodg = eta / om^2 +
                q * (3.0 * xi2 / om^2 +
                     6.0 * xi2 * eta / om^3) +
                q^2 * (4.0 * xi2^2 / om^3 +
                       6.0 * xi2^2 * eta / om^4)

        weight = x[i] * (m[i] - 1.0)
        chain_sum += weight * log(gii)
        chain_zsum += weight * rhodg / gii
    end
    ahc = mbar * ahs - chain_sum

    zhs = eta / om +
          3.0 * xi1 * xi2 / (xi0 * om^2) +
          xi2^3 * (3.0 - eta) / (xi0 * om^3)
    zhc = mbar * zhs - chain_zsum

    mix1 = 0.0
    mix2 = 0.0
    @inbounds for i in eachindex(x), j in eachindex(x)
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        common = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        er = epsilonij / T
        mix1 += common * er
        mix2 += common * er^2
    end

    ca, cb = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    @inbounds for q in 0:6
        ep = eta^q
        I1 += ca[q + 1] * ep
        I2 += cb[q + 1] * ep
        d_eta_I1 += (q + 1.0) * ca[q + 1] * ep
        d_eta_I2 += (q + 1.0) * cb[q + 1] * ep
    end

    f_eta = (8.0 * eta - 2.0 * eta^2) / om^4
    g_eta = (20.0 * eta - 27.0 * eta^2 +
             12.0 * eta^3 - 2.0 * eta^4) /
            ((1.0 - eta) * (2.0 - eta))^2
    C1 = 1.0 / (1.0 + mbar * f_eta + (1.0 - mbar) * g_eta)

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta) * (2.0 - eta))^3
    )

    adisp = -2.0 * pi * rhoN * I1 * mix1 -
            pi * rhoN * mbar * C1 * I2 * mix2

    zdisp = -2.0 * pi * rhoN * d_eta_I1 * mix1 -
            pi * rhoN * mbar *
            (C1 * d_eta_I2 + C2 * eta * I2) * mix2

    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta)
end

@inline function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    return rho * R_GAS * T * c.Z
end

function _rho_for_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    moment3 = sum(x .* m .* d.^3)
    rhoN = 6.0 * eta / (pi * moment3)
    return rhoN * ANGSTROM3_PER_M3 / AVOGADRO
end

function _bisect_density(T, P, lo, hi, x, m, sigma, epsilon, kij)
    flo = _pressure_raw(T, lo, x, m, sigma, epsilon, kij) - P
    fhi = _pressure_raw(T, hi, x, m, sigma, epsilon, kij) - P
    if flo == 0.0
        return lo
    elseif fhi == 0.0
        return hi
    end

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _pressure_raw(T, mid, x, m, sigma, epsilon, kij) - P
        if !isfinite(fm)
            hi = mid
            continue
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
        if abs(hi - lo) <= 2.0e-12 * max(mid, 1.0)
            break
        end
    end
    return 0.5 * (lo + hi)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    etas = vcat(
        10.0 .^ collect(range(-12.0, -3.0; length=120)),
        collect(range(0.001, 0.7404; length=1000))
    )
    roots = Float64[]

    eta_a = etas[1]
    rho_a = _rho_for_eta(T, eta_a, x, m, sigma, epsilon)
    f_a = _pressure_raw(T, rho_a, x, m, sigma, epsilon, kij) - P

    for k in 2:length(etas)
        eta_b = etas[k]
        rho_b = _rho_for_eta(T, eta_b, x, m, sigma, epsilon)
        f_b = _pressure_raw(T, rho_b, x, m, sigma, epsilon, kij) - P

        if isfinite(f_a) && isfinite(f_b)
            if f_a == 0.0
                push!(roots, rho_a)
            elseif f_b == 0.0
                push!(roots, rho_b)
            elseif signbit(f_a) != signbit(f_b)
                push!(roots, _bisect_density(
                    T, P, rho_a, rho_b, x, m, sigma, epsilon, kij
                ))
            end
        end

        rho_a = rho_b
        f_a = f_b
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        if isempty(unique_roots) ||
           abs(r - unique_roots[end]) > 1.0e-7 * max(r, 1.0)
            push!(unique_roots, r)
        end
    end
    return unique_roots
end

function _choose_root(T, P, roots, x, m, sigma, epsilon, kij, phase)
    isempty(roots) && return NaN
    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    best_rho = first(roots)
    best_g = Inf
    for rho in roots
        c = _core(T, rho, x, m, sigma, epsilon, kij)
        if isfinite(c.a) && isfinite(c.Z) && c.Z > 0.0
            gres = c.a + c.Z - 1.0 - log(c.Z)
            if gres < best_g
                best_g = gres
                best_rho = rho
            end
        end
    end
    return best_rho
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-3, 1.0e-4 * T)
    h = min(h, 0.2 * T)
    fp2 = _core(T + 2.0h, rho, x, m, sigma, epsilon, kij).a
    fp1 = _core(T + h, rho, x, m, sigma, epsilon, kij).a
    fm1 = _core(T - h, rho, x, m, sigma, epsilon, kij).a
    fm2 = _core(T - 2.0h, rho, x, m, sigma, epsilon, kij).a
    return (-fp2 + 8.0fp1 - 8.0fm1 + fm2) / (12.0h)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    ncomp = length(x)
    answer = Vector{Float64}(undef, ncomp)

    function total_a(k, delta)
        amounts = copy(x)
        amounts[k] += delta
        nt = 1.0 + delta
        xp = amounts ./ nt
        rhop = rho * nt
        return nt * _core(T, rhop, xp, m, sigma, epsilon, kij).a
    end

    for k in 1:ncomp
        mu_res = if x[k] > 1.0e-6
            h = min(1.0e-5, 0.2 * x[k])
            (total_a(k, h) - total_a(k, -h)) / (2.0h)
        else
            h = 1.0e-6
            f0 = _core(T, rho, x, m, sigma, epsilon, kij).a
            f1 = total_a(k, h)
            f2 = total_a(k, 2.0h)
            (-3.0f0 + 4.0f1 - f2) / (2.0h)
        end
        answer[k] = mu_res - log(Z)
    end
    return answer
end

function _failed_state(n)
    nanv = fill(NaN, n)
    return (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        phi=nanv,
        lnphi=copy(nanv),
        converged=false
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a specified molar density. Inputs and
outputs are SI except that `sigma_A` is in angstrom and `epsilon_K` is
epsilon/k in kelvin.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, mv, sv, ev, K, _ = _prepare(
        T_K, x, m, sigma_A, epsilon_K, kij; density=rho_mol_m3
    )
    rho = Float64(rho_mol_m3)

    if rho == 0.0
        return (
            P_Pa=0.0,
            Z=1.0,
            Ares_J_mol=0.0,
            converged=true
        )
    end

    c = _core(T, rho, xv, mv, sv, ev, K)
    P = rho * R_GAS * T * c.Z
    ok = isfinite(P) && isfinite(c.a) && isfinite(c.Z) &&
         c.Z > 0.0 && c.eta < 0.7405

    return (
        P_Pa=ok ? P : NaN,
        Z=ok ? c.Z : NaN,
        Ares_J_mol=ok ? R_GAS * T * c.a : NaN,
        converged=ok
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`. Residual entropy follows the constant-volume
departure convention, Sres/R = -T*(d ares/dT)_rho - ares.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, mv, sv, ev, K, MM = _prepare(
        T_K, x, m, sigma_A, epsilon_K, kij;
        pressure=P_Pa, molar_mass=molar_mass_g_mol
    )
    P = Float64(P_Pa)
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T, P, xv, mv, sv, ev, K)
    rho = _choose_root(T, P, roots, xv, mv, sv, ev, K, phase_name)
    isfinite(rho) || return _failed_state(length(xv))

    c = _core(T, rho, xv, mv, sv, ev, K)
    if !(isfinite(c.a) && isfinite(c.Z) && c.Z > 0.0 &&
         c.eta < 0.7405)
        return _failed_state(length(xv))
    end

    dadt = _temperature_derivative(T, rho, xv, mv, sv, ev, K)
    if !isfinite(dadt)
        return _failed_state(length(xv))
    end

    Ares = R_GAS * T * c.a
    Hres = R_GAS * T * (-T * dadt + c.Z - 1.0)
    Sres = -R_GAS * (T * dadt + c.a)
    lnphi = _lnphi(T, rho, xv, mv, sv, ev, K, c.Z)

    if !all(isfinite, lnphi)
        return _failed_state(length(xv))
    end

    mmix_g_mol = sum(xv .* MM)
    rho_mass = rho * mmix_g_mol / 1000.0

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho_mass,
        Z=c.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        phi=exp.(clamp.(lnphi, -700.0, 700.0)),
        lnphi=lnphi,
        converged=true
    )
end

function _bubble_residual(T, P, x, m, sigma, epsilon, MM, kij, yseed)
    liquid = evaluate_state(
        T, P, x, m, sigma, epsilon, MM, kij, "liquid"
    )
    liquid.converged ||
        return (ok=false, f=NaN, y=copy(yseed),
                liquid=liquid, vapor=_failed_state(2))

    y = copy(yseed)
    y ./= sum(y)
    vapor = _failed_state(2)
    S = NaN
    converged_y = false

    for _ in 1:80
        vapor = evaluate_state(
            T, P, y, m, sigma, epsilon, MM, kij, "vapor"
        )
        vapor.converged ||
            return (ok=false, f=NaN, y=y,
                    liquid=liquid, vapor=vapor)

        logK = liquid.lnphi .- vapor.lnphi
        raw = x .* exp.(clamp.(logK, -100.0, 100.0))
        S = sum(raw)
        if !(isfinite(S) && S > 0.0)
            return (ok=false, f=NaN, y=y,
                    liquid=liquid, vapor=vapor)
        end

        ynew = raw ./ S
        err = maximum(abs.(ynew .- y))
        if err < 2.0e-10
            y = ynew
            converged_y = true
            break
        end
        y = 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)
    end

    if !converged_y
        return (ok=false, f=NaN, y=y,
                liquid=liquid, vapor=vapor)
    end

    vapor = evaluate_state(
        T, P, y, m, sigma, epsilon, MM, kij, "vapor"
    )
    vapor.converged ||
        return (ok=false, f=NaN, y=y,
                liquid=liquid, vapor=vapor)

    raw = x .* exp.(clamp.(
        liquid.lnphi .- vapor.lnphi, -100.0, 100.0
    ))
    S = sum(raw)
    y = raw ./ S

    return (
        ok=isfinite(S) && S > 0.0,
        f=log(S),
        y=y,
        liquid=liquid,
        vapor=vapor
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

Calculate an isothermal binary bubble point by enforcing equality of
component fugacities. The liquid and vapor density roots are selected
independently.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mv, sv, ev, K, MM = _prepare(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol
    )
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    all(v -> v > 0.0, x) ||
        throw(ArgumentError("binary bubble compositions must be positive"))

    pressures = 10.0 .^ collect(range(0.0, 9.0; length=64))
    yseed = copy(x)

    have_previous = false
    previous_P = NaN
    previous_f = NaN
    previous_y = copy(yseed)
    lowP = NaN
    highP = NaN
    lowf = NaN
    highf = NaN
    lowy = copy(yseed)
    highy = copy(yseed)

    for P in pressures
        r = _bubble_residual(T, P, x, mv, sv, ev, MM, K, yseed)
        if r.ok
            yseed = r.y
            if have_previous && signbit(r.f) != signbit(previous_f)
                lowP = previous_P
                highP = P
                lowf = previous_f
                highf = r.f
                lowy = previous_y
                highy = r.y
                break
            elseif r.f == 0.0
                return (
                    P_Pa=P,
                    y_vapor=r.y,
                    rho_liquid_mol_m3=r.liquid.rho_mol_m3,
                    rho_vapor_mol_m3=r.vapor.rho_mol_m3,
                    converged=true
                )
            end
            have_previous = true
            previous_P = P
            previous_f = r.f
            previous_y = r.y
        end
    end

    isfinite(lowP) || return _failed_bubble()

    final_result = nothing
    for _ in 1:70
        midP = sqrt(lowP * highP)
        ymid = sqrt.(max.(lowy, 1.0e-300) .*
                       max.(highy, 1.0e-300))
        ymid ./= sum(ymid)

        r = _bubble_residual(T, midP, x, mv, sv, ev, MM, K, ymid)
        if !r.ok
            midP = 0.5 * (lowP + highP)
            r = _bubble_residual(T, midP, x, mv, sv, ev, MM, K, ymid)
            r.ok || return _failed_bubble()
        end
        final_result = r

        if abs(r.f) < 2.0e-9 ||
           abs(highP - lowP) < 2.0e-9 * max(midP, 1.0)
            lowP = midP
            highP = midP
            break
        end

        if signbit(r.f) == signbit(lowf)
            lowP = midP
            lowf = r.f
            lowy = r.y
        else
            highP = midP
            highf = r.f
            highy = r.y
        end
    end

    P = 0.5 * (lowP + highP)
    yguess = final_result === nothing ? x : final_result.y
    result = _bubble_residual(T, P, x, mv, sv, ev, MM, K, yguess)
    result.ok || return _failed_bubble()

    return (
        P_Pa=P,
        y_vapor=result.y ./ sum(result.y),
        rho_liquid_mol_m3=result.liquid.rho_mol_m3,
        rho_vapor_mol_m3=result.vapor.rho_mol_m3,
        converged=abs(result.f) < 1.0e-6
    )
end

end