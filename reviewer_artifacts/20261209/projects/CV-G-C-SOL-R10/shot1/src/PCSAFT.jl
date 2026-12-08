module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const PACKING_LIMIT = 0.74048

# Gross and Sadowski (2001), Table 1. Rows correspond to powers 0:6.
const ACOEF = [
     0.91056314451539  -0.30840169182720  -0.09061483509767;
     0.63612814494991   0.18605311591713   0.45278428063920;
     2.68613478913903  -2.50300472586548   0.59627007280101;
   -26.5473624914884   21.4197936296668   -1.72418291311787;
    97.7592087835073  -65.2558853303492   -4.13021125311661;
  -159.591540865600    83.3186804808856   13.7766318697211;
    91.2977740839123  -33.7469229297323   -8.67284703679646
]

const BCOEF = [
     0.72409469413165   -0.57554980753450    0.09768831158356;
     2.23827918609380    0.69950955214436   -0.25575749816100;
    -4.00258494846342    3.89256733905307   -9.15585615297321;
   -21.0035768148465   -17.2154716477721    20.6420759743972;
    26.8556413626615   192.672264465250    -38.8044300520628;
   206.551338406619   -161.826461648764     93.6267740770146;
  -355.602356122080   -165.207693455561    -29.6669055851473
]

function _vectors(x, m, sigma_A, epsilon_K)
    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)
    n in (1, 2) || throw(ArgumentError("PC-SAFT supports one or two components"))
    length(mv) == n || throw(DimensionMismatch("m must match x"))
    length(sv) == n || throw(DimensionMismatch("sigma_A must match x"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K must match x"))
    all(isfinite, xv) || throw(ArgumentError("composition must be finite"))
    all(v -> v >= 0.0, xv) || throw(ArgumentError("composition cannot be negative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    xv ./= sx
    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers m must be positive"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError("all sigma_A values must be positive"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be positive"))
    return xv, mv, sv, ev
end

function _kij_matrix(kij, n::Int)
    K = Float64.(Array(kij))
    size(K) == (n, n) || throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(K .- transpose(K))) <= 1e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag_elements(K))) <= 1e-10 ||
        throw(ArgumentError("kij diagonal must be zero"))
    return K
end

diag_elements(K) = [K[i, i] for i in axes(K, 1)]

function _validate_temperature(T)
    Tf = Float64(T)
    isfinite(Tf) && Tf > 0.0 ||
        throw(ArgumentError("temperature must be positive and finite"))
    return Tf
end

function _parameters(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = similar(sigma)
    for i in 1:n
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    moments = zeros(4)
    for q in 0:3, i in 1:n
        moments[q + 1] += x[i] * m[i] * d[i]^q
    end
    mbar = moments[1]

    sigmaij = Matrix{Float64}(undef, n, n)
    epsilonij = Matrix{Float64}(undef, n, n)
    dij = Matrix{Float64}(undef, n, n)
    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsilonij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        dij[i, j] = d[i] * d[j] / (d[i] + d[j])
        common = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        reduced_energy = epsilonij[i, j] / T
        order1 += common * reduced_energy
        order2 += common * reduced_energy^2
    end

    a = zeros(7)
    b = zeros(7)
    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    for i in 1:7
        a[i] = ACOEF[i, 1] + f1 * ACOEF[i, 2] + f2 * ACOEF[i, 3]
        b[i] = BCOEF[i, 1] + f1 * BCOEF[i, 2] + f2 * BCOEF[i, 3]
    end

    return (; d, moments, mbar, dij, order1, order2, a, b)
end

function _poly_and_ed(coeff, eta)
    value = 0.0
    ed = 0.0
    p = 1.0
    for j in 0:6
        c = coeff[j + 1]
        value += c * p
        ed += c * (j + 1) * p
        p *= eta
    end
    return value, ed
end

function _core(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_mol > 0.0 || throw(ArgumentError("molar density must be positive"))
    p = _parameters(T, x, m, sigma, epsilon, kij)
    rho_num = rho_mol * N_A / 1.0e30
    zeta = (pi / 6.0) .* rho_num .* p.moments
    z0, z1, z2, eta = zeta
    eta < PACKING_LIMIT ||
        throw(DomainError(eta, "packing fraction exceeds the PC-SAFT domain"))
    eta > 0.0 || throw(DomainError(eta, "packing fraction must be positive"))
    om = 1.0 - eta

    n = length(x)
    gij = Matrix{Float64}(undef, n, n)
    dg = Matrix{Float64}(undef, n, n)
    c2eta = z2 / eta
    for i in 1:n, j in 1:n
        q = p.dij[i, j]
        gij[i, j] = 1.0 / om + 3.0 * q * z2 / om^2 +
                    2.0 * (q * z2)^2 / om^3
        dg[i, j] = 1.0 / om^2 +
                   3.0 * q * c2eta * (1.0 + eta) / om^3 +
                   2.0 * q^2 * c2eta^2 * eta * (2.0 + eta) / om^4
    end

    ahs = (3.0 * z1 * z2 / om +
           z2^3 / (eta * om^2) +
           (z2^3 / eta^2 - z0) * log(om)) / z0
    ahc = p.mbar * ahs
    for i in 1:n
        ahc += x[i] * (1.0 - m[i]) * log(gij[i, i])
    end

    I1, edI1 = _poly_and_ed(p.a, eta)
    I2, edI2 = _poly_and_ed(p.b, eta)

    denC = 1.0 +
        p.mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - p.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om * (2.0 - eta))^2
    C1 = 1.0 / denC
    C2 = -C1^2 * (
        p.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - p.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om * (2.0 - eta))^3
    )

    adisp = -2.0 * pi * rho_num * I1 * p.order1 -
            pi * rho_num * p.mbar * C1 * I2 * p.order2
    ares = ahc + adisp

    Zhs = p.mbar * (
        eta / om +
        3.0 * z1 * z2 / (z0 * om^2) +
        z2^3 * (3.0 - eta) / (z0 * om^3)
    )
    Zhc = Zhs
    for i in 1:n
        Zhc += x[i] * (1.0 - m[i]) * eta * dg[i, i] / gij[i, i]
    end
    Zdisp = -2.0 * pi * rho_num * edI1 * p.order1 -
        pi * rho_num * p.order2 * p.mbar *
        (C2 * I2 * eta + C1 * edI2)
    Z = 1.0 + Zhc + Zdisp
    pressure = Z * rho_mol * R * T

    return (; P_Pa=pressure, Z, ares, eta)
end

function _ares(T, rho, x, m, sigma, epsilon, kij)
    return _core(T, rho, x, m, sigma, epsilon, kij).ares
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _validate_temperature(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be positive and finite"))
    xv, mv, sv, ev = _vectors(x, m, sigma_A, epsilon_K)
    K = _kij_matrix(kij, length(xv))
    result = _core(T, rho, xv, mv, sv, ev, K)
    ok = isfinite(result.P_Pa) && isfinite(result.Z) &&
         isfinite(result.ares) && result.Z > 0.0
    return (
        P_Pa=result.P_Pa,
        Z=result.Z,
        Ares_J_mol=R * T * result.ares,
        converged=ok
    )
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon, kij)
    p = _parameters(T, x, m, sigma, epsilon, kij)
    return eta / ((pi / 6.0) * p.moments[4]) * 1.0e30 / N_A
end

function _pressure_eta(T, eta, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon, kij)
    return _core(T, rho, x, m, sigma, epsilon, kij).P_Pa
end

function _density_roots(T, targetP, x, m, sigma, epsilon, kij)
    etas = Float64[]
    for q in range(-12.0, -3.0; length=180)
        push!(etas, 10.0^q)
    end
    for e in range(0.00101, 0.74035; length=900)
        push!(etas, e)
    end

    roots_eta = Float64[]
    have_prev = false
    eprev = 0.0
    fprev = 0.0

    for eta in etas
        f = try
            _pressure_eta(T, eta, x, m, sigma, epsilon, kij) - targetP
        catch
            NaN
        end
        if !isfinite(f)
            have_prev = false
            continue
        end
        if f == 0.0
            push!(roots_eta, eta)
        elseif have_prev && signbit(f) != signbit(fprev)
            lo, hi = eprev, eta
            flo = fprev
            for _ in 1:90
                mid = 0.5 * (lo + hi)
                fm = _pressure_eta(T, mid, x, m, sigma, epsilon, kij) - targetP
                if abs(fm) <= max(1e-8, 1e-12 * targetP)
                    lo = hi = mid
                    break
                elseif signbit(fm) == signbit(flo)
                    lo = mid
                    flo = fm
                else
                    hi = mid
                end
            end
            push!(roots_eta, 0.5 * (lo + hi))
        end
        eprev, fprev = eta, f
        have_prev = true
    end

    sort!(roots_eta)
    unique_eta = Float64[]
    for e in roots_eta
        if isempty(unique_eta) || abs(e - unique_eta[end]) > 1e-8 * max(1.0, e)
            push!(unique_eta, e)
        end
    end
    return [_rho_from_eta(T, e, x, m, sigma, epsilon, kij)
            for e in unique_eta]
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false, roots
    if phase == "vapor"
        return first(roots), true, roots
    elseif phase == "liquid"
        return last(roots), true, roots
    end

    merits = Float64[]
    for rho in roots
        c = _core(T, rho, x, m, sigma, epsilon, kij)
        push!(merits, c.Z > 0.0 ?
            c.ares + c.Z - 1.0 - log(c.Z) : Inf)
    end
    idx = argmin(merits)
    return roots[idx], isfinite(merits[idx]), roots
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1e-3, 1e-4 * T)
    if T > 2.1 * h
        fm2 = _ares(T - 2h, rho, x, m, sigma, epsilon, kij)
        fm1 = _ares(T - h, rho, x, m, sigma, epsilon, kij)
        fp1 = _ares(T + h, rho, x, m, sigma, epsilon, kij)
        fp2 = _ares(T + 2h, rho, x, m, sigma, epsilon, kij)
        return (fm2 - 8fm1 + 8fp1 - fp2) / (12h)
    end
    f0 = _ares(T, rho, x, m, sigma, epsilon, kij)
    f1 = _ares(T + h, rho, x, m, sigma, epsilon, kij)
    f2 = _ares(T + 2h, rho, x, m, sigma, epsilon, kij)
    return (-3f0 + 4f1 - f2) / (2h)
end

function _total_residual(nvec, T, base_rho, m, sigma, epsilon, kij)
    nt = sum(nvec)
    xx = nvec ./ nt
    return nt * _ares(T, base_rho * nt, xx, m, sigma, epsilon, kij)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    n = length(x)
    answer = zeros(n)
    base = copy(x)
    h = 2.0e-6
    F0 = _total_residual(base, T, rho, m, sigma, epsilon, kij)
    for i in 1:n
        if base[i] > 2.2h
            nm2 = copy(base)
            nm2[i] -= 2h
            nm1 = copy(base)
            nm1[i] -= h
            np1 = copy(base)
            np1[i] += h
            np2 = copy(base)
            np2[i] += 2h
            mu = (_total_residual(nm2, T, rho, m, sigma, epsilon, kij) -
                  8.0 * _total_residual(nm1, T, rho, m, sigma, epsilon, kij) +
                  8.0 * _total_residual(np1, T, rho, m, sigma, epsilon, kij) -
                  _total_residual(np2, T, rho, m, sigma, epsilon, kij)) / (12h)
        else
            vals = zeros(4)
            for q in 1:4
                np = copy(base)
                np[i] += q * h
                vals[q] = _total_residual(np, T, rho, m, sigma, epsilon, kij)
            end
            mu = (-25.0 * F0 + 48.0 * vals[1] - 36.0 * vals[2] +
                  16.0 * vals[3] - 3.0 * vals[4]) / (12h)
        end
        answer[i] = mu - log(Z)
    end
    return answer
end

function _state_at(T, P, x, m, sigma, epsilon, kij, phase)
    rho, density_ok, roots = _select_density(
        T, P, x, m, sigma, epsilon, kij, phase
    )
    if !density_ok
        nanvec = fill(NaN, length(x))
        return (
            rho_mol_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=nanvec,
            phi=nanvec,
            converged=false,
            roots=roots
        )
    end

    c = _core(T, rho, x, m, sigma, epsilon, kij)
    if !(isfinite(c.Z) && c.Z > 0.0)
        nanvec = fill(NaN, length(x))
        return (
            rho_mol_m3=rho,
            Z=c.Z,
            Ares_J_mol=R * T * c.ares,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=nanvec,
            phi=nanvec,
            converged=false,
            roots=roots
        )
    end

    dadt = _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    Ares = R * T * c.ares
    Hres = R * T * (-T * dadt + c.Z - 1.0)
    Sres = R * (-T * dadt - c.ares)
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, c.Z)
    phi = exp.(lnphi)
    ok = all(isfinite, (rho, c.Z, Ares, Hres, Sres)) &&
         all(isfinite, lnphi)

    return (
        rho_mol_m3=rho,
        Z=c.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=phi,
        converged=ok,
        roots=roots
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _validate_temperature(T_K)
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be positive and finite"))
    xv, mv, sv, ev = _vectors(x, m, sigma_A, epsilon_K)
    n = length(xv)
    masses = Float64.(collect(molar_mass_g_mol))
    length(masses) == n ||
        throw(DimensionMismatch("molar_mass_g_mol must match x"))
    all(v -> isfinite(v) && v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    K = _kij_matrix(kij, n)
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    s = _state_at(T, P, xv, mv, sv, ev, K, ph)
    mass_density = s.converged ?
        s.rho_mol_m3 * dot_simple(xv, masses) / 1000.0 : NaN
    return (
        rho_mol_m3=s.rho_mol_m3,
        rho_mass_kg_m3=mass_density,
        Z=s.Z,
        Ares_J_mol=s.Ares_J_mol,
        Hres_J_mol=s.Hres_J_mol,
        Sres_J_mol_K=s.Sres_J_mol_K,
        lnphi=s.lnphi,
        phi=s.phi,
        converged=s.converged
    )
end

dot_simple(a, b) = sum(a[i] * b[i] for i in eachindex(a))

function _logsumexp(v)
    vmax = maximum(v)
    return vmax + log(sum(exp(q - vmax) for q in v))
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij; y0=x)
    liquid = _state_at(T, P, x, m, sigma, epsilon, kij, "liquid")
    liquid.converged || return (
        valid=false,
        residual=NaN,
        y=copy(x),
        liquid=liquid,
        vapor=liquid
    )

    y = max.(Float64.(copy(y0)), 1e-14)
    y ./= sum(y)
    vapor = liquid
    inner_ok = false
    residual = NaN

    for _ in 1:100
        vapor = _state_at(T, P, y, m, sigma, epsilon, kij, "vapor")
        vapor.converged || return (
            valid=false,
            residual=NaN,
            y=y,
            liquid=liquid,
            vapor=vapor
        )
        if liquid.rho_mol_m3 <= 1.001 * vapor.rho_mol_m3
            return (
                valid=false,
                residual=NaN,
                y=y,
                liquid=liquid,
                vapor=vapor
            )
        end
        logs = log.(x) .+ liquid.lnphi .- vapor.lnphi
        lsum = _logsumexp(logs)
        ynew = exp.(logs .- lsum)
        residual = lsum
        err = maximum(abs.(ynew .- y))
        y .= 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)
        if err < 2e-10
            inner_ok = true
            break
        end
    end

    vapor = _state_at(T, P, y, m, sigma, epsilon, kij, "vapor")
    if vapor.converged
        logs = log.(x) .+ liquid.lnphi .- vapor.lnphi
        residual = _logsumexp(logs)
    end
    valid = inner_ok && vapor.converged &&
            liquid.rho_mol_m3 > 1.001 * vapor.rho_mol_m3 &&
            isfinite(residual)
    return (; valid, residual, y=copy(y), liquid, vapor)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _validate_temperature(T_K)
    x, mv, sv, ev = _vectors(x_liquid, m, sigma_A, epsilon_K)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    all(v -> v > 0.0, x) ||
        throw(ArgumentError("both liquid mole fractions must be positive"))
    masses = Float64.(collect(molar_mass_g_mol))
    length(masses) == 2 ||
        throw(DimensionMismatch("molar_mass_g_mol must have length two"))
    all(v -> isfinite(v) && v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    K = _kij_matrix(kij, 2)

    samples = NamedTuple[]
    best = nothing
    for lp in range(log(1.0), log(1.0e10); length=96)
        P = exp(lp)
        r = _bubble_residual(T, P, x, mv, sv, ev, K)
        if r.valid
            item = (; lp, P, result=r)
            push!(samples, item)
            if best === nothing || abs(r.residual) < abs(best.result.residual)
                best = item
            end
        end
    end

    lower = nothing
    upper = nothing
    for i in 2:length(samples)
        a = samples[i - 1]
        b = samples[i]
        if signbit(a.result.residual) != signbit(b.result.residual)
            lower, upper = a, b
            break
        end
    end

    if lower !== nothing
        lo, hi = lower.lp, upper.lp
        rlo = lower.result
        final = abs(rlo.residual) < abs(upper.result.residual) ?
                lower : upper
        for _ in 1:70
            mid = 0.5 * (lo + hi)
            Pmid = exp(mid)
            rm = _bubble_residual(
                T, Pmid, x, mv, sv, ev, K; y0=final.result.y
            )
            if !rm.valid
                break
            end
            candidate = (; lp=mid, P=Pmid, result=rm)
            if abs(rm.residual) < abs(final.result.residual)
                final = candidate
            end
            if abs(rm.residual) < 2e-9 || hi - lo < 2e-10
                final = candidate
                break
            elseif signbit(rm.residual) == signbit(rlo.residual)
                lo = mid
                rlo = rm
            else
                hi = mid
            end
        end
        best = final
    end

    if best === nothing
        return (
            P_Pa=NaN,
            y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    r = best.result
    ok = r.valid && abs(r.residual) < 2e-6
    return (
        P_Pa=best.P,
        y_vapor=r.y ./ sum(r.y),
        rho_liquid_mol_m3=r.liquid.rho_mol_m3,
        rho_vapor_mol_m3=r.vapor.rho_mol_m3,
        converged=ok
    )
end

end