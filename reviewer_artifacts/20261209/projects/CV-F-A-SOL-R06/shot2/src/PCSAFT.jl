module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A / 1.0e30
const ETA_LIMIT = 0.74045
const ETA_SEARCH_LIMIT = ETA_LIMIT * (1.0 - 1.0e-8)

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

diag_values(a) = [a[i, i] for i in 1:min(size(a)...)]

function _finite_positive(v, label)
    all(isfinite, v) ||
        throw(ArgumentError("$label must contain only finite values"))
    all(z -> z > 0.0, v) ||
        throw(ArgumentError("$label must contain only positive values"))
end

function _prepare_inputs(T, x, m, sigma, epsilon, kij; molar_mass=nothing)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(mv) == n || throw(DimensionMismatch("m has the wrong length"))
    length(sv) == n ||
        throw(DimensionMismatch("sigma_A has the wrong length"))
    length(ev) == n ||
        throw(DimensionMismatch("epsilon_K has the wrong length"))

    all(isfinite, xv) ||
        throw(ArgumentError("composition must be finite"))
    all(z -> z >= 0.0, xv) ||
        throw(ArgumentError("composition cannot be negative"))
    sx = sum(xv)
    sx > 0.0 ||
        throw(ArgumentError("composition sum must be positive"))
    xv ./= sx

    _finite_positive(mv, "m")
    _finite_positive(sv, "sigma_A")
    _finite_positive(ev, "epsilon_K")

    km = Float64.(kij)
    ndims(km) == 2 ||
        throw(DimensionMismatch("kij must be a matrix"))
    size(km) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    all(isfinite, km) ||
        throw(ArgumentError("kij must be finite"))
    maximum(abs.(km .- transpose(km))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag_values(km))) <= 1.0e-12 ||
        throw(ArgumentError("kij must have a zero diagonal"))
    all(km[i, j] < 1.0 for i in 1:n for j in 1:n) ||
        throw(ArgumentError("valid dispersion combining rules require kij < 1"))

    mw = nothing
    if molar_mass !== nothing
        mw = Float64.(collect(molar_mass))
        length(mw) == n ||
            throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
        _finite_positive(mw, "molar_mass_g_mol")
    end

    return T, xv, mv, sv, ev, mw, km
end

function _diameters(T, sigma, epsilon)
    d = similar(sigma)
    @inbounds for i in eachindex(d)
        d[i] = sigma[i] *
               (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end
    return d
end

function _maximum_density(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    volume_sum = 0.0
    @inbounds for i in eachindex(x)
        volume_sum += x[i] * m[i] * d[i]^3
    end
    return ETA_SEARCH_LIMIT /
           ((pi / 6.0) * NUMBER_DENSITY_FACTOR * volume_sum)
end

function _coefficients(mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)

    @inbounds for j in 1:7
        a[j] = ACOEFF[j, 1] +
               f1 * ACOEFF[j, 2] +
               f2 * ACOEFF[j, 3]
        b[j] = BCOEFF[j, 1] +
               f1 * BCOEFF[j, 2] +
               f2 * BCOEFF[j, 3]
    end

    return a, b
end

function _core(T, rho, x, m, sigma, epsilon, kij)
    rho > 0.0 && isfinite(rho) ||
        throw(ArgumentError("density must be finite and positive"))

    ncomp = length(x)
    d = _diameters(T, sigma, epsilon)
    rho_num = rho * NUMBER_DENSITY_FACTOR

    zeta0 = 0.0
    zeta1 = 0.0
    zeta2 = 0.0
    zeta3 = 0.0

    @inbounds for i in 1:ncomp
        w = (pi / 6.0) * rho_num * x[i] * m[i]
        zeta0 += w
        zeta1 += w * d[i]
        zeta2 += w * d[i]^2
        zeta3 += w * d[i]^3
    end

    eta = zeta3
    0.0 < eta < ETA_LIMIT ||
        throw(DomainError(
            eta,
            "packing fraction is outside the physical calculation interval"
        ))

    om = 1.0 - eta
    mbar = sum(x .* m)
    zeta2cubed = zeta2^3

    ahs = (
        3.0 * zeta1 * zeta2 / om +
        zeta2cubed / (zeta3 * om^2) +
        (zeta2cubed / zeta3^2 - zeta0) * log(om)
    ) / zeta0

    zhs = eta / om +
          3.0 * zeta1 * zeta2 / (zeta0 * om^2) +
          (3.0 - eta) * zeta2cubed / (zeta0 * om^3)

    ahc = mbar * ahs
    zhc = mbar * zhs

    @inbounds for i in 1:ncomp
        q = d[i] / 2.0
        gii = 1.0 / om +
              q * 3.0 * zeta2 / om^2 +
              q^2 * 2.0 * zeta2^2 / om^3

        rho_dg = eta / om^2 +
                 q * (
                     3.0 * zeta2 / om^2 +
                     6.0 * zeta2 * eta / om^3
                 ) +
                 q^2 * (
                     4.0 * zeta2^2 / om^3 +
                     6.0 * zeta2^2 * eta / om^4
                 )

        chain_weight = x[i] * (m[i] - 1.0)
        ahc -= chain_weight * log(gii)
        zhc -= chain_weight * rho_dg / gii
    end

    avec, bvec = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0
    etapow = 1.0

    @inbounds for j in 0:6
        I1 += avec[j + 1] * etapow
        I2 += bvec[j + 1] * etapow
        detaI1 += avec[j + 1] * (j + 1.0) * etapow
        detaI2 += bvec[j + 1] * (j + 1.0) * etapow
        etapow *= eta
    end

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
           (1.0 - mbar) *
           (
               20.0 * eta -
               27.0 * eta^2 +
               12.0 * eta^3 -
               2.0 * eta^4
           ) / ((1.0 - eta) * (2.0 - eta))^2
    C1 = inv(cden)

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (
            2.0 * eta^3 +
            12.0 * eta^2 -
            48.0 * eta +
            40.0
        ) / ((1.0 - eta) * (2.0 - eta))^3
    )

    mix1 = 0.0
    mix2 = 0.0

    @inbounds for i in 1:ncomp, j in 1:ncomp
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsij_T = sqrt(epsilon[i] * epsilon[j]) *
                  (1.0 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        mix1 += weight * epsij_T
        mix2 += weight * epsij_T^2
    end

    adisp = -2.0 * pi * rho_num * I1 * mix1 -
            pi * rho_num * mbar * C1 * I2 * mix2

    zdisp = -2.0 * pi * rho_num * detaI1 * mix1 -
            pi * rho_num * mbar *
            (C1 * detaI2 + C2 * eta * I2) * mix2

    ares = ahc + adisp
    Z = 1.0 + zhc + zdisp
    return ares, Z, eta
end

_ares(T, rho, x, m, sigma, epsilon, kij) =
    first(_core(T, rho, x, m, sigma, epsilon, kij))

function _pressure(T, rho, x, m, sigma, epsilon, kij)
    ares, Z, eta = _core(T, rho, x, m, sigma, epsilon, kij)
    return rho * R * T * Z, Z, ares, eta
end

function _bisect_density(T, P, x, m, sigma, epsilon, kij, r1, r2)
    lo, hi = minmax(r1, r2)
    flo = _pressure(T, lo, x, m, sigma, epsilon, kij)[1] - P
    fhi = _pressure(T, hi, x, m, sigma, epsilon, kij)[1] - P

    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) == signbit(fhi) && return NaN

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _pressure(T, mid, x, m, sigma, epsilon, kij)[1] - P

        if abs(fm) <= max(1.0e-7 * P, 1.0e-4) ||
           (hi - lo) <= 2.0e-12 * max(mid, 1.0)
            return mid
        end

        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end

    return 0.5 * (lo + hi)
end

function _directional_density_root(
    T, P, x, m, sigma, epsilon, kij, phase
)
    rhomax = _maximum_density(T, x, m, sigma, epsilon)
    rhomin = max(1.0e-10, rhomax * 1.0e-13)
    loglo = log(rhomin)
    loghi = log(rhomax)
    nscan = 400

    if phase == "vapor"
        previous_rho = rhomin
        previous_f =
            _pressure(T, previous_rho, x, m, sigma, epsilon, kij)[1] - P

        for q in 1:nscan
            rho = exp(loglo + (loghi - loglo) * q / nscan)
            f = _pressure(T, rho, x, m, sigma, epsilon, kij)[1] - P

            if f == 0.0 || signbit(f) != signbit(previous_f)
                return _bisect_density(
                    T, P, x, m, sigma, epsilon, kij,
                    previous_rho, rho
                )
            end

            previous_rho = rho
            previous_f = f
        end
    else
        previous_rho = rhomax
        previous_f =
            _pressure(T, previous_rho, x, m, sigma, epsilon, kij)[1] - P

        for q in 1:nscan
            rho = exp(loghi + (loglo - loghi) * q / nscan)
            f = _pressure(T, rho, x, m, sigma, epsilon, kij)[1] - P

            if f == 0.0 || signbit(f) != signbit(previous_f)
                return _bisect_density(
                    T, P, x, m, sigma, epsilon, kij,
                    rho, previous_rho
                )
            end

            previous_rho = rho
            previous_f = f
        end
    end

    return NaN
end

function _all_density_roots(T, P, x, m, sigma, epsilon, kij)
    rhomax = _maximum_density(T, x, m, sigma, epsilon)
    rhomin = max(1.0e-10, rhomax * 1.0e-13)
    loglo = log(rhomin)
    loghi = log(rhomax)
    nscan = 520
    roots = Float64[]

    previous_rho = rhomin
    previous_f =
        _pressure(T, previous_rho, x, m, sigma, epsilon, kij)[1] - P

    for q in 1:nscan
        rho = exp(loglo + (loghi - loglo) * q / nscan)
        f = _pressure(T, rho, x, m, sigma, epsilon, kij)[1] - P

        if f == 0.0 || signbit(f) != signbit(previous_f)
            root = _bisect_density(
                T, P, x, m, sigma, epsilon, kij,
                previous_rho, rho
            )

            if isfinite(root) &&
               (
                   isempty(roots) ||
                   abs(root - roots[end]) > 1.0e-7 * root
               )
                push!(roots, root)
            end
        end

        previous_rho = rho
        previous_f = f
    end

    return roots
end

function _density_at_pressure(T, P, x, m, sigma, epsilon, kij, phase)
    if phase == "vapor" || phase == "liquid"
        return _directional_density_root(
            T, P, x, m, sigma, epsilon, kij, phase
        )
    end

    roots = _all_density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN

    best = roots[1]
    bestg = Inf

    for rho in roots
        ares, Z, _ = _core(T, rho, x, m, sigma, epsilon, kij)
        if Z > 0.0
            gres_RT = ares + (Z - 1.0) - log(Z)
            if gres_RT < bestg
                bestg = gres_RT
                best = rho
            end
        end
    end

    return best
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    _, Z, _ = _core(T, rho, x, m, sigma, epsilon, kij)
    Z > 0.0 || return fill(NaN, length(x))

    ncomp = length(x)
    result = Vector{Float64}(undef, ncomp)
    h = 1.0e-5

    for k in 1:ncomp
        function extensive(delta)
            ntotal = 1.0 + delta
            xn = copy(x)
            xn[k] += delta
            xn ./= ntotal
            return ntotal *
                   _ares(
                       T, rho * ntotal, xn,
                       m, sigma, epsilon, kij
                   )
        end

        if x[k] > 2.0h
            fm2 = extensive(-2.0h)
            fm1 = extensive(-h)
            fp1 = extensive(h)
            fp2 = extensive(2.0h)
            mu_RT =
                (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0h)
        else
            f0 = extensive(0.0)
            f1 = extensive(h)
            f2 = extensive(2.0h)
            f3 = extensive(3.0h)
            f4 = extensive(4.0h)
            mu_RT = (
                -25.0 * f0 +
                48.0 * f1 -
                36.0 * f2 +
                16.0 * f3 -
                3.0 * f4
            ) / (12.0h)
        end

        result[k] = mu_RT - log(Z)
    end

    return result
end

function _dadt(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-4, 1.0e-4 * T)
    h = min(h, 0.2 * T)

    fm2 = _ares(T - 2.0h, rho, x, m, sigma, epsilon, kij)
    fm1 = _ares(T - h, rho, x, m, sigma, epsilon, kij)
    fp1 = _ares(T + h, rho, x, m, sigma, epsilon, kij)
    fp2 = _ares(T + 2.0h, rho, x, m, sigma, epsilon, kij)

    return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0h)
end

function _failed_state(n)
    nanvec = fill(NaN, n)
    return (
        rho_mol_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        phi = nanvec,
        lnphi = copy(nanvec),
        converged = false
    )
end

function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T, xv, mv, sv, ev, _, km =
        _prepare_inputs(T_K, x, m, sigma_A, epsilon_K, kij)

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    try
        P, Z, ares, _ = _pressure(T, rho, xv, mv, sv, ev, km)
        ok = isfinite(P) &&
             isfinite(Z) &&
             isfinite(ares) &&
             P > 0.0 &&
             Z > 0.0

        return (
            P_Pa = ok ? P : NaN,
            Z = ok ? Z : NaN,
            Ares_J_mol = ok ? R * T * ares : NaN,
            converged = ok
        )
    catch err
        if err isa DomainError
            return (
                P_Pa = NaN,
                Z = NaN,
                Ares_J_mol = NaN,
                converged = false
            )
        end
        rethrow()
    end
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T, xv, mv, sv, ev, _, km =
        _prepare_inputs(
            T_K, x, m, sigma_A, epsilon_K, kij;
            molar_mass=molar_mass_g_mol
        )

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    rho = try
        _density_at_pressure(
            T, P, xv, mv, sv, ev, km, phase_name
        )
    catch err
        err isa DomainError ? NaN : rethrow()
    end

    isfinite(rho) || return _failed_state(length(xv))

    try
        ares, Z, _ = _core(T, rho, xv, mv, sv, ev, km)
        if !(isfinite(Z) && Z > 0.0)
            return _failed_state(length(xv))
        end

        lnphi = _lnphi(T, rho, xv, mv, sv, ev, km)
        all(isfinite, lnphi) ||
            return _failed_state(length(xv))

        dadt = _dadt(T, rho, xv, mv, sv, ev, km)
        Ares = R * T * ares
        Hres = R * T * (-T * dadt + Z - 1.0)
        Sres = R * (-T * dadt - ares)

        pressure_check = rho * R * T * Z
        ok = all(isfinite, (Ares, Hres, Sres, pressure_check)) &&
             abs(pressure_check - P) <= max(2.0e-6 * P, 0.1)

        return (
            rho_mol_m3 = rho,
            Z = Z,
            Ares_J_mol = Ares,
            Hres_J_mol = Hres,
            Sres_J_mol_K = Sres,
            phi = exp.(lnphi),
            lnphi = lnphi,
            converged = ok
        )
    catch err
        err isa DomainError &&
            return _failed_state(length(xv))
        rethrow()
    end
end

function _phase_properties(
    T, P, x, m, sigma, epsilon, kij, phase
)
    rho = _density_at_pressure(
        T, P, x, m, sigma, epsilon, kij, phase
    )
    isfinite(rho) || return nothing

    ares, Z, _ = _core(T, rho, x, m, sigma, epsilon, kij)
    Z > 0.0 || return nothing

    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij)
    all(isfinite, lnphi) || return nothing

    return (rho=rho, Z=Z, ares=ares, lnphi=lnphi)
end

function _logsumexp2(a, b)
    shift = max(a, b)
    return shift + log(exp(a - shift) + exp(b - shift))
end

function _normalized_fugacity_weights(x, lnK)
    l1 = log(x[1]) + lnK[1]
    l2 = log(x[2]) + lnK[2]
    logsum = _logsumexp2(l1, l2)
    y1 = exp(l1 - logsum)
    return [y1, 1.0 - y1], logsum
end

function _bubble_candidate_from_start(
    T, P, x, m, sigma, epsilon, kij, liquid, initial
)
    y = Float64.(initial)
    y .= max.(y, 1.0e-12)
    y ./= sum(y)
    damping = 0.20

    for iteration in 1:500
        vapor = try
            _phase_properties(
                T, P, y, m, sigma, epsilon, kij, "vapor"
            )
        catch
            nothing
        end
        vapor === nothing && return nothing
        liquid.rho > vapor.rho * 1.000001 || return nothing

        lnK = liquid.lnphi .- vapor.lnphi
        all(isfinite, lnK) || return nothing
        maximum(abs.(lnK)) < 700.0 || return nothing

        ynew, logsum = _normalized_fugacity_weights(x, lnK)
        err = maximum(abs.(ynew .- y))

        if err < 2.0e-11
            y .= ynew
            vapor = try
                _phase_properties(
                    T, P, y, m, sigma, epsilon, kij, "vapor"
                )
            catch
                nothing
            end
            vapor === nothing && return nothing
            liquid.rho > vapor.rho * 1.000001 || return nothing

            lnK = liquid.lnphi .- vapor.lnphi
            yfinal, logsum = _normalized_fugacity_weights(x, lnK)

            return (
                residual = logsum,
                y = yfinal,
                rho_liquid = liquid.rho,
                rho_vapor = vapor.rho
            )
        end

        if iteration > 80
            damping = 0.10
        elseif iteration > 30
            damping = 0.15
        end

        y .= (1.0 - damping) .* y .+ damping .* ynew
        y .= max.(y, 1.0e-12)
        y ./= sum(y)
    end

    return nothing
end

function _composition_sample(
    T, P, x, m, sigma, epsilon, kij, liquid, y1
)
    y1 = min(max(y1, 1.0e-10), 1.0 - 1.0e-10)
    y = [y1, 1.0 - y1]

    vapor = try
        _phase_properties(
            T, P, y, m, sigma, epsilon, kij, "vapor"
        )
    catch
        nothing
    end
    vapor === nothing && return nothing
    liquid.rho > vapor.rho * 1.000001 || return nothing

    lnK = liquid.lnphi .- vapor.lnphi
    all(isfinite, lnK) || return nothing
    ycalc, logsum = _normalized_fugacity_weights(x, lnK)

    return (
        error = ycalc[1] - y1,
        residual = logsum,
        y = y,
        rho_liquid = liquid.rho,
        rho_vapor = vapor.rho
    )
end

function _bisect_vapor_composition(
    T, P, x, m, sigma, epsilon, kij, liquid,
    left_y, right_y, left_sample, right_sample
)
    lo = left_y
    hi = right_y
    slo = left_sample
    shi = right_sample

    if slo.error == 0.0
        return slo
    elseif shi.error == 0.0
        return shi
    elseif signbit(slo.error) == signbit(shi.error)
        return nothing
    end

    best = abs(slo.error) < abs(shi.error) ? slo : shi

    for _ in 1:90
        mid = 0.5 * (lo + hi)
        smid = _composition_sample(
            T, P, x, m, sigma, epsilon, kij, liquid, mid
        )
        smid === nothing && return nothing

        if abs(smid.error) < abs(best.error)
            best = smid
        end

        if abs(smid.error) < 2.0e-12 ||
           hi - lo < 2.0e-12
            return smid
        end

        if signbit(smid.error) == signbit(slo.error)
            lo = mid
            slo = smid
        else
            hi = mid
            shi = smid
        end
    end

    return best
end

function _bubble_candidate_by_composition_scan(
    T, P, x, m, sigma, epsilon, kij, liquid
)
    points = Float64[1.0e-8]

    for q in 1:160
        push!(points, q / 161.0)
    end

    push!(points, 1.0 - 1.0e-8)

    previous_y = NaN
    previous_sample = nothing
    candidates = Any[]

    for y1 in points
        sample = _composition_sample(
            T, P, x, m, sigma, epsilon, kij, liquid, y1
        )

        if sample === nothing
            previous_y = NaN
            previous_sample = nothing
            continue
        end

        if abs(sample.error) < 2.0e-10
            push!(candidates, sample)
        elseif previous_sample !== nothing &&
               signbit(sample.error) != signbit(previous_sample.error)
            candidate = _bisect_vapor_composition(
                T, P, x, m, sigma, epsilon, kij, liquid,
                previous_y, y1, previous_sample, sample
            )
            candidate !== nothing && push!(candidates, candidate)
        end

        previous_y = y1
        previous_sample = sample
    end

    isempty(candidates) && return nothing

    best = candidates[1]
    best_gap = best.rho_liquid / best.rho_vapor

    for candidate in candidates[2:end]
        gap = candidate.rho_liquid / candidate.rho_vapor
        if gap > best_gap
            best = candidate
            best_gap = gap
        end
    end

    return (
        residual = best.residual,
        y = best.y,
        rho_liquid = best.rho_liquid,
        rho_vapor = best.rho_vapor
    )
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij)
    liquid = try
        _phase_properties(
            T, P, x, m, sigma, epsilon, kij, "liquid"
        )
    catch
        nothing
    end
    liquid === nothing && return nothing

    volatility = exp.(-epsilon ./ T)
    volatility_start = x .* volatility
    volatility_start ./= sum(volatility_start)

    starts = (
        volatility_start,
        [0.99, 0.01],
        [0.95, 0.05],
        [0.80, 0.20],
        [0.50, 0.50],
        [0.20, 0.80],
        [0.05, 0.95],
        [0.01, 0.99],
        copy(x)
    )

    candidates = Any[]

    for initial in starts
        candidate = _bubble_candidate_from_start(
            T, P, x, m, sigma, epsilon, kij, liquid, initial
        )
        candidate !== nothing && push!(candidates, candidate)
    end

    if isempty(candidates)
        return _bubble_candidate_by_composition_scan(
            T, P, x, m, sigma, epsilon, kij, liquid
        )
    end

    best = candidates[1]
    best_gap = best.rho_liquid / best.rho_vapor

    for candidate in candidates[2:end]
        gap = candidate.rho_liquid / candidate.rho_vapor
        if gap > best_gap
            best = candidate
            best_gap = gap
        end
    end

    return best
end

function _failed_bubble()
    return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T, x, mv, sv, ev, _, km =
        _prepare_inputs(
            T_K, x_liquid, m, sigma_A, epsilon_K, kij;
            molar_mass=molar_mass_g_mol
        )

    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    all(z -> z > 0.0, x) ||
        throw(ArgumentError(
            "binary bubble compositions must contain two positive mole fractions"
        ))

    logPmin = log(100.0)
    logPmax = log(1.0e9)
    nscan = 320

    previous_P = NaN
    previous_solution = nothing
    bracket = nothing

    for q in 0:nscan
        P = exp(logPmin + (logPmax - logPmin) * q / nscan)
        solution = _bubble_residual(T, P, x, mv, sv, ev, km)

        if solution === nothing
            previous_P = NaN
            previous_solution = nothing
            continue
        end

        if previous_solution !== nothing
            f1 = previous_solution.residual
            f2 = solution.residual

            if f1 == 0.0 ||
               f2 == 0.0 ||
               signbit(f1) != signbit(f2)
                bracket = (
                    previous_P, P,
                    previous_solution, solution
                )
                break
            end
        end

        previous_P = P
        previous_solution = solution
    end

    bracket === nothing && return _failed_bubble()

    Plo, Phi, slo, shi = bracket

    if Plo > Phi
        Plo, Phi = Phi, Plo
        slo, shi = shi, slo
    end

    if abs(slo.residual) < abs(shi.residual)
        final_solution = slo
        final_P = Plo
    else
        final_solution = shi
        final_P = Phi
    end

    for _ in 1:90
        Pmid = sqrt(Plo * Phi)
        smid = _bubble_residual(
            T, Pmid, x, mv, sv, ev, km
        )
        smid === nothing && return _failed_bubble()

        if abs(smid.residual) < abs(final_solution.residual)
            final_solution = smid
            final_P = Pmid
        end

        if abs(smid.residual) < 2.0e-10 ||
           log(Phi / Plo) < 2.0e-10
            final_solution = smid
            final_P = Pmid
            break
        end

        if signbit(smid.residual) == signbit(slo.residual)
            Plo = Pmid
            slo = smid
        else
            Phi = Pmid
            shi = smid
        end
    end

    y = final_solution.y ./ sum(final_solution.y)
    ok = isfinite(final_P) &&
         final_P > 0.0 &&
         all(isfinite, y) &&
         all(z -> z > 0.0, y) &&
         isfinite(final_solution.rho_liquid) &&
         isfinite(final_solution.rho_vapor) &&
         final_solution.rho_liquid >
             final_solution.rho_vapor > 0.0 &&
         abs(final_solution.residual) < 2.0e-6

    return (
        P_Pa = ok ? final_P : NaN,
        y_vapor = ok ? y : [NaN, NaN],
        rho_liquid_mol_m3 =
            ok ? final_solution.rho_liquid : NaN,
        rho_vapor_mol_m3 =
            ok ? final_solution.rho_vapor : NaN,
        converged = ok
    )
end

end