module PCSAFT

using LinearAlgebra: dot

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.7404

const A0 = (
     0.9105631445,   0.6361281449,   2.6861347891,
   -26.547362491,   97.759208784, -159.59154087,
    91.297774084
)
const A1 = (
    -0.3084016918,   0.1860531159,  -2.5030047259,
    21.419793629,  -65.255885330,   83.318680481,
   -33.746922930
)
const A2 = (
    -0.0906148351,   0.4527842806,   0.5962700728,
    -1.7241829131,  -4.1302112531,  13.776631870,
    -8.6728470368
)
const B0 = (
     0.7240946941,   2.2382791861,  -4.0025849485,
   -21.003576815,   26.855641363,  206.55133841,
  -355.60235612
)
const B1 = (
    -0.5755498075,   0.6995095521,   3.8925673390,
   -17.215471648,  192.67226447,  -161.82646165,
  -165.20769346
)
const B2 = (
     0.0976883116,  -0.2557574982,  -9.1558561530,
    20.642075974,  -38.804430052,   93.626774077,
   -29.666905585
)

function _inputs(x, m, sigma, epsilon, kij; molar_mass=nothing)
    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    n = length(xv)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mv) == n || throw(DimensionMismatch("m and x have different lengths"))
    length(sv) == n || throw(DimensionMismatch("sigma_A and x have different lengths"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K and x have different lengths"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be an n by n matrix"))

    kv = Float64.(kij)
    all(isfinite, xv) || throw(ArgumentError("composition contains a non-finite value"))
    all(isfinite, mv) || throw(ArgumentError("m contains a non-finite value"))
    all(isfinite, sv) || throw(ArgumentError("sigma_A contains a non-finite value"))
    all(isfinite, ev) || throw(ArgumentError("epsilon_K contains a non-finite value"))
    all(isfinite, kv) || throw(ArgumentError("kij contains a non-finite value"))
    all(v -> v >= 0.0, xv) || throw(ArgumentError("mole fractions must be nonnegative"))
    all(v -> v > 0.0, mv) || throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, sv) || throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0.0, ev) || throw(ArgumentError("segment energies must be positive"))

    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    abs(sx - 1.0) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    for i in 1:n
        abs(kv[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in (i + 1):n
            isapprox(kv[i, j], kv[j, i]; atol=1e-12, rtol=1e-12) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    if molar_mass === nothing
        return xv, mv, sv, ev, kv, nothing
    end

    mw = Float64.(collect(molar_mass))
    length(mw) == n ||
        throw(DimensionMismatch("molar_mass_g_mol and x have different lengths"))
    all(v -> isfinite(v) && v > 0.0, mw) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    return xv, mv, sv, ev, kv, mw
end

function _core(T, rho, x, m, sigma, epsilon, kij)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    rhon = rho * N_A * 1e-30
    mbar = dot(x, m)

    zeta = ntuple(q -> begin
        s = 0.0
        @inbounds for i in eachindex(x)
            s += x[i] * m[i] * d[i]^(q - 1)
        end
        (pi / 6.0) * rhon * s
    end, 4)

    z0, z1, z2, eta = zeta
    if !(eta > 0.0 && eta < ETA_MAX)
        return nothing
    end

    om = 1.0 - eta
    zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 - eta) * z2^3 / (z0 * om^3)

    n = length(x)
    gii = Vector{Float64}(undef, n)
    rhodg = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        q = d[i] / 2.0
        gii[i] = 1.0 / om + q * 3.0 * z2 / om^2 +
                 q^2 * 2.0 * z2^2 / om^3
        rhodg[i] = eta / om^2 +
                   q * (3.0 * z2 / om^2 + 6.0 * z2 * eta / om^3) +
                   q^2 * (4.0 * z2^2 / om^3 +
                          6.0 * z2^2 * eta / om^4)
    end

    zhc = mbar * zhs
    @inbounds for i in 1:n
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

    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    ai = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bi = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)

    I1 = 0.0
    I2 = 0.0
    d_etaI1 = 0.0
    d_etaI2 = 0.0
    @inbounds for j in 0:6
        ep = eta^j
        I1 += ai[j + 1] * ep
        I2 += bi[j + 1] * ep
        d_etaI1 += ai[j + 1] * (j + 1.0) * ep
        d_etaI2 += bi[j + 1] * (j + 1.0) * ep
    end

    mix1 = 0.0
    mix2 = 0.0
    @inbounds for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        pref = x[i] * x[j] * m[i] * m[j] * sij^3
        mix1 += pref * eij / T
        mix2 += pref * (eij / T)^2
    end

    zdisp = -2.0 * pi * rhon * d_etaI1 * mix1 -
            pi * rhon * mbar *
            (c1 * d_etaI2 + c2 * eta * I2) * mix2
    Z = 1.0 + zhc + zdisp

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs
    @inbounds for i in 1:n
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * pi * rhon * I1 * mix1 -
            pi * rhon * mbar * c1 * I2 * mix2
    ares = ahc + adisp
    P = Z * R * T * rho

    return (; P, Z, ares, eta)
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    denom = 0.0
    @inbounds for i in eachindex(x)
        denom += x[i] * m[i] * d[i]^3
    end
    rhon = 6.0 * eta / (pi * denom)
    return rhon / (N_A * 1e-30)
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    grid = vcat(
        exp.(range(log(1e-12), log(0.08); length=190)),
        collect(range(0.08, 0.70; length=280))
    )
    sort!(unique!(grid))

    f(eta) = begin
        rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
        c = _core(T, rho, x, m, sigma, epsilon, kij)
        c === nothing ? NaN : c.P - Ptarget
    end

    roots_eta = Float64[]
    ea = grid[1]
    fa = f(ea)

    for ib in 2:length(grid)
        eb = grid[ib]
        fb = f(eb)

        if isfinite(fa) && fa == 0.0
            push!(roots_eta, ea)
        end

        if isfinite(fa) && isfinite(fb) && signbit(fa) != signbit(fb)
            lo, hi = ea, eb
            flo = fa
            for _ in 1:100
                mid = 0.5 * (lo + hi)
                fm = f(mid)
                if !isfinite(fm)
                    hi = mid
                    continue
                end
                if signbit(flo) != signbit(fm)
                    hi = mid
                else
                    lo, flo = mid, fm
                end
                if hi - lo <= 2e-13 * max(mid, 1e-8)
                    break
                end
            end
            push!(roots_eta, 0.5 * (lo + hi))
        end

        ea, fa = eb, fb
    end

    sort!(roots_eta)
    filtered = Float64[]
    for eta in roots_eta
        if isempty(filtered) ||
           abs(eta - filtered[end]) > 1e-7 * max(eta, filtered[end], 1e-8)
            push!(filtered, eta)
        end
    end

    return [_rho_from_eta(T, eta, x, m, sigma, epsilon)
            for eta in filtered]
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    elseif phase == "stable"
        values = map(roots) do rho
            c = _core(T, rho, x, m, sigma, epsilon, kij)
            if c === nothing || !(c.Z > 0.0)
                Inf
            else
                c.ares + c.Z - 1.0 - log(c.Z)
            end
        end
        return roots[argmin(values)]
    end

    throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
end

function _mu_residual(T, rho, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    result = Vector{Float64}(undef, ncomp)
    base = _core(T, rho, x, m, sigma, epsilon, kij)
    base === nothing && return fill(NaN, ncomp)
    F0 = base.ares

    @inbounds for k in 1:ncomp
        if x[k] > 2e-6
            h = 1e-6
            np = copy(x)
            nm = copy(x)
            np[k] += h
            nm[k] -= h
            ntp = 1.0 + h
            ntm = 1.0 - h
            xp = np ./ ntp
            xm = nm ./ ntm
            cp = _core(T, rho * ntp, xp, m, sigma, epsilon, kij)
            cm = _core(T, rho * ntm, xm, m, sigma, epsilon, kij)
            if cp === nothing || cm === nothing
                result[k] = NaN
            else
                result[k] = (ntp * cp.ares - ntm * cm.ares) / (2.0 * h)
            end
        else
            h = 1e-7
            np = copy(x)
            np[k] += h
            ntp = 1.0 + h
            xp = np ./ ntp
            cp = _core(T, rho * ntp, xp, m, sigma, epsilon, kij)
            result[k] = cp === nothing ? NaN : (ntp * cp.ares - F0) / h
        end
    end
    return result
end

function _phase_properties(T, P, x, m, sigma, epsilon, kij, phase)
    rho = _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    if !isfinite(rho)
        return nothing
    end

    c = _core(T, rho, x, m, sigma, epsilon, kij)
    if c === nothing || !(c.Z > 0.0)
        return nothing
    end

    mu = _mu_residual(T, rho, x, m, sigma, epsilon, kij)
    lnphi = mu .- log(c.Z)
    return (; rho, c.Z, c.ares, c.P, lnphi)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    xv, mv, sv, ev, kv, _ = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _core(T, rho, xv, mv, sv, ev, kv)

    if c === nothing || !isfinite(c.P) || !isfinite(c.Z)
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
        converged=c.Z > 0.0
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    xv, mv, sv, ev, kv, mw =
        _inputs(x, m, sigma_A, epsilon_K, kij;
                molar_mass=molar_mass_g_mol)
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    st = _phase_properties(T, P, xv, mv, sv, ev, kv, ph)
    if st === nothing
        nanv = fill(NaN, length(xv))
        return (
            rho_mol_m3=NaN,
            rho_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=nanv,
            phi=nanv,
            converged=false
        )
    end

    hT = 1e-4 * T
    cp = _core(T + hT, st.rho, xv, mv, sv, ev, kv)
    cm = _core(T - hT, st.rho, xv, mv, sv, ev, kv)

    if cp === nothing || cm === nothing
        dadt = NaN
    else
        dadt = (cp.ares - cm.ares) / (2.0 * hT)
    end

    hres_rt = -T * dadt + st.Z - 1.0

    # Residual entropy in the constant-volume convention associated with
    # the supplied residual Helmholtz energy:
    # Sres/R = -T*(partial ares/partial T)_rho,x - ares.
    sres_r = -T * dadt - st.ares

    pressure_error = abs(st.P - P) / P
    ok = isfinite(dadt) &&
         all(isfinite, st.lnphi) &&
         pressure_error < 1e-7

    return (
        rho_mol_m3=st.rho,
        rho_kg_m3=st.rho * dot(xv, mw) / 1000.0,
        Z=st.Z,
        Ares_J_mol=R * T * st.ares,
        Hres_J_mol=R * T * hres_rt,
        Sres_J_mol_K=R * sres_r,
        lnphi=st.lnphi,
        phi=exp.(st.lnphi),
        converged=ok
    )
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    x, mv, sv, ev, kv, _ =
        _inputs(x_liquid, m, sigma_A, epsilon_K, kij;
                molar_mass=molar_mass_g_mol)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point supports binary systems"))
    all(v -> v > 0.0, x) ||
        throw(ArgumentError("binary bubble compositions must be strictly positive"))

    attraction = mv .* ev
    weights = x .* exp.(clamp.(
        -2.0 .* (attraction .- minimum(attraction)) ./ T,
        -50.0, 50.0
    ))
    y = weights ./ sum(weights)

    P = 1.0e3
    liquid = nothing
    vapor = nothing

    for _ in 1:160
        liquid = _phase_properties(T, P, x, mv, sv, ev, kv, "liquid")
        vapor = _phase_properties(T, P, y, mv, sv, ev, kv, "vapor")

        if liquid === nothing || vapor === nothing
            P = max(1.0, 0.5 * P)
            continue
        end

        logterms = log.(x) .+ liquid.lnphi .- vapor.lnphi
        shift = maximum(logterms)
        logS = shift + log(sum(exp.(logterms .- shift)))
        ytarget = exp.(logterms .- logS)
        ytarget ./= sum(ytarget)

        erry = maximum(abs.(ytarget .- y))
        y .= 0.40 .* y .+ 0.60 .* ytarget
        y ./= sum(y)

        if abs(logS) < 2e-10 && erry < 2e-9
            y .= ytarget
            break
        end

        P *= exp(clamp(0.70 * logS, -1.5, 1.5))
        P = clamp(P, 1.0, 1.0e10)
    end

    liquid = _phase_properties(T, P, x, mv, sv, ev, kv, "liquid")
    vapor = _phase_properties(T, P, y, mv, sv, ev, kv, "vapor")

    if liquid === nothing || vapor === nothing
        return (
            P_Pa=P,
            y_vapor=y,
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    residual = log.(x) .+ liquid.lnphi .-
               log.(y) .- vapor.lnphi
    distinct = liquid.rho > vapor.rho * (1.0 + 1e-4)
    pressure_ok = abs(liquid.P - P) / P < 1e-7 &&
                  abs(vapor.P - P) / P < 1e-7
    ok = distinct && pressure_ok &&
         maximum(abs.(residual)) < 2e-6 &&
         all(v -> isfinite(v) && v > 0.0, y) &&
         isfinite(P) && P > 0.0

    return (
        P_Pa=P,
        y_vapor=y ./ sum(y),
        rho_liquid_mol_m3=liquid.rho,
        rho_vapor_mol_m3=vapor.rho,
        converged=ok
    )
end

end