module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_LIMIT = 0.74045

# Gross and Sadowski (2001), Table 1. Rows correspond to powers 0:6.
const ACOEF = [
     0.9105631445   -0.3084016918   -0.0906148351;
     0.6361281449    0.1860531159    0.4527842806;
     2.6861347891   -2.5030047259    0.5962700728;
   -26.547362491    21.419793629    -1.7241829131;
    97.759208784   -65.255885330    -4.1302112531;
  -159.59154087     83.318680481    13.776631870;
    91.297774084   -33.746922930    -8.6728470368
]

const BCOEF = [
     0.7240946941   -0.5755498075    0.0976883116;
     2.2382791861    0.6995095521   -0.2557574982;
    -4.0025849485    3.8925673390   -9.1558561530;
   -21.003576815   -17.215471648    20.642075974;
    26.855641363   192.67226447    -38.804430052;
   206.55133841   -161.82646165     93.626774077;
  -355.60235612   -165.20769346    -29.666905585
]

function _vectors(x, m, sigma, epsilon; molar_mass=nothing)
    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    n = length(xv)

    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mv) == n || throw(DimensionMismatch("m and x must have the same length"))
    length(sv) == n || throw(DimensionMismatch("sigma_A and x must have the same length"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K and x must have the same length"))
    all(isfinite, xv) || throw(ArgumentError("composition contains a non-finite value"))
    all(z -> z >= 0.0, xv) || throw(ArgumentError("composition must be nonnegative"))
    sum(xv) > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    all(z -> isfinite(z) && z > 0.0, mv) || throw(ArgumentError("segment numbers must be positive"))
    all(z -> isfinite(z) && z > 0.0, sv) || throw(ArgumentError("segment diameters must be positive"))
    all(z -> isfinite(z) && z > 0.0, ev) || throw(ArgumentError("epsilon/k values must be positive"))
    xv ./= sum(xv)

    mm = nothing
    if molar_mass !== nothing
        mm = Float64.(collect(molar_mass))
        length(mm) == n || throw(DimensionMismatch("molar masses and x must have the same length"))
        all(z -> isfinite(z) && z > 0.0, mm) ||
            throw(ArgumentError("molar masses must be positive"))
    end
    return xv, mv, sv, ev, mm
end

function _kij_matrix(kij, n)
    K = Matrix{Float64}(kij)
    size(K) == (n, n) || throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij contains a non-finite value"))
    maximum(abs.(K .- transpose(K))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(K))) <= 1.0e-12 ||
        throw(ArgumentError("the diagonal of kij must be zero"))
    return K
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _chain_coefficients(mbar)
    q1 = (mbar - 1.0) / mbar
    q2 = (mbar - 1.0) * (mbar - 2.0) / (mbar * mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    for i in 1:7
        a[i] = ACOEF[i, 1] + q1 * ACOEF[i, 2] + q2 * ACOEF[i, 3]
        b[i] = BCOEF[i, 1] + q1 * BCOEF[i, 2] + q2 * BCOEF[i, 3]
    end
    return a, b
end

function _poly_and_derivative(c, eta)
    value = 0.0
    derivative_eta_times = 0.0
    eta_power = 1.0
    for j in 0:6
        value += c[j + 1] * eta_power
        derivative_eta_times += (j + 1) * c[j + 1] * eta_power
        eta_power *= eta
    end
    return value, derivative_eta_times
end

function _core(T, rho, x, m, sigma, epsilon, kij)
    if !(isfinite(T) && T > 0.0 && isfinite(rho) && rho > 0.0)
        return nothing
    end

    d = _diameters(T, sigma, epsilon)
    rho_number = rho * N_A * 1.0e-30
    xi = zeros(Float64, 4)
    prefactor = (pi / 6.0) * rho_number
    for n in 0:3
        xi[n + 1] = prefactor * sum(x .* m .* (d .^ n))
    end
    xi0, xi1, xi2, eta = xi

    if !(isfinite(eta) && eta > 0.0 && eta < ETA_LIMIT)
        return nothing
    end

    om = 1.0 - eta
    logom = log1p(-eta)
    mbar = sum(x .* m)

    ahs = (
        3.0 * xi1 * xi2 / om +
        xi2^3 / (eta * om^2) +
        (xi2^3 / eta^2 - xi0) * logom
    ) / xi0

    gdiag = Vector{Float64}(undef, length(x))
    for i in eachindex(x)
        q = d[i] / 2.0
        gdiag[i] = 1.0 / om + q * 3.0 * xi2 / om^2 +
                   q^2 * 2.0 * xi2^2 / om^3
    end
    if any(z -> !(isfinite(z) && z > 0.0), gdiag)
        return nothing
    end

    ahc = mbar * ahs
    for i in eachindex(x)
        ahc -= x[i] * (m[i] - 1.0) * log(gdiag[i])
    end

    F = 1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((1.0 - eta) * (2.0 - eta))^2
    if !(isfinite(F) && abs(F) > eps(Float64))
        return nothing
    end
    C1 = 1.0 / F
    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta) * (2.0 - eta))^3
    )

    acoef, bcoef = _chain_coefficients(mbar)
    I1, detaI1 = _poly_and_derivative(acoef, eta)
    I2, detaI2 = _poly_and_derivative(bcoef, eta)

    mix1 = 0.0
    mix2 = 0.0
    for i in eachindex(x), j in eachindex(x)
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        eij_T = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        mix1 += weight * eij_T
        mix2 += weight * eij_T^2
    end

    adisp = -2.0 * pi * rho_number * I1 * mix1 -
            pi * rho_number * mbar * C1 * I2 * mix2
    ares = ahc + adisp

    Zhs = eta / om +
          3.0 * xi1 * xi2 / (xi0 * om^2) +
          xi2^3 * (3.0 - eta) / (xi0 * om^3)

    Zhc = mbar * Zhs
    for i in eachindex(x)
        q = d[i] / 2.0
        rho_dg = eta / om^2 +
                 q * (3.0 * xi2 / om^2 + 6.0 * xi2 * eta / om^3) +
                 q^2 * (4.0 * xi2^2 / om^3 +
                        6.0 * xi2^2 * eta / om^4)
        Zhc -= x[i] * (m[i] - 1.0) * rho_dg / gdiag[i]
    end

    Zdisp = -2.0 * pi * rho_number * detaI1 * mix1 -
            pi * rho_number * mbar *
            (C1 * detaI2 + C2 * eta * I2) * mix2
    Z = 1.0 + Zhc + Zdisp
    P = rho * R * T * Z

    values = (ares, ahc, adisp, Z, Zhc, Zdisp, P, eta)
    all(isfinite, values) || return nothing
    return (
        ares=ares, ahc=ahc, adisp=adisp, Z=Z, Zhc=Zhc,
        Zdisp=Zdisp, P=P, eta=eta, d=d
    )
end

function _pressure_validated(T, rho, x, m, sigma, epsilon, kij)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    c === nothing && return NaN
    return c.P
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive"))
    isfinite(rho) && rho > 0.0 || throw(ArgumentError("molar density must be positive"))
    xv, mv, sv, ev, _ = _vectors(x, m, sigma_A, epsilon_K)
    K = _kij_matrix(kij, length(xv))
    c = _core(T, rho, xv, mv, sv, ev, K)
    if c === nothing
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    end
    return (
        P_Pa=c.P,
        Z=c.Z,
        Ares_J_mol=R * T * c.ares,
        converged=true
    )
end

function _bisect_density(T, target, lo, hi, flo, fhi, x, m, sigma, epsilon, kij)
    a, b = lo, hi
    fa, fb = flo, fhi
    for _ in 1:140
        mid = 0.5 * (a + b)
        fm = _pressure_validated(T, mid, x, m, sigma, epsilon, kij) - target
        if !isfinite(fm)
            b = mid
            fb = fm
            continue
        end
        if abs(fm) <= max(1.0e-7, 1.0e-10 * target) ||
           abs(b - a) <= 1.0e-11 * max(mid, 1.0)
            return mid
        end
        if signbit(fa) == signbit(fm)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
    end
    return 0.5 * (a + b)
end

function _density_roots(T, target, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    eta_per_rho = (pi / 6.0) * N_A * 1.0e-30 * sum(x .* m .* d.^3)
    rho_max = ETA_LIMIT / eta_per_rho

    etas_log = exp.(range(log(1.0e-14), log(1.0e-2), length=260))
    etas_lin = collect(range(1.0e-2, ETA_LIMIT, length=1000))
    etas = sort!(unique(vcat(0.0, etas_log, etas_lin)))
    rhos = etas ./ eta_per_rho

    roots = Float64[]
    last_rho = 0.0
    last_f = -target
    for rho in rhos[2:end]
        p = _pressure_validated(T, rho, x, m, sigma, epsilon, kij)
        if !isfinite(p)
            continue
        end
        f = p - target
        if f == 0.0
            push!(roots, rho)
        elseif signbit(f) != signbit(last_f)
            root = _bisect_density(
                T, target, last_rho, rho, last_f, f,
                x, m, sigma, epsilon, kij
            )
            if isempty(roots) || abs(root - roots[end]) > 1.0e-7 * max(root, 1.0)
                push!(roots, root)
            end
        end
        last_rho, last_f = rho, f
    end
    filter!(r -> isfinite(r) && r > 0.0 && r < rho_max, roots)
    return roots
end

function _select_density(roots, phase, T, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN
    phase == :vapor && return first(roots)
    phase == :liquid && return last(roots)

    best = roots[1]
    best_g = Inf
    for rho in roots
        c = _core(T, rho, x, m, sigma, epsilon, kij)
        c === nothing && continue
        # At fixed T, P, and composition, omitted ideal terms are common.
        score = c.ares + c.Z - 1.0 + log(rho)
        if score < best_g
            best_g = score
            best = rho
        end
    end
    return best
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-4, 2.0e-5 * T)
    if T - 2.0 * h <= 0.0
        h = T / 5.0
    end
    fm2 = _core(T - 2.0 * h, rho, x, m, sigma, epsilon, kij)
    fm1 = _core(T - h, rho, x, m, sigma, epsilon, kij)
    fp1 = _core(T + h, rho, x, m, sigma, epsilon, kij)
    fp2 = _core(T + 2.0 * h, rho, x, m, sigma, epsilon, kij)
    any(z -> z === nothing, (fm2, fm1, fp1, fp2)) && return NaN
    return (fm2.ares - 8.0 * fm1.ares + 8.0 * fp1.ares - fp2.ares) / (12.0 * h)
end

function _total_reduced_helmholtz(T, base_rho, amounts, m, sigma, epsilon, kij)
    nt = sum(amounts)
    nt > 0.0 || return NaN
    any(z -> z < 0.0, amounts) && return NaN
    composition = amounts ./ nt
    rho = base_rho * nt
    c = _core(T, rho, composition, m, sigma, epsilon, kij)
    c === nothing && return NaN
    return nt * c.ares
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    ncomp = length(x)
    result = Vector{Float64}(undef, ncomp)
    base = copy(x)
    F0 = _total_reduced_helmholtz(T, rho, base, m, sigma, epsilon, kij)

    for k in 1:ncomp
        h = 1.0e-6 * max(1.0, base[k])
        if base[k] > 1.1 * h
            plus = copy(base)
            minus = copy(base)
            plus[k] += h
            minus[k] -= h
            Fp = _total_reduced_helmholtz(T, rho, plus, m, sigma, epsilon, kij)
            Fm = _total_reduced_helmholtz(T, rho, minus, m, sigma, epsilon, kij)
            mu_res = (Fp - Fm) / (2.0 * h)
        else
            plus1 = copy(base)
            plus2 = copy(base)
            plus1[k] += h
            plus2[k] += 2.0 * h
            F1 = _total_reduced_helmholtz(T, rho, plus1, m, sigma, epsilon, kij)
            F2 = _total_reduced_helmholtz(T, rho, plus2, m, sigma, epsilon, kij)
            mu_res = (-3.0 * F0 + 4.0 * F1 - F2) / (2.0 * h)
        end
        result[k] = mu_res - log(Z)
    end
    return result
end

function _failed_state(n)
    return (
        rho_mol_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        mass_density_kg_m3=NaN,
        converged=false
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase
)
    T = Float64(T_K)
    P = Float64(P_Pa)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive"))
    isfinite(P) && P > 0.0 || throw(ArgumentError("pressure must be positive"))

    xv, mv, sv, ev, mm = _vectors(
        x, m, sigma_A, epsilon_K; molar_mass=molar_mass_g_mol
    )
    K = _kij_matrix(kij, length(xv))
    phase_symbol = Symbol(lowercase(String(phase)))
    phase_symbol in (:stable, :vapor, :liquid) ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    roots = _density_roots(T, P, xv, mv, sv, ev, K)
    rho = _select_density(roots, phase_symbol, T, xv, mv, sv, ev, K)
    isfinite(rho) || return _failed_state(length(xv))

    c = _core(T, rho, xv, mv, sv, ev, K)
    c === nothing && return _failed_state(length(xv))
    c.Z > 0.0 || return _failed_state(length(xv))

    dadt = _temperature_derivative(T, rho, xv, mv, sv, ev, K)
    isfinite(dadt) || return _failed_state(length(xv))
    lnphi = _lnphi(T, rho, xv, mv, sv, ev, K, c.Z)
    all(isfinite, lnphi) || return _failed_state(length(xv))
    phi = exp.(clamp.(lnphi, -700.0, 700.0))

    Ares = R * T * c.ares
    Hres = R * T * (-T * dadt + c.Z - 1.0)
    # Residual entropy at the specified density: -d(Ares)/dT at V,n.
    Sres = -R * (c.ares + T * dadt)
    mass_density = rho * sum(xv .* mm) / 1000.0

    return (
        rho_mol_m3=rho,
        Z=c.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=phi,
        mass_density_kg_m3=mass_density,
        converged=true
    )
end

function _bubble_residual(T, P, x, m, sigma, epsilon, mm, kij; initial_y=nothing)
    liquid = evaluate_state(T, P, x, m, sigma, epsilon, mm, kij, "liquid")
    liquid.converged || return nothing

    y = initial_y === nothing ? copy(x) : copy(initial_y)
    y ./= sum(y)
    S = NaN
    vapor = nothing

    for _ in 1:70
        vapor = evaluate_state(T, P, y, m, sigma, epsilon, mm, kij, "vapor")
        vapor.converged || return nothing
        delta = clamp.(liquid.lnphi .- vapor.lnphi, -100.0, 100.0)
        Kvalues = exp.(delta)
        terms = x .* Kvalues
        S = sum(terms)
        isfinite(S) && S > 0.0 || return nothing
        ynew = terms ./ S
        if maximum(abs.(ynew .- y)) < 2.0e-10
            y = ynew
            vapor = evaluate_state(T, P, y, m, sigma, epsilon, mm, kij, "vapor")
            vapor.converged || return nothing
            delta = clamp.(liquid.lnphi .- vapor.lnphi, -100.0, 100.0)
            S = sum(x .* exp.(delta))
            return (
                residual=log(S), y=y, liquid=liquid, vapor=vapor
            )
        end
        y = 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)
    end
    return nothing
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

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive"))
    x, mv, sv, ev, mm = _vectors(
        x_liquid, m, sigma_A, epsilon_K; molar_mass=molar_mass_g_mol
    )
    length(x) == 2 || throw(ArgumentError("bubble_point requires exactly two components"))
    K = _kij_matrix(kij, 2)

    pressures = exp.(range(log(1.0), log(1.0e9), length=100))
    previous = nothing
    bracket = nothing

    for P in pressures
        current = _bubble_residual(T, P, x, mv, sv, ev, mm, K)
        current === nothing && continue
        if abs(current.residual) < 1.0e-8
            return (
                P_Pa=P,
                y_vapor=current.y ./ sum(current.y),
                rho_liquid_mol_m3=current.liquid.rho_mol_m3,
                rho_vapor_mol_m3=current.vapor.rho_mol_m3,
                converged=true
            )
        end
        if previous !== nothing &&
           signbit(previous.value.residual) != signbit(current.residual)
            bracket = (previous.P, P, previous.value, current)
            break
        end
        previous = (P=P, value=current)
    end

    bracket === nothing && return _failed_bubble()
    Plo, Phi, vlo, vhi = bracket

    best = abs(vlo.residual) < abs(vhi.residual) ? (Plo, vlo) : (Phi, vhi)
    for _ in 1:80
        Pmid = sqrt(Plo * Phi)
        yguess = abs(log(Pmid / Plo)) < abs(log(Phi / Pmid)) ? vlo.y : vhi.y
        vmid = _bubble_residual(
            T, Pmid, x, mv, sv, ev, mm, K; initial_y=yguess
        )
        if vmid === nothing
            Pmid = 0.5 * (Plo + Phi)
            vmid = _bubble_residual(T, Pmid, x, mv, sv, ev, mm, K)
            vmid === nothing && return _failed_bubble()
        end

        if abs(vmid.residual) < abs(best[2].residual)
            best = (Pmid, vmid)
        end
        if abs(vmid.residual) < 2.0e-8 ||
           abs(Phi - Plo) <= 1.0e-8 * max(Pmid, 1.0)
            best = (Pmid, vmid)
            break
        end

        if signbit(vlo.residual) == signbit(vmid.residual)
            Plo, vlo = Pmid, vmid
        else
            Phi, vhi = Pmid, vmid
        end
    end

    Pfinal, result = best
    converged = abs(result.residual) < 2.0e-6
    return (
        P_Pa=Pfinal,
        y_vapor=result.y ./ sum(result.y),
        rho_liquid_mol_m3=result.liquid.rho_mol_m3,
        rho_vapor_mol_m3=result.vapor.rho_mol_m3,
        converged=converged
    )
end

end # module