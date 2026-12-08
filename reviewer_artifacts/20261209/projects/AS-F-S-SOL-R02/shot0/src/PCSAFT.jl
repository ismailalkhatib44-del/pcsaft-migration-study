module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point
export residual_helmholtz, R_GAS, AVOGADRO

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.74045

# Gross and Sadowski (2001), Table 1. Rows correspond to powers 0:6.
const A0 = Float64[
     0.9105631445,
     0.6361281449,
     2.6861347891,
   -26.547362491,
    97.759208784,
  -159.59154087,
    91.297774084
]
const A1 = Float64[
    -0.3084016918,
     0.1860531159,
    -2.5030047259,
    21.419793629,
   -65.255885330,
    83.318680481,
   -33.746922930
]
const A2 = Float64[
    -0.0906148351,
     0.4527842806,
     0.5962700728,
    -1.7241829131,
    -4.1302112531,
    13.776631870,
    -8.6728470368
]
const B0 = Float64[
     0.7240946941,
     2.2382791861,
    -4.0025849485,
   -21.003576815,
    26.855641363,
   206.55133841,
  -355.60235612
]
const B1 = Float64[
    -0.5755498075,
     0.6995095521,
     3.8925673390,
   -17.215471648,
   192.67226447,
  -161.82646165,
  -165.20769346
]
const B2 = Float64[
     0.0976883116,
    -0.2557574982,
    -9.1558561530,
    20.642075974,
   -38.804430052,
    93.626774077,
   -29.666905585
]

function _normalized_composition(x)
    xv = Float64.(collect(x))
    isempty(xv) && throw(ArgumentError("composition must not be empty"))
    all(isfinite, xv) || throw(ArgumentError("composition contains a nonfinite value"))
    all(v -> v >= 0.0, xv) || throw(ArgumentError("composition must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    isapprox(sx, 1.0; atol=1e-8, rtol=1e-8) ||
        throw(ArgumentError("composition must sum to one"))
    xv ./= sx
    return xv
end

function _prepare(x, m, sigma_A, epsilon_K, kij)
    xv = _normalized_composition(x)
    n = length(xv)
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))

    length(mv) == n || throw(DimensionMismatch("m and x must have the same length"))
    length(sv) == n || throw(DimensionMismatch("sigma_A and x must have the same length"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K and x must have the same length"))
    all(isfinite, mv) && all(v -> v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers m must be finite and positive"))
    all(isfinite, sv) && all(v -> v > 0.0, sv) ||
        throw(ArgumentError("all sigma_A values must be finite and positive"))
    all(isfinite, ev) && all(v -> v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be finite and positive"))

    kij isa AbstractMatrix || throw(DimensionMismatch("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be an n-by-n matrix"))
    kv = Float64.(kij)
    all(isfinite, kv) || throw(ArgumentError("kij contains a nonfinite value"))
    maximum(abs.(kv .- transpose(kv))) <= 1e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    for i in 1:n
        abs(kv[i, i]) <= 1e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        kv[i, i] = 0.0
    end

    return (x=xv, m=mv, sigma=sv, epsilon=ev, kij=kv)
end

function _validate_masses(molar_mass_g_mol, n)
    mass = Float64.(collect(molar_mass_g_mol))
    length(mass) == n ||
        throw(DimensionMismatch("molar_mass_g_mol and x must have the same length"))
    all(isfinite, mass) && all(v -> v > 0.0, mass) ||
        throw(ArgumentError("all molar masses must be finite and positive"))
    return mass
end

@inline function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

@inline function _number_density_A3(rho_mol_m3)
    return rho_mol_m3 * AVOGADRO / ANGSTROM3_PER_M3
end

function _moments(rhoN, x, m, d)
    z = Vector{Float64}(undef, 4)
    prefactor = pi * rhoN / 6.0
    for n in 0:3
        z[n + 1] = prefactor * sum(x .* m .* (d .^ n))
    end
    return z
end

function _dispersion_coefficients(mbar)
    q1 = (mbar - 1.0) / mbar
    q2 = (mbar - 1.0) * (mbar - 2.0) / (mbar * mbar)
    a = A0 .+ q1 .* A1 .+ q2 .* A2
    b = B0 .+ q1 .* B1 .+ q2 .* B2
    return a, b
end

function _mixing_sums(T, x, m, sigma, epsilon, kij)
    n = length(x)
    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij_T = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        s1 += weight * epsilonij_T
        s2 += weight * epsilonij_T^2
    end
    return s1, s2
end

function _hard_sphere_ares(z)
    z0, z1, z2, z3 = z
    if z3 <= 1e-14
        return 0.0
    end
    om = 1.0 - z3
    return (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * log(om)
    ) / z0
end

@inline function _g_contact(di, dj, z2, z3)
    h = di * dj / (di + dj)
    om = 1.0 - z3
    return 1.0 / om + h * 3.0 * z2 / om^2 +
           h^2 * 2.0 * z2^2 / om^3
end

function _c1(eta, mbar)
    om = 1.0 - eta
    q = (1.0 - eta) * (2.0 - eta)
    denominator =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) / q^2
    return inv(denominator)
end

function _ares(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    rho_mol_m3 >= 0.0 || throw(ArgumentError("molar density must be nonnegative"))
    rho_mol_m3 == 0.0 && return 0.0

    rhoN = _number_density_A3(rho_mol_m3)
    d = _diameters(T, sigma, epsilon)
    z = _moments(rhoN, x, m, d)
    eta = z[4]
    eta < 0.999999 || return NaN

    mbar = sum(x .* m)
    ahs = _hard_sphere_ares(z)
    chain = 0.0
    for i in eachindex(x)
        gii = _g_contact(d[i], d[i], z[3], eta)
        gii > 0.0 || return NaN
        chain += x[i] * (m[i] - 1.0) * log(gii)
    end
    ahc = mbar * ahs - chain

    a, b = _dispersion_coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    for j in 0:6
        I1 += a[j + 1] * eta^j
        I2 += b[j + 1] * eta^j
    end
    mix1, mix2 = _mixing_sums(T, x, m, sigma, epsilon, kij)
    C1 = _c1(eta, mbar)
    adisp = -2.0 * pi * rhoN * I1 * mix1 -
            pi * rhoN * mbar * C1 * I2 * mix2

    return ahc + adisp
end

function residual_helmholtz(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be finite and positive"))
    isfinite(rho) && rho >= 0.0 || throw(ArgumentError("molar density must be finite and nonnegative"))
    p = _prepare(x, m, sigma_A, epsilon_K, kij)
    return R_GAS * T * _ares(T, rho, p.x, p.m, p.sigma, p.epsilon, p.kij)
end

function _hard_sphere_zres(z)
    z0, z1, z2, z3 = z
    om = 1.0 - z3
    return z3 / om +
           3.0 * z1 * z2 / (z0 * om^2) +
           z2^3 * (3.0 - z3) / (z0 * om^3)
end

function _rho_dg(di, dj, z2, z3)
    h = di * dj / (di + dj)
    om = 1.0 - z3
    return z3 / om^2 +
           h * (3.0 * z2 / om^2 + 6.0 * z2 * z3 / om^3) +
           h^2 * (4.0 * z2^2 / om^3 + 6.0 * z2^2 * z3 / om^4)
end

function _zfactor(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    rho_mol_m3 == 0.0 && return 1.0
    rhoN = _number_density_A3(rho_mol_m3)
    d = _diameters(T, sigma, epsilon)
    z = _moments(rhoN, x, m, d)
    eta = z[4]
    eta < 0.999999 || return NaN

    mbar = sum(x .* m)
    Zhs = _hard_sphere_zres(z)
    chain_z = 0.0
    for i in eachindex(x)
        gii = _g_contact(d[i], d[i], z[3], eta)
        chain_z += x[i] * (m[i] - 1.0) *
                   _rho_dg(d[i], d[i], z[3], eta) / gii
    end
    Zhc = mbar * Zhs - chain_z

    a, b = _dispersion_coefficients(mbar)
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0
    for j in 0:6
        detaI1 += (j + 1.0) * a[j + 1] * eta^j
        detaI2 += (j + 1.0) * b[j + 1] * eta^j
        I2 += b[j + 1] * eta^j
    end

    C1 = _c1(eta, mbar)
    om = 1.0 - eta
    q = (1.0 - eta) * (2.0 - eta)
    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) / q^3
    )

    mix1, mix2 = _mixing_sums(T, x, m, sigma, epsilon, kij)
    Zdisp = -2.0 * pi * rhoN * detaI1 * mix1 -
            pi * rhoN * mbar * (C1 * detaI2 + C2 * eta * I2) * mix2

    return 1.0 + Zhc + Zdisp
end

@inline function _packing_fraction(T, rho, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    return pi * _number_density_A3(rho) * sum(x .* m .* d.^3) / 6.0
end

@inline function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    denominator = pi * AVOGADRO * sum(x .* m .* d.^3)
    return 6.0 * eta * ANGSTROM3_PER_M3 / denominator
end

@inline function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    Z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
    return rho * R_GAS * T * Z
end

function _thermo_density(T, rho, x, m, sigma, epsilon, kij)
    eta = _packing_fraction(T, rho, x, m, sigma, epsilon)
    if !(isfinite(eta) && 0.0 <= eta < ETA_MAX)
        return (P=NaN, Z=NaN, ares=NaN, Ares=NaN,
                Hres=NaN, Sres=NaN, converged=false)
    end

    ares = _ares(T, rho, x, m, sigma, epsilon, kij)
    Z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
    P = rho * R_GAS * T * Z
    hT = max(1e-4 * T, 1e-4)
    if T - hT <= 0.0
        hT = 0.25 * T
    end
    ap = _ares(T + hT, rho, x, m, sigma, epsilon, kij)
    am = _ares(T - hT, rho, x, m, sigma, epsilon, kij)
    da_dT = (ap - am) / (2.0 * hT)

    Ares = R_GAS * T * ares
    Hres = R_GAS * T * (-T * da_dT + Z - 1.0)
    Sres = R_GAS * (-T * da_dT - ares + log(Z))
    ok = all(isfinite, (P, Z, Ares, Hres, Sres)) && Z > 0.0
    return (P=P, Z=Z, ares=ares, Ares=Ares,
            Hres=Hres, Sres=Sres, converged=ok)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be finite and positive"))
    isfinite(rho) && rho > 0.0 || throw(ArgumentError("molar density must be finite and positive"))
    p = _prepare(x, m, sigma_A, epsilon_K, kij)
    th = _thermo_density(T, rho, p.x, p.m, p.sigma, p.epsilon, p.kij)
    return (
        P_Pa=th.P,
        Z=th.Z,
        Ares_J_mol=th.Ares,
        converged=th.converged
    )
end

function _eta_grid()
    grid = collect(exp.(range(log(1e-14), log(0.02); length=280)))
    append!(grid, collect(range(0.02, ETA_MAX; length=720)))
    sort!(unique!(grid))
    return grid
end

function _bisect_eta(T, Ptarget, lo, hi, x, m, sigma, epsilon, kij)
    f(eta) = _pressure_raw(
        T, _rho_from_eta(T, eta, x, m, sigma, epsilon),
        x, m, sigma, epsilon, kij
    ) - Ptarget

    flo = f(lo)
    fhi = f(hi)
    if !isfinite(flo) || !isfinite(fhi)
        return NaN
    end
    abs(flo) <= max(1e-7 * Ptarget, 1e-4) && return lo
    abs(fhi) <= max(1e-7 * Ptarget, 1e-4) && return hi

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        isfinite(fm) || return NaN
        if abs(fm) <= max(1e-11 * Ptarget, 1e-5) ||
           abs(hi - lo) <= 1e-13 * max(mid, 1e-8)
            return mid
        end
        if (flo <= 0.0 && fm >= 0.0) || (flo >= 0.0 && fm <= 0.0)
            hi = mid
            fhi = fm
        else
            lo = mid
            flo = fm
        end
    end
    return 0.5 * (lo + hi)
end

function _density_root_phase(T, Ptarget, x, m, sigma, epsilon, kij, phase)
    grid = _eta_grid()
    indices = phase == :vapor ? eachindex(grid) : reverse(eachindex(grid))

    previous_eta = NaN
    previous_f = NaN
    first_point = true
    for index in indices
        eta = grid[index]
        rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
        f = _pressure_raw(T, rho, x, m, sigma, epsilon, kij) - Ptarget
        if isfinite(f)
            if abs(f) <= max(1e-9 * Ptarget, 1e-4)
                return rho
            end
            if !first_point &&
               ((previous_f <= 0.0 && f >= 0.0) ||
                (previous_f >= 0.0 && f <= 0.0))
                lo = min(previous_eta, eta)
                hi = max(previous_eta, eta)
                root_eta = _bisect_eta(
                    T, Ptarget, lo, hi, x, m, sigma, epsilon, kij
                )
                return isfinite(root_eta) ?
                    _rho_from_eta(T, root_eta, x, m, sigma, epsilon) : NaN
            end
            previous_eta = eta
            previous_f = f
            first_point = false
        end
    end
    return NaN
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    grid = _eta_grid()
    roots = Float64[]
    previous_eta = grid[1]
    previous_rho = _rho_from_eta(T, previous_eta, x, m, sigma, epsilon)
    previous_f = _pressure_raw(
        T, previous_rho, x, m, sigma, epsilon, kij
    ) - Ptarget

    for index in 2:length(grid)
        eta = grid[index]
        rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
        f = _pressure_raw(T, rho, x, m, sigma, epsilon, kij) - Ptarget
        if isfinite(previous_f) && isfinite(f)
            if abs(f) <= max(1e-9 * Ptarget, 1e-4)
                push!(roots, rho)
            elseif (previous_f <= 0.0 && f >= 0.0) ||
                   (previous_f >= 0.0 && f <= 0.0)
                root_eta = _bisect_eta(
                    T, Ptarget, previous_eta, eta,
                    x, m, sigma, epsilon, kij
                )
                if isfinite(root_eta)
                    push!(roots, _rho_from_eta(
                        T, root_eta, x, m, sigma, epsilon
                    ))
                end
            end
        end
        previous_eta = eta
        previous_f = f
    end

    sort!(roots)
    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) > 1e-7 * max(root, 1.0)
            push!(unique_roots, root)
        end
    end
    return unique_roots
end

function _extensive_ares(T, nvec, volume, m, sigma, epsilon, kij)
    ntotal = sum(nvec)
    ntotal > 0.0 || return NaN
    x = nvec ./ ntotal
    rho = ntotal / volume
    return ntotal * _ares(T, rho, x, m, sigma, epsilon, kij)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    Z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
    Z > 0.0 || return fill(NaN, length(x))
    nvec = copy(x)
    volume = 1.0 / rho
    base = _extensive_ares(T, nvec, volume, m, sigma, epsilon, kij)
    mu = similar(x)

    for k in eachindex(x)
        if nvec[k] > 1e-5
            h = min(2e-6, 0.2 * nvec[k])
            np = copy(nvec)
            nm = copy(nvec)
            np[k] += h
            nm[k] -= h
            fp = _extensive_ares(T, np, volume, m, sigma, epsilon, kij)
            fm = _extensive_ares(T, nm, volume, m, sigma, epsilon, kij)
            mu[k] = (fp - fm) / (2.0 * h)
        else
            h = 2e-7
            np = copy(nvec)
            np[k] += h
            fp = _extensive_ares(T, np, volume, m, sigma, epsilon, kij)
            mu[k] = (fp - base) / h
        end
    end
    return mu .- log(Z)
end

function _failed_state(n)
    nanvec = fill(NaN, n)
    return (
        rho_mol_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=nanvec,
        phi=copy(nanvec),
        converged=false
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T = Float64(T_K)
    Ptarget = Float64(P_Pa)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be finite and positive"))
    isfinite(Ptarget) && Ptarget > 0.0 || throw(ArgumentError("pressure must be finite and positive"))

    p = _prepare(x, m, sigma_A, epsilon_K, kij)
    mass = _validate_masses(molar_mass_g_mol, length(p.x))
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    rho = NaN
    if phase_name == "vapor"
        rho = _density_root_phase(
            T, Ptarget, p.x, p.m, p.sigma, p.epsilon, p.kij, :vapor
        )
    elseif phase_name == "liquid"
        rho = _density_root_phase(
            T, Ptarget, p.x, p.m, p.sigma, p.epsilon, p.kij, :liquid
        )
    else
        roots = _density_roots(
            T, Ptarget, p.x, p.m, p.sigma, p.epsilon, p.kij
        )
        isempty(roots) && return _failed_state(length(p.x))
        scores = Float64[]
        for candidate in roots
            ares = _ares(
                T, candidate, p.x, p.m, p.sigma, p.epsilon, p.kij
            )
            Z = _zfactor(
                T, candidate, p.x, p.m, p.sigma, p.epsilon, p.kij
            )
            score = Z > 0.0 ? ares + (Z - 1.0) - log(Z) : Inf
            push!(scores, score)
        end
        rho = roots[argmin(scores)]
    end

    isfinite(rho) || return _failed_state(length(p.x))
    th = _thermo_density(T, rho, p.x, p.m, p.sigma, p.epsilon, p.kij)
    th.converged || return _failed_state(length(p.x))
    lnphi = _lnphi(T, rho, p.x, p.m, p.sigma, p.epsilon, p.kij)
    pressure_ok = abs(th.P - Ptarget) <= max(2e-7 * Ptarget, 0.1)
    ok = pressure_ok && all(isfinite, lnphi)
    phi = exp.(clamp.(lnphi, -700.0, 700.0))
    mean_mass_kg_mol = sum(p.x .* mass) / 1000.0

    return (
        rho_mol_m3=rho,
        mass_density_kg_m3=rho * mean_mass_kg_mol,
        Z=th.Z,
        Ares_J_mol=th.Ares,
        Hres_J_mol=th.Hres,
        Sres_J_mol_K=th.Sres,
        lnphi=lnphi,
        phi=phi,
        converged=ok
    )
end

@inline function _logsumexp(values)
    vmax = maximum(values)
    return vmax + log(sum(exp.(values .- vmax)))
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij)
    rhoL = _density_root_phase(
        T, P, x, m, sigma, epsilon, kij, :liquid
    )
    isfinite(rhoL) || return nothing
    lnphiL = _lnphi(T, rhoL, x, m, sigma, epsilon, kij)
    all(isfinite, lnphiL) || return nothing

    y = copy(x)
    rhoV = NaN
    logS = NaN
    for iteration in 1:60
        rhoV = _density_root_phase(
            T, P, y, m, sigma, epsilon, kij, :vapor
        )
        isfinite(rhoV) || return nothing
        rhoL / rhoV > 1.001 || return nothing

        lnphiV = _lnphi(T, rhoV, y, m, sigma, epsilon, kij)
        all(isfinite, lnphiV) || return nothing
        logterms = log.(x) .+ lnphiL .- lnphiV
        logS = _logsumexp(logterms)
        ytarget = exp.(logterms .- logS)
        ytarget ./= sum(ytarget)

        error = maximum(abs.(ytarget .- y))
        if error < 2e-10
            y = ytarget
            rhoV = _density_root_phase(
                T, P, y, m, sigma, epsilon, kij, :vapor
            )
            isfinite(rhoV) || return nothing
            lnphiV = _lnphi(T, rhoV, y, m, sigma, epsilon, kij)
            logterms = log.(x) .+ lnphiL .- lnphiV
            logS = _logsumexp(logterms)
            return (
                residual=logS, y=exp.(logterms .- logS),
                rhoL=rhoL, rhoV=rhoV
            )
        end
        y = 0.5 .* y .+ 0.5 .* ytarget
        y = max.(y, 1e-15)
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
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be finite and positive"))
    p = _prepare(x_liquid, m, sigma_A, epsilon_K, kij)
    length(p.x) == 2 ||
        throw(ArgumentError("bubble_point supports exactly two components"))
    all(v -> v > 0.0, p.x) ||
        throw(ArgumentError("binary bubble composition must contain both components"))
    _validate_masses(molar_mass_g_mol, 2)

    pressures = exp.(range(log(1e-2), log(1e10); length=100))
    previous_P = NaN
    previous_result = nothing
    bracket = nothing
    exact = nothing

    for P in pressures
        result = _bubble_residual(
            T, P, p.x, p.m, p.sigma, p.epsilon, p.kij
        )
        if result !== nothing && isfinite(result.residual)
            if abs(result.residual) < 2e-8
                exact = (P=P, result=result)
                break
            end
            if previous_result !== nothing
                f1 = previous_result.residual
                f2 = result.residual
                if (f1 <= 0.0 && f2 >= 0.0) ||
                   (f1 >= 0.0 && f2 <= 0.0)
                    bracket = (
                        Plo=previous_P, Phi=P,
                        flo=f1, fhi=f2
                    )
                    break
                end
            end
            previous_P = P
            previous_result = result
        end
    end

    final_P = NaN
    final_result = nothing
    if exact !== nothing
        final_P = exact.P
        final_result = exact.result
    elseif bracket !== nothing
        Plo = bracket.Plo
        Phi = bracket.Phi
        flo = bracket.flo
        for _ in 1:70
            Pmid = sqrt(Plo * Phi)
            result = _bubble_residual(
                T, Pmid, p.x, p.m, p.sigma, p.epsilon, p.kij
            )
            result === nothing && return _failed_bubble()
            fm = result.residual
            if abs(fm) < 2e-9 || abs(log(Phi / Plo)) < 2e-10
                final_P = Pmid
                final_result = result
                break
            end
            if (flo <= 0.0 && fm >= 0.0) ||
               (flo >= 0.0 && fm <= 0.0)
                Phi = Pmid
            else
                Plo = Pmid
                flo = fm
            end
        end
        if final_result === nothing
            final_P = sqrt(Plo * Phi)
            final_result = _bubble_residual(
                T, final_P, p.x, p.m, p.sigma, p.epsilon, p.kij
            )
        end
    else
        return _failed_bubble()
    end

    final_result === nothing && return _failed_bubble()
    y = final_result.y ./ sum(final_result.y)
    ok = isfinite(final_P) && final_P > 0.0 &&
         all(isfinite, y) &&
         isfinite(final_result.rhoL) &&
         isfinite(final_result.rhoV) &&
         final_result.rhoL > final_result.rhoV &&
         abs(final_result.residual) < 1e-6

    return (
        P_Pa=final_P,
        y_vapor=y,
        rho_liquid_mol_m3=final_result.rhoL,
        rho_vapor_mol_m3=final_result.rhoV,
        converged=ok
    )
end

end