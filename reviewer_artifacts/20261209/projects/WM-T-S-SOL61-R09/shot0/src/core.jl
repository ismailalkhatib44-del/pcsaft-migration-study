# Rows correspond to polynomial powers 0:6; columns to constants 0:2.
const UA = [
    0.9105631445 -0.3084016918 -0.0906148351;
    0.6361281449 0.1860531159 0.4527842806;
    2.6861347891 -2.5030047259 0.5962700728;
    -26.547362491 21.419793629 -1.7241829131;
    97.759208784 -65.255885330 -4.1302112531;
    -159.59154087 83.318680481 13.776631870;
    91.297774084 -33.746922930 -8.6728470368
]
const UB = [
    0.7240946941 -0.5755498075 0.0976883116;
    2.2382791861 0.6995095521 -0.2557574982;
    -4.0025849485 3.8925673390 -9.1558561530;
    -21.003576815 -17.215471648 20.642075974;
    26.855641363 192.67226447 -38.804430052;
    206.55133841 -161.82646165 93.626774077;
    -355.60235612 -165.20769346 -29.666905585
]

struct Parameters
    x::Vector{Float64}
    m::Vector{Float64}
    sigma::Vector{Float64}
    energy::Vector{Float64}
    mass::Vector{Float64}  # kg/mol
    kij::Matrix{Float64}
end

_vec(v) = Float64.(collect(v))

function _positive(v, name)
    z = Float64(v)
    isfinite(z) && z > 0 || throw(ArgumentError("$name must be finite and positive"))
    return z
end

function _composition(v)
    x = _vec(v)
    !isempty(x) || throw(ArgumentError("composition must not be empty"))
    all(isfinite, x) && all(z -> z >= 0, x) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    abs(sum(x) - 1.0) <= 1e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return x ./ sum(x)
end

function _parameters(x, m, sigma, energy, mass_g, kij)
    xx = _composition(x)
    mm, ss, ee, mass = _vec(m), _vec(sigma), _vec(energy), _vec(mass_g)
    n = length(xx)
    all(length(v) == n for v in (mm, ss, ee, mass)) ||
        throw(ArgumentError("all component vectors must have the same length"))
    for (v, label) in ((mm, "m"), (ss, "sigma_A"),
                       (ee, "epsilon_K"), (mass, "molar_mass_g_mol"))
        all(isfinite, v) && all(z -> z > 0, v) ||
            throw(ArgumentError("$label entries must be finite and positive"))
    end
    K = Matrix{Float64}(kij)
    size(K) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(K - transpose(K))) <= 1e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs(K[i, i]) for i in 1:n) <= 1e-12 ||
        throw(ArgumentError("kij must have zero diagonal"))
    K = (K + transpose(K)) / 2
    for i in 1:n
        K[i, i] = 0.0
    end
    return Parameters(xx, mm, ss, ee, mass / 1000, K)
end

_recompose(p, x) = Parameters(_composition(x), p.m, p.sigma, p.energy, p.mass, p.kij)

function _coefficients(mbar, table)
    f1 = (mbar - 1) / mbar
    f2 = f1 * (mbar - 2) / mbar
    return [table[i, 1] + f1 * table[i, 2] + f2 * table[i, 3] for i in 1:7]
end

function _polynomial(c, z)
    ans = c[end]
    for i in (length(c) - 1):-1:1
        ans = ans * z + c[i]
    end
    return ans
end

# Reduced residual Helmholtz energy. n is mol/m^3.
# This expression is analytic in T, n and independently varied x.
# No composition normalization occurs here: composition derivatives hold
# number density fixed, as in Gross & Sadowski A.33-A.45.
function _helmholtz(T, n, x, p)
    nc = length(x)
    d = [p.sigma[i] * (1 - 0.12exp(-3p.energy[i] / T)) for i in 1:nc]
    s0 = sum(x[i] * p.m[i] for i in 1:nc)
    s1 = sum(x[i] * p.m[i] * d[i] for i in 1:nc)
    s2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:nc)
    s3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:nc)
    number_A3 = n * Navo * 1e-30
    eta = (pi / 6) * number_A3 * s3
    z2 = (pi / 6) * number_A3 * s2
    om = 1 - eta

    # Algebraic rewrite of A.6 avoids divisions by small density moments.
    c12 = s1 * s2 / (s0 * s3)
    c23 = s2^3 / (s0 * s3^2)
    ahs = 3c12 * eta / om + c23 * eta / om^2 +
          (c23 - 1) * log1p(-eta)
    ahc = s0 * ahs
    for i in 1:nc
        h = d[i] / 2
        g = 1 / om + h * 3z2 / om^2 + h^2 * 2z2^2 / om^3
        ahc -= x[i] * (p.m[i] - 1) * log(g)
    end

    c1 = inv(1 + s0 * (8eta - 2eta^2) / om^4 +
             (1 - s0) * (20eta - 27eta^2 + 12eta^3 - 2eta^4) /
             (om^2 * (2 - eta)^2))
    i1 = _polynomial(_coefficients(s0, UA), eta)
    i2 = _polynomial(_coefficients(s0, UB), eta)
    e1 = zero(T + n + s0)
    e2 = zero(e1)
    for i in 1:nc, j in 1:nc
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2
        eij_T = sqrt(p.energy[i] * p.energy[j]) * (1 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        e1 += weight * eij_T
        e2 += weight * eij_T^2
    end
    adisp = -2pi * number_A3 * i1 * e1 -
            pi * number_A3 * s0 * c1 * i2 * e2
    return ahc + adisp
end

function _eta_scale(T, p)
    d = p.sigma .* (1 .- 0.12 .* exp.(-3 .* p.energy ./ T))
    return (pi / 6) * Navo * 1e-30 * sum(p.x .* p.m .* d.^3)
end

function _check_density(T, n, p)
    eta = n * _eta_scale(T, p)
    isfinite(eta) && 0 < eta < MAX_ETA ||
        throw(DomainError(eta, "packing fraction must lie between zero and closest packing"))
    return eta
end

# Complex-step differentiation is applied to the same analytic Helmholtz
# expression for pressure, chemical potentials and temperature derivatives.
function _pressure(T, n, p)
    hn = n * 1e-20
    ac = _helmholtz(T, complex(n, hn), p.x, p)
    Z = 1 + n * imag(ac) / hn
    return (P = n * R * T * Z, Z = Z, a = real(ac))
end

function _failure(nc, message)
    return (
        rho_mol_m3 = NaN, rho_kg_m3 = NaN, P_Pa = NaN, T_K = NaN,
        eta = NaN, Z = NaN, Ares_J_mol = NaN, Hres_J_mol = NaN,
        Sres_J_mol_K = NaN, Sres_PT_J_mol_K = NaN,
        Gres_J_mol = NaN, lnphi = fill(NaN, nc), phi = fill(NaN, nc),
        muskT_k = fill(NaN, nc), converged = false, message = message
    )
end

function _state_at_density(T, n, p)
    eta = _check_density(T, n, p)
    pr = _pressure(T, n, p)
    ht = T * 1e-20
    aT = imag(_helmholtz(complex(T, ht), n, p.x, p)) / ht
    ax = zeros(length(p.x))
    for i in eachindex(p.x)
        xc = ComplexF64.(p.x)
        xc[i] += 1e-20im
        ax[i] = imag(_helmholtz(T, n, xc, p)) / 1e-20
    end
    mu = pr.a + pr.Z - 1 .+ ax .- sum(p.x .* ax)
    valid = isfinite(pr.P) && isfinite(pr.Z) && pr.Z > 0 &&
            isfinite(aT) && all(isfinite, mu)
    lz = valid ? log(pr.Z) : NaN
    lnphi = mu .- lz
    A = R * T * pr.a
    H = R * T * (pr.Z - 1 - T * aT)
    # The supplied public table uses the fixed-density entropy convention.
    SvT = -R * (pr.a + T * aT)
    SPT = SvT + R * lz
    G = A + R * T * (pr.Z - 1 - lz)
    return (
        rho_mol_m3 = n, rho_kg_m3 = n * sum(p.x .* p.mass),
        P_Pa = pr.P, T_K = T, eta = eta, Z = pr.Z,
        Ares_J_mol = A, Hres_J_mol = H,
        Sres_J_mol_K = SvT, Sres_PT_J_mol_K = SPT,
        Gres_J_mol = G, lnphi = lnphi, phi = exp.(lnphi),
        muskT_k = mu, converged = valid,
        message = valid ? "ok" : "nonpositive Z or nonfinite thermodynamic result"
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    n = _positive(rho_mol_m3, "rho_mol_m3")
    p = _parameters(x, m, sigma_A, epsilon_K, fill(1.0, length(x)), kij)
    eta = _check_density(T, n, p)
    r = _pressure(T, n, p)
    ok = all(isfinite, (r.P, r.Z, r.a))
    return (
        P_Pa = r.P, Z = r.Z, Ares_J_mol = R * T * r.a,
        eta = eta, converged = ok,
        message = ok ? "ok" : "nonfinite pressure result"
    )
end

function _bisect_pressure(T, P, p, scale, lo, hi)
    flo = _pressure(T, lo / scale, p).P - P
    best = (lo + hi) / 2
    for iteration in 1:100
        best = (lo + hi) / 2
        fm = _pressure(T, best / scale, p).P - P
        if abs(fm) <= 1e-10 * P
            return best / scale
        end
        if signbit(fm) == signbit(flo)
            lo = best
            flo = fm
        else
            hi = best
        end
    end
    residual = abs(_pressure(T, best / scale, p).P / P - 1)
    return residual <= 1e-8 ? best / scale : NaN
end

function _pressure_roots(T, P, p)
    scale = _eta_scale(T, p)
    ideal_eta = P / (R * T) * scale
    low = max(1e-290, min(1e-14, ideal_eta * 1e-3))
    grid = sort!(unique!(vcat(
        10.0 .^ collect(range(log10(low), -2; length = 150)),
        collect(range(0.01, MAX_ETA; length = 700))
    )))
    roots = Float64[]
    prev = grid[1]
    fprev = _pressure(T, prev / scale, p).P - P
    for eta in grid[2:end]
        f = _pressure(T, eta / scale, p).P - P
        if isfinite(f) && isfinite(fprev)
            n = NaN
            if f == 0
                n = eta / scale
            elseif fprev == 0
                n = prev / scale
            elseif signbit(f) != signbit(fprev)
                n = _bisect_pressure(T, P, p, scale, prev, eta)
            end
            if isfinite(n)
                nh = n * 1e-5
                derivative = (_pressure(T, n + nh, p).P -
                              _pressure(T, n - nh, p).P) / (2nh)
                if derivative > 0 &&
                   (isempty(roots) || abs(n / roots[end] - 1) > 1e-7)
                    push!(roots, n)
                end
            end
        end
        prev, fprev = eta, f
    end
    return sort!(roots)
end

function _state_PT(T, P, p, phase)
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    roots = _pressure_roots(T, P, p)
    isempty(roots) && return _failure(length(p.x), "no mechanically stable pressure root found")
    if phase == "vapor"
        return _state_at_density(T, first(roots), p)
    elseif phase == "liquid"
        return _state_at_density(T, last(roots), p)
    end
    states = [_state_at_density(T, n, p) for n in roots]
    good = filter(s -> s.converged, states)
    isempty(good) && return _failure(length(p.x), "pressure roots have invalid fugacities")
    return good[argmin([s.Gres_J_mol for s in good])]
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, P = _positive(T_K, "T_K"), _positive(P_Pa, "P_Pa")
    p = _parameters(x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    return _state_PT(T, P, p, String(phase))
end

# Fast phase-specific Newton iteration for repeated equilibrium calculations.
# A bounded, pressure-decreasing line search precedes fallback to root enumeration.
function _branch_density(T, P, p, phase)
    scale = _eta_scale(T, p)
    eta = phase == "liquid" ? 0.5 : clamp(P / (R * T) * scale, 1e-15, 0.2)
    for iteration in 1:50
        r = _pressure(T, eta / scale, p)
        f = r.P / P - 1
        if isfinite(f) && abs(f) < 1e-9
            h = eta * 1e-5
            dp = (_pressure(T, (eta + h) / scale, p).P -
                  _pressure(T, (eta - h) / scale, p).P) / (2h)
            dp > 0 && return eta / scale
            break
        end
        h = min(eta * 1e-5, (MAX_ETA - eta) / 4)
        h > 0 || break
        dp = (_pressure(T, (eta + h) / scale, p).P -
              _pressure(T, (eta - h) / scale, p).P) / (2h * P)
        isfinite(dp) && dp > 0 || break
        step = -f / dp
        accepted = false
        for line in 0:25
            trial = eta + step * 0.5^line
            if 0 < trial < MAX_ETA
                ft = _pressure(T, trial / scale, p).P / P - 1
                if isfinite(ft) && abs(ft) < abs(f)
                    eta = trial
                    accepted = true
                    break
                end
            end
        end
        accepted || break
    end
    roots = _pressure_roots(T, P, p)
    isempty(roots) && return NaN
    return phase == "liquid" ? last(roots) : first(roots)
end