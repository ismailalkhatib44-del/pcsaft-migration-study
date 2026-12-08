module TitanPCSAFT

export evaluate_pressure, evaluate_state, bubble_point, R, NA

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1e-30
const ETA_MAX = 0.74048
const COMPLEX_STEP = 1e-20

# Gross and Sadowski (2001), Table 1. Each row corresponds to i = 0,...,6.
const ACOEF = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const BCOEF = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

function positive_scalar(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v > 0 || throw(ArgumentError("$label must be finite and positive"))
    return v
end

function real_vector(values, label)
    values isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("$label must contain real numbers"))
    result = Float64.(values)
    all(isfinite, result) || throw(ArgumentError("$label must contain finite numbers"))
    return result
end

function composition(values, n)
    x = real_vector(values, "composition")
    length(x) == n || throw(ArgumentError("composition has incorrect length"))
    all(v -> v >= 0, x) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    s = sum(x)
    isfinite(s) && abs(s - 1) <= 1e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return x ./ s
end

function parameters(x, m, sigma, energy, kij)
    mm = real_vector(m, "m")
    n = length(mm)
    n >= 1 || throw(ArgumentError("at least one component is required"))
    ss = real_vector(sigma, "sigma_A")
    ee = real_vector(energy, "epsilon_K")
    length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component parameter lengths must agree"))
    all(v -> v > 0, mm) && all(v -> v > 0, ss) && all(v -> v > 0, ee) ||
        throw(ArgumentError("m, sigma_A, and epsilon_K must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    all(v -> v isa Real && isfinite(v), kij) ||
        throw(ArgumentError("kij must contain finite real numbers"))
    kk = Float64.(kij)
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            k = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    return composition(x, n), (m=mm, sigma=ss, energy=ee, kij=kk)
end

function masses(values, n)
    mass = real_vector(values, "molar_mass_g_mol")
    length(mass) == n || throw(ArgumentError("molar mass has incorrect length"))
    all(v -> v > 0, mass) || throw(ArgumentError("molar masses must be positive"))
    return mass .* 1e-3
end

# This internal function deliberately does not normalize x. Unconstrained
# composition derivatives must hold total molecular density fixed (A.33).
function prepare(T, x, p)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.energy[i] / T)) for i in 1:n]
    moments = [sum(x[i] * p.m[i] * d[i]^k for i in 1:n) for k in 0:3]
    mb = moments[1]
    u = moments[2] * moments[3] / (moments[1] * moments[4])
    v = moments[3]^3 / (moments[1] * moments[4]^2)
    r2 = moments[3] / moments[4]
    f1 = (mb - 1) / mb
    f2 = f1 * (mb - 2) / mb
    a = [c[1] + f1 * c[2] + f2 * c[3] for c in ACOEF]
    b = [c[1] + f1 * c[2] + f2 * c[3] for c in BCOEF]
    mix1 = zero(T + mb)
    mix2 = zero(T + mb)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.energy[i] * p.energy[j]) * (1 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        mix1 += weight * eij
        mix2 += weight * eij^2
    end
    ceta = (pi / 6) * NUMBER_DENSITY_FACTOR * moments[4]
    return (T=T, x=x, p=p, d=d, mb=mb, u=u, v=v, r2=r2,
            a=a, b=b, mix1=mix1, mix2=mix2, ceta=ceta,
            number_per_eta=6 / (pi * moments[4]))
end

function polynomial(c, eta)
    value = c[end] + zero(eta)
    for i in (length(c) - 1):-1:1
        value = value * eta + c[i]
    end
    return value
end

function eta_polynomial_derivative(c, eta)
    value = length(c) * c[end] + zero(eta)
    for i in (length(c) - 1):-1:1
        value = value * eta + i * c[i]
    end
    return value
end

function correction(q, eta)
    w = 1 - eta
    f = (8 * eta - 2 * eta^2) / w^4
    g = (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (w^2 * (2 - eta)^2)
    c1 = inv(1 + q.mb * f + (1 - q.mb) * g)
    c2 = -c1^2 * (
        q.mb * (-4 * eta^2 + 20 * eta + 8) / w^5 +
        (1 - q.mb) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (w^3 * (2 - eta)^3))
    return c1, c2
end

# Residual compressibility contributions, A.25--A.31.
function zfactor(q, eta)
    w = 1 - eta
    z2 = eta * q.r2
    zhs = eta / w + 3 * q.u * eta / w^2 +
          q.v * eta^2 * (3 - eta) / w^3
    zhc = q.mb * zhs
    for i in eachindex(q.x)
        h = q.d[i] / 2
        g = 1 / w + h * 3 * z2 / w^2 + h^2 * 2 * z2^2 / w^3
        rdg = eta / w^2 +
              h * (3 * z2 / w^2 + 6 * z2 * eta / w^3) +
              h^2 * (4 * z2^2 / w^3 + 6 * z2^2 * eta / w^4)
        zhc -= q.x[i] * (q.p.m[i] - 1) * rdg / g
    end
    c1, c2 = correction(q, eta)
    i2 = polynomial(q.b, eta)
    j1 = eta_polynomial_derivative(q.a, eta)
    j2 = eta_polynomial_derivative(q.b, eta)
    number_density = eta * q.number_per_eta
    zdisp = -2 * pi * number_density * j1 * q.mix1 -
            pi * number_density * q.mb * (c1 * j2 + c2 * eta * i2) * q.mix2
    return 1 + zhc + zdisp
end

# A.4--A.19. Moment ratios remove the apparent zero-density singularities.
function helmholtz(q, eta)
    w = 1 - eta
    ahs = 3 * q.u * eta / w + q.v * eta / w^2 +
          (q.v - 1) * log1p(-eta)
    ahc = q.mb * ahs
    z2 = eta * q.r2
    for i in eachindex(q.x)
        h = q.d[i] / 2
        gminus1 = eta / w + h * 3 * z2 / w^2 + h^2 * 2 * z2^2 / w^3
        ahc -= q.x[i] * (q.p.m[i] - 1) * log1p(gminus1)
    end
    c1, _ = correction(q, eta)
    number_density = eta * q.number_per_eta
    adisp = -2 * pi * number_density * polynomial(q.a, eta) * q.mix1 -
            pi * number_density * q.mb * c1 * polynomial(q.b, eta) * q.mix2
    return ahc + adisp
end

pressure_eta(q, eta) = (R * q.T / q.ceta) * eta * zfactor(q, eta)
pressure_slope(q, eta) =
    imag(pressure_eta(q, complex(eta, COMPLEX_STEP))) / COMPLEX_STEP

function validate_eta(eta)
    isfinite(eta) && 0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must lie in [0, $ETA_MAX)"))
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous fixed-density state. Zero density returns the ideal-gas
limit. Negative EOS pressures are permitted here and are returned explicitly.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive_scalar(T_K, "temperature")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    xx, p = parameters(x, m, sigma_A, epsilon_K, kij)
    q = prepare(T, xx, p)
    eta = rho * q.ceta
    validate_eta(eta)
    Z = zfactor(q, eta)
    A = R * T * helmholtz(q, eta)
    P = rho * R * T * Z
    ok = isfinite(P) && isfinite(Z) && isfinite(A)
    return (P_Pa=P, Z=Z, Ares_J_mol=A, converged=ok, eta=eta)
end

function bisect(f, lo, hi; iterations=180)
    fl, fh = f(lo), f(hi)
    isfinite(fl) && isfinite(fh) ||
        throw(ErrorException("nonfinite function value in root bracket"))
    fl == 0 && return lo
    fh == 0 && return hi
    signbit(fl) != signbit(fh) ||
        throw(ErrorException("root is not bracketed"))
    for _ in 1:iterations
        mid = lo + (hi - lo) / 2
        (mid == lo || mid == hi) && return mid
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("nonfinite root iteration"))
        fm == 0 && return mid
        if signbit(fm) == signbit(fl)
            lo, fl = mid, fm
        else
            hi, fh = mid, fm
        end
        abs(hi - lo) <= 8 * eps(Float64) * max(abs(mid), 1e-280) &&
            return lo + (hi - lo) / 2
    end
    throw(ErrorException("bisection iteration limit exceeded"))
end

# Locate stationary pressures, then bracket density roots on monotone pieces.
# A logarithmic dilute grid and a dense linear grid cover both phase branches.
function landscape(q)
    grid = vcat(0.0,
                exp.(range(log(1e-12), log(0.01); length=100)),
                collect(range(0.01, ETA_MAX - 1e-10; length=641))[2:end])
    turns = Float64[]
    previous_eta = grid[1]
    previous_slope = pressure_slope(q, previous_eta)
    isfinite(previous_slope) ||
        throw(ErrorException("nonfinite EOS pressure derivative"))
    for eta in grid[2:end]
        slope = pressure_slope(q, eta)
        isfinite(slope) || throw(ErrorException("nonfinite EOS pressure derivative"))
        if slope == 0
            push!(turns, eta)
        elseif previous_slope != 0 && signbit(slope) != signbit(previous_slope)
            push!(turns, bisect(e -> pressure_slope(q, e), previous_eta, eta))
        end
        previous_eta, previous_slope = eta, slope
    end
    sort!(turns)
    unique_turns = Float64[]
    for e in turns
        if isempty(unique_turns) || abs(e - unique_turns[end]) > 1e-12
            push!(unique_turns, e)
        end
    end
    return vcat(0.0, unique_turns, ETA_MAX - 1e-10)
end

function density_roots(q, P, knots=landscape(q))
    roots = Float64[]
    for i in 1:(length(knots) - 1)
        lo, hi = knots[i], knots[i + 1]
        fl = pressure_eta(q, lo) - P
        fh = pressure_eta(q, hi) - P
        isfinite(fl) && isfinite(fh) ||
            throw(ErrorException("nonfinite EOS pressure in density search"))
        candidate = if fl == 0
            lo
        elseif fh == 0
            hi
        elseif signbit(fl) != signbit(fh)
            bisect(e -> pressure_eta(q, e) - P, lo, hi)
        else
            continue
        end
        if candidate > 0 && pressure_slope(q, candidate) > 0
            if isempty(roots) || abs(candidate - roots[end]) >
                                  1e-10 * max(candidate, 1e-20)
                push!(roots, candidate)
            end
        end
    end
    return roots
end

function chosen_root(q, P, phase, knots=landscape(q))
    roots = density_roots(q, P, knots)
    isempty(roots) && throw(ErrorException("no mechanically stable density root found"))
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    gibbs = [helmholtz(q, e) + zfactor(q, e) - 1 - log(zfactor(q, e))
             for e in roots]
    return roots[argmin(gibbs)]
end

function fugacity(q, eta)
    rho = eta / q.ceta
    a = helmholtz(q, eta)
    Z = zfactor(q, eta)
    isfinite(Z) && Z > 0 ||
        throw(DomainError(Z, "fugacity requires positive compressibility"))
    if length(q.x) == 1
        return [a + Z - 1 - log(Z)]
    end
    ax = Vector{Float64}(undef, length(q.x))
    for k in eachindex(q.x)
        xc = ComplexF64.(q.x)
        xc[k] += complex(0, COMPLEX_STEP)
        qc = prepare(q.T, xc, q.p)
        ax[k] = imag(helmholtz(qc, rho * qc.ceta)) / COMPLEX_STEP
    end
    average = sum(q.x .* ax)
    return [a + Z - 1 + ax[k] - average - log(Z) for k in eachindex(ax)]
end

function failed_state(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), converged=false, message=message)
end

numerical_exception(err) = err isa DomainError || err isa ErrorException

"""
    evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Select the least-density, greatest-density, or minimum-Gibbs mechanically
stable homogeneous root for phase "vapor", "liquid", or "stable".

Sres_J_mol_K uses the same-temperature, same-density ideal-gas reference,
matching the supplied public table. Sres_TP_J_mol_K additionally supplies the
same-temperature, same-pressure entropy departure of Gross A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = positive_scalar(T_K, "temperature")
    P = positive_scalar(P_Pa, "pressure")
    xx, p = parameters(x, m, sigma_A, epsilon_K, kij)
    mass = masses(molar_mass_g_mol, length(xx))
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    branch = lowercase(String(phase))
    branch in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    try
        q = prepare(T, xx, p)
        eta = chosen_root(q, P, branch)
        rho = eta / q.ceta
        Z = zfactor(q, eta)
        a = helmholtz(q, eta)
        qt = prepare(complex(T, COMPLEX_STEP), xx, p)
        aT = imag(helmholtz(qt, rho * qt.ceta)) / COMPLEX_STEP
        lnphi = fugacity(q, eta)
        A = R * T * a
        H = R * T * (-T * aT + Z - 1)
        Sv = -R * (a + T * aT)
        Sp = Sv + R * log(Z)
        G = R * T * (a + Z - 1 - log(Z))
        calculated_pressure = rho * R * T * Z
        ok = all(isfinite, (rho, Z, A, H, Sv, Sp, G)) &&
             all(isfinite, lnphi) &&
             abs(calculated_pressure - P) <= max(2e-5, 2e-8 * P)
        return (rho_mol_m3=rho, rho_mass_kg_m3=rho * sum(xx .* mass),
                Z=Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=Sv,
                Sres_TP_J_mol_K=Sp, Gres_J_mol=G, lnphi=lnphi,
                converged=ok, eta=eta, P_calculated_Pa=calculated_pressure,
                message=ok ? "converged" : "pressure closure or finiteness check failed")
    catch err
        numerical_exception(err) || rethrow()
        return failed_state(length(xx), sprint(showerror, err))
    end
end

include("bubble.jl")

end