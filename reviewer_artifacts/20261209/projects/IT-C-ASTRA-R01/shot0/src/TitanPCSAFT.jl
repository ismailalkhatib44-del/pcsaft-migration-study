module TitanPCSAFT

export evaluate_pressure, evaluate_state, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const COMPLEX_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1; coefficient index is power + 1.
const A0 = (0.9105631445, 0.6361281449, 2.6861347891,
            -26.547362491, 97.759208784, -159.59154087, 91.297774084)
const A1 = (-0.3084016918, 0.1860531159, -2.5030047259,
            21.419793629, -65.255885330, 83.318680481, -33.746922930)
const A2 = (-0.0906148351, 0.4527842806, 0.5962700728,
            -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368)
const B0 = (0.7240946941, 2.2382791861, -4.0025849485,
            -21.003576815, 26.855641363, 206.55133841, -355.60235612)
const B1 = (-0.5755498075, 0.6995095521, 3.8925673390,
            -17.215471648, 192.67226447, -161.82646165, -165.20769346)
const B2 = (0.0976883116, -0.2557574982, -9.1558561530,
            20.642075974, -38.804430052, 93.626774077, -29.666905585)

function _positive(value, label)
    v = Float64(value)
    isfinite(v) && v > 0 || throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _vector(value, label)
    value isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    v = [Float64(t) for t in value]
    all(isfinite, v) || throw(ArgumentError("$label must contain finite numbers"))
    return v
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive(T, "temperature")
    xx = _vector(x, "composition")
    mm = _vector(m, "segment counts")
    ss = _vector(sigma, "segment diameters")
    ee = _vector(epsilon, "segment energies")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("all component vectors must have the same length"))
    all(t -> t >= 0, xx) || throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0 && abs(sx - 1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(t -> t > 0, mm) || throw(ArgumentError("segment counts must be positive"))
    all(t -> t > 0, ss) || throw(ArgumentError("segment diameters must be positive"))
    all(t -> t >= 0, ee) || throw(ArgumentError("segment energies must be nonnegative"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be n by n"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 || throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            k = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    return temperature, xx, mm, ss, ee, kk
end

function _masses(masses, n)
    mass = _vector(masses, "molar masses")
    length(mass) == n || throw(DimensionMismatch("molar mass vector has wrong length"))
    all(t -> t > 0, mass) || throw(ArgumentError("molar masses must be positive"))
    return mass
end

# This internal function deliberately permits complex, independently varied x.
# Composition differentiation is at fixed molar density, before projection onto
# the normalized composition simplex.
function _prepare(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1 - 0.12 * exp(-3 * epsilon[i] / T)) for i in 1:n]
    q0 = sum(x[i] * m[i] for i in 1:n)
    q1 = sum(x[i] * m[i] * d[i] for i in 1:n)
    q2 = sum(x[i] * m[i] * d[i]^2 for i in 1:n)
    q3 = sum(x[i] * m[i] * d[i]^3 for i in 1:n)
    f1 = (q0 - 1) / q0
    f2 = f1 * (q0 - 2) / q0
    ac = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bc = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    s1 = zero(T + x[1])
    s2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2
        eij = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        s1 += weight * eij
        s2 += weight * eij^2
    end
    veta = (pi / 6) * NUMBER_DENSITY_FACTOR * q3
    return (T=T, x=x, m=m, sigma=sigma, epsilon=epsilon, kij=kij,
            d=d, chain=[x[i] * (m[i] - 1) for i in 1:n],
            mbar=q0, veta=veta, pref=R * T / veta,
            t1=q1 * q2 / (q0 * q3),
            t2=q2^3 / (q0 * q3^2), q2q3=q2 / q3,
            ac=ac, bc=bc, s1=s1, s2=s2)
end

function _integral(coefficients, eta)
    integral = zero(eta + coefficients[1])
    derivative_eta_integral = zero(integral)
    power = one(eta)
    for j in 1:7
        term = coefficients[j] * power
        integral += term
        derivative_eta_integral += j * term
        power *= eta
    end
    return integral, derivative_eta_integral
end

# a = Ares/(R*T), Z includes the ideal contribution.
# Scaled moments avoid the removable zero-density singularities of the
# original zeta formula.
function _core(q, rho)
    eta = q.veta * rho
    u = 1 - eta
    z2 = eta * q.q2q3
    ahs = 3 * q.t1 * eta / u + q.t2 * eta / u^2 +
          (q.t2 - 1) * log1p(-eta)
    zhs = eta / u + 3 * q.t1 * eta / u^2 +
          q.t2 * eta^2 * (3 - eta) / u^3
    ahc = q.mbar * ahs
    zhc = q.mbar * zhs
    for i in eachindex(q.d)
        halfd = q.d[i] / 2
        gm1 = eta / u + 3 * halfd * z2 / u^2 +
              2 * halfd^2 * z2^2 / u^3
        rhodg = eta / u^2 +
                halfd * (3 * z2 / u^2 + 6 * z2 * eta / u^3) +
                halfd^2 * (4 * z2^2 / u^3 + 6 * z2^2 * eta / u^4)
        ahc -= q.chain[i] * log1p(gm1)
        zhc -= q.chain[i] * rhodg / (1 + gm1)
    end
    c1 = 1 / (1 + q.mbar * (8 * eta - 2 * eta^2) / u^4 +
         (1 - q.mbar) *
         (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
         (u^2 * (2 - eta)^2))
    c2 = -c1^2 * (
         q.mbar * (-4 * eta^2 + 20 * eta + 8) / u^5 +
         (1 - q.mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
         (u^3 * (2 - eta)^3))
    i1, j1 = _integral(q.ac, eta)
    i2, j2 = _integral(q.bc, eta)
    number_density = NUMBER_DENSITY_FACTOR * rho
    adisp = -2 * pi * number_density * i1 * q.s1 -
             pi * number_density * q.mbar * c1 * i2 * q.s2
    zdisp = -2 * pi * number_density * j1 * q.s1 -
             pi * number_density * q.mbar * (c1 * j2 + c2 * eta * i2) * q.s2
    return (a=ahc + adisp, Z=1 + zhc + zdisp, eta=eta)
end

_peta(q, eta) = q.pref * eta * _core(q, eta / q.veta).Z
_dpeta(q, eta) = imag(_peta(q, complex(eta, COMPLEX_STEP))) / COMPLEX_STEP

const ETA_GRID = vcat(
    [0.0],
    exp.(range(log(1e-10), log(0.02), length=96)),
    collect(range(0.021, 0.98, length=640)),
    [0.99, 0.999, 0.9999, 1 - 1e-8]
)

function _bisect(f, lo, hi; ftol=0.0, maxiter=120)
    flo = f(lo)
    fhi = f(hi)
    isfinite(flo) && isfinite(fhi) || return NaN
    abs(flo) <= ftol && return lo
    abs(fhi) <= ftol && return hi
    signbit(flo) != signbit(fhi) || return NaN
    for iteration in 1:maxiter
        mid = (lo + hi) / 2
        fm = f(mid)
        isfinite(fm) || return NaN
        if abs(fm) <= ftol || mid == lo || mid == hi
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2
end

# Locate spinodals first, then invert pressure only on increasing branches.
# This avoids relying on a single liquid/vapor Newton initial guess.
function _topology(q)
    turns = Float64[0.0]
    previous_eta = ETA_GRID[1]
    previous_d = _dpeta(q, previous_eta)
    isfinite(previous_d) || error("Nonfinite pressure derivative")
    for eta in ETA_GRID[2:end]
        derivative = _dpeta(q, eta)
        isfinite(derivative) || error("Nonfinite pressure derivative")
        if derivative == 0
            push!(turns, eta)
        elseif previous_d != 0 && signbit(derivative) != signbit(previous_d)
            root = _bisect(t -> _dpeta(q, t), previous_eta, eta)
            isfinite(root) && push!(turns, root)
        end
        previous_eta, previous_d = eta, derivative
    end
    push!(turns, ETA_GRID[end])
    sort!(turns)
    unique!(turns)
    segments = Tuple{Float64,Float64,Float64,Float64}[]
    for j in 1:(length(turns) - 1)
        lo, hi = turns[j], turns[j + 1]
        mid = (lo + hi) / 2
        if _dpeta(q, mid) > 0
            plo, phi = _peta(q, lo), _peta(q, hi)
            if isfinite(plo) && isfinite(phi) && phi > plo
                push!(segments, (lo, hi, plo, phi))
            end
        end
    end
    return segments
end

function _root_eta(q, pressure, lo, hi)
    flo = _peta(q, lo) - pressure
    fhi = _peta(q, hi) - pressure
    tol = max(1e-7, pressure * 1e-11)
    abs(flo) <= tol && return lo
    abs(fhi) <= tol && return hi
    flo < 0 && fhi > 0 || return NaN
    eta = lo == 0 ? pressure / q.pref : (lo + hi) / 2
    lo < eta < hi || (eta = (lo + hi) / 2)
    for iteration in 1:180
        f = _peta(q, eta) - pressure
        isfinite(f) || return NaN
        abs(f) <= tol && return eta
        if f > 0
            hi = eta
        else
            lo = eta
        end
        derivative = _dpeta(q, eta)
        candidate = eta - f / derivative
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = (lo + hi) / 2
        end
        if candidate == eta || candidate == lo || candidate == hi
            return eta
        end
        eta = candidate
    end
    return eta
end

function _roots(q, pressure, segments=_topology(q))
    densities = Float64[]
    for (lo, hi, plo, phi) in segments
        if plo <= pressure <= phi
            eta = _root_eta(q, pressure, lo, hi)
            if isfinite(eta) && eta > 0
                residual = abs(_peta(q, eta) - pressure)
                if residual <= max(2e-6, pressure * 2e-9)
                    rho = eta / q.veta
                    if isempty(densities) ||
                       abs(rho - densities[end]) > 1e-9 * max(rho, densities[end])
                        push!(densities, rho)
                    end
                end
            end
        end
    end
    sort!(densities)
    return densities
end

function _chemical(q, rho)
    e = _core(q, rho)
    e.Z > 0 || throw(DomainError(e.Z, "fugacity requires positive pressure"))
    n = length(q.x)
    if n == 1
        mu = [e.a + e.Z - 1]
    else
        derivatives = zeros(n)
        for i in 1:n
            xc = ComplexF64.(q.x)
            xc[i] += complex(0.0, COMPLEX_STEP)
            qc = _prepare(q.T, xc, q.m, q.sigma, q.epsilon, q.kij)
            derivatives[i] = imag(_core(qc, rho).a) / COMPLEX_STEP
        end
        projection = sum(q.x[i] * derivatives[i] for i in 1:n)
        mu = [e.a + e.Z - 1 + derivatives[i] - projection for i in 1:n]
    end
    return e, mu, mu .- log(e.Z)
end

function _failed_state(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            lnphi=fill(NaN, n), converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT at fixed molar density. Pressure is in Pa and Ares
in J/mol. Zero density is supported as an exact ideal-gas limiting state.
Negative pressure within the Helmholtz domain is returned without taking
a logarithm or interpreting that state as a stable phase.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, mm, ss, ee, kk = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    q = _prepare(T, xx, mm, ss, ee, kk)
    eta = q.veta * rho
    0 <= eta < 1 || throw(DomainError(eta, "packing fraction must be below one"))
    e = _core(q, rho)
    P = rho * R * T * e.Z
    A = R * T * e.a
    ok = isfinite(P) && isfinite(e.Z) && isfinite(A)
    return (P_Pa=P, Z=e.Z, Ares_J_mol=A, eta=eta, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Return a homogeneous state on the lowest-density ("vapor"), highest-density
("liquid"), or minimum-Gibbs-energy ("stable") mechanically stable root.

Ares and Sres use the ideal gas at the same T and molar density. Hres is
relative to the ideal gas at the same T. lnphi uses the same-T,P fugacity
convention. The interaction matrix is held constant in derivatives.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, mm, ss, ee, kk = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    masses = _masses(molar_mass_g_mol, length(xx))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    q = _prepare(T, xx, mm, ss, ee, kk)
    roots = _roots(q, P)
    isempty(roots) && return _failed_state(length(xx), "No stable density root was resolved")
    rho = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        gibbs = [begin
            e = _core(q, r)
            e.a + e.Z - 1 - log(e.Z)
        end for r in roots]
        roots[argmin(gibbs)]
    end
    e, mu, lnphi = _chemical(q, rho)
    h = COMPLEX_STEP * max(1.0, T)
    qt = _prepare(complex(T, h), xx, mm, ss, ee, kk)
    aT = imag(_core(qt, rho).a) / h
    A = R * T * e.a
    H = R * T * (e.Z - 1 - T * aT)
    S = -R * (e.a + T * aT)
    mean_mass = sum(xx .* masses) / 1000
    ok = all(isfinite, (rho, e.Z, A, H, S)) && all(isfinite, lnphi)
    return (T_K=T, P_Pa=P, rho_mol_m3=rho, rho_mass_kg_m3=rho * mean_mass,
            Z=e.Z, eta=e.eta, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=S, Gres_J_mol=R * T * sum(xx .* lnphi),
            lnphi=lnphi, mu_res_RT=mu, converged=ok,
            density_root_count=length(roots), phase=String(phase),
            message=ok ? "converged" : "Nonfinite thermodynamic result")
end

include("equilibrium.jl")

end