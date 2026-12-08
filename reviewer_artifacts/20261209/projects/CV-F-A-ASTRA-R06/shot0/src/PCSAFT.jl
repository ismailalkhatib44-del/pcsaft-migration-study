module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM_DENSITY = N_A * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1. Indices correspond to powers 0:6.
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

# Small forward-mode differentiator. Derivatives are with respect to
# molar density, temperature, x1, and x2. Composition derivatives inside
# the Helmholtz expression are unconstrained; normalization is applied
# only to public inputs.
struct Jet
    v::Float64
    d::NTuple{4,Float64}
end

Jet(v::Real) = Jet(Float64(v), (0.0, 0.0, 0.0, 0.0))
_seed(v::Real, j::Int) =
    Jet(Float64(v), ntuple(i -> i == j ? 1.0 : 0.0, 4))

Base.zero(::Jet) = Jet(0.0)
Base.one(::Jet) = Jet(1.0)
Base.:+(a::Jet, b::Jet) =
    Jet(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], 4))
Base.:-(a::Jet, b::Jet) =
    Jet(a.v - b.v, ntuple(i -> a.d[i] - b.d[i], 4))
Base.:-(a::Jet) = Jet(-a.v, ntuple(i -> -a.d[i], 4))
Base.:*(a::Jet, b::Jet) =
    Jet(a.v * b.v, ntuple(i -> a.d[i] * b.v + a.v * b.d[i], 4))
function Base.:/(a::Jet, b::Jet)
    v = a.v / b.v
    Jet(v, ntuple(i -> (a.d[i] - v * b.d[i]) / b.v, 4))
end
Base.:+(a::Jet, b::Real) = a + Jet(b)
Base.:+(a::Real, b::Jet) = Jet(a) + b
Base.:-(a::Jet, b::Real) = a - Jet(b)
Base.:-(a::Real, b::Jet) = Jet(a) - b
Base.:*(a::Jet, b::Real) = a * Jet(b)
Base.:*(a::Real, b::Jet) = Jet(a) * b
Base.:/(a::Jet, b::Real) = a / Jet(b)
Base.:/(a::Real, b::Jet) = Jet(a) / b
function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    v = a.v^n
    scale = n * a.v^(n - 1)
    Jet(v, ntuple(i -> scale * a.d[i], 4))
end
function Base.exp(a::Jet)
    v = exp(a.v)
    Jet(v, ntuple(i -> v * a.d[i], 4))
end
Base.log(a::Jet) = Jet(log(a.v), ntuple(i -> a.d[i] / a.v, 4))
Base.log1p(a::Jet) =
    Jet(log1p(a.v), ntuple(i -> a.d[i] / (1.0 + a.v), 4))

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, name::String)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$name must be finite"))
    a
end

function _positive(v, name::String)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    a = Float64(v)
    (isfinite(a) && a > 0.0) ||
        throw(ArgumentError("$name must be finite and positive"))
    a
end

function _inputs(T, x, m, sigma, epsilon, kij)
    t = _positive(T, "temperature")
    mm = _vector(m, "m")
    n = length(mm)
    1 <= n <= 2 ||
        throw(ArgumentError("one or two components are supported"))
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    xx = _vector(x, "composition")
    (length(ss) == n && length(ee) == n && length(xx) == n) ||
        throw(ArgumentError("component vectors have inconsistent dimensions"))
    all(v -> v > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    (sx > 0.0 && abs(sx - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have one row and column per component"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    t, xx, Parameters(mm, ss, ee, kk)
end

function _masses(v, n)
    a = _vector(v, "molar_mass_g_mol")
    length(a) == n ||
        throw(ArgumentError("molar masses have inconsistent dimensions"))
    all(x -> x > 0.0, a) ||
        throw(ArgumentError("molar masses must be positive"))
    a
end

# This function also accepts Jet-valued T and x.
function _context(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    D0 = zero(T + x[1])
    D1 = zero(D0)
    D2 = zero(D0)
    D3 = zero(D0)
    for i in 1:n
        w = x[i] * p.m[i]
        D0 = D0 + w
        D1 = D1 + w * d[i]
        D2 = D2 + w * d[i]^2
        D3 = D3 + w * d[i]^3
    end
    f1 = (D0 - 1.0) / D0
    f2 = f1 * (D0 - 2.0) / D0
    aa = [A0[j] + f1 * A1[j] + f2 * A2[j] for j in 1:7]
    bb = [B0[j] + f1 * B1[j] + f2 * B2[j] for j in 1:7]
    s1 = zero(D0)
    s2 = zero(D0)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) * (1.0 - p.kij[i, j])
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        et = eij / T
        s1 = s1 + w * et
        s2 = s2 + w * et^2
    end
    (x=x, m=p.m, d=d, mb=D0, D3=D3,
     q=(pi / 6.0) * ANGSTROM_DENSITY * D3,
     ratio2=D2 / D3,
     Q=D1 * D2 / (D0 * D3),
     W=D2^3 / (D0 * D3^2),
     aa=aa, bb=bb, s1=s1, s2=s2)
end

function _poly_and_derivative(a, eta)
    v = a[7]
    dv = zero(v)
    for j in 6:-1:1
        dv = dv * eta + v
        v = v * eta + a[j]
    end
    v, dv
end

# Equations A.3-A.31. Moment ratios remove all divisions by density,
# preserving the exact zero-density limit.
function _eos_eta(eta, c)
    u = 1.0 - eta
    zeta2 = eta * c.ratio2
    ahs = 3.0 * eta * c.Q / u +
          eta * c.W / u^2 + (c.W - 1.0) * log1p(-eta)
    zhs = eta / u + 3.0 * eta * c.Q / u^2 +
          eta^2 * c.W * (3.0 - eta) / u^3
    ahc = c.mb * ahs
    zhc = c.mb * zhs
    for i in eachindex(c.x)
        h = c.d[i] / 2.0
        gm1 = eta / u + 3.0 * h * zeta2 / u^2 +
              2.0 * h^2 * zeta2^2 / u^3
        rhodg = eta / u^2 +
                h * (3.0 * zeta2 / u^2 + 6.0 * zeta2 * eta / u^3) +
                h^2 * (4.0 * zeta2^2 / u^3 +
                       6.0 * zeta2^2 * eta / u^4)
        w = c.x[i] * (c.m[i] - 1.0)
        ahc = ahc - w * log1p(gm1)
        zhc = zhc - w * rhodg / (1.0 + gm1)
    end
    I1, dI1 = _poly_and_derivative(c.aa, eta)
    I2, dI2 = _poly_and_derivative(c.bb, eta)
    den = 1.0 + c.mb * (8.0 * eta - 2.0 * eta^2) / u^4 +
          (1.0 - c.mb) *
          (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
          (u * (2.0 - eta))^2
    C1 = 1.0 / den
    C2 = -C1^2 *
         (c.mb * (8.0 + 20.0 * eta - 4.0 * eta^2) / u^5 +
          (1.0 - c.mb) *
          (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (u * (2.0 - eta))^3)
    number_density = 6.0 * eta / (pi * c.D3)
    adisp = -2.0 * pi * number_density * I1 * c.s1 -
            pi * number_density * c.mb * C1 * I2 * c.s2
    zdisp = -2.0 * pi * number_density * (I1 + eta * dI1) * c.s1 -
            pi * number_density * c.mb *
            (C1 * (I2 + eta * dI2) + C2 * eta * I2) * c.s2
    ahc + adisp, 1.0 + zhc + zdisp
end

function _thermo(T, rho, x, p)
    tj = _seed(T, 2)
    rj = _seed(rho, 1)
    xj = [_seed(x[i], i + 2) for i in eachindex(x)]
    c = _context(tj, xj, p)
    a, z = _eos_eta(rj * c.q, c)
    ax = [a.d[i + 2] for i in eachindex(x)]
    average = sum(x[i] * ax[i] for i in eachindex(x))
    mu = [a.v + z.v - 1.0 + ax[i] - average for i in eachindex(x)]
    (a=a.v, Z=z.v, da_drho=a.d[1], da_dT=a.d[2], mu=mu)
end

# Mechanical stability: (1 / RT) dP / d(rho_molar).
function _slope(c, eta)
    _, z = _eos_eta(_seed(eta, 1), c)
    z.v + eta * z.d[1]
end

function _bisect(f, left, right)
    fl = f(left)
    fr = f(right)
    fl == 0.0 && return left
    fr == 0.0 && return right
    for _ in 1:110
        mid = (left + right) / 2.0
        fm = f(mid)
        fm == 0.0 && return mid
        if signbit(fm) == signbit(fl)
            left = mid
            fl = fm
        else
            right = mid
        end
        if right - left <= 8.0 * eps(Float64) *
                           max(abs(left), abs(right), 1.0e-300)
            break
        end
    end
    (left + right) / 2.0
end

function _addroot!(roots, eta)
    eta > 0.0 || return
    if isempty(roots) || abs(eta - roots[end]) >
                         1.0e-9 * max(eta, roots[end])
        push!(roots, eta)
    end
end

# Search the entire allowed packing-fraction interval. Spinodal locations
# augment the pressure grid so that roots between adjacent extrema are
# bracketed even when pressure crossings are close together.
function _root_etas(c, T, P)
    target = P * c.q / (R * T)
    f(eta) = begin
        _, z = _eos_eta(eta, c)
        eta * z - target
    end
    grid = [0.0]
    append!(grid, [10.0^v for v in range(-15.0, stop=log10(0.02), length=100)])
    append!(grid, collect(range(0.02, stop=ETA_MAX, length=650)))
    extrema = Float64[]
    oldeta = 0.0
    oldslope = 1.0
    for eta in range(0.002, stop=ETA_MAX, length=220)
        slope = _slope(c, eta)
        if isfinite(slope) && isfinite(oldslope) &&
           signbit(slope) != signbit(oldslope)
            push!(extrema, _bisect(e -> _slope(c, e), oldeta, eta))
        end
        oldeta = eta
        oldslope = slope
    end
    append!(grid, extrema)
    sort!(grid)
    unique!(grid)
    roots = Float64[]
    left = grid[1]
    fl = f(left)
    for right in grid[2:end]
        fr = f(right)
        if isfinite(fl) && isfinite(fr)
            if fr == 0.0
                _addroot!(roots, right)
            elseif fl != 0.0 && signbit(fl) != signbit(fr)
                _addroot!(roots, _bisect(f, left, right))
            end
        end
        left = right
        fl = fr
    end
    filter!(eta -> _slope(c, eta) > 0.0, roots)
    roots
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT at fixed molar density. Returns pressure in Pa,
the total compressibility factor Z, and residual Helmholtz energy in J/mol.
Zero density is accepted as the analytic ideal-gas limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be a real number"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("density must be finite and nonnegative"))
    c = _context(T, xx, p)
    eta = rho * c.q
    0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the physical domain"))
    a, Z = _eos_eta(eta, c)
    P = rho * R * T * Z
    A = R * T * a
    (P_Pa=P, Z=Z, Ares_J_mol=A,
     converged=isfinite(P) && isfinite(Z) && isfinite(A))
end

function _state_failure(n, message)
    (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
     Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
     Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
     lnphi=fill(NaN, n), P_calculated_Pa=NaN,
     pressure_residual=NaN, converged=false, message=message)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

`phase` is "vapor", "liquid", or "stable". The outer mechanically stable
density roots define vapor and liquid. "stable" minimizes homogeneous
molar Gibbs energy over the density roots at the specified composition.

Sres_J_mol_K is the residual entropy at equal T and density, matching the
supplied public reference. Sres_TP_J_mol_K uses equal T and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    masses = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _context(T, xx, p)
    roots = _root_etas(c, T, P)
    isempty(roots) &&
        return _state_failure(length(xx), "No mechanically stable density root found")
    eta = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        gibbs = map(roots) do e
            a, z = _eos_eta(e, c)
            z > 0.0 ? a + z - 1.0 - log(z) : Inf
        end
        roots[argmin(gibbs)]
    end
    rho = eta / c.q
    s = _thermo(T, rho, xx, p)
    s.Z > 0.0 ||
        return _state_failure(length(xx), "Selected root has nonpositive Z")
    A = R * T * s.a
    H = R * T * (s.Z - 1.0 - T * s.da_dT)
    SV = R * (-s.a - T * s.da_dT)
    SP = SV + R * log(s.Z)
    lnphi = s.mu .- log(s.Z)
    G = R * T * (s.a + s.Z - 1.0 - log(s.Z))
    Pcalc = rho * R * T * s.Z
    residual = abs(Pcalc - P) / P
    finite = all(isfinite, (rho, s.Z, A, H, SV, SP, G)) &&
             all(isfinite, lnphi)
    good = finite && abs(Pcalc - P) <= max(2.0e-8 * P, 2.0e-4)
    (rho_mol_m3=rho,
     rho_mass_kg_m3=rho * sum(xx .* masses) / 1000.0,
     Z=s.Z, Ares_J_mol=A, Hres_J_mol=H,
     Sres_J_mol_K=SV, Sres_TP_J_mol_K=SP, Gres_J_mol=G,
     lnphi=lnphi, P_calculated_Pa=Pcalc, pressure_residual=residual,
     converged=good,
     message=good ? "Converged" : "Density root failed the final pressure check")
end

_logistic(v) = v >= 0.0 ? 1.0 / (1.0 + exp(-v)) :
                                exp(v) / (1.0 + exp(v))
_logit(v) = log(v) - log1p(-v)

function _bubble_failure(x)
    (P_Pa=NaN, y_vapor=copy(x), rho_liquid_mol_m3=NaN,
     rho_vapor_mol_m3=NaN, pressure_residual=NaN,
     fugacity_residual=NaN, converged=false,
     message="No distinct mechanically stable vapor-liquid solution was found")
end

# Use total chemical potentials ln(rho*x_i) + mu_i^res/(RT).
# This formulation remains defined during iterations with negative
# intermediate pressure, unlike a formulation containing ln(Z).
function _bubble_data(u, T, x, p, cL, active)
    etaL = exp(u[1])
    etaV = exp(u[2])
    (1.0e-12 < etaL < ETA_MAX && 1.0e-15 < etaV < ETA_MAX) ||
        return nothing
    binary = length(active) == 2
    y = if binary
        abs(u[3]) < 36.0 || return nothing
        y1 = _logistic(u[3])
        [y1, 1.0 - y1]
    else
        copy(x)
    end
    cV = _context(T, y, p)
    rL = etaL / cL.q
    rV = etaV / cV.q
    rL > rV * 1.00001 || return nothing
    sL = _thermo(T, rL, x, p)
    sV = _thermo(T, rV, y, p)
    f = Float64[sL.Z - (rV / rL) * sV.Z]
    for i in active
        push!(f, log(rL / rV) + log(x[i] / y[i]) + sL.mu[i] - sV.mu[i])
    end
    all(isfinite, f) || return nothing
    (f=f, y=y, rL=rL, rV=rV, etaL=etaL, etaV=etaV,
     sL=sL, sV=sV, cV=cV)
end

function _bubble_newton(initial, T, x, p, cL, active)
    u = copy(initial)
    n = length(u)
    for _ in 1:90
        data = _bubble_data(u, T, x, p, cL, active)
        data === nothing && return nothing
        error = maximum(abs, data.f)
        error < 2.0e-10 && return data
        J = Matrix{Float64}(undef, n, n)
        h = 1.0e-5
        for j in 1:n
            up = copy(u)
            um = copy(u)
            up[j] += h
            um[j] -= h
            dp = _bubble_data(up, T, x, p, cL, active)
            dm = _bubble_data(um, T, x, p, cL, active)
            if dp !== nothing && dm !== nothing
                J[:, j] = (dp.f - dm.f) / (2.0 * h)
            elseif dp !== nothing
                J[:, j] = (dp.f - data.f) / h
            elseif dm !== nothing
                J[:, j] = (data.f - dm.f) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        accepted = false
        for damping in (0.0, 1.0e-5, 1.0e-3, 0.1)
            step = try
                damping == 0.0 ? J \ data.f :
                    (transpose(J) * J + damping * I) \ (transpose(J) * data.f)
            catch
                continue
            end
            all(isfinite, step) || continue
            limiter = max(1.0, abs(step[1]) / 0.30, abs(step[2]) / 1.5)
            if n == 3
                limiter = max(limiter, abs(step[3]) / 2.0)
            end
            step ./= limiter
            scale = 1.0
            for _ in 1:22
                candidate = u - scale * step
                trial = _bubble_data(candidate, T, x, p, cL, active)
                if trial !== nothing &&
                   maximum(abs, trial.f) < error * (1.0 - 1.0e-4 * scale)
                    u = candidate
                    accepted = true
                    break
                end
                scale *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    nothing
end

function _accept_bubble(data, T, x, p, cL)
    data === nothing && return nothing
    rL, rV = data.rL, data.rV
    rL > 1.0001 * rV || return nothing
    _slope(cL, data.etaL) > 1.0e-8 || return nothing
    _slope(data.cV, data.etaV) > 1.0e-8 || return nothing
    PL = rL * R * T * data.sL.Z
    PV = rV * R * T * data.sV.Z
    (isfinite(PL) && isfinite(PV) && PL > 0.0 && PV > 0.0) ||
        return nothing
    P = (PL + PV) / 2.0
    pres = abs(PL - PV) / P
    fres = maximum(abs, data.f[2:end])
    (pres < 1.0e-7 && fres < 1.0e-8) || return nothing

    # Reject an interior density root or a liquid-liquid solution.
    lroots = _root_etas(cL, T, P)
    vroots = _root_etas(data.cV, T, P)
    (isempty(lroots) || isempty(vroots)) && return nothing
    abs(log(data.etaL / last(lroots))) < 2.0e-6 || return nothing
    abs(log(data.etaV / first(vroots))) < 2.0e-6 || return nothing
    (P_Pa=P, y_vapor=data.y ./ sum(data.y),
     rho_liquid_mol_m3=rL, rho_vapor_mol_m3=rV,
     pressure_residual=pres, fugacity_residual=fres,
     converged=true, message="Converged")
end

function _liquid_seed(c, T)
    roots = _root_etas(c, T, 1.0)
    if !isempty(roots) && last(roots) > 0.12
        return last(roots)
    end
    minimum_eta = NaN
    oldeta = 0.01
    oldslope = _slope(c, oldeta)
    for eta in range(0.015, stop=0.65, length=180)
        slope = _slope(c, eta)
        if isfinite(slope) && isfinite(oldslope) && oldslope < 0.0 && slope > 0.0
            minimum_eta = _bisect(e -> _slope(c, e), oldeta, eta)
        end
        oldeta = eta
        oldslope = slope
    end
    isfinite(minimum_eta) ? min(0.65, minimum_eta + 0.02) : 0.38
end

function _ideal_vapor_seed(T, x, p, cL, etaL, active)
    rL = etaL / cL.q
    s = _thermo(T, rL, x, p)
    weights = [log(x[i]) + log(rL) + s.mu[i] for i in active]
    largest = maximum(weights)
    if !isfinite(largest)
        return 0.01, copy(x)
    end
    ew = exp.(weights .- largest)
    total = sum(ew)
    logrho = largest + log(total)
    y = zeros(length(x))
    for (j, i) in enumerate(active)
        y[i] = ew[j] / total
    end
    if length(active) == 2
        y[1] = clamp(y[1], 1.0e-10, 1.0 - 1.0e-10)
        y[2] = 1.0 - y[1]
    end
    cV = _context(T, y, p)
    rhoV = min(exp(clamp(logrho, -600.0, 600.0)), 0.35 * rL)
    etaV = clamp(rhoV * cV.q, 1.0e-10, 0.18)
    etaV, y
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point from equality of pressure and both
component chemical potentials. Exact pure endpoints are also supported.
Returns `converged=false` when no distinct admissible solution is found.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    active = findall(v -> v > 0.0, x)
    cL = _context(T, x, p)
    etaL = _liquid_seed(cL, T)
    etaV, y = _ideal_vapor_seed(T, x, p, cL, etaL, active)
    binary = length(active) == 2

    function attempt(eL, eV, y1)
        initial = binary ? [log(eL), log(eV), _logit(clamp(y1, 1.0e-10, 1.0 - 1.0e-10))] :
                           [log(eL), log(eV)]
        data = _bubble_newton(initial, T, x, p, cL, active)
        _accept_bubble(data, T, x, p, cL)
    end

    # A dilute-vapor estimate from the EOS chemical potentials usually
    # supplies a close initial guess without pure critical-property data.
    for offset in (0.0, 0.025), factor in (1.0, 0.5, 2.0)
        result = attempt(min(etaL + offset, 0.68),
                         clamp(etaV * factor, 1.0e-12, 0.22), y[1])
        result !== nothing && return result
    end

    # Deterministic multistart fallback, independent of component names,
    # public case identifiers, and any tabulated coexistence properties.
    first_more_volatile = p.m[1] * p.epsilon[1] < p.m[2] * p.epsilon[2]
    enriched = first_more_volatile ? 0.95 : 0.05
    moderate = first_more_volatile ? 0.75 : 0.25
    ystarts = binary ? unique([y[1], enriched, moderate]) : [x[1]]
    lstarts = unique([etaL, 0.30, 0.40, 0.50, 0.22])
    for ys in ystarts, el in lstarts, ev in (0.003, 0.015, 0.05, 0.12)
        result = attempt(el, ev, ys)
        result !== nothing && return result
    end
    _bubble_failure(x)
end

end