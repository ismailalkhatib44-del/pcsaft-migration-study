module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_PER_A3 = AVOGADRO * 1e-30
const COMPLEX_STEP = 1e-24
const ETA_MAX = 1.0 - 1e-8

# Rows correspond to powers eta^0 through eta^6.
# Columns are the three chain-length coefficients of Gross and Sadowski.
const ACOEF = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368)
)

const BCOEF = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585)
)

struct ConvergenceError <: Exception
    message::String
end

Base.showerror(io::IO, err::ConvergenceError) = print(io, err.message)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, name)
    v = Float64(value)
    isfinite(v) && v > 0 ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    return v
end

function _vector(value, name)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    result = Float64.(collect(value))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain only finite values"))
    return result
end

function _inputs(x, m, sigma, epsilon, kij)
    xv = _vector(x, "x")
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    n = length(xv)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(ArgumentError("all component vectors must have the same length"))
    all(v -> v > 0, mv) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0, sv) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0, ev) ||
        throw(ArgumentError("segment energies must be positive"))
    all(v -> v >= 0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    sx > 0 && abs(sx - 1.0) <= 1e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    kv = Matrix{Float64}(kij)
    all(isfinite, kv) ||
        throw(ArgumentError("kij must contain only finite values"))
    for i in 1:n
        abs(kv[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kv[i, j] + kv[j, i]) / 2
            kv[i, j] = v
            kv[j, i] = v
        end
    end
    return xv, Parameters(mv, sv, ev, kv)
end

function _masses(mass, n)
    v = _vector(mass, "molar_mass_g_mol")
    length(v) == n ||
        throw(ArgumentError("molar masses must match the component count"))
    all(a -> a > 0, v) ||
        throw(ArgumentError("molar masses must be positive"))
    return v
end

# This function deliberately accepts complex T or complex composition.
# Those extensions supply derivatives of the same Helmholtz expression.
function _context(p::Parameters, T, x)
    n = length(p.m)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
         for i in 1:n]
    s0 = sum(x[i] * p.m[i] for i in 1:n)
    s1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    s2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    s3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)
    w = [x[i] * (p.m[i] - 1) for i in 1:n]
    u = (s0 - 1) / s0
    v = u * (s0 - 2) / s0
    ai = ntuple(i -> ACOEF[i][1] + u * ACOEF[i][2] +
                    v * ACOEF[i][3], 7)
    bi = ntuple(i -> BCOEF[i][1] + u * BCOEF[i][2] +
                    v * BCOEF[i][3], 7)
    D1 = zero(T + s0)
    D2 = zero(T + s0)
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) *
              (1 - p.kij[i, j]) / T
        q = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        D1 += q * eij
        D2 += q * eij^2
    end
    return (
        T=T, d=d, w=w, mbar=s0, s3=s3, s2=s2,
        hs1=s1 * s2 / (s0 * s3),
        hs2=s2^3 / (s0 * s3^2),
        ai=ai, bi=bi, D1=D1, D2=D2,
        ceta=(pi / 6) * NUMBER_PER_A3 * s3
    )
end

# Returns a = Ares/(RT) and zr = Z-1.
# The rearranged hard-sphere formula is regular at eta = 0.
function _at_eta(c, eta)
    t = 1 - eta
    zeta2 = eta * c.s2 / c.s3
    ahs = 3 * eta * c.hs1 / t +
          eta * c.hs2 / t^2 +
          (c.hs2 - 1) * log1p(-eta)
    zhs = eta / t +
          3 * eta * c.hs1 / t^2 +
          (3 - eta) * eta^2 * c.hs2 / t^3
    ahc = c.mbar * ahs
    zhc = c.mbar * zhs

    for i in eachindex(c.d)
        h = c.d[i] / 2
        gm1 = eta / t + 3 * h * zeta2 / t^2 +
              2 * h^2 * zeta2^2 / t^3
        rdg = eta / t^2 +
              h * (3 * zeta2 / t^2 + 6 * zeta2 * eta / t^3) +
              h^2 * (4 * zeta2^2 / t^3 +
                     6 * zeta2^2 * eta / t^4)
        ahc -= c.w[i] * log1p(gm1)
        zhc -= c.w[i] * rdg / (1 + gm1)
    end

    I1 = c.ai[7]
    I2 = c.bi[7]
    J1 = 7 * c.ai[7]
    J2 = 7 * c.bi[7]
    for j in 6:-1:1
        I1 = I1 * eta + c.ai[j]
        I2 = I2 * eta + c.bi[j]
        J1 = J1 * eta + j * c.ai[j]
        J2 = J2 * eta + j * c.bi[j]
    end

    C1 = inv(1 + c.mbar * (8 * eta - 2 * eta^2) / t^4 +
             (1 - c.mbar) *
             (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
             (t^2 * (2 - eta)^2))
    C2 = -C1^2 * (
        c.mbar * (-4 * eta^2 + 20 * eta + 8) / t^5 +
        (1 - c.mbar) *
        (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (t^3 * (2 - eta)^3)
    )

    number_density = 6 * eta / (pi * c.s3)
    adisp = -2 * pi * number_density * I1 * c.D1 -
            pi * number_density * c.mbar * C1 * I2 * c.D2
    zdisp = -2 * pi * number_density * J1 * c.D1 -
            pi * number_density * c.mbar *
            (C1 * J2 + C2 * eta * I2) * c.D2
    return (a=ahc + adisp, zr=zhc + zdisp)
end

_at_rho(c, rho) = _at_eta(c, rho * c.ceta)

function _pressure_eta(c, eta)
    b = _at_eta(c, eta)
    return (R * c.T / c.ceta) * eta * (1 + b.zr)
end

# d[eta Z]/deta, proportional to the isothermal mechanical stiffness.
function _slope_eta(c, eta)
    b = _at_eta(c, complex(eta, COMPLEX_STEP))
    return 1 + real(b.zr) + eta * imag(b.zr) / COMPLEX_STEP
end

function _bisect(f, lo, hi; rtol=8 * eps(Float64), ftol=0.0,
                 maxiter=180)
    flo = f(lo)
    fhi = f(hi)
    isfinite(flo) && isfinite(fhi) ||
        throw(ConvergenceError("nonfinite endpoint in a root bracket"))
    flo == 0 && return lo
    fhi == 0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ConvergenceError("root is not bracketed"))
    best = abs(flo) < abs(fhi) ? lo : hi
    fbest = min(abs(flo), abs(fhi))
    for iteration in 1:maxiter
        mid = lo + (hi - lo) / 2
        mid == lo || mid == hi ? (return best) : nothing
        fm = f(mid)
        isfinite(fm) ||
            throw(ConvergenceError("nonfinite value during root refinement"))
        if abs(fm) < fbest
            best = mid
            fbest = abs(fm)
        end
        abs(fm) <= ftol && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
        hi - lo <= rtol * max(abs(mid), floatmin(Float64)) &&
            return best
    end
    throw(ConvergenceError("bracket refinement exceeded its iteration limit"))
end

# Locate spinodals before solving pressure. This resolves two roots close to
# a pressure extremum even when a pressure-only grid would miss the crossing.
function _topology(c)
    grid = vcat(
        [0.0],
        exp.(range(log(1e-12), log(0.03); length=80)),
        collect(range(0.03, 0.85; length=501))[2:end],
        [0.90, 0.93, 0.96, 0.98, 0.99, 0.999, 0.9999, ETA_MAX]
    )
    stationary = Float64[]
    previous_eta = grid[1]
    previous_slope = _slope_eta(c, previous_eta)
    for eta in grid[2:end]
        slope = _slope_eta(c, eta)
        isfinite(slope) ||
            throw(ConvergenceError("nonfinite EOS stiffness in density search"))
        if slope == 0
            push!(stationary, eta)
        elseif previous_slope != 0 &&
               signbit(slope) != signbit(previous_slope)
            root = _bisect(e -> _slope_eta(c, e), previous_eta, eta;
                           rtol=2e-13)
            if isempty(stationary) ||
               abs(root - stationary[end]) > 1e-11 * max(root, 1e-6)
                push!(stationary, root)
            end
        end
        previous_eta = eta
        previous_slope = slope
    end
    return stationary
end

function _density_roots(c, P; topology=nothing)
    stationary = topology === nothing ? _topology(c) : topology
    edges = vcat([0.0], stationary, [ETA_MAX])
    pstar = P * c.ceta / (R * c.T)
    f(eta) = eta * (1 + _at_eta(c, eta).zr) - pstar
    roots = Float64[]
    for i in 1:(length(edges) - 1)
        lo, hi = edges[i], edges[i + 1]
        _slope_eta(c, (lo + hi) / 2) > 0 || continue
        flo, fhi = f(lo), f(hi)
        isfinite(flo) && isfinite(fhi) || continue
        flo <= 0 && fhi >= 0 || continue
        eta = _bisect(f, lo, hi; ftol=abs(pstar) * 2e-13)
        eta > 0 && _slope_eta(c, eta) > 0 || continue
        rho = eta / c.ceta
        if isempty(roots) || abs(rho - roots[end]) > 1e-9 * rho
            push!(roots, rho)
        end
    end
    return roots
end

function _composition_context(p, T, x)
    return _context(p, T,
                    ComplexF64[x[1] + im * COMPLEX_STEP,
                               x[2] - im * COMPLEX_STEP])
end

function _binary_chemical(c, cd, rho, x1)
    b = _at_rho(c, rho)
    derivative = imag(_at_rho(cd, rho).a) / COMPLEX_STEP
    common = b.a + b.zr
    mu = (common + (1 - x1) * derivative,
          common - x1 * derivative)
    return b, mu
end

function _chemical(p, T, x, rho, c)
    if length(x) == 1
        b = _at_rho(c, rho)
        return b, [b.a + b.zr]
    end
    cd = _composition_context(p, T, x)
    b, mu = _binary_chemical(c, cd, rho, x[1])
    return b, [mu[1], mu[2]]
end

function _check_pressure(Pactual, P)
    isfinite(Pactual) && abs(Pactual - P) <= max(1e-3, 2e-8 * P) ||
        throw(ConvergenceError("density root did not reproduce the requested pressure"))
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT at specified molar density. Returns pressure in Pa,
Z (including the ideal-gas 1), residual Helmholtz energy in J/mol, and
converged. The zero-density limit is supported. Negative pressures are
returned when the specified homogeneous density implies tension.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    xv, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _context(p, T, xv)
    eta = rho * c.ceta
    0 <= eta < 1 ||
        throw(DomainError(eta, "packing fraction must lie in [0, 1)"))
    b = _at_eta(c, eta)
    Z = 1 + b.zr
    P = rho * R * T * Z
    A = R * T * b.a
    all(isfinite, (Z, P, A)) ||
        throw(ConvergenceError("nonfinite fixed-density EOS result"))
    return (P_Pa=P, Z=Z, Ares_J_mol=A, eta=eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. phase is "vapor", "liquid", or "stable".
The first two select the least and greatest mechanically stable densities.
"stable" minimizes Gibbs energy among the homogeneous roots.

Ares and Sres use the ideal gas at the same T and molar density as reference.
Hres is the enthalpy departure from the ideal gas at the same T.
Sres_TP_J_mol_K additionally supplies the entropy departure at equal T,P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    xv, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    mass = _masses(molar_mass_g_mol, length(xv))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _context(p, T, xv)
    roots = _density_roots(c, P)
    isempty(roots) &&
        throw(ConvergenceError("no mechanically stable density root was found"))

    if ph == "vapor"
        rho = first(roots)
    elseif ph == "liquid"
        rho = last(roots)
    else
        # At fixed T,P,x, ideal Gibbs energy is common to all roots.
        gs = map(roots) do r
            b = _at_rho(c, r)
            b.a + b.zr - log(P / (r * R * T))
        end
        rho = roots[argmin(gs)]
    end

    b, mu = _chemical(p, T, xv, rho, c)
    Z = 1 + b.zr
    Z > 0 || throw(ConvergenceError("density root has nonpositive Z"))
    _check_pressure(rho * R * T * Z, P)
    lnphi = mu .- log(Z)

    ct = _context(p, complex(T, COMPLEX_STEP), xv)
    da_dT = imag(_at_rho(ct, rho).a) / COMPLEX_STEP
    A = R * T * b.a
    U = -R * T^2 * da_dT
    H = U + R * T * b.zr
    S = -R * (b.a + T * da_dT)
    all(isfinite, (A, U, H, S, Z)) && all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite homogeneous-state properties"))
    return (
        T_K=T, P_Pa=P, rho_mol_m3=rho,
        rho_kg_m3=rho * sum(xv .* mass) * 1e-3,
        Z=Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
        Ures_J_mol=U,
        Sres_TP_J_mol_K=S + R * log(Z),
        Gres_TP_J_mol=R * T * (b.a + b.zr - log(Z)),
        lnphi=lnphi, mu_res_RT=mu,
        eta=rho * c.ceta, phase=ph,
        mechanically_stable=true, density_root_count=length(roots),
        converged=true
    )
end

# Pure-fluid saturation is used for endpoints and for bubble initial guesses.
# All estimates are calculated from the EOS, never from a compound database.
function _pure_saturation(p::Parameters, T)
    c = _context(p, T, [1.0])
    stationary = _topology(c)
    length(stationary) >= 2 ||
        throw(ConvergenceError("no distinct pure-fluid liquid/vapor branches at this temperature"))
    pmax = _pressure_eta(c, first(stationary))
    pmin = _pressure_eta(c, last(stationary))
    isfinite(pmax) && pmax > 0 && pmin < pmax ||
        throw(ConvergenceError("pure-fluid saturation pressure is not bracketed"))
    plo = max(pmax * 1e-12, pmin + 1e-9 * max(abs(pmin), pmax))
    phi = pmax * (1 - 1e-9)
    0 < plo < phi ||
        throw(ConvergenceError("pure-fluid coexistence interval is too narrow"))

    function difference(logp)
        P = exp(logp)
        roots = _density_roots(c, P; topology=stationary)
        length(roots) >= 2 ||
            throw(ConvergenceError("distinct roots disappeared during saturation search"))
        rv, rl = first(roots), last(roots)
        bv, bl = _at_rho(c, rv), _at_rho(c, rl)
        gv = bv.a + bv.zr - log(P / (rv * R * T))
        gl = bl.a + bl.zr - log(P / (rl * R * T))
        return gl - gv
    end

    lo, hi = log(plo), log(phi)
    flo, fhi = difference(lo), difference(hi)
    if signbit(flo) == signbit(fhi) && flo != 0 && fhi != 0
        found = false
        previous = lo
        previous_f = flo
        for u in collect(range(lo, hi; length=81))[2:end]
            fu = difference(u)
            if fu == 0 || signbit(fu) != signbit(previous_f)
                lo, hi = previous, u
                found = true
                break
            end
            previous, previous_f = u, fu
        end
        found ||
            throw(ConvergenceError("no pure-fluid fugacity equality in the coexistence interval"))
    end
    logp = _bisect(difference, lo, hi; rtol=2e-13, ftol=2e-11)
    P = exp(logp)
    roots = _density_roots(c, P; topology=stationary)
    rv, rl = first(roots), last(roots)
    rl > rv * (1 + 1e-5) ||
        throw(ConvergenceError("pure-fluid phases are numerically indistinguishable"))
    _check_pressure(_pressure_eta(c, rv * c.ceta), P)
    _check_pressure(_pressure_eta(c, rl * c.ceta), P)
    return (P_Pa=P, rhol=rl, rhov=rv)
end

function _pure_component(p, i)
    return Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
end

# A logistic evaluation retaining the small fraction when the other rounds
# to one. log fractions are evaluated without subtractive cancellation.
function _logistic_pair(v)
    if v >= 0
        e = exp(-v)
        den = 1 + e
        y = [1 / den, e / den]
        ly = (-log1p(e), -v - log1p(e))
    else
        e = exp(v)
        den = 1 + e
        y = [e / den, 1 / den]
        ly = (v - log1p(e), -log1p(e))
    end
    return y, ly
end

# Unknowns: log(rhoL), log(rhoV), log(y1/y2).
# Chemical equations use log(rho*x) + mu_res/(RT), so intermediate
# iterations need not take log of a possibly negative trial pressure.
function _bubble_trial(p, T, x, cL, cdL, u)
    all(isfinite, u) || return nothing
    abs(u[1]) < 650 && abs(u[2]) < 650 && abs(u[3]) < 650 ||
        return nothing
    u[1] - u[2] > 1e-5 || return nothing
    rL, rV = exp(u[1]), exp(u[2])
    y, logy = _logistic_pair(u[3])
    cV = _context(p, T, y)
    etaL, etaV = rL * cL.ceta, rV * cV.ceta
    0 < etaL < ETA_MAX && 0 < etaV < ETA_MAX || return nothing
    cdV = _composition_context(p, T, y)
    bL, muL = _binary_chemical(cL, cdL, rL, x[1])
    bV, muV = _binary_chemical(cV, cdV, rV, y[1])
    ZL, ZV = 1 + bL.zr, 1 + bV.zr
    ratio = exp((u[1] - u[2]) / 2)
    F = [
        ratio * ZL - ZV / ratio,
        u[1] - u[2] + log(x[1]) - logy[1] + muL[1] - muV[1],
        u[1] - u[2] + log(x[2]) - logy[2] + muL[2] - muV[2]
    ]
    all(isfinite, F) || return nothing
    return (
        F=F, rL=rL, rV=rV, y=y, cV=cV,
        PL=R * T * rL * ZL, PV=R * T * rV * ZV
    )
end

function _accept_bubble(q, cL, topL)
    maximum(abs, q.F) <= 2e-8 || return nothing
    q.PL > 0 && q.PV > 0 || return nothing
    abs(q.PL - q.PV) <= max(1e-3, 1e-7 * max(q.PL, q.PV)) ||
        return nothing
    q.rL > q.rV * (1 + 1e-4) || return nothing
    _slope_eta(cL, q.rL * cL.ceta) > 0 || return nothing
    _slope_eta(q.cV, q.rV * q.cV.ceta) > 0 || return nothing
    P = (q.PL + q.PV) / 2
    rootsL = _density_roots(cL, P; topology=topL)
    rootsV = _density_roots(q.cV, P)
    isempty(rootsL) || isempty(rootsV) ? (return nothing) : nothing
    abs(last(rootsL) / q.rL - 1) <= 2e-6 || return nothing
    abs(first(rootsV) / q.rV - 1) <= 2e-6 || return nothing
    return (
        P_Pa=P, y_vapor=q.y ./ sum(q.y),
        rho_liquid_mol_m3=q.rL, rho_vapor_mol_m3=q.rV,
        equilibrium_residual=maximum(abs, q.F),
        converged=true
    )
end

function _bubble_newton(p, T, x, cL, cdL, topL, initial)
    u = copy(initial)
    q = _bubble_trial(p, T, x, cL, cdL, u)
    q === nothing && return nothing
    for iteration in 1:100
        if maximum(abs, q.F) <= 5e-9
            answer = _accept_bubble(q, cL, topL)
            answer !== nothing && return answer
        end
        J = Matrix{Float64}(undef, 3, 3)
        h = 1e-5
        for j in 1:3
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            qp = _bubble_trial(p, T, x, cL, cdL, up)
            qm = _bubble_trial(p, T, x, cL, cdL, um)
            qp === nothing || qm === nothing ? (return nothing) : nothing
            J[:, j] = (qp.F - qm.F) / (2 * h)
        end
        step = try
            -(J \ q.F)
        catch err
            err isa SingularException || rethrow()
            return nothing
        end
        all(isfinite, step) || return nothing
        scale = max(1.0, abs(step[1]), abs(step[2]) / 2,
                    abs(step[3]) / 4)
        step ./= scale
        oldmerit = sum(abs2, q.F)
        accepted = false
        damping = 1.0
        for backtrack in 1:28
            nextu = u + damping * step
            nextq = _bubble_trial(p, T, x, cL, cdL, nextu)
            if nextq !== nothing &&
               sum(abs2, nextq.F) < oldmerit * (1 - 1e-4 * damping)
                u, q = nextu, nextq
                accepted = true
                break
            end
            damping /= 2
        end
        if !accepted
            return _accept_bubble(q, cL, topL)
        end
    end
    return _accept_bubble(q, cL, topL)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Binary isothermal bubble point using pressure and component chemical-potential
equality. Pure binary endpoints are supported. The result contains pressure,
normalized vapor composition, both molar densities, and converged=true.

A ConvergenceError is thrown if distinct, mechanically stable phases satisfying
the equations cannot be established. A failed search is not proof that no
phase equilibrium exists.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    x, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)

    if x[1] == 0 || x[2] == 0
        i = x[1] == 0 ? 2 : 1
        sat = _pure_saturation(_pure_component(p, i), T)
        return (
            P_Pa=sat.P_Pa, y_vapor=copy(x),
            rho_liquid_mol_m3=sat.rhol,
            rho_vapor_mol_m3=sat.rhov, converged=true
        )
    end

    cL = _context(p, T, x)
    cdL = _composition_context(p, T, x)
    topL = _topology(cL)
    estimates = zeros(2)
    for i in 1:2
        pure = _pure_component(p, i)
        estimates[i] = try
            _pure_saturation(pure, T).P_Pa
        catch err
            err isa ConvergenceError || rethrow()
            # Only an initial pressure scale for supercritical components.
            cpure = _context(pure, T, [1.0])
            0.04 * R * T / cpure.ceta
        end
    end
    P0 = sum(x .* estimates)
    y0 = clamp(x[1] * estimates[1] / P0, 1e-12, 1 - 1e-12)
    seeds = Tuple{Float64,Float64}[
        (P0, y0), (0.3 * P0, y0), (3 * P0, y0),
        (0.05 * P0, y0), (P0, (y0 + x[1]) / 2)
    ]
    for y in (0.001, 0.01, 0.1, 0.5, 0.9, 0.99, 0.999)
        push!(seeds, (P0, y))
    end

    for (Pguess, yguess) in seeds
        y = [yguess, 1 - yguess]
        cV = _context(p, T, y)
        rootsL = _density_roots(cL, Pguess; topology=topL)
        rootsV = _density_roots(cV, Pguess)
        rL = isempty(rootsL) ? 0.45 / cL.ceta : last(rootsL)
        if rL * cL.ceta < 0.12
            rL = 0.45 / cL.ceta
        end
        rV = isempty(rootsV) ? Pguess / (R * T) : first(rootsV)
        if rV >= 0.7 * rL || rV * cV.ceta > 0.2
            rV = min(Pguess / (R * T), 0.1 * rL, 0.05 / cV.ceta)
        end
        initial = [log(rL), log(rV), log(yguess / (1 - yguess))]
        answer = _bubble_newton(p, T, x, cL, cdL, topL, initial)
        answer !== nothing && return answer
    end
    throw(ConvergenceError(
        "bubble search did not establish distinct liquid and vapor phases; " *
        "the state may be outside the coexistence region or require a different initial search"
    ))
end

end