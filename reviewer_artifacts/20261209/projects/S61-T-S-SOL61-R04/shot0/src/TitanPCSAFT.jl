module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM_CUBED = 1.0e-30
const NUMBER_DENSITY_FACTOR = N_A * ANGSTROM_CUBED
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_LIMIT = ETA_MAX * (1.0 - 1.0e-12)
const COMPLEX_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1. Each row is (c0, c1, c2);
# rows correspond to powers eta^0 through eta^6.
const A_COEFF = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368)
)

const B_COEFF = (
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

Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(values, name)
    values isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(values)
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return result
end

function _parameters(x, m, sigma, epsilon, kij; mass=nothing)
    xv = _vector(x, "x")
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    n = length(xv)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(ArgumentError("all component vectors must have the same length"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions cannot be negative"))
    sx = sum(xv)
    abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx
    all(v -> v > 0.0, mv) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, sv) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0.0, ev) ||
        throw(ArgumentError("segment energies must be positive"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kv = Float64.(kij)
    all(isfinite, kv) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            value = (kv[i, j] + kv[j, i]) / 2.0
            kv[i, j] = value
            kv[j, i] = value
        end
    end

    massv = nothing
    if mass !== nothing
        massv = _vector(mass, "molar_mass_g_mol")
        length(massv) == n ||
            throw(ArgumentError("molar masses must match the component count"))
        all(v -> v > 0.0, massv) ||
            throw(ArgumentError("molar masses must be positive"))
    end
    return (x=xv, m=mv, sigma=sv, epsilon=ev, kij=kv, mass=massv)
end

# This internal function intentionally permits independent, unnormalized
# composition perturbations. Public input validation is kept outside it.
function _prepare(T, x, p)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    s0 = sum(x[i] * p.m[i] for i in 1:n)
    s1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    s2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    s3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)
    f1 = (s0 - 1.0) / s0
    f2 = f1 * (s0 - 2.0) / s0
    ai = ntuple(i -> A_COEFF[i][1] + f1 * A_COEFF[i][2] +
                     f2 * A_COEFF[i][3], 7)
    bi = ntuple(i -> B_COEFF[i][1] + f1 * B_COEFF[i][2] +
                     f2 * B_COEFF[i][3], 7)

    e1 = zero(s0 / T)
    e2 = zero(s0 / T)
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2.0
        epsilonij = sqrt(p.epsilon[i] * p.epsilon[j]) *
                    (1.0 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        e1 += weight * epsilonij
        e2 += weight * epsilonij^2
    end
    return (x=x, m=p.m, d=d, s0=s0, s1=s1, s2=s2, s3=s3,
            ai=ai, bi=bi, e1=e1, e2=e2)
end

function _poly(c, z)
    result = c[end]
    for i in (length(c) - 1):-1:1
        result = result * z + c[i]
    end
    return result
end

function _weighted_poly(c, z)
    result = length(c) * c[end]
    for i in (length(c) - 1):-1:1
        result = result * z + i * c[i]
    end
    return result
end

# q = pi/6 times molecular number density in angstrom^-3.
# Moment ratios remove divisions by density and make the zero-density
# limit regular. log1p preserves dilute-state accuracy.
function _at_q(q, b)
    eta = q * b.s3
    u = 1.0 - eta
    z2 = q * b.s2

    ahs = 3.0 * q * b.s1 * b.s2 / (b.s0 * u) +
          q * b.s2^3 / (b.s0 * b.s3 * u^2) +
          (b.s2^3 / (b.s0 * b.s3^2) - 1.0) * log1p(-eta)

    zhs = eta / u +
          3.0 * q * b.s1 * b.s2 / (b.s0 * u^2) +
          q^2 * b.s2^3 * (3.0 - eta) / (b.s0 * u^3)

    ahc = b.s0 * ahs
    zhc = b.s0 * zhs
    for i in eachindex(b.x)
        h = b.d[i] / 2.0
        gm1 = eta / u + h * 3.0 * z2 / u^2 +
              h^2 * 2.0 * z2^2 / u^3
        rhodg = eta / u^2 +
                h * (3.0 * z2 / u^2 + 6.0 * z2 * eta / u^3) +
                h^2 * (4.0 * z2^2 / u^3 +
                       6.0 * z2^2 * eta / u^4)
        chain_weight = b.x[i] * (b.m[i] - 1.0)
        ahc -= chain_weight * log1p(gm1)
        zhc -= chain_weight * rhodg / (1.0 + gm1)
    end

    f = (8.0 * eta - 2.0 * eta^2) / u^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
         2.0 * eta^4) / (u^2 * (2.0 - eta)^2)
    c1 = 1.0 / (1.0 + b.s0 * f + (1.0 - b.s0) * g)
    c2 = -c1^2 * (
        b.s0 * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
        (1.0 - b.s0) * (2.0 * eta^3 + 12.0 * eta^2 -
                        48.0 * eta + 40.0) /
        (u^3 * (2.0 - eta)^3)
    )

    i1 = _poly(b.ai, eta)
    i2 = _poly(b.bi, eta)
    di1 = _weighted_poly(b.ai, eta)
    di2 = _weighted_poly(b.bi, eta)
    number_density = 6.0 * q / pi
    adisp = -2.0 * pi * number_density * i1 * b.e1 -
            pi * number_density * b.s0 * c1 * i2 * b.e2
    zdisp = -2.0 * pi * number_density * di1 * b.e1 -
            pi * number_density * b.s0 *
            (c1 * di2 + c2 * eta * i2) * b.e2
    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta,
            ahc=ahc, adisp=adisp, Zhc=zhc, Zdisp=zdisp)
end

_at_eta(eta, b) = _at_q(eta / b.s3, b)

function _at_density(rho, T, x, p)
    b = _prepare(T, x, p)
    q = (pi / 6.0) * NUMBER_DENSITY_FACTOR * rho
    return _at_q(q, b)
end

_cscale(b) = 6.0 / (pi * NUMBER_DENSITY_FACTOR * b.s3)

function _p_eta(eta, T, b)
    return _cscale(b) * eta * R * T * _at_eta(eta, b).Z
end

function _slope(eta, T, b)
    return imag(_p_eta(complex(eta, COMPLEX_STEP), T, b)) /
           COMPLEX_STEP
end

function _bisect(f, a, b; rtol=5.0e-15, maxiter=300)
    fa = f(a)
    fb = f(b)
    isfinite(fa) && isfinite(fb) ||
        throw(ConvergenceError("Nonfinite bracket residual"))
    fa == 0.0 && return a
    fb == 0.0 && return b
    (fa < 0.0) != (fb < 0.0) ||
        throw(ConvergenceError("Root is not bracketed"))
    for iteration in 1:maxiter
        middle = a + (b - a) / 2.0
        if middle == a || middle == b ||
           abs(b - a) <= rtol * max(abs(a), abs(b), 1.0e-300)
            return abs(fa) < abs(fb) ? a : b
        end
        fm = f(middle)
        isfinite(fm) ||
            throw(ConvergenceError("Nonfinite root residual"))
        fm == 0.0 && return middle
        if (fm < 0.0) == (fa < 0.0)
            a = middle
            fa = fm
        else
            b = middle
            fb = fm
        end
    end
    throw(ConvergenceError("Bracketed root exceeded its iteration limit"))
end

# Locate pressure extrema first, then solve on monotonic intervals.
# A logarithmic grid supplements the uniform grid near zero density.
function _layout(T, b)
    grid = vcat([0.0],
                10.0 .^ collect(range(-14.0, -2.0; length=90)),
                collect(range(0.0, ETA_LIMIT; length=701)))
    sort!(grid)
    unique!(grid)
    extrema = Float64[]
    previous = grid[1]
    previous_d = _slope(previous, T, b)
    isfinite(previous_d) ||
        throw(ConvergenceError("Nonfinite pressure derivative"))
    for current in grid[2:end]
        current_d = _slope(current, T, b)
        isfinite(current_d) ||
            throw(ConvergenceError("Nonfinite pressure derivative"))
        if current_d == 0.0
            push!(extrema, current)
        elseif previous_d != 0.0 &&
               (previous_d < 0.0) != (current_d < 0.0)
            root = _bisect(e -> _slope(e, T, b), previous, current;
                           rtol=1.0e-12)
            push!(extrema, root)
        end
        previous = current
        previous_d = current_d
    end
    sort!(extrema)
    boundaries = [0.0]
    for root in extrema
        if 0.0 < root < ETA_LIMIT &&
           root - boundaries[end] > 1.0e-12
            push!(boundaries, root)
        end
    end
    push!(boundaries, ETA_LIMIT)
    pressures = [_p_eta(e, T, b) for e in boundaries]
    all(isfinite, pressures) ||
        throw(ConvergenceError("Nonfinite pressures during root isolation"))
    return (eta=boundaries, pressures=pressures)
end

function _density_roots(P, T, b; layout=nothing)
    intervals = layout === nothing ? _layout(T, b) : layout
    records = NamedTuple[]
    for i in 1:(length(intervals.eta) - 1)
        lo = intervals.eta[i]
        hi = intervals.eta[i + 1]
        flo = intervals.pressures[i] - P
        fhi = intervals.pressures[i + 1] - P
        root = if flo == 0.0
            lo
        elseif fhi == 0.0
            hi
        elseif (flo < 0.0) != (fhi < 0.0)
            _bisect(e -> _p_eta(e, T, b) - P, lo, hi)
        else
            continue
        end
        root > 0.0 || continue
        t = _at_eta(root, b)
        dp = _slope(root, T, b)
        rho = _cscale(b) * root
        calculated = rho * R * T * t.Z
        if dp > 0.0 && t.Z > 0.0 &&
           isfinite(t.a) && isfinite(t.Z) &&
           abs(calculated - P) <= max(1.0e-5, 2.0e-8 * P)
            if isempty(records) ||
               abs(root - records[end].eta) >
               1.0e-11 * max(root, records[end].eta)
                gibbs = t.a + t.Z - 1.0 - log(t.Z)
                push!(records, (rho=rho, eta=root, Z=t.Z, a=t.a,
                                dp=dp, gibbs=gibbs))
            end
        end
    end
    isempty(records) &&
        throw(ConvergenceError(
            "No mechanically stable density root below closest packing"))
    sort!(records; by=r -> r.rho)
    return records
end

function _select_root(records, phase)
    phase == "vapor" && return records[1]
    phase == "liquid" && return records[end]
    best = records[1]
    for record in records[2:end]
        if record.gibbs < best.gibbs
            best = record
        end
    end
    return best
end

# Complex-step derivatives of the same Helmholtz expression give
# unconstrained composition derivatives at fixed molecular/molar density.
# This automatically includes the direct derivative of x_k*log(g_kk).
function _chemical_potentials(rho, T, x, p, a, Z)
    ax = zeros(length(x))
    for k in eachindex(x)
        xc = ComplexF64.(x)
        xc[k] += complex(0.0, COMPLEX_STEP)
        ax[k] = imag(_at_density(rho, T, xc, p).a) / COMPLEX_STEP
    end
    weighted = sum(x .* ax)
    mu = a .+ (Z - 1.0) .+ ax .- weighted
    all(isfinite, mu) ||
        throw(ConvergenceError("Nonfinite residual chemical potentials"))
    return mu
end

function _fast_state(P, T, x, p, phase; prepared=nothing, layout=nothing)
    b = prepared === nothing ? _prepare(T, x, p) : prepared
    roots = _density_roots(P, T, b; layout=layout)
    root = _select_root(roots, phase)
    mu = _chemical_potentials(root.rho, T, x, p, root.a, root.Z)
    lnphi = mu .- log(root.Z)
    return (rho=root.rho, eta=root.eta, Z=root.Z, a=root.a,
            mu=mu, lnphi=lnphi, dp=root.dp, roots=roots)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT at specified molar density. Returns pressure in Pa,
the total compressibility factor Z, and residual molar Helmholtz energy.
Zero density is accepted as the exact ideal-gas limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    p = _parameters(x, m, sigma_A, epsilon_K, kij)
    b = _prepare(T, p.x, p)
    eta = (pi / 6.0) * NUMBER_DENSITY_FACTOR * rho * b.s3
    0.0 <= eta < ETA_MAX ||
        throw(ArgumentError("density reaches or exceeds closest packing"))
    t = _at_q((pi / 6.0) * NUMBER_DENSITY_FACTOR * rho, b)
    P = rho * R * T * t.Z
    all(isfinite, (P, t.Z, t.a)) ||
        throw(ConvergenceError("Nonfinite fixed-density calculation"))
    return (P_Pa=P, Z=t.Z, Ares_J_mol=R * T * t.a,
            eta=eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable homogeneous density root. `phase` is
"vapor", "liquid", or "stable"; stable minimizes molar Gibbs energy
among density roots at the supplied composition.

Sres_J_mol_K uses the same-density ideal-gas reference of the supplied
public table. Sres_PT_J_mol_K additionally applies R*log(Z), giving the
same-pressure reference in Gross and Sadowski, Appendix A.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase_name = lowercase(string(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = _parameters(x, m, sigma_A, epsilon_K, kij;
                    mass=molar_mass_g_mol)
    b = _prepare(T, p.x, p)
    state = _fast_state(P, T, p.x, p, phase_name; prepared=b)
    aT = imag(_at_density(state.rho, complex(T, COMPLEX_STEP),
                          p.x, p).a) / COMPLEX_STEP
    A = R * T * state.a
    H = R * T * (-T * aT + state.Z - 1.0)
    Sv = -R * (state.a + T * aT)
    Sp = Sv + R * log(state.Z)
    G = R * T * (state.a + state.Z - 1.0 - log(state.Z))
    all(isfinite, (A, H, Sv, Sp, G)) ||
        throw(ConvergenceError("Nonfinite caloric properties"))
    mass_average = sum(p.x .* p.mass) * 1.0e-3
    return (rho_mol_m3=state.rho,
            rho_kg_m3=state.rho * mass_average,
            Z=state.Z,
            Ares_J_mol=A,
            Hres_J_mol=H,
            Sres_J_mol_K=Sv,
            Sres_PT_J_mol_K=Sp,
            Gres_J_mol=G,
            lnphi=state.lnphi,
            mu_res_RT=state.mu,
            eta=state.eta,
            dP_drho_Pa_m3_mol=state.dp / _cscale(b),
            density_root_count=length(state.roots),
            converged=true)
end

# Internal pure-fluid saturation calculation, also used for binary endpoints
# and for initial guesses. It never uses named components or reference data.
function _pure_saturation(T, m, sigma, epsilon)
    p = (x=[1.0], m=[m], sigma=[sigma], epsilon=[epsilon],
         kij=zeros(1, 1), mass=nothing)
    b = _prepare(T, p.x, p)
    layout = _layout(T, b)
    length(layout.eta) >= 4 || return nothing
    pmax = layout.pressures[2]
    pmin = layout.pressures[end - 1]
    pmax > 0.0 || return nothing
    lower = max(pmax * 1.0e-12, pmin + pmax * 1.0e-10)
    upper = pmax * (1.0 - 1.0e-10)
    0.0 < lower < upper || return nothing

    function difference(logP)
        roots = _density_roots(exp(logP), T, b; layout=layout)
        length(roots) >= 2 ||
            throw(ConvergenceError("Saturation requires distinct density roots"))
        return roots[end].gibbs - roots[1].gibbs
    end

    previous_logP = nothing
    previous_f = 0.0
    bracket = nothing
    for logP in range(log(lower), log(upper); length=100)
        value = try
            difference(logP)
        catch err
            if err isa ConvergenceError || err isa DomainError
                previous_logP = nothing
                continue
            end
            rethrow()
        end
        if value == 0.0
            bracket = (logP, logP)
            break
        end
        if previous_logP !== nothing &&
           (value < 0.0) != (previous_f < 0.0)
            bracket = (previous_logP, logP)
            break
        end
        previous_logP = logP
        previous_f = value
    end
    bracket === nothing && return nothing
    logP = bracket[1] == bracket[2] ? bracket[1] :
           _bisect(difference, bracket[1], bracket[2]; rtol=1.0e-13)
    P = exp(logP)
    roots = _density_roots(P, T, b; layout=layout)
    residual = roots[end].gibbs - roots[1].gibbs
    abs(residual) <= 2.0e-7 || return nothing
    roots[end].rho > roots[1].rho * (1.0 + 1.0e-6) || return nothing
    return (P=P, liquid=roots[end], vapor=roots[1])
end

function _logistic(v)
    if v >= 0.0
        e = exp(-v)
        return 1.0 / (1.0 + e)
    end
    e = exp(v)
    return e / (1.0 + e)
end

_logit(y) = log(y) - log1p(-y)

function _bubble_evaluation(logP, v, T, p, liquid_data, liquid_layout)
    isfinite(logP) && isfinite(v) ||
        throw(ConvergenceError("Nonfinite bubble-point iterate"))
    P = exp(logP)
    isfinite(P) && P > 0.0 ||
        throw(ConvergenceError("Bubble-point pressure is outside floating-point range"))
    y1 = _logistic(v)
    1.0e-14 < y1 < 1.0 - 1.0e-14 ||
        throw(ConvergenceError("Bubble-point vapor composition reached a boundary"))
    y = [y1, 1.0 - y1]
    liquid = _fast_state(P, T, p.x, p, "liquid";
                         prepared=liquid_data, layout=liquid_layout)
    vapor = _fast_state(P, T, y, p, "vapor")
    liquid.rho > vapor.rho * (1.0 + 1.0e-6) ||
        throw(ConvergenceError("Bubble-point iterate has no distinct liquid and vapor"))
    residual = log.(p.x) .+ liquid.lnphi .- log.(y) .- vapor.lnphi
    all(isfinite, residual) ||
        throw(ConvergenceError("Nonfinite fugacity residual"))
    return (P=P, y=y, liquid=liquid, vapor=vapor, residual=residual)
end

function _try_bubble(logP, v, T, p, liquid_data, liquid_layout)
    try
        return _bubble_evaluation(logP, v, T, p, liquid_data, liquid_layout)
    catch err
        if err isa ConvergenceError || err isa DomainError || err isa OverflowError
            return nothing
        end
        rethrow()
    end
end

function _bubble_newton(P0, y0, T, p, liquid_data, liquid_layout)
    u = [log(P0), _logit(clamp(y0, 1.0e-10, 1.0 - 1.0e-10))]
    state = _try_bubble(u[1], u[2], T, p, liquid_data, liquid_layout)
    state === nothing && return nothing
    for iteration in 1:60
        norm0 = maximum(abs.(state.residual))
        if norm0 <= 2.0e-9
            return (state=state, iterations=iteration)
        end

        jacobian = zeros(2, 2)
        for column in 1:2
            h = 2.0e-4
            found = false
            for attempt in 1:8
                plus = copy(u)
                minus = copy(u)
                plus[column] += h
                minus[column] -= h
                sp = _try_bubble(plus[1], plus[2], T, p,
                                 liquid_data, liquid_layout)
                sm = _try_bubble(minus[1], minus[2], T, p,
                                 liquid_data, liquid_layout)
                if sp !== nothing && sm !== nothing
                    jacobian[:, column] =
                        (sp.residual .- sm.residual) ./ (2.0 * h)
                    found = true
                    break
                elseif sp !== nothing
                    jacobian[:, column] =
                        (sp.residual .- state.residual) ./ h
                    found = true
                    break
                elseif sm !== nothing
                    jacobian[:, column] =
                        (state.residual .- sm.residual) ./ h
                    found = true
                    break
                end
                h /= 2.0
            end
            found || return nothing
        end
        all(isfinite, jacobian) || return nothing
        step = try
            -(jacobian \ state.residual)
        catch err
            if err isa SingularException
                return nothing
            end
            rethrow()
        end
        all(isfinite, step) || return nothing
        step ./= max(1.0, abs(step[1]) / 1.5, abs(step[2]) / 3.0)
        accepted = false
        damping = 1.0
        for attempt in 1:24
            trial = u .+ damping .* step
            next = _try_bubble(trial[1], trial[2], T, p,
                               liquid_data, liquid_layout)
            if next !== nothing &&
               maximum(abs.(next.residual)) <
               norm0 * (1.0 - 1.0e-4 * damping)
                u = trial
                state = next
                accepted = true
                break
            end
            damping /= 2.0
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_failure(reason)
    return (P_Pa=NaN,
            y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false,
            reason=reason)
end

function _bubble_result(solution)
    s = solution.state
    return (P_Pa=s.P,
            y_vapor=s.y ./ sum(s.y),
            rho_liquid_mol_m3=s.liquid.rho,
            rho_vapor_mol_m3=s.vapor.rho,
            lnphi_liquid=s.liquid.lnphi,
            lnphi_vapor=s.vapor.lnphi,
            fugacity_log_residual=copy(s.residual),
            iterations=solution.iterations,
            converged=true)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point from component fugacity equality. Pressure
and vapor composition are solved together with safeguarded Newton steps.
Pure endpoints use a pure-fluid saturation calculation. A failed search
returns converged=false and NaN numerical outputs.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    p = _parameters(x_liquid, m, sigma_A, epsilon_K, kij;
                    mass=molar_mass_g_mol)
    length(p.x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    if any(v -> v == 0.0, p.x)
        active = p.x[1] > 0.0 ? 1 : 2
        sat = try
            _pure_saturation(T, p.m[active], p.sigma[active],
                             p.epsilon[active])
        catch err
            if err isa ConvergenceError || err isa DomainError
                nothing
            else
                rethrow()
            end
        end
        sat === nothing &&
            return _bubble_failure("No pure-fluid saturation point was found")
        return (P_Pa=sat.P,
                y_vapor=copy(p.x),
                rho_liquid_mol_m3=sat.liquid.rho,
                rho_vapor_mol_m3=sat.vapor.rho,
                fugacity_log_residual=[0.0],
                iterations=0,
                converged=true)
    end

    liquid_data = _prepare(T, p.x, p)
    liquid_layout = try
        _layout(T, liquid_data)
    catch err
        if err isa ConvergenceError || err isa DomainError
            return _bubble_failure(sprint(showerror, err))
        end
        rethrow()
    end
    pressure_scale = _cscale(liquid_data) * R * T
    isfinite(pressure_scale) && pressure_scale > 0.0 ||
        return _bubble_failure("Invalid numerical pressure scale")
    estimates = Tuple{Float64, Float64}[]

    # A low-pressure liquid provides an escape-fugacity estimate:
    # f_i = x_i * rho_L * R*T * exp(mu_i^res/RT).
    # Unlike P*phi, this expression remains well-conditioned near P=0.
    lower_liquid_pressure = length(liquid_layout.eta) >= 4 ?
                            liquid_layout.pressures[end - 1] : 0.0
    baseline = max(pressure_scale * 1.0e-8,
                   lower_liquid_pressure + pressure_scale * 1.0e-8)
    try
        liquid = _fast_state(baseline, T, p.x, p, "liquid";
                             prepared=liquid_data, layout=liquid_layout)
        if liquid.eta > 0.04
            logf = log.(p.x) .+ liquid.mu .+
                   log(liquid.rho * R * T)
            largest = maximum(logf)
            logsum = largest + log(sum(exp.(logf .- largest)))
            Pguess = exp(logsum)
            yguess = exp(logf[1] - logsum)
            if isfinite(Pguess) && Pguess > 0.0
                push!(estimates, (Pguess, yguess))
            end
        end
    catch err
        if !(err isa ConvergenceError || err isa DomainError)
            rethrow()
        end
    end

    sats = Any[nothing, nothing]
    for i in 1:2
        sats[i] = try
            _pure_saturation(T, p.m[i], p.sigma[i], p.epsilon[i])
        catch err
            if err isa ConvergenceError || err isa DomainError
                nothing
            else
                rethrow()
            end
        end
    end
    if sats[1] !== nothing && sats[2] !== nothing
        Pguess = p.x[1] * sats[1].P + p.x[2] * sats[2].P
        yguess = p.x[1] * sats[1].P / Pguess
        push!(estimates, (Pguess, yguess))
    end

    # Additional liquid-density estimates help when a pure component is
    # supercritical or the liquid pressure minimum is positive.
    if isempty(estimates)
        for eta in (0.25, 0.40, 0.55)
            t = _at_eta(eta, liquid_data)
            rho = _cscale(liquid_data) * eta
            if _slope(eta, T, liquid_data) > 0.0 && isfinite(t.a)
                mu = _chemical_potentials(rho, T, p.x, p, t.a, t.Z)
                logf = log.(p.x) .+ mu .+ log(rho * R * T)
                largest = maximum(logf)
                logsum = largest + log(sum(exp.(logf .- largest)))
                Pguess = exp(logsum)
                yguess = exp(logf[1] - logsum)
                if isfinite(Pguess) && Pguess > 0.0
                    push!(estimates, (Pguess, yguess))
                end
            end
        end
    end

    seeds = Tuple{Float64, Float64}[]
    for (Pguess, yguess) in estimates
        for factor in (0.50, 0.85, 1.0, 0.20, 1.30, 2.0, 4.0)
            push!(seeds, (Pguess * factor, yguess))
        end
    end
    for (Pguess, yguess) in estimates
        for y in (0.01, 0.10, 0.50, 0.90, 0.99)
            push!(seeds, (Pguess, y))
        end
    end
    for factor in (1.0e-6, 1.0e-4, 1.0e-3, 0.01, 0.05, 0.20)
        for y in (0.05, 0.50, 0.95)
            push!(seeds, (pressure_scale * factor, y))
        end
    end

    for (Pguess, yguess) in seeds
        isfinite(Pguess) && Pguess > 0.0 || continue
        solution = _bubble_newton(Pguess, yguess, T, p,
                                  liquid_data, liquid_layout)
        solution === nothing || return _bubble_result(solution)
    end
    return _bubble_failure(
        "No distinct vapor-liquid bubble point converged; the state may be " *
        "outside the two-phase region or near a critical point")
end

end