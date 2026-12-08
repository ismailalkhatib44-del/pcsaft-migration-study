module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const NUMBER_CONVERSION = N_A * 1.0e-30
const PI = Float64(pi)
const ETA_MAX = PI / (3.0 * sqrt(2.0))
const ROOT_RTOL = 1.0e-10

# Values from PERTPAR in the supplied Gross Fortran source.
const A_TABLE = [
    0.91056314451539 -0.30840169182720 -0.09061483509767;
    0.63612814494991  0.18605311591713  0.45278428063920;
    2.68613478913903 -2.50300472586548  0.59627007280101;
   -26.5473624914884  21.4197936296668 -1.72418291311787;
    97.7592087835073 -65.2558853303492 -4.13021125311661;
   -159.591540865600  83.3186804808856 13.7766318697211;
    91.2977740839123 -33.7469229297323 -8.67284703679646
]

# The source stores these values before multiplying row i by i.
const B_RAW = [
    0.72409469413165 -0.57554980753450  0.09768831158356;
    1.11913959304690  0.34975477607218 -0.12787874908050;
   -1.33419498282114  1.29752244631769 -3.05195205099107;
   -5.25089420371162 -4.30386791194303  5.16051899359931;
    5.37112827253230 38.5344528930499  -7.76088601041257;
    34.4252230677698 -26.9710769414608 15.6044623461691;
   -50.8003365888685 -23.6010990650801 -4.23812936930675
]
const B_TABLE = [i * B_RAW[i, j] for i in 1:7, j in 1:3]

# A private scalar carrying a value and its first two derivatives.
# These are ordinary derivatives, not Taylor coefficients.
struct Jet
    v::Float64
    d1::Float64
    d2::Float64
end

Jet(v::Real) = Jet(Float64(v), 0.0, 0.0)

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d1 + b.d1, a.d2 + b.d2)
Base.:+(a::Jet, b::Real) = Jet(a.v + Float64(b), a.d1, a.d2)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, -a.d1, -a.d2)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-Float64(b))
Base.:-(a::Real, b::Jet) = Jet(a) - b

Base.:*(a::Jet, b::Jet) = Jet(
    a.v * b.v,
    a.d1 * b.v + a.v * b.d1,
    a.d2 * b.v + 2.0 * a.d1 * b.d1 + a.v * b.d2
)
Base.:*(a::Jet, b::Real) = Jet(
    a.v * Float64(b), a.d1 * Float64(b), a.d2 * Float64(b)
)
Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet)
    z = 1.0 / a.v
    return Jet(z, -a.d1 * z^2, 2.0 * a.d1^2 * z^3 - a.d2 * z^2)
end
Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * (1.0 / Float64(b))
Base.:/(a::Real, b::Jet) = Float64(a) * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    v = a.v^n
    first_factor = n * a.v^(n - 1)
    return Jet(
        v,
        first_factor * a.d1,
        n * (n - 1) * a.v^(n - 2) * a.d1^2 + first_factor * a.d2
    )
end

function Base.exp(a::Jet)
    v = exp(a.v)
    return Jet(v, v * a.d1, v * (a.d2 + a.d1^2))
end

function Base.log(a::Jet)
    z = a.d1 / a.v
    return Jet(log(a.v), z, a.d2 / a.v - z^2)
end

function Base.log1p(a::Jet)
    u = 1.0 + a.v
    z = a.d1 / u
    return Jet(log1p(a.v), z, a.d2 / u - z^2)
end

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    sigma3::Matrix{Float64}
    energy::Matrix{Float64}
end

function _vector(values, label)
    (values isa AbstractVector || values isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    v = Float64.(collect(values))
    all(isfinite, v) || throw(ArgumentError("$label must contain finite values"))
    return v
end

function _positive(value, label)
    v = Float64(value)
    (isfinite(v) && v > 0.0) ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _model(m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    (length(ss) == n && length(ee) == n) ||
        throw(ArgumentError("component parameter dimensions do not agree"))
    all(v -> v > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must have size ($n, $n)"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = v
            kk[j, i] = v
        end
        kk[i, i] = 0.0
    end
    sigma3 = Matrix{Float64}(undef, n, n)
    energy = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        sigma3[i, j] = (0.5 * ss[i] + 0.5 * ss[j])^3
        energy[i, j] = (1.0 - kk[i, j]) * sqrt(ee[i]) * sqrt(ee[j])
    end
    (all(isfinite, sigma3) && all(isfinite, energy)) ||
        throw(DomainError((ss, ee, kk), "derived pair parameters overflow"))
    return Model(mm, ss, ee, kk, sigma3, energy)
end

function _composition(x, n)
    xx = _vector(x, "x")
    length(xx) == n || throw(ArgumentError("composition dimension does not agree"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xx)
    (total > 0.0 && abs(total - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xx ./ total
end

function _masses(masses, n)
    mw = _vector(masses, "molar_mass_g_mol")
    length(mw) == n || throw(ArgumentError("molar mass dimension does not agree"))
    all(v -> v > 0.0, mw) ||
        throw(ArgumentError("molar masses must be positive"))
    return mw
end

function _diameters(T, model)
    return [
        model.sigma[i] * (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        for i in eachindex(model.m)
    ]
end

function _volume_coefficient(T, x, model)
    d = _diameters(T, model)
    c3 = (PI / 6.0) * sum(x[i] * model.m[i] * d[i]^3 for i in eachindex(x))
    (isfinite(c3) && c3 > 0.0) ||
        throw(DomainError(c3, "invalid molecular packing volume"))
    return c3
end

function _poly(coefficients, eta)
    v = coefficients[7]
    for i in 6:-1:1
        v = v * eta + coefficients[i]
    end
    return v
end

# Reduced residual Helmholtz energy Ares/(N*kB*T).
# rho is the molecular number density in angstrom^-3.
# This function deliberately does not normalize x: composition derivatives
# in Appendix A treat the mole fractions as independent variables.
function _helmholtz(T, rho, x, model)
    n = length(model.m)
    d = _diameters(T, model)
    mbar = 0.0
    c1 = 0.0
    c2 = 0.0
    c3 = 0.0
    for i in 1:n
        w = x[i] * model.m[i]
        mbar = mbar + w
        c1 = c1 + w * d[i]
        c2 = c2 + w * d[i]^2
        c3 = c3 + w * d[i]^3
    end
    c0 = (PI / 6.0) * mbar
    c1 = (PI / 6.0) * c1
    c2 = (PI / 6.0) * c2
    c3 = (PI / 6.0) * c3
    eta = rho * c3
    zeta2 = rho * c2
    u = 1.0 - eta

    # Algebraically equivalent to A.6, with no division by density.
    bhs = c1 * c2 / (c0 * c3)
    qhs = c2^3 / (c0 * c3^2)
    ahs = 3.0 * bhs * eta / u +
          qhs * eta / u^2 + (qhs - 1.0) * log1p(-eta)
    ahc = mbar * ahs
    for i in 1:n
        h = 0.5 * d[i] * zeta2
        # g_ii - 1, evaluated without subtracting nearly equal numbers.
        gm1 = eta / u + 3.0 * h / u^2 + 2.0 * h^2 / u^3
        ahc = ahc - x[i] * (model.m[i] - 1.0) * log1p(gm1)
    end

    s1 = 1.0 - 1.0 / mbar
    s2 = s1 * (1.0 - 2.0 / mbar)
    aa = [A_TABLE[i, 1] + s1 * A_TABLE[i, 2] + s2 * A_TABLE[i, 3] for i in 1:7]
    bb = [B_TABLE[i, 1] + s1 * B_TABLE[i, 2] + s2 * B_TABLE[i, 3] for i in 1:7]
    I1 = _poly(aa, eta)
    I2 = _poly(bb, eta)

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        w = x[i] * x[j] * model.m[i] * model.m[j] * model.sigma3[i, j]
        e = model.energy[i, j] / T
        order1 = order1 + w * e
        order2 = order2 + w * e^2
    end

    # The entire expression is inverted, correcting the A.11 misprint.
    C1 = inv(
        1.0 + mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u * (2.0 - eta))^2
    )
    adisp = -2.0 * PI * rho * I1 * order1 -
            PI * rho * mbar * C1 * I2 * order2
    return ahc + adisp
end

function _eta_properties(T, eta, x, model, c3)
    rho = eta / c3
    a = _helmholtz(T, Jet(rho, 1.0 / c3, 0.0), x, model)
    Z = 1.0 + eta * a.d1
    scale = R * T / (NUMBER_CONVERSION * c3)
    P = scale * eta * Z
    dp = scale * (1.0 + 2.0 * eta * a.d1 + eta^2 * a.d2)
    return (
        eta=eta, rho_A3=rho, rho_mol_m3=rho / NUMBER_CONVERSION,
        a=a.v, Z=Z, P=P, dp=dp
    )
end

function _finite_density_result(v)
    return all(isfinite, (v.eta, v.rho_A3, v.rho_mol_m3, v.a, v.Z, v.P, v.dp))
end

function _slope_minimum(T, x, model, c3, a, b)
    g = 0.6180339887498949
    c = b - g * (b - a)
    d = a + g * (b - a)
    fc = _eta_properties(T, c, x, model, c3).dp
    fd = _eta_properties(T, d, x, model, c3).dp
    for iteration in 1:48
        if fc < fd
            b = d
            d = c
            fd = fc
            c = b - g * (b - a)
            fc = _eta_properties(T, c, x, model, c3).dp
        else
            a = c
            c = d
            fc = fd
            d = a + g * (b - a)
            fd = _eta_properties(T, d, x, model, c3).dp
        end
    end
    return fc < fd ? c : d
end

function _slope_root(T, x, model, c3, a, b)
    fa = _eta_properties(T, a, x, model, c3).dp
    fb = _eta_properties(T, b, x, model, c3).dp
    fa == 0.0 && return a
    fb == 0.0 && return b
    for iteration in 1:80
        mid = a + 0.5 * (b - a)
        fm = _eta_properties(T, mid, x, model, c3).dp
        if fm == 0.0 || b - a < 1.0e-13 * max(1.0, abs(mid))
            return mid
        end
        if signbit(fm) == signbit(fa)
            a = mid
            fa = fm
        else
            b = mid
        end
    end
    return a + 0.5 * (b - a)
end

# Identify monotonic pressure intervals. Positive sampled derivative minima
# are refined to detect narrow spinodal pairs close to a critical point.
function _landscape(T, x, model)
    c3 = _volume_coefficient(T, x, model)
    hi = ETA_MAX * (1.0 - 1.0e-9)
    grid = collect(range(0.0, hi; length=321))
    append!(grid, [10.0^v for v in range(-14.0, log10(hi); length=97)])
    grid = sort(unique(grid))
    values = [_eta_properties(T, eta, x, model, c3) for eta in grid]
    all(_finite_density_result, values) ||
        throw(ErrorException("nonfinite EOS values during density root search"))

    extra = Float64[]
    for i in 2:(length(grid) - 1)
        if values[i].dp > 0.0 &&
           values[i].dp <= values[i - 1].dp &&
           values[i].dp <= values[i + 1].dp
            eta = _slope_minimum(T, x, model, c3, grid[i - 1], grid[i + 1])
            v = _eta_properties(T, eta, x, model, c3)
            if isfinite(v.dp) && v.dp <= 0.0
                push!(extra, eta)
            end
        end
    end
    if !isempty(extra)
        append!(grid, extra)
        grid = sort(unique(grid))
        values = [_eta_properties(T, eta, x, model, c3) for eta in grid]
    end

    extrema = Float64[]
    for i in 1:(length(grid) - 1)
        fa = values[i].dp
        fb = values[i + 1].dp
        if fa == 0.0 && grid[i] > 0.0
            push!(extrema, grid[i])
        elseif signbit(fa) != signbit(fb)
            push!(extrema, _slope_root(T, x, model, c3, grid[i], grid[i + 1]))
        end
    end
    extrema = sort(unique(extrema))
    clean = Float64[]
    for eta in extrema
        if 0.0 < eta < hi &&
           (isempty(clean) || abs(eta - clean[end]) >
            5.0e-12 * max(abs(eta), abs(clean[end]), 1.0e-5))
            push!(clean, eta)
        end
    end
    bounds = [0.0; clean; hi]
    boundary_values = [_eta_properties(T, eta, x, model, c3) for eta in bounds]
    return (c3=c3, bounds=bounds, values=boundary_values, extrema=clean)
end

function _pressure_root(T, P, x, model, landscape, a, b, fa, fb)
    scale = R * T / (NUMBER_CONVERSION * landscape.c3)
    ideal_eta = P / scale
    eta = a < ideal_eta < b ? ideal_eta : a + 0.5 * (b - a)
    last = nothing
    for iteration in 1:110
        v = _eta_properties(T, eta, x, model, landscape.c3)
        _finite_density_result(v) || return nothing
        last = v
        f = v.P - P
        abs(v.P / P - 1.0) <= ROOT_RTOL && return v
        if signbit(f) == signbit(fa)
            a = eta
            fa = f
        else
            b = eta
            fb = f
        end
        trial = v.dp == 0.0 ? NaN : eta - f / v.dp
        margin = 0.02 * (b - a)
        if !(isfinite(trial) && a + margin < trial < b - margin)
            trial = a + 0.5 * (b - a)
        end
        if trial == eta
            return abs(v.P / P - 1.0) <= 1.0e-8 ? v : nothing
        end
        eta = trial
    end
    return last !== nothing && abs(last.P / P - 1.0) <= 1.0e-8 ? last : nothing
end

function _pressure_roots(T, P, x, model, landscape)
    candidates = NamedTuple[]
    for i in 1:(length(landscape.bounds) - 1)
        a = landscape.bounds[i]
        b = landscape.bounds[i + 1]
        va = landscape.values[i]
        vb = landscape.values[i + 1]
        fa = va.P - P
        fb = vb.P - P
        abs(va.P / P - 1.0) <= ROOT_RTOL && push!(candidates, va)
        abs(vb.P / P - 1.0) <= ROOT_RTOL && push!(candidates, vb)
        if signbit(fa) != signbit(fb)
            v = _pressure_root(T, P, x, model, landscape, a, b, fa, fb)
            v !== nothing && push!(candidates, v)
        end
    end
    sort!(candidates; by=v -> v.eta)
    roots = NamedTuple[]
    for v in candidates
        if _finite_density_result(v) && v.eta > 0.0 && v.Z > 0.0 &&
           v.dp > 0.0 && abs(v.P / P - 1.0) <= 1.0e-8
            if isempty(roots) || abs(v.eta - roots[end].eta) >
               1.0e-9 * max(v.eta, roots[end].eta, 1.0e-30)
                push!(roots, v)
            end
        end
    end
    return roots
end

_reduced_gibbs(v) = v.a + (v.Z - 1.0) - log(v.Z)

function _lnphi(T, x, model, root)
    n = length(x)
    partials = Vector{Float64}(undef, n)
    for k in 1:n
        xx = [Jet(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        partials[k] = _helmholtz(T, root.rho_A3, xx, model).d1
    end
    projection = sum(x[i] * partials[i] for i in 1:n)
    g = _reduced_gibbs(root)
    return [g + partials[i] - projection for i in 1:n]
end

function _failed_state(n, message)
    return (
        rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN, Ares_J_mol=NaN,
        Hres_J_mol=NaN, Sres_J_mol_K=NaN, Sres_TP_J_mol_K=NaN,
        Gres_J_mol=NaN, lnphi=fill(NaN, n), P_Pa=NaN, eta=NaN,
        converged=false, message=message
    )
end

function _state_properties(T, x, model, masses, root)
    lnphi = _lnphi(T, x, model, root)
    # This temperature derivative holds molecular density fixed.
    aT = _helmholtz(Jet(T, 1.0, 0.0), root.rho_A3, x, model).d1
    Ares = R * T * root.a
    Hres = R * T * (-T * aT + root.Z - 1.0)
    # The public reference entropy uses an ideal gas at the same T and
    # density. A.47 converts this to the same-T,P residual entropy.
    Sres = R * (-T * aT - root.a)
    Sres_TP = Sres + R * log(root.Z)
    Gres = R * T * _reduced_gibbs(root)
    mean_mass = sum(x[i] * masses[i] for i in eachindex(x))
    mass_density = root.rho_mol_m3 * mean_mass * 1.0e-3
    if !all(isfinite, (Ares, Hres, Sres, Sres_TP, Gres, mass_density)) ||
       !all(isfinite, lnphi)
        return _failed_state(length(x), "nonfinite thermodynamic properties")
    end
    return (
        rho_mol_m3=root.rho_mol_m3, rho_kg_m3=mass_density, Z=root.Z,
        Ares_J_mol=Ares, Hres_J_mol=Hres, Sres_J_mol_K=Sres,
        Sres_TP_J_mol_K=Sres_TP, Gres_J_mol=Gres,
        lnphi=lnphi, P_Pa=root.P, eta=root.eta,
        converged=true, message=""
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous non-associating PC-SAFT state. `phase` is "stable",
"vapor", or "liquid". Stable compares Gibbs energies of mechanically stable
homogeneous roots at the specified composition.

`Sres_J_mol_K` uses the same-temperature, same-density ideal-gas reference
of the supplied public table. `Sres_TP_J_mol_K` uses the same-temperature,
same-pressure reference and equals `Sres_J_mol_K + R*log(Z)`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    model = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(model.m))
    masses = _masses(molar_mass_g_mol, length(model.m))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    landscape = _landscape(T, xx, model)
    roots = _pressure_roots(T, P, xx, model, landscape)
    isempty(roots) &&
        return _failed_state(length(xx), "no converged mechanically stable density root")
    root = if ph == "vapor"
        roots[1]
    elseif ph == "liquid"
        roots[end]
    else
        scores = [_reduced_gibbs(v) for v in roots]
        roots[argmin(scores)]
    end
    return _state_properties(T, xx, model, masses, root)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the EOS at a specified nonnegative molar density. Mechanically
unstable portions of an isotherm are included. Zero density gives the ideal
limiting values P=0, Z=1, and Ares=0.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    density = Float64(rho_mol_m3)
    (isfinite(density) && density >= 0.0) ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    model = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(model.m))
    c3 = _volume_coefficient(T, xx, model)
    eta = density * NUMBER_CONVERSION * c3
    (isfinite(eta) && 0.0 <= eta < ETA_MAX) ||
        throw(DomainError(eta, "packing fraction must be below closest packing"))
    v = _eta_properties(T, eta, xx, model, c3)
    Ares = R * T * v.a
    derivative = v.dp * NUMBER_CONVERSION * c3
    ok = _finite_density_result(v) && isfinite(Ares) && isfinite(derivative)
    return (
        P_Pa=v.P, Z=v.Z, Ares_J_mol=Ares, eta=eta,
        dP_drho_Pa_m3_mol=derivative,
        converged=ok, message=ok ? "" : "nonfinite fixed-density EOS result"
    )
end

function _pure_model(model, i)
    return _model(
        [model.m[i]], [model.sigma[i]], [model.epsilon[i]], zeros(1, 1)
    )
end

function _coexistence(T, P, model, landscape)
    xx = [1.0]
    roots = _pressure_roots(T, P, xx, model, landscape)
    length(roots) >= 2 || return nothing
    vapor = roots[1]
    liquid = roots[end]
    liquid.rho_mol_m3 > vapor.rho_mol_m3 * (1.0 + 1.0e-7) || return nothing
    difference = _reduced_gibbs(liquid) - _reduced_gibbs(vapor)
    isfinite(difference) || return nothing
    return (P=P, vapor=vapor, liquid=liquid, difference=difference)
end

function _saturation_bracket(T, model, landscape, first, second)
    a = log(first.P)
    b = log(second.P)
    fa = first.difference
    fb = second.difference
    if a > b
        a, b = b, a
        fa, fb = fb, fa
    end
    last = nothing
    for iteration in 1:80
        mid = a + 0.5 * (b - a)
        v = _coexistence(T, exp(mid), model, landscape)
        v === nothing && return nothing
        last = v
        abs(v.difference) <= 5.0e-9 && return v
        if signbit(v.difference) == signbit(fa)
            a = mid
            fa = v.difference
        else
            b = mid
            fb = v.difference
        end
    end
    return last !== nothing && abs(last.difference) <= 1.0e-7 ? last : nothing
end

function _pure_saturation(T, model)
    landscape = _landscape(T, [1.0], model)
    isempty(landscape.extrema) && return nothing
    spin_pressures = Float64[]
    for eta in landscape.extrema
        p = _eta_properties(T, eta, [1.0], model, landscape.c3).P
        if isfinite(p) && p > 0.0
            push!(spin_pressures, p)
        end
    end
    isempty(spin_pressures) && return nothing
    spin_pressures = sort(unique(spin_pressures))
    high = spin_pressures[end]
    pressures = [high * exp(v) for v in range(-128.0, -1.0e-8; length=161)]

    # Resolve small pressure windows near criticality using the spinodals.
    edges = [0.0; spin_pressures]
    for i in 1:(length(edges) - 1)
        lo = edges[i]
        hi = edges[i + 1]
        for fraction in (1.0e-6, 0.01, 0.25, 0.5, 0.75, 0.99, 1.0 - 1.0e-6)
            push!(pressures, lo + fraction * (hi - lo))
        end
    end
    pressures = sort(unique(filter(p -> isfinite(p) && p > 0.0, pressures)); rev=true)
    previous = nothing
    for P in pressures
        v = _coexistence(T, P, model, landscape)
        if v === nothing
            previous = nothing
            continue
        end
        abs(v.difference) <= 5.0e-9 && return v
        if previous !== nothing && signbit(previous.difference) != signbit(v.difference)
            solution = _saturation_bracket(T, model, landscape, previous, v)
            solution !== nothing && return solution
        end
        previous = v
    end
    return nothing
end

function _binary_fractions(q)
    if q >= 0.0
        z = exp(-q)
        return [1.0 / (1.0 + z), z / (1.0 + z)]
    else
        z = exp(q)
        return [z / (1.0 + z), 1.0 / (1.0 + z)]
    end
end

function _logsumexp(a, b)
    hi = max(a, b)
    return hi + log(exp(a - hi) + exp(b - hi))
end

function _bubble_residual(T, lp, q, x, model, liquid_landscape)
    P = exp(lp)
    (isfinite(P) && P > 0.0 && isfinite(q) && abs(q) <= 702.0) || return nothing
    y = _binary_fractions(q)
    all(v -> v > 0.0, y) || return nothing
    try
        liquid_roots = _pressure_roots(T, P, x, model, liquid_landscape)
        isempty(liquid_roots) && return nothing
        vapor_landscape = _landscape(T, y, model)
        vapor_roots = _pressure_roots(T, P, y, model, vapor_landscape)
        isempty(vapor_roots) && return nothing
        liquid = liquid_roots[end]
        vapor = vapor_roots[1]
        lnL = _lnphi(T, x, model, liquid)
        lnV = _lnphi(T, y, model, vapor)
        f = [
            log(x[i]) + lnL[i] - log(y[i]) - lnV[i]
            for i in 1:2
        ]
        all(isfinite, f) || return nothing
        norm = max(abs(f[1]), abs(f[2]))
        separated = liquid.rho_mol_m3 > vapor.rho_mol_m3 * (1.0 + 1.0e-7)
        return (
            P=P, y=y, liquid=liquid, vapor=vapor,
            lnL=lnL, lnV=lnV, f=f, norm=norm, separated=separated
        )
    catch err
        if err isa DomainError || err isa OverflowError || err isa ErrorException
            return nothing
        end
        rethrow()
    end
end

function _bubble_column(T, lp, q, x, model, landscape, which, base)
    h = 1.0e-4
    plus = which == 1 ?
        _bubble_residual(T, lp + h, q, x, model, landscape) :
        _bubble_residual(T, lp, q + h, x, model, landscape)
    minus = which == 1 ?
        _bubble_residual(T, lp - h, q, x, model, landscape) :
        _bubble_residual(T, lp, q - h, x, model, landscape)
    if base.separated
        plus !== nothing && !plus.separated && (plus = nothing)
        minus !== nothing && !minus.separated && (minus = nothing)
    end
    if plus !== nothing && minus !== nothing
        return [(plus.f[i] - minus.f[i]) / (2.0 * h) for i in 1:2]
    elseif plus !== nothing
        return [(plus.f[i] - base.f[i]) / h for i in 1:2]
    elseif minus !== nothing
        return [(base.f[i] - minus.f[i]) / h for i in 1:2]
    end
    return nothing
end

function _bubble_step(T, lp, q, dl, dq, x, model, landscape, base, bounds)
    scale = max(1.0, abs(dl) / 1.5, abs(dq) / 3.0)
    dl /= scale
    dq /= scale
    alpha = 1.0
    for attempt in 1:13
        new_lp = clamp(lp + alpha * dl, bounds[1], bounds[2])
        new_q = clamp(q + alpha * dq, -700.0, 700.0)
        trial = _bubble_residual(T, new_lp, new_q, x, model, landscape)
        if trial !== nothing && trial.norm < base.norm &&
           (!base.separated || trial.separated)
            return (lp=new_lp, q=new_q, value=trial)
        end
        alpha *= 0.5
    end
    return nothing
end

function _bubble_iteration(T, lp, q, x, model, landscape, bounds)
    lp = clamp(lp, bounds[1], bounds[2])
    q = clamp(q, -700.0, 700.0)
    current = _bubble_residual(T, lp, q, x, model, landscape)
    current === nothing && return nothing
    for iteration in 1:75
        if current.norm <= 1.0e-8
            return current.separated ? current : nothing
        end
        c1 = _bubble_column(T, lp, q, x, model, landscape, 1, current)
        c2 = _bubble_column(T, lp, q, x, model, landscape, 2, current)
        accepted = nothing
        if c1 !== nothing && c2 !== nothing
            determinant = c1[1] * c2[2] - c2[1] * c1[2]
            detscale = max(1.0, abs(c1[1] * c2[2]), abs(c2[1] * c1[2]))
            if isfinite(determinant) && abs(determinant) > 1.0e-12 * detscale
                dl = (-current.f[1] * c2[2] + c2[1] * current.f[2]) / determinant
                dq = (c1[2] * current.f[1] - c1[1] * current.f[2]) / determinant
                if isfinite(dl) && isfinite(dq)
                    accepted = _bubble_step(
                        T, lp, q, dl, dq, x, model, landscape, current, bounds
                    )
                end
            end
        end
        if accepted === nothing
            # A damped fugacity-ratio iteration provides a second direction.
            a = log(x[1]) + current.lnL[1] - current.lnV[1]
            b = log(x[2]) + current.lnL[2] - current.lnV[2]
            dl = _logsumexp(a, b)
            dq = (a - b) - q
            accepted = _bubble_step(
                T, lp, q, dl, dq, x, model, landscape, current, bounds
            )
        end
        accepted === nothing && return nothing
        lp = accepted.lp
        q = accepted.q
        current = accepted.value
    end
    return current.norm <= 1.0e-7 && current.separated ? current : nothing
end

function _failed_bubble(n, message)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve an isothermal binary bubble point from component fugacity equality.
Pure fluids and pure binary endpoints are handled by saturation calculations.
A collapsed homogeneous solution is not accepted as a bubble point.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    x = _composition(x_liquid, n)
    _masses(molar_mass_g_mol, n)

    if n == 1 || any(v -> v == 0.0, x)
        component = argmax(x)
        pure = _pure_model(model, component)
        saturation = _pure_saturation(T, pure)
        saturation === nothing &&
            return _failed_bubble(n, "no converged pure-fluid saturation state")
        y = zeros(n)
        y[component] = 1.0
        return (
            P_Pa=saturation.P, y_vapor=y,
            rho_liquid_mol_m3=saturation.liquid.rho_mol_m3,
            rho_vapor_mol_m3=saturation.vapor.rho_mol_m3,
            converged=true, message=""
        )
    end

    landscape = _landscape(T, x, model)
    pressure_scale = R * T / (NUMBER_CONVERSION * landscape.c3)
    (isfinite(pressure_scale) && pressure_scale > 0.0) ||
        return _failed_bubble(n, "nonfinite pressure scale")
    bounds = (
        max(log(pressure_scale) - 80.0, log(nextfloat(0.0)) + 2.0),
        min(log(pressure_scale) + log(100.0), log(floatmax(Float64)) - 2.0)
    )

    guesses = Vector{Float64}(undef, 2)
    for i in 1:2
        pure = _pure_model(model, i)
        saturation = _pure_saturation(T, pure)
        if saturation !== nothing
            guesses[i] = saturation.P
        else
            # An initialization estimate only; final results use the EOS.
            reference = 0.1 * R * T /
                        (NUMBER_CONVERSION * model.m[i] * model.sigma[i]^3)
            Tc_estimate = model.epsilon[i] * (0.8 + 0.5 * model.m[i])
            estimate_log = log(reference) +
                           clamp(5.0 * (1.0 - Tc_estimate / T), -80.0, 40.0)
            guesses[i] = exp(clamp(estimate_log, bounds[1], bounds[2]))
        end
    end
    a = log(x[1]) + log(guesses[1])
    b = log(x[2]) + log(guesses[2])
    lp0 = clamp(_logsumexp(a, b), bounds[1], bounds[2])
    q0 = clamp(a - b, -700.0, 700.0)
    qx = log(x[1]) - log(x[2])
    pressure_starts = [
        lp0, lp0 - log(2.0), lp0 + log(2.0),
        lp0 - log(10.0), lp0 + log(5.0),
        log(pressure_scale) - log(1000.0),
        log(pressure_scale) - log(100.0),
        log(pressure_scale) - log(10.0),
        log(pressure_scale), log(pressure_scale) + log(10.0)
    ]
    pressure_starts = unique(clamp.(pressure_starts, bounds[1], bounds[2]))
    composition_starts = unique(clamp.([q0, qx + 3.0, qx - 3.0], -700.0, 700.0))
    for q in composition_starts, lp in pressure_starts
        solution = _bubble_iteration(T, lp, q, x, model, landscape, bounds)
        if solution !== nothing
            y = solution.y ./ sum(solution.y)
            return (
                P_Pa=solution.P, y_vapor=y,
                rho_liquid_mol_m3=solution.liquid.rho_mol_m3,
                rho_vapor_mol_m3=solution.vapor.rho_mol_m3,
                converged=true, message=""
            )
        end
    end
    return _failed_bubble(
        n, "no separated bubble point satisfied the pressure and fugacity tolerances"
    )
end

end