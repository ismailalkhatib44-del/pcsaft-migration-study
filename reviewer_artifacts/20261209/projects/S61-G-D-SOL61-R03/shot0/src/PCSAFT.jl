module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

# Gross and Sadowski, Ind. Eng. Chem. Res. 2001, 40, 1244-1260.
# Non-associating PC-SAFT only. All calculations use explicit parameters.
const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const NUMBER_A3_PER_MOL_M3 = N_A * 1.0e-30
const PI = Float64(pi)
const ETA_LIMIT = PI / (3.0 * sqrt(2.0)) * (1.0 - 1.0e-10)

const A_COEFFICIENTS = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

# These are the unmultiplied constants in the supplied Fortran.
# Each row is multiplied by its one-based row number exactly once.
const B_RAW = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (1.11913959304690, 0.34975477607218, -0.12787874908050),
    (-1.33419498282114, 1.29752244631769, -3.05195205099107),
    (-5.25089420371162, -4.30386791194303, 5.16051899359931),
    (5.37112827253230, 38.5344528930499, -7.76088601041257),
    (34.4252230677698, -26.9710769414608, 15.6044623461691),
    (-50.8003365888685, -23.6010990650801, -4.23812936930675)
)
const B_COEFFICIENTS =
    ntuple(i -> ntuple(j -> Float64(i) * B_RAW[i][j], 3), 7)

# Small, internal forward-mode differentiation type. It differentiates
# the same Helmholtz kernel used for ordinary numerical evaluation.
struct Jet <: Real
    v::Float64
    d::Vector{Float64}
end

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d .+ b.d)
Base.:+(a::Jet, b::Real) = Jet(a.v + Float64(b), copy(a.d))
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, .-a.d)
Base.:-(a::Jet, b::Jet) = Jet(a.v - b.v, a.d .- b.d)
Base.:-(a::Jet, b::Real) = Jet(a.v - Float64(b), copy(a.d))
Base.:-(a::Real, b::Jet) = Jet(Float64(a) - b.v, .-b.d)
Base.:*(a::Jet, b::Jet) =
    Jet(a.v * b.v, b.v .* a.d .+ a.v .* b.d)
Base.:*(a::Jet, b::Real) =
    Jet(a.v * Float64(b), Float64(b) .* a.d)
Base.:*(a::Real, b::Jet) = b * a
Base.:/(a::Jet, b::Jet) =
    Jet(a.v / b.v, (a.d .- (a.v / b.v) .* b.d) ./ b.v)
Base.:/(a::Jet, b::Real) =
    Jet(a.v / Float64(b), a.d ./ Float64(b))
Base.:/(a::Real, b::Jet) =
    Jet(Float64(a) / b.v, (-Float64(a) / b.v^2) .* b.d)
Base.inv(a::Jet) = 1.0 / a
Base.zero(a::Jet) = Jet(0.0, zeros(length(a.d)))
Base.one(a::Jet) = Jet(1.0, zeros(length(a.d)))

function Base.:^(a::Jet, n::Integer)
    n == 0 && return one(a)
    return Jet(a.v^n, (n * a.v^(n - 1)) .* a.d)
end

function Base.exp(a::Jet)
    v = exp(a.v)
    return Jet(v, v .* a.d)
end

Base.log(a::Jet) = Jet(log(a.v), a.d ./ a.v)
Base.log1p(a::Jet) = Jet(log1p(a.v), a.d ./ (1.0 + a.v))

function Base.sqrt(a::Jet)
    v = sqrt(a.v)
    return Jet(v, a.d ./ (2.0 * v))
end

function _seed(v::Float64, n::Int, index::Int)
    d = zeros(n)
    d[index] = 1.0
    return Jet(v, d)
end

function _scalar(v, name::String; allow_zero::Bool=false)
    v isa Real || throw(ArgumentError("$name must be a real scalar"))
    w = try
        Float64(v)
    catch
        throw(ArgumentError("$name must be representable as Float64"))
    end
    isfinite(w) || throw(ArgumentError("$name must be finite"))
    if allow_zero
        w >= 0.0 || throw(ArgumentError("$name must be nonnegative"))
    else
        w > 0.0 || throw(ArgumentError("$name must be positive"))
    end
    return w
end

function _vector(v, name::String)
    v isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    w = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$name must contain real numeric values"))
    end
    all(isfinite, w) ||
        throw(ArgumentError("$name must contain only finite values"))
    return w
end

function _validate(T_K, x, m, sigma_A, epsilon_K, kij)
    T = _scalar(T_K, "T_K")
    xx = _vector(x, "x")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))

    mm = _vector(m, "m")
    ss = _vector(sigma_A, "sigma_A")
    ee = _vector(epsilon_K, "epsilon_K")
    for (v, name) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        length(v) == n ||
            throw(ArgumentError("$name must have the same length as x"))
        all(t -> t > 0.0, v) ||
            throw(ArgumentError("$name must contain positive values"))
    end

    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("x must contain nonnegative mole fractions"))
    sx = sum(xx)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("x must have a finite positive sum"))
    isapprox(sx, 1.0; atol=1.0e-10, rtol=1.0e-10) ||
        throw(ArgumentError("x must sum to one"))
    xx ./= sx

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an n-component square matrix"))
    kk = try
        Float64.(collect(kij))
    catch
        throw(ArgumentError("kij must contain real numeric values"))
    end
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain only finite values"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * (kk[i, j] + kk[j, i])
            kk[i, j] = v
            kk[j, i] = v
        end
    end

    return (T=T, x=xx, m=mm, sigma=ss, epsilon=ee, kij=kk, n=n)
end

function _masses(molar_mass_g_mol, n::Int)
    M = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(M) == n ||
        throw(ArgumentError("molar_mass_g_mol must have the same length as x"))
    all(v -> v > 0.0, M) ||
        throw(ArgumentError("molar masses must be positive"))
    return M
end

# Density-independent parameter preparation. x is deliberately not
# normalized here: chemical-potential derivatives require independent
# mole-fraction coordinates at fixed temperature and molecular density.
function _prepare(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in 1:n]

    q0 = 0.0
    q1 = 0.0
    q2 = 0.0
    q3 = 0.0
    for i in 1:n
        xm = x[i] * m[i]
        q0 = q0 + xm
        q1 = q1 + xm * d[i]
        q2 = q2 + xm * d[i]^2
        q3 = q3 + xm * d[i]^3
    end

    mbar = q0
    c0 = (PI / 6.0) * q0
    c1 = (PI / 6.0) * q1
    c2 = (PI / 6.0) * q2
    c3 = (PI / 6.0) * q3

    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    a = [A_COEFFICIENTS[i][1] +
         f1 * A_COEFFICIENTS[i][2] +
         f2 * A_COEFFICIENTS[i][3] for i in 1:7]
    b = [B_COEFFICIENTS[i][1] +
         f1 * B_COEFFICIENTS[i][2] +
         f2 * B_COEFFICIENTS[i][3] for i in 1:7]

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = (1.0 - kij[i, j]) * sqrt(epsilon[i]) * sqrt(epsilon[j])
        eT = eij / T
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        order1 = order1 + weight * eT
        order2 = order2 + weight * eT^2
    end

    q12 = (c1 / c0) * (c2 / c3)
    q23 = (c2 / c0) * (c2 / c3)^2
    contact_scale = [0.5 * d[i] * c2 / c3 for i in 1:n]

    return (T=T, x=x, m=m, mbar=mbar, d=d,
            c0=c0, c1=c1, c2=c2, c3=c3,
            q12=q12, q23=q23, contact_scale=contact_scale,
            a=a, b=b, order1=order1, order2=order2)
end

function _checked_cache(v)
    c = _prepare(v.T, v.x, v.m, v.sigma, v.epsilon, v.kij)
    values = (c.c0, c.c1, c.c2, c.c3, c.q12, c.q23,
              c.mbar, c.order1, c.order2)
    all(isfinite, values) && c.c0 > 0.0 && c.c3 > 0.0 ||
        throw(DomainError(values, "parameters exceed the usable Float64 range"))
    all(isfinite, c.a) && all(isfinite, c.b) ||
        throw(DomainError(c.mbar, "dispersion coefficients are not finite"))
    scale = R * c.T / (NUMBER_A3_PER_MOL_M3 * c.c3)
    isfinite(scale) && scale > 0.0 ||
        throw(DomainError(scale, "pressure scale is not finite and positive"))
    return c
end

function _poly(coefficients, eta)
    value = coefficients[7]
    for i in 6:-1:1
        value = value * eta + coefficients[i]
    end
    return value
end

# d(eta * I)/deta, evaluated without negative powers of eta.
function _eta_poly_derivative(coefficients, eta)
    value = 7.0 * coefficients[7]
    for i in 6:-1:1
        value = value * eta + Float64(i) * coefficients[i]
    end
    return value
end

# The single numerical and differentiable thermodynamic kernel.
# The hard-sphere formula is algebraically A.6, using zeta_n = c_n*rho.
# This form is regular at zero molecular density.
function _core(c, eta)
    s = 1.0 - eta
    s2 = s^2
    s3 = s^3
    s4 = s^4
    eta2 = eta^2

    a_hs = 3.0 * c.q12 * eta / s +
           c.q23 * eta / s2 +
           (c.q23 - 1.0) * log1p(-eta)

    z_hs = eta / s +
           3.0 * c.q12 * eta / s2 +
           c.q23 * eta2 * (3.0 - eta) / s3

    a_hc = c.mbar * a_hs
    z_hc = c.mbar * z_hs
    for i in eachindex(c.x)
        v = c.contact_scale[i]
        gminus = eta / s +
                 3.0 * v * eta / s2 +
                 2.0 * v^2 * eta2 / s3
        g = 1.0 + gminus
        eta_gprime = eta / s2 +
                     3.0 * v * eta * (1.0 + eta) / s3 +
                     2.0 * v^2 * eta2 * (2.0 + eta) / s4
        chain_weight = c.x[i] * (1.0 - c.m[i])
        a_hc = a_hc + chain_weight * log1p(gminus)
        z_hc = z_hc + chain_weight * eta_gprime / g
    end

    I1 = _poly(c.a, eta)
    I2 = _poly(c.b, eta)
    J1 = _eta_poly_derivative(c.a, eta)
    J2 = _eta_poly_derivative(c.b, eta)

    aa = (8.0 * eta - 2.0 * eta2) / s4
    bb = (20.0 * eta - 27.0 * eta2 +
          12.0 * eta^3 - 2.0 * eta^4) / (s * (2.0 - eta))^2

    # Corrected A.11: the whole denominator is inverted.
    C1 = 1.0 / (1.0 + bb + c.mbar * (aa - bb))
    aa_prime = (-4.0 * eta2 + 20.0 * eta + 8.0) / s^5
    bb_prime = (2.0 * eta^3 + 12.0 * eta2 -
                48.0 * eta + 40.0) / (s * (2.0 - eta))^3
    C2 = -C1^2 * (bb_prime + c.mbar * (aa_prime - bb_prime))

    rho_A3 = eta / c.c3
    a_disp = -2.0 * PI * rho_A3 * I1 * c.order1 -
             PI * rho_A3 * c.mbar * C1 * I2 * c.order2
    z_disp = -2.0 * PI * rho_A3 * J1 * c.order1 -
             PI * rho_A3 * c.mbar * c.order2 *
             (C1 * J2 + C2 * eta * I2)

    return (a=a_hc + a_disp, Z=1.0 + z_hc + z_disp,
            a_hc=a_hc, a_disp=a_disp)
end

_pscale(c) = R * c.T / (NUMBER_A3_PER_MOL_M3 * c.c3)

function _point(c, eta::Float64)
    r = _core(c, Jet(eta, [1.0]))
    Z = r.Z.v
    return (a=r.a.v, Z=Z, P=_pscale(c) * eta * Z,
            dp=Z + eta * r.Z.d[1])
end

_slope(c, eta::Float64) = _point(c, eta).dp

function _golden_extreme(c, lo::Float64, hi::Float64, sense::Float64)
    q = (sqrt(5.0) - 1.0) / 2.0
    a = lo
    b = hi
    u = b - q * (b - a)
    w = a + q * (b - a)
    fu = sense * _slope(c, u)
    fw = sense * _slope(c, w)
    for _ in 1:55
        if fu < fw
            b = w
            w = u
            fw = fu
            u = b - q * (b - a)
            fu = sense * _slope(c, u)
        else
            a = u
            u = w
            fu = fw
            w = a + q * (b - a)
            fw = sense * _slope(c, w)
        end
    end
    return fu < fw ? u : w
end

function _bisect_slope(c, lo::Float64, hi::Float64)
    a = lo
    b = hi
    fa = _slope(c, a)
    for _ in 1:90
        mid = 0.5 * (a + b)
        fm = _slope(c, mid)
        if fm == 0.0 || b - a <= 8.0 * eps(Float64)
            return mid
        end
        if signbit(fm) == signbit(fa)
            a = mid
            fa = fm
        else
            b = mid
        end
    end
    return 0.5 * (a + b)
end

function _unique_etas(points)
    sorted = sort(Float64.(points))
    result = Float64[]
    for e in sorted
        if isempty(result) ||
           abs(e - result[end]) > 16.0 * eps(Float64)
            push!(result, e)
        end
    end
    return result
end

# Locate stationary pressure points, including narrow derivative dips
# that can occur close to a critical point. The partition is independent
# of requested pressure and can be reused throughout a bubble solve.
function _partition(c)
    grid = Float64[0.0, ETA_LIMIT]
    append!(grid, [10.0^q for q in
                   range(-14.0, stop=log10(0.03), length=80)])
    append!(grid, collect(range(0.0, stop=ETA_LIMIT, length=321)))
    grid = sort!(unique(grid))
    slopes = [_slope(c, e) for e in grid]
    samples = [(eta=grid[i], dp=slopes[i]) for i in eachindex(grid)]

    for i in 2:(length(grid) - 1)
        dl = slopes[i - 1]
        dm = slopes[i]
        dr = slopes[i + 1]
        all(isfinite, (dl, dm, dr)) || continue
        if dl > 0.0 && dm > 0.0 && dr > 0.0 &&
           dm <= dl && dm < dr
            e = _golden_extreme(c, grid[i - 1], grid[i + 1], 1.0)
            de = _slope(c, e)
            de < 0.0 && push!(samples, (eta=e, dp=de))
        elseif dl < 0.0 && dm < 0.0 && dr < 0.0 &&
               dm >= dl && dm > dr
            e = _golden_extreme(c, grid[i - 1], grid[i + 1], -1.0)
            de = _slope(c, e)
            de > 0.0 && push!(samples, (eta=e, dp=de))
        end
    end
    sort!(samples; by=t -> t.eta)

    extrema = Float64[]
    for i in 1:(length(samples) - 1)
        a = samples[i]
        b = samples[i + 1]
        isfinite(a.dp) && isfinite(b.dp) || continue
        if a.dp == 0.0 && 0.0 < a.eta < ETA_LIMIT
            push!(extrema, a.eta)
        end
        if signbit(a.dp) != signbit(b.dp) && a.dp != 0.0 && b.dp != 0.0
            push!(extrema, _bisect_slope(c, a.eta, b.eta))
        end
    end

    bounds = _unique_etas(vcat([0.0], extrema, [ETA_LIMIT]))
    pressures = [_point(c, e).P for e in bounds]
    return (bounds=bounds, pressures=pressures)
end

# Relative closure plus the attainable floating-point pressure resolution
# at the current density. The latter matters for a dense liquid at very
# low positive pressure, where Z is obtained by cancellation.
function _pressure_tolerance(c, P::Float64, eta::Float64, Z::Float64)
    floor = 128.0 * eps(Float64) * _pscale(c) *
            max(eta, abs(eta * Z), 1.0e-300)
    return max(1.0e-10 * P, floor)
end

function _root_record(c, P, eta, e, iterations, converged)
    rho = eta / (c.c3 * NUMBER_A3_PER_MOL_M3)
    Z = P / (rho * R * c.T)
    return (eta=eta, rho_mol_m3=rho, Z=Z, Z_eos=e.Z,
            a=e.a, P_calculated_Pa=e.P, slope=e.dp,
            iterations=iterations, converged=converged)
end

function _refine_root(c, P::Float64, lo::Float64, hi::Float64)
    scale = _pscale(c)
    target = P / scale
    a = lo
    b = hi
    ea = _point(c, a)
    eb = _point(c, b)
    fa = a * ea.Z - target
    fb = b * eb.Z - target
    all(isfinite, (fa, fb)) || return nothing

    if fa == 0.0 && a > 0.0
        return _root_record(c, P, a, ea, 0, true)
    elseif fb == 0.0 && b > 0.0
        return _root_record(c, P, b, eb, 0, true)
    elseif signbit(fa) == signbit(fb)
        return nothing
    end

    trial = if a == 0.0 && 0.0 < target < b
        target
    else
        a + (b - a) * (-fa) / (fb - fa)
    end
    if !isfinite(trial) || !(a < trial < b)
        trial = 0.5 * (a + b)
    end

    best_eta = trial
    best_e = _point(c, trial)
    best_error = abs(best_e.P - P)
    count = 0

    for iter in 1:130
        count = iter
        e = _point(c, trial)
        all(isfinite, (e.a, e.Z, e.P, e.dp)) || break
        err = abs(e.P - P)
        if err < best_error
            best_eta = trial
            best_e = e
            best_error = err
        end
        if err <= _pressure_tolerance(c, P, trial, e.Z)
            return _root_record(c, P, trial, e, iter, true)
        end

        f = trial * e.Z - target
        if signbit(f) == signbit(fa)
            a = trial
            fa = f
        else
            b = trial
            fb = f
        end

        next_trial = trial - f / e.dp
        if !isfinite(next_trial) || !(a < next_trial < b)
            next_trial = 0.5 * (a + b)
        end
        if next_trial == trial || next_trial == a || next_trial == b
            break
        end
        trial = next_trial
    end

    ok = all(isfinite, (best_e.a, best_e.Z, best_e.P, best_e.dp)) &&
         best_error <= _pressure_tolerance(c, P, best_eta, best_e.Z)
    return _root_record(c, P, best_eta, best_e, count, ok)
end

function _roots(c, P::Float64, partition)
    found = NamedTuple[]
    for i in 1:(length(partition.bounds) - 1)
        lo = partition.bounds[i]
        hi = partition.bounds[i + 1]
        pl = partition.pressures[i]
        ph = partition.pressures[i + 1]
        isfinite(pl) && isfinite(ph) || continue
        min(pl, ph) <= P <= max(pl, ph) || continue
        r = _refine_root(c, P, lo, hi)
        r === nothing && continue
        if r.converged && r.eta > 0.0 && r.slope > 0.0 &&
           isfinite(r.a) && isfinite(r.Z) && r.Z > 0.0 &&
           isfinite(r.rho_mol_m3) && r.rho_mol_m3 > 0.0
            push!(found, r)
        end
    end
    sort!(found; by=r -> r.eta)
    result = NamedTuple[]
    for r in found
        if isempty(result) ||
           abs(r.eta - result[end].eta) > 32.0 * eps(Float64)
            push!(result, r)
        elseif abs(r.P_calculated_Pa - P) <
               abs(result[end].P_calculated_Pa - P)
            result[end] = r
        end
    end
    return result
end

# Partial derivatives of reduced residual Helmholtz energy with respect
# to T and each independent x_i, at fixed molecular number density.
function _a_derivatives(T::Float64, rho_A3::Float64, x,
                        m, sigma, epsilon, kij)
    n = length(x)
    dimension = n + 1
    td = _seed(T, dimension, 1)
    xd = [_seed(x[i], dimension, i + 1) for i in 1:n]
    c = _prepare(td, xd, m, sigma, epsilon, kij)
    return _core(c, rho_A3 * c.c3).a
end

function _lnphis(c, root, parameters)
    a = _a_derivatives(c.T, root.eta / c.c3, c.x,
                       parameters.m, parameters.sigma,
                       parameters.epsilon, parameters.kij)
    weighted = 0.0
    for i in eachindex(c.x)
        weighted += c.x[i] * a.d[i + 1]
    end
    common = a.v + root.Z - 1.0 - weighted - log(root.Z)
    return [common + a.d[i + 1] for i in eachindex(c.x)]
end

function _state_failure(n, P, message)
    return (P_Pa=P, rho_mol_m3=NaN, mass_density_kg_m3=NaN,
            Z=NaN, Ares_J_mol=NaN, Hres_J_mol=NaN,
            Sres_J_mol_K=NaN, Sres_TV_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT pressure and residual Helmholtz
energy at specified molar density. External units are K, mol/m³, Pa and
J/mol; sigma_A is in angstrom. Zero density returns the ideal limit.
A finite EOS evaluation may have negative pressure in an unstable region.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    v = _validate(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _scalar(rho_mol_m3, "rho_mol_m3"; allow_zero=true)
    c = _checked_cache(v)
    eta = rho * NUMBER_A3_PER_MOL_M3 * c.c3
    isfinite(eta) && 0.0 <= eta < ETA_LIMIT ||
        throw(DomainError(eta, "density exceeds the physical packing domain"))
    e = _core(c, eta)
    P = rho * R * v.T * e.Z
    A = R * v.T * e.a
    ok = all(isfinite, (P, e.Z, A))
    return (P_Pa=ok ? P : NaN, Z=ok ? e.Z : NaN,
            Ares_J_mol=ok ? A : NaN, eta=eta, converged=ok,
            message=ok ? "EOS evaluated" : "nonfinite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a mechanically stable homogeneous density root. phase is "vapor",
"liquid", or "stable"; the last selects the root with minimum molar Gibbs
energy at the specified composition.

Sres_J_mol_K uses the equal-temperature/equal-density ideal reference
observed in the supplied public rows. Sres_TP_J_mol_K adds R*log(Z), as in
Appendix A.48. Fugacity and Gres use the temperature/pressure reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    v = _validate(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _scalar(P_Pa, "P_Pa")
    M = _masses(molar_mass_g_mol, v.n)
    selector = string(phase)
    selector in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _checked_cache(v)
    roots = _roots(c, P, _partition(c))
    isempty(roots) &&
        return _state_failure(v.n, P, "no converged mechanically stable root")

    root = if selector == "vapor"
        first(roots)
    elseif selector == "liquid"
        last(roots)
    else
        values = [r.a + r.Z - 1.0 - log(r.Z) for r in roots]
        roots[argmin(values)]
    end

    a = _a_derivatives(v.T, root.eta / c.c3, v.x,
                       v.m, v.sigma, v.epsilon, v.kij)
    Z = root.Z
    weighted = sum(v.x[i] * a.d[i + 1] for i in 1:v.n)
    lnphi = [a.v + Z - 1.0 + a.d[i + 1] -
             weighted - log(Z) for i in 1:v.n]

    A = R * v.T * a.v
    H = R * v.T * (-v.T * a.d[1] + Z - 1.0)
    S_TV = R * (-v.T * a.d[1] - a.v)
    S_TP = S_TV + R * log(Z)
    G = R * v.T * (a.v + Z - 1.0 - log(Z))
    mean_mass = sum(v.x .* M) * 1.0e-3
    ok = all(isfinite, (A, H, S_TV, S_TP, G)) && all(isfinite, lnphi)
    ok || return _state_failure(v.n, P, "nonfinite thermodynamic derivatives")

    return (P_Pa=P, rho_mol_m3=root.rho_mol_m3,
            mass_density_kg_m3=root.rho_mol_m3 * mean_mass,
            Z=Z, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=S_TV, Sres_TV_J_mol_K=S_TV,
            Sres_TP_J_mol_K=S_TP, Gres_J_mol=G, lnphi=lnphi,
            eta=root.eta, density_root_count=length(roots),
            P_calculated_Pa=root.P_calculated_Pa,
            relative_pressure_error=abs(root.P_calculated_Pa - P) / P,
            iterations=root.iterations, converged=true,
            message="homogeneous root converged")
end

function _sat_failure(message)
    return (converged=false, P_Pa=NaN, liquid=nothing, vapor=nothing,
            message=message)
end

function _sat_at(c, partition, P::Float64)
    roots = _roots(c, P, partition)
    length(roots) >= 2 || return nothing
    vapor = first(roots)
    liquid = last(roots)
    liquid.rho_mol_m3 > vapor.rho_mol_m3 * (1.0 + 1.0e-6) ||
        return nothing
    f = liquid.a - vapor.a + liquid.Z - vapor.Z -
        log(liquid.Z) + log(vapor.Z)
    isfinite(f) || return nothing
    return (P_Pa=P, liquid=liquid, vapor=vapor, f=f)
end

function _sat_success(e)
    return (converged=true, P_Pa=e.P_Pa,
            liquid=e.liquid, vapor=e.vapor,
            message="pure-fluid saturation converged")
end

function _sat_refine(c, partition, left, right)
    a = log(left.P_Pa)
    b = log(right.P_Pa)
    ea = left
    eb = right
    if a > b
        a, b = b, a
        ea, eb = eb, ea
    end
    best = abs(ea.f) < abs(eb.f) ? ea : eb
    for _ in 1:100
        mid = 0.5 * (a + b)
        e = _sat_at(c, partition, exp(mid))
        e === nothing && return _sat_failure("saturation branches could not be resolved")
        abs(e.f) < abs(best.f) && (best = e)
        if abs(e.f) <= 1.0e-10
            return _sat_success(e)
        end
        if signbit(e.f) == signbit(ea.f)
            a = mid
            ea = e
        else
            b = mid
            eb = e
        end
        b - a <= 2.0e-13 && break
    end
    return abs(best.f) <= 1.0e-8 ?
           _sat_success(best) :
           _sat_failure("pure-fluid fugacity closure did not converge")
end

# Saturation seeds are obtained from the EOS itself, with no critical
# property correlation, compound identifier, or external reference table.
function _pure_saturation(T::Float64, m::Float64,
                          sigma::Float64, epsilon::Float64)
    c = _prepare(T, [1.0], [m], [sigma], [epsilon], zeros(1, 1))
    partition = _partition(c)
    stable_intervals = NamedTuple[]
    for i in 1:(length(partition.bounds) - 1)
        lo = partition.bounds[i]
        hi = partition.bounds[i + 1]
        _slope(c, 0.5 * (lo + hi)) > 0.0 || continue
        pl = partition.pressures[i]
        ph = partition.pressures[i + 1]
        all(isfinite, (pl, ph)) || continue
        push!(stable_intervals, (pmin=min(pl, ph), pmax=max(pl, ph)))
    end
    length(stable_intervals) >= 2 ||
        return _sat_failure("no distinct pure-fluid vapor and liquid branches")

    vapor_range = first(stable_intervals)
    liquid_range = last(stable_intervals)
    lower = max(0.0, vapor_range.pmin, liquid_range.pmin)
    upper = min(vapor_range.pmax, liquid_range.pmax)
    isfinite(upper) && upper > lower && upper > 0.0 ||
        return _sat_failure("pure-fluid branches have no positive-pressure overlap")

    width = upper - lower
    high = upper - 1.0e-7 * width
    high > 0.0 ||
        return _sat_failure("saturation pressure range is unresolved")
    loghigh = log(high)
    logs = if lower > 0.0
        low = lower + 1.0e-7 * width
        high > low ||
            return _sat_failure("saturation pressure range is unresolved")
        collect(range(loghigh, stop=log(low), length=90))
    else
        bottom = max(-700.0, loghigh - 80.0)
        first_logs = collect(range(loghigh, stop=bottom, length=100))
        if bottom > max(-700.0, loghigh - 600.0)
            append!(first_logs, collect(range(bottom,
                    stop=max(-700.0, loghigh - 600.0), length=70))[2:end])
        end
        first_logs
    end

    previous = nothing
    best = nothing
    for lp in logs
        e = _sat_at(c, partition, exp(lp))
        e === nothing && continue
        if best === nothing || abs(e.f) < abs(best.f)
            best = e
        end
        abs(e.f) <= 1.0e-10 && return _sat_success(e)
        if previous !== nothing && signbit(e.f) != signbit(previous.f)
            return _sat_refine(c, partition, previous, e)
        end
        previous = e
    end
    return _sat_failure("no bracketed pure-fluid saturation pressure")
end

function _bubble_failure(n::Int, message::String)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

# Both small components remain representable even when one mole fraction
# rounds to 1.0. log fractions are evaluated without subtracting from one.
function _vapor_coordinates(u::Float64)
    if u >= 0.0
        q = exp(-u)
        den = 1.0 + q
        y = [1.0 / den, q / den]
        ly = [-log1p(q), -u - log1p(q)]
    else
        q = exp(u)
        den = 1.0 + q
        y = [q / den, 1.0 / den]
        ly = [u - log1p(q), -log1p(q)]
    end
    return y, ly
end

function _bubble_at(lp::Float64, u::Float64, context)
    isfinite(lp) && isfinite(u) && -700.0 < lp < 700.0 &&
        -700.0 < u < 700.0 || return nothing
    P = exp(lp)
    liquid_roots = _roots(context.liquid_cache, P, context.liquid_partition)
    isempty(liquid_roots) && return nothing
    liquid = last(liquid_roots)

    y, logy = _vapor_coordinates(u)
    p = context.parameters
    vapor_cache = _prepare(p.T, y, p.m, p.sigma, p.epsilon, p.kij)
    vapor_roots = _roots(vapor_cache, P, _partition(vapor_cache))
    isempty(vapor_roots) && return nothing
    vapor = first(vapor_roots)

    lphi = _lnphis(context.liquid_cache, liquid, p)
    vphi = _lnphis(vapor_cache, vapor, p)
    all(isfinite, lphi) && all(isfinite, vphi) || return nothing
    f = (context.logx[1] + lphi[1] - logy[1] - vphi[1],
         context.logx[2] + lphi[2] - logy[2] - vphi[2])
    all(isfinite, f) || return nothing

    density_distance = abs(log(liquid.rho_mol_m3) -
                           log(vapor.rho_mol_m3))
    packing_distance = abs(liquid.eta - vapor.eta)
    distinct = density_distance > 1.0e-6 || packing_distance > 1.0e-7
    return (lp=lp, u=u, P_Pa=P, y=y, f=f,
            norm=max(abs(f[1]), abs(f[2])),
            liquid=liquid, vapor=vapor, distinct=distinct)
end

function _bubble_column(current, coordinate::Int, context)
    step = 1.0e-4
    plus = coordinate == 1 ?
           _bubble_at(current.lp + step, current.u, context) :
           _bubble_at(current.lp, current.u + step, context)
    minus = coordinate == 1 ?
            _bubble_at(current.lp - step, current.u, context) :
            _bubble_at(current.lp, current.u - step, context)

    if plus !== nothing && !plus.distinct
        plus = nothing
    end
    if minus !== nothing && !minus.distinct
        minus = nothing
    end

    if plus !== nothing && minus !== nothing
        return ((plus.f[1] - minus.f[1]) / (2.0 * step),
                (plus.f[2] - minus.f[2]) / (2.0 * step))
    elseif plus !== nothing
        return ((plus.f[1] - current.f[1]) / step,
                (plus.f[2] - current.f[2]) / step)
    elseif minus !== nothing
        return ((current.f[1] - minus.f[1]) / step,
                (current.f[2] - minus.f[2]) / step)
    end
    return nothing
end

function _bubble_newton(initial, context)
    current = initial
    current.distinct || return nothing
    for iteration in 1:70
        if current.norm <= 1.0e-8
            return (point=current, iterations=iteration - 1)
        end
        col1 = _bubble_column(current, 1, context)
        col2 = _bubble_column(current, 2, context)
        (col1 === nothing || col2 === nothing) && return nothing
        j11, j21 = col1
        j12, j22 = col2
        f1, f2 = current.f
        det = j11 * j22 - j12 * j21
        scale_j = max(abs(j11), abs(j12), abs(j21), abs(j22), 1.0)
        dp = 0.0
        du = 0.0
        if abs(det) > 1.0e-10 * scale_j^2
            dp = (-j22 * f1 + j12 * f2) / det
            du = (j21 * f1 - j11 * f2) / det
        else
            # A regularized least-squares direction for nearly singular
            # fugacity Jacobians, followed by the same residual line search.
            regularizer = 1.0e-6 * scale_j^2
            aa = j11^2 + j21^2 + regularizer
            bb = j11 * j12 + j21 * j22
            cc = j12^2 + j22^2 + regularizer
            g1 = j11 * f1 + j21 * f2
            g2 = j12 * f1 + j22 * f2
            normal_det = aa * cc - bb^2
            normal_det > 0.0 || return nothing
            dp = (-cc * g1 + bb * g2) / normal_det
            du = (bb * g1 - aa * g2) / normal_det
        end
        all(isfinite, (dp, du)) || return nothing
        shrink = max(1.0, abs(dp) / 2.0, abs(du) / 4.0)
        dp /= shrink
        du /= shrink

        accepted = false
        for j in 0:18
            alpha = 0.5^j
            next = _bubble_at(current.lp + alpha * dp,
                              current.u + alpha * du, context)
            if next !== nothing && next.distinct &&
               (next.norm < current.norm * (1.0 - 1.0e-4 * alpha) ||
                next.norm <= 1.0e-8)
                current = next
                accepted = true
                break
            end
        end
        accepted || return nothing
    end
    return current.norm <= 1.0e-8 ?
           (point=current, iterations=70) : nothing
end

function _bubble_seed(lp::Float64, u::Float64, context)
    best = nothing
    coordinate = clamp(u, -699.0, 699.0)
    for _ in 1:8
        e = _bubble_at(lp, coordinate, context)
        e === nothing && break
        if e.distinct && (best === nothing || e.norm < best.norm)
            best = e
        end
        change = e.f[1] - e.f[2]
        abs(change) < 1.0e-6 && break
        coordinate = clamp(coordinate + 0.65 * change, -699.0, 699.0)
    end
    return best
end

function _bubble_result(solution)
    e = solution.point
    y = e.y ./ sum(e.y)
    return (P_Pa=e.P_Pa, y_vapor=y,
            rho_liquid_mol_m3=e.liquid.rho_mol_m3,
            rho_vapor_mol_m3=e.vapor.rho_mol_m3,
            eta_liquid=e.liquid.eta, eta_vapor=e.vapor.eta,
            fugacity_log_residual=collect(e.f),
            liquid_pressure_error_Pa=e.liquid.P_calculated_Pa - e.P_Pa,
            vapor_pressure_error_Pa=e.vapor.P_calculated_Pa - e.P_Pa,
            iterations=solution.iterations, converged=true,
            message="distinct coexisting density branches converged")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal coexistence with specified liquid composition.
Pressure is in Pa and both returned densities are in mol/m³. Pure-fluid
and exactly pure binary endpoints use an EOS saturation calculation.
Unsuccessful calculations return converged=false and NaN result fields.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    v = _validate(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, v.n)

    if v.n == 1 || any(t -> t == 0.0, v.x)
        i = argmax(v.x)
        s = _pure_saturation(v.T, v.m[i], v.sigma[i], v.epsilon[i])
        s.converged || return _bubble_failure(v.n, s.message)
        return (P_Pa=s.P_Pa, y_vapor=copy(v.x),
                rho_liquid_mol_m3=s.liquid.rho_mol_m3,
                rho_vapor_mol_m3=s.vapor.rho_mol_m3,
                eta_liquid=s.liquid.eta, eta_vapor=s.vapor.eta,
                fugacity_log_residual=zeros(v.n), converged=true,
                message=s.message)
    end

    cL = _checked_cache(v)
    partL = _partition(cL)
    context = (parameters=v, liquid_cache=cL,
               liquid_partition=partL, logx=log.(v.x))

    pure = [_pure_saturation(v.T, v.m[i], v.sigma[i], v.epsilon[i])
            for i in 1:2]
    candidates = NamedTuple[]
    pressure_seeds = Float64[]
    scale = _pscale(cL)
    factors = (1.0e-10, 1.0e-8, 1.0e-6, 1.0e-4,
               1.0e-3, 0.003, 0.01, 0.03, 0.1, 0.3,
               1.0, 3.0, 10.0, 30.0, 100.0)
    append!(pressure_seeds, [scale * f for f in factors])
    for P in partL.pressures
        if isfinite(P) && P > 0.0
            append!(pressure_seeds, [0.8 * P, 1.05 * P])
        end
    end
    for s in pure
        s.converged && push!(pressure_seeds, s.P_Pa)
    end

    if all(s -> s.converged, pure)
        P0 = v.x[1] * pure[1].P_Pa + v.x[2] * pure[2].P_Pa
        push!(pressure_seeds, P0)
        u0 = log(v.x[1]) + log(pure[1].P_Pa) -
             log(v.x[2]) - log(pure[2].P_Pa)
        e = _bubble_seed(log(P0), u0, context)
        e !== nothing && push!(candidates, e)
    end

    pressure_seeds = sort!(unique(filter(P -> isfinite(P) && P > 0.0,
                                         pressure_seeds)))
    for P in pressure_seeds
        rootsL = _roots(cL, P, partL)
        isempty(rootsL) && continue
        lp = log(P)
        -700.0 < lp < 700.0 || continue
        lphi = _lnphis(cL, last(rootsL), v)
        all(isfinite, lphi) || continue
        u0 = context.logx[1] + lphi[1] -
             context.logx[2] - lphi[2]
        e = _bubble_seed(lp, u0, context)
        e !== nothing && push!(candidates, e)
    end

    isempty(candidates) &&
        return _bubble_failure(2, "no distinct vapor/liquid starting branches")

    sort!(candidates; by=e -> e.norm)
    for i in 1:min(length(candidates), 18)
        solution = _bubble_newton(candidates[i], context)
        solution !== nothing && return _bubble_result(solution)
    end
    return _bubble_failure(2, "binary bubble fugacity equations did not converge")
end

end