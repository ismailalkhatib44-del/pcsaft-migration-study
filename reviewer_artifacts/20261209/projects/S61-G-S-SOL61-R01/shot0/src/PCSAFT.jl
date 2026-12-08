module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const KB = R / AVOGADRO
const ANGSTROM_VOLUME = 1.0e-30
const ETA_LIMIT = pi / (3.0 * sqrt(2.0)) - 1.0e-10
const P6 = pi / 6.0

# Full precision coefficients from the supplied Gross implementation.
# Rows correspond to powers zero through six; columns to 0i, 1i, 2i.
const AC = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

const BC = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (1.11913959304690 * 2.0, 0.34975477607218 * 2.0, -0.12787874908050 * 2.0),
    (-1.33419498282114 * 3.0, 1.29752244631769 * 3.0, -3.05195205099107 * 3.0),
    (-5.25089420371162 * 4.0, -4.30386791194303 * 4.0, 5.16051899359931 * 4.0),
    (5.37112827253230 * 5.0, 38.5344528930499 * 5.0, -7.76088601041257 * 5.0),
    (34.4252230677698 * 6.0, -26.9710769414608 * 6.0, 15.6044623461691 * 6.0),
    (-50.8003365888685 * 7.0, -23.6010990650801 * 7.0, -4.23812936930675 * 7.0)
)

# Directional second-order forward differentiation.
# d and dd are the first and second derivatives, not Taylor coefficients.
# This small internal type keeps every thermodynamic derivative tied to
# the same Helmholtz expression without numerical differencing.
struct _Jet <: Number
    v::Float64
    d::Float64
    dd::Float64
end

_Jet(v::Real) = _Jet(Float64(v), 0.0, 0.0)
Base.zero(::Type{_Jet}) = _Jet(0.0)
Base.one(::Type{_Jet}) = _Jet(1.0)
Base.zero(::_Jet) = zero(_Jet)
Base.one(::_Jet) = one(_Jet)

Base.:+(a::_Jet, b::_Jet) = _Jet(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::_Jet, b::Real) = _Jet(a.v + Float64(b), a.d, a.dd)
Base.:+(a::Real, b::_Jet) = b + a
Base.:-(a::_Jet) = _Jet(-a.v, -a.d, -a.dd)
Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::_Jet) = a + (-b)

function Base.:*(a::_Jet, b::_Jet)
    _Jet(a.v * b.v,
         a.d * b.v + a.v * b.d,
         a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd)
end

Base.:*(a::_Jet, b::Real) =
    _Jet(a.v * Float64(b), a.d * Float64(b), a.dd * Float64(b))
Base.:*(a::Real, b::_Jet) = b * a

function Base.inv(a::_Jet)
    _Jet(inv(a.v), -a.d / a.v^2,
         2.0 * a.d^2 / a.v^3 - a.dd / a.v^2)
end

Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:/(a::_Jet, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::_Jet) = _Jet(a) * inv(b)

function Base.:^(a::_Jet, n::Integer)
    n == 0 && return _Jet(1.0)
    n == 1 && return a
    n < 0 && return inv(a)^(-n)
    _Jet(a.v^n,
         n * a.v^(n - 1) * a.d,
         n * a.v^(n - 1) * a.dd +
         n * (n - 1) * a.v^(n - 2) * a.d^2)
end

function Base.exp(a::_Jet)
    v = exp(a.v)
    _Jet(v, v * a.d, v * (a.dd + a.d^2))
end

Base.log(a::_Jet) =
    _Jet(log(a.v), a.d / a.v, a.dd / a.v - a.d^2 / a.v^2)

function Base.log1p(a::_Jet)
    q = 1.0 + a.v
    _Jet(log1p(a.v), a.d / q, a.dd / q - a.d^2 / q^2)
end

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    sigma3::Matrix{Float64}
    energy::Matrix{Float64}
end

function _real_vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$label must contain real numbers"))
    out = Float64.(collect(v))
    all(isfinite, out) ||
        throw(ArgumentError("$label must contain finite numbers"))
    out
end

function _positive(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    out = Float64(v)
    (isfinite(out) && out > 0.0) ||
        throw(ArgumentError("$label must be finite and positive"))
    out
end

function _model(m, sigma, epsilon, kij)
    mm = _real_vector(m, "m")
    ss = _real_vector(sigma, "sigma_A")
    ee = _real_vector(epsilon, "epsilon_K")
    n = length(mm)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    (length(ss) == n && length(ee) == n) ||
        throw(ArgumentError("parameter vector lengths must agree"))
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ee) ||
        throw(ArgumentError("epsilon_K must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    sig3 = zeros(n, n)
    energy = zeros(n, n)
    for i in 1:n, j in 1:n
        sig3[i, j] = ((ss[i] + ss[j]) / 2.0)^3
        energy[i, j] = (1.0 - kk[i, j]) * sqrt(ee[i]) * sqrt(ee[j])
    end
    (all(isfinite, sig3) && all(isfinite, energy)) ||
        throw(ArgumentError("combined parameters exceed numerical range"))
    _Model(mm, ss, ee, sig3, energy)
end

function _composition(x, n)
    xx = _real_vector(x, "x")
    length(xx) == n ||
        throw(ArgumentError("composition and parameter lengths must agree"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    s = sum(xx)
    (s > 0.0 && abs(s - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./ s
end

function _masses(v, n)
    mm = _real_vector(v, "molar_mass_g_mol")
    length(mm) == n ||
        throw(ArgumentError("molar mass and parameter lengths must agree"))
    all(t -> t > 0.0, mm) ||
        throw(ArgumentError("molar masses must be positive"))
    mm
end

# T or individual x entries may be jets. Composition is deliberately
# unconstrained here, as required by the chemical-potential derivative.
function _prepare(T, x, model::_Model)
    n = length(model.m)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]
    mb = 0.0
    c1 = 0.0
    c2 = 0.0
    c3 = 0.0
    for i in 1:n
        w = x[i] * model.m[i]
        mb += w
        c1 += w * d[i]
        c2 += w * d[i]^2
        c3 += w * d[i]^3
    end
    c0 = P6 * mb
    c1 *= P6
    c2 *= P6
    c3 *= P6
    q1 = 1.0 - 1.0 / mb
    q2 = q1 * (1.0 - 2.0 / mb)
    aa = [AC[i][1] + q1 * AC[i][2] + q2 * AC[i][3] for i in 1:7]
    bb = [BC[i][1] + q1 * BC[i][2] + q2 * BC[i][3] for i in 1:7]
    o1 = 0.0
    o2 = 0.0
    for i in 1:n, j in 1:n
        w = x[i] * x[j] * model.m[i] * model.m[j] * model.sigma3[i, j]
        e = model.energy[i, j] / T
        o1 += w * e
        o2 += w * e^2
    end
    weights = [x[i] * (1.0 - model.m[i]) for i in 1:n]
    (d=d, mbar=mb, c0=c0, c1=c1, c2=c2, c3=c3,
     aa=aa, bb=bb, order1=o1, order2=o2, weights=weights)
end

function _polynomial(coeff, eta)
    v = coeff[end]
    for i in (length(coeff) - 1):-1:1
        v = v * eta + coeff[i]
    end
    v
end

# Dimensionless residual molar Helmholtz energy, Ares/(R*T).
# rho is molecular number density in angstrom^-3.
function _energy(rho, c)
    eta = rho * c.c3
    q = 1.0 - eta
    z2 = rho * c.c2

    # A.6 rearranged into density-independent moment ratios. This
    # removes all divisions by rho and gives the exact rho=0 limit.
    ahs = 3.0 * rho * c.c1 * c.c2 / (c.c0 * q) +
          rho * c.c2^3 / (c.c0 * c.c3 * q^2) +
          (c.c2^3 / (c.c0 * c.c3^2) - 1.0) * log1p(-eta)

    chain = 0.0
    for i in eachindex(c.d)
        h = c.d[i] / 2.0
        # g_ii - 1, evaluated without subtracting nearly equal numbers.
        gm1 = eta / q + 3.0 * h * z2 / q^2 +
              2.0 * (h * z2)^2 / q^3
        chain += c.weights[i] * log1p(gm1)
    end

    # A.11 includes the inverse, as corrected in the supplied source.
    C1 = inv(1.0 + c.mbar * (8.0 * eta - 2.0 * eta^2) / q^4 +
             (1.0 - c.mbar) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (q * (2.0 - eta))^2)
    I1 = _polynomial(c.aa, eta)
    I2 = _polynomial(c.bb, eta)
    dispersion = -2.0 * pi * rho * I1 * c.order1 -
                 pi * rho * c.mbar * C1 * I2 * c.order2
    c.mbar * ahs + chain + dispersion
end

function _eos_eta(T, eta, c)
    rho = eta / c.c3
    a = _energy(_Jet(rho, 1.0, 0.0), c)
    Z = 1.0 + rho * a.d
    scale = KB * T / ANGSTROM_VOLUME
    derivative = scale *
                 (1.0 + 2.0 * rho * a.d + rho^2 * a.dd) / c.c3
    (P=scale * rho * Z, Z=Z, a=a.v, rho=rho,
     dP_deta=derivative, eta=eta)
end

function _slope(eta, c)
    rho = eta / c.c3
    a = _energy(_Jet(rho, 1.0, 0.0), c)
    1.0 + 2.0 * rho * a.d + rho^2 * a.dd
end

function _grid()
    sort!(unique(vcat(
        [0.0],
        exp.(range(log(1.0e-12), stop=log(0.10), length=90)),
        collect(range(0.0, stop=ETA_LIMIT, length=241)))))
end

function _golden(f, lo, hi)
    g = (sqrt(5.0) - 1.0) / 2.0
    a = hi - g * (hi - lo)
    b = lo + g * (hi - lo)
    fa = f(a)
    fb = f(b)
    for _ in 1:64
        if fa <= fb
            hi = b
            b = a
            fb = fa
            a = hi - g * (hi - lo)
            fa = f(a)
        else
            lo = a
            a = b
            fa = fb
            b = lo + g * (hi - lo)
            fb = f(b)
        end
        hi - lo <= 16.0 * eps(max(abs(lo), abs(hi))) && break
    end
    fa <= fb ? (eta=a, value=fa) : (eta=b, value=fb)
end

function _bisect_zero(f, lo, hi)
    fl = f(lo)
    fl == 0.0 && return lo
    f(hi) == 0.0 && return hi
    for _ in 1:90
        mid = (lo + hi) / 2.0
        (mid == lo || mid == hi) && return mid
        fm = f(mid)
        fm == 0.0 && return mid
        if signbit(fm) == signbit(fl)
            lo = mid
            fl = fm
        else
            hi = mid
        end
    end
    (lo + hi) / 2.0
end

function _distinct_sorted(v)
    sort!(v)
    out = Float64[]
    for t in v
        if isempty(out) ||
           abs(t - out[end]) > 32.0 * eps(max(abs(t), abs(out[end])))
            push!(out, t)
        end
    end
    out
end

# Isolate spinodals before solving pressure roots. Refining sampled
# local extrema also detects a narrow negative-slope pocket near Tc
# when its two zero crossings lie between the original grid points.
function _turning_points(c)
    grid = _grid()
    values = [_slope(e, c) for e in grid]
    all(isfinite, values) ||
        throw(ErrorException("non-finite pressure derivative"))
    extra = Float64[]
    f = e -> _slope(e, c)
    for i in 2:(length(grid) - 1)
        if values[i] >= 0.0 &&
           values[i] < values[i - 1] && values[i] < values[i + 1]
            q = _golden(f, grid[i - 1], grid[i + 1])
            q.value < 0.0 && push!(extra, q.eta)
        elseif values[i] <= 0.0 &&
               values[i] > values[i - 1] && values[i] > values[i + 1]
            q = _golden(e -> -f(e), grid[i - 1], grid[i + 1])
            q.value < 0.0 && push!(extra, q.eta)
        end
    end
    if !isempty(extra)
        grid = _distinct_sorted(vcat(grid, extra))
        values = [f(e) for e in grid]
    end
    turns = Float64[]
    for i in 1:(length(grid) - 1)
        if values[i] == 0.0 && grid[i] > 0.0
            push!(turns, grid[i])
        elseif signbit(values[i]) != signbit(values[i + 1])
            push!(turns, _bisect_zero(f, grid[i], grid[i + 1]))
        end
    end
    _distinct_sorted(turns)
end

function _isotherm(T, x, model)
    c = _prepare(T, x, model)
    vals = (c.c0, c.c1, c.c2, c.c3, c.mbar, c.order1, c.order2)
    (all(isfinite, vals) && c.c3 > 0.0) ||
        throw(ErrorException("isotherm exceeds numerical range"))
    (T=T, c=c, turns=_turning_points(c))
end

function _pressure_tolerance(P, T, c, pt)
    scale = KB * T / (ANGSTROM_VOLUME * c.c3)
    # Account for cancellation and density rounding in a dense root.
    # This remains relative to P for a dilute root.
    1.0e-11 * P +
    64.0 * eps(Float64) *
    max(P, abs(scale * pt.eta), abs(pt.dP_deta * pt.eta))
end

function _pressure_root(iso, P, lo, hi)
    T = iso.T
    c = iso.c
    pl = _eos_eta(T, lo, c)
    ph = _eos_eta(T, hi, c)
    fl = pl.P - P
    fh = ph.P - P
    if lo > 0.0 && abs(fl) <= _pressure_tolerance(P, T, c, pl)
        return lo
    end
    if abs(fh) <= _pressure_tolerance(P, T, c, ph)
        return hi
    end
    signbit(fl) == signbit(fh) && return nothing
    eta = (lo + hi) / 2.0
    for _ in 1:160
        pt = _eos_eta(T, eta, c)
        f = pt.P - P
        !isfinite(f) && return nothing
        abs(f) <= _pressure_tolerance(P, T, c, pt) && return eta
        if signbit(f) == signbit(fl)
            lo = eta
            fl = f
        else
            hi = eta
            fh = f
        end
        trial = eta - f / pt.dP_deta
        if !isfinite(trial) || trial <= lo || trial >= hi
            trial = (lo + hi) / 2.0
        end
        if trial == eta || trial == lo || trial == hi
            candidates = (lo, hi, eta)
            best = eta
            bestres = abs(f)
            for q in candidates
                qp = _eos_eta(T, q, c)
                qr = abs(qp.P - P)
                if qr < bestres
                    best = q
                    bestres = qr
                end
            end
            bp = _eos_eta(T, best, c)
            return best > 0.0 &&
                   bestres <= _pressure_tolerance(P, T, c, bp) ? best : nothing
        end
        eta = trial
    end
    nothing
end

function _roots(iso, P)
    nodes = vcat([0.0], iso.turns, [ETA_LIMIT])
    roots = NamedTuple[]
    for i in 1:(length(nodes) - 1)
        eta = _pressure_root(iso, P, nodes[i], nodes[i + 1])
        eta === nothing && continue
        eta > 0.0 || continue
        pt = _eos_eta(iso.T, eta, iso.c)
        pt.dP_deta > 0.0 || continue
        # At a converged pressure root this is identical to 1+rho*a_rho.
        # Using the specified P avoids loss of relative accuracy in log(Z)
        # when the dense EOS pressure is a difference of large terms.
        Z = P * ANGSTROM_VOLUME / (KB * iso.T * pt.rho)
        (isfinite(Z) && Z > 0.0 && isfinite(pt.a)) || continue
        push!(roots, (eta=eta, rho=pt.rho, Z=Z, a=pt.a,
                      pressure_residual=pt.P - P))
    end
    sort!(roots; by=r -> r.eta)
    out = NamedTuple[]
    for r in roots
        if isempty(out) ||
           abs(r.eta - out[end].eta) >
           64.0 * eps(max(r.eta, out[end].eta))
            push!(out, r)
        elseif abs(r.pressure_residual) < abs(out[end].pressure_residual)
            out[end] = r
        end
    end
    out
end

_gibbs_reduced(r) = r.a + r.Z - 1.0 - log(r.Z)
_molar_density(rho) = rho / (AVOGADRO * ANGSTROM_VOLUME)

function _select_root(roots, phase)
    isempty(roots) && return nothing
    phase == "vapor" && return roots[1]
    phase == "liquid" && return roots[end]
    best = roots[1]
    for r in roots
        _gibbs_reduced(r) < _gibbs_reduced(best) && (best = r)
    end
    best
end

function _lnphi(T, x, model, root)
    n = length(x)
    grad = zeros(n)
    for k in 1:n
        xx = [_Jet(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        grad[k] = _energy(root.rho, _prepare(T, xx, model)).d
    end
    average = sum(x .* grad)
    base = root.a + root.Z - 1.0 - log(root.Z) - average
    [base + grad[k] for k in 1:n]
end

function _failed_state(n, message)
    (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
     Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
     Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
     lnphi=fill(NaN, n), converged=false, message=message,
     pressure_residual_Pa=NaN, density_roots_mol_m3=Float64[])
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT EOS at specified molar density.
Return P_Pa, Z, Ares_J_mol, converged, and packing_fraction.
Zero density returns the ideal-gas limit. Negative predicted pressures
are retained: they can occur on an EOS isotherm.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rm = Float64(rho_mol_m3)
    (isfinite(rm) && rm >= 0.0) ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    model = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(model.m))
    c = _prepare(T, xx, model)
    rho = rm * AVOGADRO * ANGSTROM_VOLUME
    eta = rho * c.c3
    (isfinite(eta) && eta < ETA_LIMIT) ||
        throw(DomainError(eta, "packing fraction must be below close packing"))
    a = _energy(_Jet(rho, 1.0, 0.0), c)
    Z = 1.0 + rho * a.d
    P = rm * R * T * Z
    A = R * T * a.v
    ok = all(isfinite, (P, Z, A))
    (P_Pa=P, Z=Z, Ares_J_mol=A, converged=ok,
     packing_fraction=eta,
     message=ok ? "ok" : "non-finite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve for a homogeneous state. phase is "stable", "vapor", or "liquid".
Stable minimizes homogeneous molar Gibbs energy over mechanically stable
density roots; vapor/liquid select the lowest/highest such root.

Sres_J_mol_K uses the fixed-volume ideal-gas reference of the supplied
public table. Sres_TP_J_mol_K adds R*log(Z), as in Appendix A.48.
Fugacity coefficients are supplied as lnphi.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    xx = _composition(x, n)
    masses = _masses(molar_mass_g_mol, n)
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    iso = _isotherm(T, xx, model)
    roots = _roots(iso, P)
    root = _select_root(roots, ph)
    root === nothing &&
        return _failed_state(n, "no converged mechanically stable density root")
    at = _energy(root.rho, _prepare(_Jet(T, 1.0, 0.0), xx, model)).d
    lp = _lnphi(T, xx, model, root)
    RT = R * T
    A = RT * root.a
    H = RT * (-T * at + root.Z - 1.0)
    Sv = -R * (T * at + root.a)
    Sp = Sv + R * log(root.Z)
    G = RT * _gibbs_reduced(root)
    rm = _molar_density(root.rho)
    mass_density = rm * sum(xx .* masses) * 1.0e-3
    ok = all(isfinite, (rm, mass_density, root.Z, A, H, Sv, Sp, G)) &&
         all(isfinite, lp)
    (rho_mol_m3=rm, rho_mass_kg_m3=mass_density, Z=root.Z,
     Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=Sv,
     Sres_TP_J_mol_K=Sp, Gres_J_mol=G, lnphi=lp,
     converged=ok, message=ok ? "ok" : "non-finite state property",
     pressure_residual_Pa=root.pressure_residual,
     density_roots_mol_m3=[_molar_density(r.rho) for r in roots])
end

function _pure_model(model, i)
    _Model([model.m[i]], [model.sigma[i]], [model.epsilon[i]],
           reshape([model.sigma3[i, i]], 1, 1),
           reshape([model.energy[i, i]], 1, 1))
end

function _pure_difference(iso, P)
    roots = _roots(iso, P)
    length(roots) >= 2 || return nothing
    l = roots[end]
    v = roots[1]
    (l.rho > v.rho * (1.0 + 1.0e-6)) || return nothing
    (value=_gibbs_reduced(l) - _gibbs_reduced(v), liquid=l, vapor=v)
end

# Pure saturation is used only as a parameterized initialization and for
# binary composition endpoints. It is computed from this EOS.
function _pure_saturation(T, model)
    iso = _isotherm(T, [1.0], model)
    length(iso.turns) >= 2 || return nothing
    upper = _eos_eta(T, iso.turns[1], iso.c).P
    lower = _eos_eta(T, iso.turns[2], iso.c).P
    (isfinite(upper) && upper > max(0.0, lower)) || return nothing
    width = upper - max(0.0, lower)
    high = upper - width * 1.0e-8
    low = lower > 0.0 ? lower + width * 1.0e-8 : upper * 1.0e-8
    dh = _pure_difference(iso, high)
    dl = _pure_difference(iso, low)
    (dh !== nothing && dl !== nothing) || return nothing
    if lower <= 0.0
        for _ in 1:24
            dl.value >= 0.0 && break
            low *= 0.01
            dl = _pure_difference(iso, low)
            dl === nothing && return nothing
        end
    end
    (dl.value >= 0.0 && dh.value <= 0.0) || return nothing
    a = log(low)
    b = log(high)
    for _ in 1:110
        mid = (a + b) / 2.0
        P = exp(mid)
        d = _pure_difference(iso, P)
        d === nothing && return nothing
        if abs(d.value) <= 1.0e-10
            return (P=P, liquid=d.liquid, vapor=d.vapor,
                    residual=abs(d.value))
        end
        if d.value > 0.0
            a = mid
        else
            b = mid
        end
        if b - a <= 1.0e-12
            return abs(d.value) <= 1.0e-8 ?
                (P=P, liquid=d.liquid, vapor=d.vapor,
                 residual=abs(d.value)) : nothing
        end
    end
    nothing
end

function _minimum_slope(c)
    grid = _grid()
    vals = [_slope(e, c) for e in grid]
    all(isfinite, vals) ||
        throw(ErrorException("non-finite critical-point search"))
    k = argmin(vals)
    best = (eta=grid[k], value=vals[k])
    f = e -> _slope(e, c)
    for i in 2:(length(grid) - 1)
        if vals[i] < vals[i - 1] && vals[i] < vals[i + 1]
            q = _golden(f, grid[i - 1], grid[i + 1])
            q.value < best.value && (best = q)
        end
    end
    best
end

function _critical(model)
    e = model.epsilon[1]
    lo = 0.25 * e
    hi = 4.0 * e
    vl = _minimum_slope(_prepare(lo, [1.0], model))
    vh = _minimum_slope(_prepare(hi, [1.0], model))
    for _ in 1:28
        vl.value < 0.0 && break
        lo *= 0.5
        vl = _minimum_slope(_prepare(lo, [1.0], model))
    end
    for _ in 1:28
        vh.value > 0.0 && break
        hi *= 2.0
        vh = _minimum_slope(_prepare(hi, [1.0], model))
    end
    (vl.value < 0.0 && vh.value > 0.0) || return nothing
    for _ in 1:48
        mid = (lo + hi) / 2.0
        q = _minimum_slope(_prepare(mid, [1.0], model))
        if q.value < 0.0
            lo = mid
        else
            hi = mid
        end
    end
    Tc = (lo + hi) / 2.0
    c = _prepare(Tc, [1.0], model)
    q = _minimum_slope(c)
    Pc = _eos_eta(Tc, q.eta, c).P
    (isfinite(Pc) && Pc > 0.0 && q.eta > 0.0) || return nothing
    (T=Tc, P=Pc)
end

function _log_vapor_guess(T, model)
    sat = _pure_saturation(T, model)
    sat !== nothing && return log(sat.P)
    critical = _critical(model)
    if critical === nothing
        # An initialization only; it never supplies final EOS properties.
        Tc = model.epsilon[1] * (1.3 + 0.2 * max(model.m[1] - 1.0, 0.0))
        Pc = 0.1 * KB * Tc / (ANGSTROM_VOLUME * model.sigma[1]^3)
        return clamp(log(Pc) + 5.373 * (1.0 - Tc / T), -650.0, 650.0)
    end
    sat07 = _pure_saturation(0.7 * critical.T, model)
    omega = sat07 === nothing ? 0.0 :
            -log10(sat07.P / critical.P) - 1.0
    clamp(log(critical.P) +
          5.373 * (1.0 + omega) * (1.0 - critical.T / T), -650.0, 650.0)
end

function _logsumexp(a, b)
    hi = max(a, b)
    hi + log(exp(a - hi) + exp(b - hi))
end

function _binary_y(u)
    if u >= 0.0
        e = exp(-u)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(u)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _bubble_trial(T, logP, u, x, model, liquid_iso)
    (isfinite(logP) && isfinite(u) &&
     abs(logP) < 700.0 && abs(u) < 650.0) || return nothing
    P = exp(logP)
    y = _binary_y(u)
    rl = _select_root(_roots(liquid_iso, P), "liquid")
    rl === nothing && return nothing
    vapor_iso = _isotherm(T, y, model)
    rv = _select_root(_roots(vapor_iso, P), "vapor")
    rv === nothing && return nothing
    # Reject the always-present coincident-phase solution.
    rl.rho > rv.rho * (1.0 + 1.0e-5) || return nothing
    ll = _lnphi(T, x, model, rl)
    lv = _lnphi(T, y, model, rv)
    f1 = log(x[1]) + ll[1] - log(y[1]) - lv[1]
    f2 = log(x[2]) + ll[2] - log(y[2]) - lv[2]
    all(isfinite, (f1, f2)) || return nothing
    (P=P, y=y, liquid=rl, vapor=rv, f1=f1, f2=f2,
     norm=max(abs(f1), abs(f2)))
end

function _bubble_column(f, lp, u, current, which)
    h = 1.0e-4
    for _ in 1:5
        plus = which == 1 ? f(lp + h, u) : f(lp, u + h)
        minus = which == 1 ? f(lp - h, u) : f(lp, u - h)
        if plus !== nothing && minus !== nothing
            return ((plus.f1 - minus.f1) / (2.0 * h),
                    (plus.f2 - minus.f2) / (2.0 * h))
        elseif plus !== nothing
            return ((plus.f1 - current.f1) / h,
                    (plus.f2 - current.f2) / h)
        elseif minus !== nothing
            return ((current.f1 - minus.f1) / h,
                    (current.f2 - minus.f2) / h)
        end
        h *= 0.1
    end
    nothing
end

function _bubble_step(f, lp, u, current, dp, du)
    scale = max(1.0, abs(dp) / 1.5, abs(du) / 3.0)
    dp /= scale
    du /= scale
    alpha = 1.0
    for _ in 1:20
        qlp = lp + alpha * dp
        qu = u + alpha * du
        q = f(qlp, qu)
        if q !== nothing &&
           (q.norm < current.norm * (1.0 - 1.0e-4 * alpha) ||
            q.norm < 1.0e-8)
            return (lp=qlp, u=qu, trial=q)
        end
        alpha *= 0.5
    end
    nothing
end

function _bubble_newton(f, lp, u)
    current = f(lp, u)
    current === nothing && return nothing
    for iteration in 1:80
        if current.norm <= 1.0e-8
            return (trial=current, iterations=iteration)
        end
        col1 = _bubble_column(f, lp, u, current, 1)
        col2 = _bubble_column(f, lp, u, current, 2)
        step = nothing
        if col1 !== nothing && col2 !== nothing
            a, c = col1
            b, d = col2
            det = a * d - b * c
            if isfinite(det) &&
               abs(det) > 1.0e-12 * max(1.0, abs(a * d), abs(b * c))
                dp = (-d * current.f1 + b * current.f2) / det
                du = (c * current.f1 - a * current.f2) / det
                if isfinite(dp) && isfinite(du)
                    step = _bubble_step(f, lp, u, current, dp, du)
                end
            end
        end
        if step === nothing
            # Damped successive-substitution fallback:
            # P <- P*sum(x*K), y <- x*K/sum(x*K).
            logS = _logsumexp(log(current.y[1]) + current.f1,
                             log(current.y[2]) + current.f2)
            step = _bubble_step(f, lp, u, current,
                                logS, current.f1 - current.f2)
        end
        step === nothing && return nothing
        lp = step.lp
        u = step.u
        current = step.trial
    end
    current.norm <= 1.0e-8 ? (trial=current, iterations=80) : nothing
end

function _failed_bubble(message)
    (P_Pa=NaN, y_vapor=[NaN, NaN],
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false, fugacity_residual=NaN, iterations=0, message=message)
end

function _bubble_result(P, y, rl, rv, iterations, residual)
    (P_Pa=P, y_vapor=y ./ sum(y),
     rho_liquid_mol_m3=_molar_density(rl.rho),
     rho_vapor_mol_m3=_molar_density(rv.rho),
     converged=true, fugacity_residual=residual, iterations=iterations,
     message="ok")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate a binary isothermal bubble point by liquid/vapor fugacity
equality. Pressure and vapor composition are solved simultaneously.
Endpoint liquid compositions reduce to pure saturation.

Returns converged=false if the bounded multistart calculation does not
find a distinct liquid/vapor solution. A failure is not proof that no
phase equilibrium exists.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    length(model.m) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    x = _composition(x_liquid, 2)
    _masses(molar_mass_g_mol, 2)
    if x[1] == 0.0 || x[2] == 0.0
        i = x[1] == 0.0 ? 2 : 1
        sat = _pure_saturation(T, _pure_model(model, i))
        sat === nothing &&
            return _failed_bubble("no converged pure saturation at this endpoint")
        return _bubble_result(sat.P, copy(x), sat.liquid, sat.vapor,
                              0, sat.residual)
    end
    liquid_iso = _isotherm(T, x, model)
    p1 = _log_vapor_guess(T, _pure_model(model, 1))
    p2 = _log_vapor_guess(T, _pure_model(model, 2))
    lp0 = _logsumexp(log(x[1]) + p1, log(x[2]) + p2)
    u0 = log(x[1]) + p1 - log(x[2]) - p2
    seeds = Tuple{Float64, Float64}[]
    for factor in (1.0, 1.0 / 3.0, 3.0, 0.1, 10.0, 0.01, 30.0)
        push!(seeds, (lp0 + log(factor), u0))
    end
    push!(seeds, (lp0, log(x[1]) - log(x[2])))
    push!(seeds, (lp0 - 1.0, u0 + 2.0))
    push!(seeds, (lp0 - 1.0, u0 - 2.0))
    for eta in liquid_iso.turns
        P = _eos_eta(T, eta, liquid_iso.c).P
        if isfinite(P) && P > 0.0
            push!(seeds, (log(P) + log(0.5), u0))
            push!(seeds, (log(P) + log(0.9), u0))
        end
    end
    f = (lp, u) -> _bubble_trial(T, lp, u, x, model, liquid_iso)
    for (lp, u) in seeds
        result = _bubble_newton(f, lp, u)
        result === nothing && continue
        q = result.trial
        return _bubble_result(q.P, q.y, q.liquid, q.vapor,
                              result.iterations, q.norm)
    end
    _failed_bubble("no distinct liquid/vapor fugacity solution found")
end

end