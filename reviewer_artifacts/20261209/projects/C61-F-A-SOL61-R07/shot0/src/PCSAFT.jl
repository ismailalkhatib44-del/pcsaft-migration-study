module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1; polynomial order is 0 through 6.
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

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

# First derivatives with respect to log(rho), T, x1, and x2.
# Composition seeds are independent: they do not impose sum(x) = 1.
struct _Jet <: Number
    v::Float64
    d::NTuple{4,Float64}
end

_Jet(v::Real) = _Jet(Float64(v), (0.0, 0.0, 0.0, 0.0))

Base.:+(a::_Jet, b::_Jet) =
    _Jet(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], 4))
Base.:+(a::_Jet, b::Real) = _Jet(a.v + Float64(b), a.d)
Base.:+(a::Real, b::_Jet) = b + a
Base.:-(a::_Jet) = _Jet(-a.v, ntuple(i -> -a.d[i], 4))
Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = a + (-Float64(b))
Base.:-(a::Real, b::_Jet) = _Jet(a) - b

Base.:*(a::_Jet, b::_Jet) =
    _Jet(a.v * b.v, ntuple(i -> a.d[i] * b.v + a.v * b.d[i], 4))
Base.:*(a::_Jet, b::Real) =
    _Jet(a.v * Float64(b), ntuple(i -> a.d[i] * Float64(b), 4))
Base.:*(a::Real, b::_Jet) = b * a

function Base.:/(a::_Jet, b::_Jet)
    v = a.v / b.v
    return _Jet(v, ntuple(i -> (a.d[i] - v * b.d[i]) / b.v, 4))
end
Base.:/(a::_Jet, b::Real) =
    _Jet(a.v / Float64(b), ntuple(i -> a.d[i] / Float64(b), 4))
Base.:/(a::Real, b::_Jet) = _Jet(a) / b

function Base.:^(a::_Jet, n::Integer)
    n == 0 && return _Jet(1.0)
    n == 1 && return a
    v = a.v^n
    factor = Float64(n) * a.v^(n - 1)
    return _Jet(v, ntuple(i -> factor * a.d[i], 4))
end

function Base.exp(a::_Jet)
    v = exp(a.v)
    return _Jet(v, ntuple(i -> v * a.d[i], 4))
end
Base.log(a::_Jet) = _Jet(log(a.v), ntuple(i -> a.d[i] / a.v, 4))
Base.log1p(a::_Jet) =
    _Jet(log1p(a.v), ntuple(i -> a.d[i] / (1.0 + a.v), 4))

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _vector(value, label)
    (value isa AbstractVector || value isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    result = Float64.(collect(value))
    all(isfinite, result) ||
        throw(ArgumentError("$label must contain finite real values"))
    return result
end

function _inputs(T, x, m, sigma, epsilon, kij; masses=nothing)
    temperature = _positive(T, "temperature")
    xx = _vector(x, "composition")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(xx)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive finite sum"))
    xx ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("parameter vectors must match the composition length"))
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v >= 0.0, ee) ||
        throw(ArgumentError("segment energies must be nonnegative"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * (kk[i, j] + kk[j, i])
            kk[i, j] = v
            kk[j, i] = v
        end
    end

    ww = nothing
    if masses !== nothing
        ww = _vector(masses, "molar_mass_g_mol")
        length(ww) == n ||
            throw(ArgumentError("molar masses must match the composition length"))
        all(v -> v > 0.0, ww) ||
            throw(ArgumentError("molar masses must be positive"))
    end
    return (T=temperature, x=xx, model=_Model(mm, ss, ee, kk), masses=ww)
end

function _coefficients(mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    a = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    b = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    return a, b
end

# Horner evaluation, including the derivative of the polynomial.
function _poly(coeff, eta)
    value = coeff[7] + 0.0 * eta
    derivative = 0.0 * eta
    for i in 6:-1:1
        derivative = derivative * eta + value
        value = value * eta + coeff[i]
    end
    return value, derivative
end

function _curve(T, x, p::_Model)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    moments = ntuple(j -> sum(x[i] * p.m[i] * d[i]^(j - 1)
                             for i in 1:n), 4)
    all(isfinite, moments) && moments[4] > 0.0 ||
        throw(ArgumentError("parameters produce nonfinite diameter moments"))
    mbar = moments[1]
    a, b = _coefficients(mbar)
    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        e = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) *
            (1.0 - p.kij[i, j]) / T
        sij = 0.5 * (p.sigma[i] + p.sigma[j])
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 += w * e
        s2 += w * e^2
    end
    rho_factor = 1.0 / ((pi / 6.0) * NUMBER_DENSITY_FACTOR * moments[4])
    return (T=T, x=x, model=p, d=d, moments=moments, mbar=mbar,
            a=a, b=b, s1=s1, s2=s2, rho_factor=rho_factor)
end

# Scalar pressure and Helmholtz energy, Appendix A.6, A.10, A.25-A.31.
# Ratios of diameter moments remove the removable singularity at eta = 0.
function _at_eta(c, eta)
    q = 1.0 - eta
    M0, M1, M2, M3 = c.moments
    aa = 3.0 * M1 * M2 / (M0 * M3)
    bb = M2^3 / (M0 * M3^2)
    ahs = aa * eta / q + bb * eta / q^2 +
          (bb - 1.0) * log1p(-eta)
    zhs = eta / q + aa * eta / q^2 +
          bb * eta^2 * (3.0 - eta) / q^3
    z2 = eta * M2 / M3
    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.x)
        h = 0.5 * c.d[i]
        u = eta / q + 3.0 * h * z2 / q^2 + 2.0 * h^2 * z2^2 / q^3
        g = 1.0 + u
        rg = eta / q^2 +
             h * (3.0 * z2 / q^2 + 6.0 * z2 * eta / q^3) +
             h^2 * (4.0 * z2^2 / q^3 + 6.0 * z2^2 * eta / q^4)
        w = c.x[i] * (c.model.m[i] - 1.0)
        ahc -= w * log1p(u)
        zhc -= w * rg / g
    end

    i1, di1 = _poly(c.a, eta)
    i2, di2 = _poly(c.b, eta)
    u = (8.0 * eta - 2.0 * eta^2) / q^4
    v = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (q * (2.0 - eta))^2
    c1 = 1.0 / (1.0 + c.mbar * u + (1.0 - c.mbar) * v)
    du = (8.0 + 20.0 * eta - 4.0 * eta^2) / q^5
    dv = (40.0 - 48.0 * eta + 12.0 * eta^2 + 2.0 * eta^3) /
         (q * (2.0 - eta))^3
    c2 = -c1^2 * (c.mbar * du + (1.0 - c.mbar) * dv)

    rho = eta * c.rho_factor
    rho_a = rho * NUMBER_DENSITY_FACTOR
    adisp = -2.0 * pi * rho_a * i1 * c.s1 -
             pi * rho_a * c.mbar * c1 * i2 * c.s2
    zdisp = -2.0 * pi * rho_a * (i1 + eta * di1) * c.s1 -
             pi * rho_a * c.mbar *
             (c1 * (i2 + eta * di2) + c2 * eta * i2) * c.s2
    z = 1.0 + zhc + zdisp
    return (P=rho * R * c.T * z, Z=z, a=ahc + adisp,
            eta=eta, rho=rho)
end

# The single differentiated Helmholtz expression supplies caloric and
# composition derivatives. Temperature-dependent diameters are differentiated.
function _helmholtz(T, rho, x, p::_Model)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    moments = [0.0 * rho for j in 1:4]
    for j in 1:4, i in 1:n
        moments[j] += x[i] * p.m[i] * d[i]^(j - 1)
    end
    M0, M1, M2, M3 = moments
    mbar = M0
    rho_a = rho * NUMBER_DENSITY_FACTOR
    c = (pi / 6.0) * rho_a
    eta = c * M3
    q = 1.0 - eta
    aa = 3.0 * M1 * M2 / (M0 * M3)
    bb = M2^3 / (M0 * M3^2)
    ahs = aa * eta / q + bb * eta / q^2 +
          (bb - 1.0) * log1p(-eta)
    ahc = mbar * ahs
    z2 = c * M2
    for i in 1:n
        h = 0.5 * d[i]
        u = eta / q + 3.0 * h * z2 / q^2 + 2.0 * h^2 * z2^2 / q^3
        ahc -= x[i] * (p.m[i] - 1.0) * log1p(u)
    end

    a, b = _coefficients(mbar)
    i1, unused1 = _poly(a, eta)
    i2, unused2 = _poly(b, eta)
    u = (8.0 * eta - 2.0 * eta^2) / q^4
    v = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (q * (2.0 - eta))^2
    c1 = 1.0 / (1.0 + mbar * u + (1.0 - mbar) * v)
    s1 = 0.0 * rho
    s2 = 0.0 * rho
    for i in 1:n, j in 1:n
        e = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) *
            (1.0 - p.kij[i, j]) / T
        sij = 0.5 * (p.sigma[i] + p.sigma[j])
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 += w * e
        s2 += w * e^2
    end
    return ahc - 2.0 * pi * rho_a * i1 * s1 -
           pi * rho_a * mbar * c1 * i2 * s2
end

function _derivatives(T, rho, x, p::_Model)
    td = _Jet(T, (0.0, 1.0, 0.0, 0.0))
    rd = _Jet(rho, (rho, 0.0, 0.0, 0.0))
    xd = [_Jet(x[i], (0.0, 0.0,
                      i == 1 ? 1.0 : 0.0,
                      i == 2 ? 1.0 : 0.0)) for i in eachindex(x)]
    a = _helmholtz(td, rd, xd, p)
    return (a=a.v, Z=1.0 + a.d[1], a_T=a.d[2],
            ax=[a.d[i + 2] for i in eachindex(x)])
end

function _lnphi(T, rho, x, p::_Model, Z)
    Z > 0.0 || return fill(NaN, length(x))
    d = _derivatives(T, rho, x, p)
    correction = sum(x[i] * d.ax[i] for i in eachindex(x))
    common = d.a + (Z - 1.0) - log(Z) - correction
    return [common + d.ax[i] for i in eachindex(x)]
end

function _pressure_slope(c, eta)
    h = max(1.0e-9, 1.0e-5 * abs(eta))
    lo = max(0.0, eta - h)
    hi = min(ETA_MAX, eta + h)
    return (_at_eta(c, hi).P - _at_eta(c, lo).P) / (hi - lo)
end

# Refine a sampled local pressure extremum without requiring second derivatives.
function _extremum(c, lo, hi, maximum)
    sign = maximum ? -1.0 : 1.0
    g = (sqrt(5.0) - 1.0) / 2.0
    z1 = hi - g * (hi - lo)
    z2 = lo + g * (hi - lo)
    f1 = sign * _at_eta(c, z1).P
    f2 = sign * _at_eta(c, z2).P
    for iteration in 1:60
        if f1 < f2
            hi = z2
            z2 = z1
            f2 = f1
            z1 = hi - g * (hi - lo)
            f1 = sign * _at_eta(c, z1).P
        else
            lo = z1
            z1 = z2
            f1 = f2
            z2 = lo + g * (hi - lo)
            f2 = sign * _at_eta(c, z2).P
        end
    end
    return 0.5 * (lo + hi)
end

# Partition at spinodals before bracketing pressure roots. This also resolves
# roots close to an extremum that a pressure sign-change scan could miss.
function _partition(c)
    dilute = [10.0^v for v in range(-14.0, log10(0.03), length=90)]
    dense = collect(range(0.03, ETA_MAX, length=801))
    grid = vcat([0.0], dilute, dense[2:end])
    pressures = [_at_eta(c, e).P for e in grid]
    all(isfinite, pressures) || return nothing
    cuts = Float64[0.0]
    for j in 2:(length(grid) - 1)
        dl = pressures[j] - pressures[j - 1]
        dr = pressures[j + 1] - pressures[j]
        if (dl > 0.0 && dr < 0.0) || (dl < 0.0 && dr > 0.0)
            e = _extremum(c, grid[j - 1], grid[j + 1], dl > 0.0)
            if e > cuts[end] + 1.0e-12
                push!(cuts, e)
            end
        end
    end
    push!(cuts, ETA_MAX)
    return cuts
end

function _solve_eta(c, P, lo, hi)
    fl = _at_eta(c, lo).P - P
    fh = _at_eta(c, hi).P - P
    fl <= 0.0 && fh >= 0.0 || return nothing
    fl == 0.0 && return _at_eta(c, lo)
    fh == 0.0 && return _at_eta(c, hi)
    ideal = P / (R * c.T * c.rho_factor)
    eta = lo < ideal < hi ? ideal : 0.5 * (lo + hi)
    tolerance = max(1.0e-8, 1.0e-11 * P)
    for iteration in 1:120
        r = _at_eta(c, eta)
        f = r.P - P
        isfinite(f) || return nothing
        abs(f) <= tolerance && return r
        if f < 0.0
            lo = eta
        else
            hi = eta
        end
        slope = _pressure_slope(c, eta)
        candidate = isfinite(slope) && slope > 0.0 ? eta - f / slope : NaN
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = 0.5 * (lo + hi)
        end
        if candidate == eta
            return abs(f) <= max(1.0e-7, 1.0e-9 * P) ? r : nothing
        end
        eta = candidate
    end
    r = _at_eta(c, eta)
    return abs(r.P - P) <= max(1.0e-7, 1.0e-9 * P) ? r : nothing
end

function _roots(c, P, cuts)
    result = NamedTuple[]
    cuts === nothing && return result
    for j in 1:(length(cuts) - 1)
        lo, hi = cuts[j], cuts[j + 1]
        pl, ph = _at_eta(c, lo).P, _at_eta(c, hi).P
        # Decreasing intervals contain mechanically unstable roots.
        if ph >= pl && pl <= P <= ph
            r = _solve_eta(c, P, lo, hi)
            if r !== nothing && r.rho > 0.0 && r.Z > 0.0 &&
               all(isfinite, (r.rho, r.Z, r.a, r.P))
                if isempty(result) ||
                   abs(r.eta - result[end].eta) >
                       1.0e-10 * max(r.eta, 1.0e-8)
                    push!(result, r)
                end
            end
        end
    end
    return result
end

function _failed_state(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_PT_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), phi=fill(NaN, n),
            P_Pa=NaN, pressure_residual=NaN,
            converged=false, message=message)
end

function _state(c, r, masses, P)
    d = _derivatives(c.T, r.rho, c.x, c.model)
    lnphi = _lnphi(c.T, r.rho, c.x, c.model, r.Z)
    ares = R * c.T * d.a
    hres = R * c.T * (-c.T * d.a_T + r.Z - 1.0)
    # The supplied public caloric rows use the T,rho residual entropy.
    sres = -R * (d.a + c.T * d.a_T)
    sres_pt = sres + R * log(r.Z)
    gres = R * c.T * (d.a + r.Z - 1.0 - log(r.Z))
    rho_mass = r.rho * sum(c.x .* masses) * 1.0e-3
    ok = all(isfinite, (ares, hres, sres, sres_pt, gres, rho_mass)) &&
         all(isfinite, lnphi) &&
         abs(r.P - P) <= max(1.0e-7, 1.0e-9 * P)
    return (rho_mol_m3=r.rho, rho_mass_kg_m3=rho_mass, Z=r.Z,
            Ares_J_mol=ares, Hres_J_mol=hres, Sres_J_mol_K=sres,
            Sres_PT_J_mol_K=sres_pt, Gres_J_mol=gres,
            lnphi=lnphi, phi=exp.(lnphi), P_Pa=r.P,
            pressure_residual=(r.P - P) / P,
            converged=ok, message=ok ? "converged" : "nonfinite state or pressure residual")
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous PC-SAFT at a specified molar density.
Inputs use SI except sigma_A (angstrom). Zero density is supported.
Compositions are normalized. Densities beyond closest packing are rejected.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    input = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("molar density must be a real number"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    c = _curve(input.T, input.x, input.model)
    eta = rho / c.rho_factor
    0.0 <= eta <= ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the physical density domain"))
    r = _at_eta(c, eta)
    ok = all(isfinite, (r.P, r.Z, r.a))
    return (P_Pa=r.P, Z=r.Z, Ares_J_mol=R * input.T * r.a,
            converged=ok,
            message=ok ? "evaluated" : "nonfinite equation-of-state value")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a mechanically stable homogeneous pressure root. `phase` is "vapor",
"liquid", or "stable". Vapor/liquid select the lowest/highest density root;
stable selects the root with the lowest homogeneous molar Gibbs energy.

Sres_J_mol_K is the T,rho residual entropy used by the public reference rows.
Sres_PT_J_mol_K additionally supplies the T,P residual entropy.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    input = _inputs(T_K, x, m, sigma_A, epsilon_K, kij;
                    masses=molar_mass_g_mol)
    P = _positive(P_Pa, "pressure")
    ph = lowercase(string(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _curve(input.T, input.x, input.model)
    roots = _roots(c, P, _partition(c))
    isempty(roots) &&
        return _failed_state(length(input.x), "no converged mechanically stable pressure root")
    index = if ph == "vapor"
        1
    elseif ph == "liquid"
        length(roots)
    else
        argmin([r.a + r.Z - 1.0 - log(r.Z) for r in roots])
    end
    return _state(c, roots[index], input.masses, P)
end

function _component_model(p::_Model, i)
    return _Model([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
end

function _sat_eval(c, cuts, logP)
    P = exp(logP)
    roots = _roots(c, P, cuts)
    length(roots) >= 2 || return nothing
    rv, rl = roots[1], roots[end]
    rl.rho > rv.rho * (1.0 + 1.0e-5) || return nothing
    lv = _lnphi(c.T, rv.rho, c.x, c.model, rv.Z)[1]
    ll = _lnphi(c.T, rl.rho, c.x, c.model, rl.Z)[1]
    isfinite(lv) && isfinite(ll) || return nothing
    return (f=ll - lv, P=P, liquid=rl, vapor=rv)
end

# Pure saturation is calculated from this EOS, and is used only as an initial
# estimate for mixture calculations or as the binary endpoint solution.
function _pure_saturation(T, p::_Model)
    c = _curve(T, [1.0], p)
    cuts = _partition(c)
    cuts === nothing && return nothing
    length(cuts) >= 4 || return nothing
    pmax = _at_eta(c, cuts[2]).P
    pmin = _at_eta(c, cuts[3]).P
    isfinite(pmax) && pmax > 0.0 && pmax > pmin || return nothing
    upper = pmax - 1.0e-7 * (pmax - max(pmin, 0.0))
    lower = pmin > 0.0 ?
            pmin + 1.0e-7 * (pmax - pmin) : pmax * 1.0e-14
    upper > lower > 0.0 || return nothing
    ulo, uhi = log(lower), log(upper)
    left = _sat_eval(c, cuts, ulo)
    right = _sat_eval(c, cuts, uhi)
    left === nothing && return nothing
    right === nothing && return nothing
    if pmin <= 0.0
        for iteration in 1:12
            left.f >= 0.0 && break
            ulo -= log(1.0e8)
            ulo > -680.0 || return nothing
            left = _sat_eval(c, cuts, ulo)
            left === nothing && return nothing
        end
    end
    left.f * right.f <= 0.0 || return nothing
    for iteration in 1:100
        umid = 0.5 * (ulo + uhi)
        mid = _sat_eval(c, cuts, umid)
        mid === nothing && return nothing
        abs(mid.f) < 2.0e-9 && return mid
        if left.f * mid.f <= 0.0
            uhi = umid
            right = mid
        else
            ulo = umid
            left = mid
        end
    end
    mid = _sat_eval(c, cuts, 0.5 * (ulo + uhi))
    return mid !== nothing && abs(mid.f) < 1.0e-7 ? mid : nothing
end

function _sigmoid(v)
    if v >= 0.0
        return 1.0 / (1.0 + exp(-v))
    else
        e = exp(v)
        return e / (1.0 + e)
    end
end

_logit(y) = log(y) - log1p(-y)
_merit(r) = hypot(r[1], r[2])

function _bubble_eval(cL, cutsL, p::_Model, u, v)
    isfinite(u) && isfinite(v) && -680.0 < u < 680.0 &&
        -36.0 < v < 36.0 || return nothing
    P = exp(u)
    y1 = _sigmoid(v)
    y = [y1, 1.0 - y1]
    rootsL = _roots(cL, P, cutsL)
    isempty(rootsL) && return nothing
    cV = _curve(cL.T, y, p)
    rootsV = _roots(cV, P, _partition(cV))
    isempty(rootsV) && return nothing
    rl, rv = rootsL[end], rootsV[1]
    # Prevent the trivial single-phase solution of the fugacity equations.
    rl.rho > rv.rho * (1.0 + 1.0e-5) || return nothing
    ll = _lnphi(cL.T, rl.rho, cL.x, p, rl.Z)
    lv = _lnphi(cL.T, rv.rho, y, p, rv.Z)
    all(isfinite, ll) && all(isfinite, lv) || return nothing
    residual = (log(cL.x[1]) + ll[1] - log(y[1]) - lv[1],
                log(cL.x[2]) + ll[2] - log(y[2]) - lv[2])
    all(isfinite, residual) || return nothing
    return (r=residual, P=P, y=y, liquid=rl, vapor=rv, u=u, v=v)
end

function _bubble_column(cL, cutsL, p, base, column)
    h = 1.0e-4
    for attempt in 1:6
        up = base.u + (column == 1 ? h : 0.0)
        um = base.u - (column == 1 ? h : 0.0)
        vp = base.v + (column == 2 ? h : 0.0)
        vm = base.v - (column == 2 ? h : 0.0)
        plus = _bubble_eval(cL, cutsL, p, up, vp)
        minus = _bubble_eval(cL, cutsL, p, um, vm)
        if plus !== nothing && minus !== nothing
            return ((plus.r[1] - minus.r[1]) / (2.0 * h),
                    (plus.r[2] - minus.r[2]) / (2.0 * h))
        elseif plus !== nothing
            return ((plus.r[1] - base.r[1]) / h,
                    (plus.r[2] - base.r[2]) / h)
        elseif minus !== nothing
            return ((base.r[1] - minus.r[1]) / h,
                    (base.r[2] - minus.r[2]) / h)
        end
        h *= 0.2
    end
    return nothing
end

function _ss_step(base)
    # Unnormalized vapor fractions x_i phi_i^L / phi_i^V.
    l1 = log(base.y[1]) + base.r[1]
    l2 = log(base.y[2]) + base.r[2]
    largest = max(l1, l2)
    logsum = largest + log(exp(l1 - largest) + exp(l2 - largest))
    return (logsum, l1 - l2 - base.v)
end

function _limited_step(du, dv)
    scale = max(1.0, abs(du) / 2.0, abs(dv) / 4.0)
    return du / scale, dv / scale
end

function _bubble_linesearch(cL, cutsL, p, base, du, dv)
    isfinite(du) && isfinite(dv) || return nothing
    du, dv = _limited_step(du, dv)
    initial = _merit(base.r)
    alpha = 1.0
    for iteration in 1:22
        candidate = _bubble_eval(cL, cutsL, p,
                                 base.u + alpha * du, base.v + alpha * dv)
        if candidate !== nothing &&
           _merit(candidate.r) < initial * (1.0 - 1.0e-4 * alpha)
            return candidate
        end
        alpha *= 0.5
    end
    return nothing
end

function _solve_bubble(cL, cutsL, p, u, v)
    base = _bubble_eval(cL, cutsL, p, u, v)
    base === nothing && return nothing
    for iteration in 1:80
        max(abs(base.r[1]), abs(base.r[2])) < 2.0e-9 && return base
        col1 = _bubble_column(cL, cutsL, p, base, 1)
        col2 = _bubble_column(cL, cutsL, p, base, 2)
        candidate = nothing
        if col1 !== nothing && col2 !== nothing
            a, cc = col1
            b, dd = col2
            determinant = a * dd - b * cc
            if isfinite(determinant) &&
               abs(determinant) > 1.0e-12 * max(1.0, abs(a * dd), abs(b * cc))
                du = (-dd * base.r[1] + b * base.r[2]) / determinant
                dv = (cc * base.r[1] - a * base.r[2]) / determinant
                candidate = _bubble_linesearch(cL, cutsL, p, base, du, dv)
            end
        end
        if candidate === nothing
            du, dv = _ss_step(base)
            candidate = _bubble_linesearch(cL, cutsL, p, base, du, dv)
        end
        candidate === nothing && return nothing
        base = candidate
    end
    return max(abs(base.r[1]), abs(base.r[2])) < 1.0e-7 ? base : nothing
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            pressure_residual_liquid=NaN, pressure_residual_vapor=NaN,
            fugacity_residual=[NaN, NaN], converged=false, message=message)
end

function _bubble_result(solution)
    P = solution.P
    rl, rv = solution.liquid, solution.vapor
    y = solution.y ./ sum(solution.y)
    residual = collect(solution.r)
    ok = P > 0.0 && rl.rho > rv.rho > 0.0 &&
         all(isfinite, (P, rl.rho, rv.rho)) &&
         all(isfinite, y) &&
         abs(rl.P - P) <= max(1.0e-7, 1.0e-9 * P) &&
         abs(rv.P - P) <= max(1.0e-7, 1.0e-9 * P) &&
         maximum(abs.(residual)) < 1.0e-7
    return (P_Pa=P, y_vapor=y,
            rho_liquid_mol_m3=rl.rho, rho_vapor_mol_m3=rv.rho,
            pressure_residual_liquid=(rl.P - P) / P,
            pressure_residual_vapor=(rv.P - P) / P,
            fugacity_residual=residual, converged=ok,
            message=ok ? "converged" : "equilibrium residual exceeds tolerance")
end

function _pressure_seed(T, p::_Model, i)
    pure = _component_model(p, i)
    saturation = _pure_saturation(T, pure)
    saturation !== nothing && return saturation.P
    # Parameter-only starting estimate when the pure component is supercritical.
    # This estimate is never used as a thermodynamic output.
    c = _curve(T, [1.0], pure)
    tc = p.epsilon[i] * (0.9 + 0.4 * p.m[i])
    pc = 0.3 * R * max(tc, 1.0) * 0.13 * c.rho_factor
    return max(1.0e-8, pc * exp(clamp(5.0 * (1.0 - tc / T), -600.0, 100.0)))
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point from pressure equality and both
component fugacity equalities. Endpoint compositions use pure saturation.
Failure, including absence of a distinct fluid equilibrium, returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    input = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                    masses=molar_mass_g_mol)
    length(input.x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    T, x, p = input.T, input.x, input.model
    if x[1] == 0.0 || x[2] == 0.0
        present = x[1] == 0.0 ? 2 : 1
        saturation = _pure_saturation(T, _component_model(p, present))
        saturation === nothing &&
            return _bubble_failure("no converged pure-component saturation at this temperature")
        return _bubble_result((P=saturation.P, y=copy(x),
                               liquid=saturation.liquid, vapor=saturation.vapor,
                               r=(0.0, 0.0)))
    end

    cL = _curve(T, x, p)
    cutsL = _partition(cL)
    cutsL === nothing &&
        return _bubble_failure("nonfinite liquid equation-of-state curve")
    seeds = [_pressure_seed(T, p, i) for i in 1:2]
    p0 = sum(x .* seeds)
    isfinite(p0) && p0 > 0.0 ||
        return _bubble_failure("unable to construct a finite initial pressure")
    y0 = clamp(x[1] * seeds[1] / p0, 1.0e-9, 1.0 - 1.0e-9)
    v0 = _logit(y0)
    factors = (1.0, 0.5, 2.0, 0.15, 4.0, 0.03, 8.0)
    for factor in factors
        solution = _solve_bubble(cL, cutsL, p, log(p0) + log(factor), v0)
        solution !== nothing && return _bubble_result(solution)
    end
    # Additional composition starts cover reversed volatility and strong
    # nonideality without using component identities or reference cases.
    for ystart in (0.98, 0.02, 0.75, 0.25)
        for factor in factors
            solution = _solve_bubble(cL, cutsL, p,
                                     log(p0) + log(factor), _logit(ystart))
            solution !== nothing && return _bubble_result(solution)
        end
    end
    return _bubble_failure("no distinct binary bubble equilibrium converged from the attempted starts")
end

end