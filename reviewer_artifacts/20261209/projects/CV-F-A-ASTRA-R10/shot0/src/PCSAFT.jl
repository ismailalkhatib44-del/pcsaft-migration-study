module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-10
const COMPLEX_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1. Index 1 corresponds to power zero.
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

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    w = Float64.(collect(v))
    all(isfinite, w) || throw(ArgumentError("$name must contain finite numbers"))
    return w
end

function _positive(value, name)
    v = Float64(value)
    (isfinite(v) && v > 0.0) ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive(T, "temperature")
    xx = _vector(x, "composition")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    (sx > 0.0 && abs(sx - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    for (v, label) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        length(v) == n || throw(DimensionMismatch("$label has incorrect length"))
        all(t -> t > 0.0, v) ||
            throw(ArgumentError("$label must be positive"))
    end
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be n by n"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            k = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    return temperature, xx, Parameters(mm, ss, ee, kk)
end

function _masses(molar_mass, n)
    mm = _vector(molar_mass, "molar_mass_g_mol")
    length(mm) == n || throw(DimensionMismatch("molar masses have incorrect length"))
    all(t -> t > 0.0, mm) ||
        throw(ArgumentError("molar masses must be positive"))
    return mm
end

# Internal composition is deliberately NOT normalized here. This allows
# unconstrained composition differentiation of the Helmholtz energy.
function _prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    mbar = sum(x[i] * p.m[i] for i in 1:n)
    M1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    M2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    M3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)

    q1 = M1 * M2 / (mbar * M3)
    q2 = M2^3 / (mbar * M3^2)
    scale = (pi / 6.0) * NUMBER_DENSITY_FACTOR * M3

    u = (mbar - 1.0) / mbar
    v = (mbar - 2.0) / mbar
    aa = [A0[i] + u * A1[i] + u * v * A2[i] for i in 1:7]
    bb = [B0[i] + u * B1[i] + u * v * B2[i] for i in 1:7]

    s1 = zero(T + x[1])
    s2 = zero(s1)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij_over_T = sqrt(p.epsilon[i] * p.epsilon[j]) *
                     (1.0 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 += weight * eij_over_T
        s2 += weight * eij_over_T^2
    end

    return (T=T, x=x, m=p.m, d=d, mbar=mbar, M2=M2, M3=M3,
            q1=q1, q2=q2, scale=scale, pref=R * T / scale,
            aa=aa, bb=bb, s1=s1, s2=s2)
end

# Returns a = Ares/(RT), and the TOTAL compressibility factor Z.
# The moment-ratio form is algebraically equivalent to Appendix A.6,
# but is regular at zero density.
function _az(c, eta)
    t = 1.0 - eta
    nA = 6.0 * eta / (pi * c.M3)
    zeta2 = eta * c.M2 / c.M3

    ahs = 3.0 * c.q1 * eta / t +
          c.q2 * eta / t^2 +
          (c.q2 - 1.0) * log1p(-eta)

    zhs = eta / t + 3.0 * c.q1 * eta / t^2 +
          c.q2 * (3.0 * eta^2 - eta^3) / t^3

    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.x)
        b = 1.5 * c.d[i] * zeta2
        cc = 0.5 * c.d[i]^2 * zeta2^2
        gm1 = eta / t + b / t^2 + cc / t^3
        g = 1.0 + gm1
        rhog = eta / t^2 + b / t^2 + 2.0 * b * eta / t^3 +
               2.0 * cc / t^3 + 3.0 * cc * eta / t^4
        weight = c.x[i] * (c.m[i] - 1.0)
        ahc -= weight * log1p(gm1)
        zhc -= weight * rhog / g
    end

    I1 = zero(eta + c.mbar)
    I2 = zero(I1)
    J1 = zero(I1)
    J2 = zero(I1)
    for j in 7:-1:1
        I1 = I1 * eta + c.aa[j]
        I2 = I2 * eta + c.bb[j]
        J1 = J1 * eta + j * c.aa[j]
        J2 = J2 * eta + j * c.bb[j]
    end

    f = (8.0 * eta - 2.0 * eta^2) / t^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
         2.0 * eta^4) / (t * (2.0 - eta))^2
    C1 = inv(1.0 + c.mbar * f + (1.0 - c.mbar) * g)
    df = (8.0 + 20.0 * eta - 4.0 * eta^2) / t^5
    dg = (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
         (t * (2.0 - eta))^3
    C2 = -C1^2 * (c.mbar * df + (1.0 - c.mbar) * dg)

    adisp = -2.0 * pi * nA * I1 * c.s1 -
            pi * nA * c.mbar * C1 * I2 * c.s2
    zdisp = -2.0 * pi * nA * J1 * c.s1 -
            pi * nA * c.mbar * (C1 * J2 + C2 * eta * I2) * c.s2

    return ahc + adisp, 1.0 + zhc + zdisp
end

_pressure(c, eta) = c.pref * eta * _az(c, eta)[2]

# Complex-step differentiation is subtraction-free. All operations in _az
# and _prepare are analytic on the physical real-density domain.
function _pressure_slope(c, eta)
    e = complex(eta, COMPLEX_STEP)
    z = _az(c, e)[2]
    q = e * z
    return c.pref * real(q), c.pref * imag(q) / COMPLEX_STEP
end

function _chemical(c, eta, p)
    a, z = _az(c, eta)
    x = c.x
    n = length(x)
    if n == 1
        return a, z, [a + z - 1.0]
    end

    rho = eta / c.scale
    gradient = zeros(n)
    for k in 1:n
        xc = ComplexF64.(x)
        xc[k] += complex(0.0, COMPLEX_STEP)
        cc = _prepare(c.T, xc, p)
        ac = _az(cc, rho * cc.scale)[1]
        gradient[k] = imag(ac) / COMPLEX_STEP
    end
    weighted = sum(x .* gradient)
    mu = a + z - 1.0 .+ gradient .- weighted
    return a, z, mu
end

function _bisect(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    (isfinite(flo) && isfinite(fhi) && signbit(flo) != signbit(fhi)) ||
        throw(ArgumentError("root is not bracketed"))
    for unused in 1:100
        mid = (lo + hi) / 2.0
        (mid == lo || mid == hi) && return mid
        fm = f(mid)
        isfinite(fm) || error("nonfinite value while refining a root")
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
        hi - lo <= 8.0 * eps(Float64) * max(abs(lo), abs(hi), 1.0e-12) &&
            return (lo + hi) / 2.0
    end
    return (lo + hi) / 2.0
end

function _golden_minimum(f, lo, hi)
    q = (sqrt(5.0) - 1.0) / 2.0
    a = hi - q * (hi - lo)
    b = lo + q * (hi - lo)
    fa, fb = f(a), f(b)
    for unused in 1:55
        if fa < fb
            hi, b, fb = b, a, fa
            a = hi - q * (hi - lo)
            fa = f(a)
        else
            lo, a, fa = a, b, fb
            b = lo + q * (hi - lo)
            fb = f(b)
        end
    end
    return fa < fb ? (a, fa) : (b, fb)
end

function _deduplicate_sorted(v)
    sort!(v)
    out = Float64[]
    for a in v
        if isempty(out) ||
           abs(a - out[end]) > 1.0e-10 * max(abs(a), abs(out[end]), 1.0e-6)
            push!(out, a)
        end
    end
    return out
end

# Locate spinodals before solving P(rho)=Ptarget. Refinement of sampled
# derivative minima also detects narrow near-critical negative-slope regions.
function _turning_points(c)
    grid = sort!(unique(vcat(
        collect(range(0.0, ETA_MAX; length=361)),
        10.0 .^ collect(range(-12.0, log10(0.03); length=50)))))
    slope(e) = _pressure_slope(c, e)[2]
    ds = [slope(e) for e in grid]
    turns = Float64[]

    for i in 1:(length(grid) - 1)
        a, b = ds[i], ds[i + 1]
        if isfinite(a) && isfinite(b)
            a == 0.0 && push!(turns, grid[i])
            if signbit(a) != signbit(b) && a != 0.0 && b != 0.0
                push!(turns, _bisect(slope, grid[i], grid[i + 1]))
            end
        end
    end

    for i in 2:(length(grid) - 1)
        for sense in (1.0, -1.0)
            left, center, right = sense .* (ds[i - 1], ds[i], ds[i + 1])
            if all(isfinite, (left, center, right)) &&
               center > 0.0 && center < left && center < right
                f(e) = sense * slope(e)
                e, value = _golden_minimum(f, grid[i - 1], grid[i + 1])
                if isfinite(value) && value < 0.0
                    push!(turns, _bisect(slope, grid[i - 1], e))
                    push!(turns, _bisect(slope, e, grid[i + 1]))
                end
            end
        end
    end
    return _deduplicate_sorted(turns)
end

function _eta_root(c, P, lo, hi)
    flo = _pressure(c, lo) - P
    fhi = _pressure(c, hi) - P
    (isfinite(flo) && isfinite(fhi)) || return nothing
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) == signbit(fhi) && return nothing

    eta = clamp(P / c.pref, lo, hi)
    (eta <= lo || eta >= hi) && (eta = (lo + hi) / 2.0)

    for unused in 1:100
        pressure, slope = _pressure_slope(c, eta)
        f = pressure - P
        isfinite(f) || return nothing
        abs(f) <= max(1.0e-7, 2.0e-11 * P) && return eta
        if signbit(f) == signbit(flo)
            lo, flo = eta, f
        else
            hi = eta
        end
        trial = eta - f / slope
        if !isfinite(trial) || !(lo < trial < hi)
            trial = (lo + hi) / 2.0
        end
        trial == eta && break
        eta = trial
    end
    abs(_pressure(c, eta) - P) <= max(1.0e-6, 1.0e-8 * P) ?
        eta : nothing
end

function _density_roots(c, P; turns=nothing)
    ts = turns === nothing ? _turning_points(c) : turns
    edges = vcat(0.0, ts, ETA_MAX)
    roots = Float64[]
    for i in 1:(length(edges) - 1)
        eta = _eta_root(c, P, edges[i], edges[i + 1])
        if eta !== nothing && 0.0 < eta < ETA_MAX
            pressure, slope = _pressure_slope(c, eta)
            if isfinite(slope) && slope > 0.0 &&
               abs(pressure - P) <= max(1.0e-5, 1.0e-8 * P)
                push!(roots, eta)
            end
        end
    end
    return _deduplicate_sorted(roots)
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), phi=fill(NaN, n),
            converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at fixed molar density. Z includes the ideal
contribution. Ares is the residual molar Helmholtz energy at the same T and
density as the ideal gas. Zero density is supported as an exact limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    c = _prepare(T, xx, p)
    eta = rho * c.scale
    0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the fluid domain"))
    a, z = _az(c, eta)
    pressure = rho * R * T * z
    ar = R * T * a
    ok = all(isfinite, (pressure, z, ar))
    return (P_Pa=pressure, Z=z, Ares_J_mol=ar, eta=eta,
            converged=ok,
            message=ok ? "EOS evaluated" : "nonfinite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

phase is "stable", "vapor", or "liquid". Vapor/liquid select the smallest/
largest mechanically stable density root. Stable selects the root with the
smallest molar Gibbs energy at the supplied composition.

Sres_J_mol_K follows the supplied public reference's same-T,density entropy
convention. Sres_TP_J_mol_K additionally supplies the same-T,P convention.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    masses = _masses(molar_mass_g_mol, length(xx))
    ph = String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _prepare(T, xx, p)
    roots = _density_roots(c, P)
    isempty(roots) &&
        return _state_failure(length(xx), "no mechanically stable density root found")

    eta = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        gibbs = [begin
            a, z = _az(c, e)
            z > 0.0 ? a + z - 1.0 - log(z) : Inf
        end for e in roots]
        roots[argmin(gibbs)]
    end

    rho = eta / c.scale
    a, z, mu = _chemical(c, eta, p)
    z > 0.0 || return _state_failure(length(xx), "nonpositive compressibility")

    ct = _prepare(complex(T, COMPLEX_STEP), xx, p)
    aT = imag(_az(ct, rho * ct.scale)[1]) / COMPLEX_STEP

    ar = R * T * a
    hr = R * T * (-T * aT + z - 1.0)
    sr = -R * (a + T * aT)
    sr_tp = sr + R * log(z)
    gr = R * T * (a + z - 1.0 - log(z))
    lnphi = mu .- log(z)
    ok = all(isfinite, (rho, z, ar, hr, sr, sr_tp, gr)) &&
         all(isfinite, lnphi)
    ok || return _state_failure(length(xx), "nonfinite thermodynamic result")

    return (rho_mol_m3=rho,
            rho_mass_kg_m3=rho * sum(xx .* masses) / 1000.0,
            Z=z, Ares_J_mol=ar, Hres_J_mol=hr,
            Sres_J_mol_K=sr, Sres_TP_J_mol_K=sr_tp,
            Gres_J_mol=gr, lnphi=lnphi, phi=exp.(lnphi),
            eta=eta, root_count=length(roots),
            pressure_residual_relative=abs(rho * R * T * z - P) / P,
            converged=true, message="density and thermodynamic properties converged")
end

# Compute both mole fractions directly so very lean components do not
# disappear through cancellation in 1-y.
function _binary_composition(q)
    if q >= 0.0
        t = exp(-q)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(q)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

# Coexistence is solved in log packing fractions and vapor log odds.
# Chemical potentials use log(rho*x) + mu_res, so negative initial liquid
# pressures do not require taking log(P) or log(Z).
function _coexist_values(w, cL, x, p, active)
    all(isfinite, w) || return nothing
    for j in 1:2
        log(1.0e-18) < w[j] < log(ETA_MAX) || return nothing
    end
    binary = length(active) == 2
    binary && abs(w[3]) >= 700.0 && return nothing

    etaL, etaV = exp(w[1]), exp(w[2])
    y = binary ? _binary_composition(w[3]) : copy(x)
    cV = _prepare(cL.T, y, p)
    rhoL, rhoV = etaL / cL.scale, etaV / cV.scale
    (isfinite(rhoL) && isfinite(rhoV) && rhoL > 0.0 && rhoV > 0.0) ||
        return nothing

    aL, zL, muL = _chemical(cL, etaL, p)
    aV, zV, muV = _chemical(cV, etaV, p)
    logratio = log(rhoL / rhoV)
    ratio = sqrt(rhoL / rhoV)
    residual = Float64[ratio * zL - zV / ratio]
    for i in active
        push!(residual, logratio + log(x[i]) - log(y[i]) + muL[i] - muV[i])
    end
    all(isfinite, residual) || return nothing

    return (residual=residual, rhoL=rhoL, rhoV=rhoV,
            etaL=etaL, etaV=etaV, y=y, cV=cV,
            pL=rhoL * R * cL.T * zL, pV=rhoV * R * cL.T * zV,
            zL=zL, zV=zV, muL=muL, muV=muV)
end

function _coexist_newton(w0, cL, x, p, active)
    w = copy(w0)
    value = _coexist_values(w, cL, x, p, active)
    value === nothing && return nothing
    value.rhoL > value.rhoV * 1.0001 || return nothing
    n = length(w)

    for unused in 1:90
        r = value.residual
        maximum(abs.(r)) < 1.0e-10 && return value
        objective = sum(abs2, r)
        J = Matrix{Float64}(undef, n, n)

        for j in 1:n
            h = 1.0e-5
            wp, wm = copy(w), copy(w)
            wp[j] += h
            wm[j] -= h
            vp = _coexist_values(wp, cL, x, p, active)
            vm = _coexist_values(wm, cL, x, p, active)
            if vp !== nothing && vm !== nothing
                J[:, j] = (vp.residual - vm.residual) / (2.0 * h)
            elseif vp !== nothing
                J[:, j] = (vp.residual - r) / h
            elseif vm !== nothing
                J[:, j] = (r - vm.residual) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing

        accepted = false
        for damping in (0.0, 1.0e-6, 1.0e-3, 0.1, 10.0)
            delta = try
                if damping == 0.0
                    -(J \ r)
                else
                    -((transpose(J) * J + damping * I) \ (transpose(J) * r))
                end
            catch
                fill(NaN, n)
            end
            all(isfinite, delta) || continue

            caps = (0.45, 1.0, 2.0)
            factor = max(1.0, maximum(abs(delta[j]) / caps[j] for j in 1:n))
            delta ./= factor
            step = 1.0
            for backtrack in 1:20
                trialw = w + step * delta
                trial = _coexist_values(trialw, cL, x, p, active)
                if trial !== nothing &&
                   trial.rhoL > trial.rhoV * 1.0001 &&
                   sum(abs2, trial.residual) < objective * (1.0 - 1.0e-4 * step)
                    w = trialw
                    value = trial
                    accepted = true
                    break
                end
                step *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return maximum(abs.(value.residual)) < 1.0e-9 ? value : nothing
end

function _accept_coexistence(v, cL, turnsL)
    v === nothing && return false
    P = (v.pL + v.pV) / 2.0
    (isfinite(P) && P > 0.0 && v.zL > 0.0 && v.zV > 0.0) || return false
    v.rhoL > v.rhoV * 1.0001 || return false
    abs(v.pL - v.pV) <= max(1.0e-3, 1.0e-7 * P) || return false
    maximum(abs.(v.residual[2:end])) < 1.0e-8 || return false
    _pressure_slope(cL, v.etaL)[2] > 0.0 || return false
    _pressure_slope(v.cV, v.etaV)[2] > 0.0 || return false

    # Exclude solutions on intermediate or inappropriate density branches.
    rootsL = _density_roots(cL, P; turns=turnsL)
    rootsV = _density_roots(v.cV, P)
    (isempty(rootsL) || isempty(rootsV)) && return false
    abs(last(rootsL) - v.etaL) <= 2.0e-6 * v.etaL || return false
    abs(first(rootsV) - v.etaV) <= 2.0e-6 * v.etaV || return false
    return true
end

function _bubble_failure(n, attempts)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, attempts=attempts,
            message="no distinct, mechanically stable vapor-liquid solution found")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve pressure equality and component chemical-potential equality for an
isothermal bubble point. Binary endpoints and pure-fluid saturation are
also supported. A failed search returns converged=false and NaN outputs.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    cL = _prepare(T, x, p)
    active = findall(t -> t > 0.0, x)
    binary = length(active) == 2
    turnsL = _turning_points(cL)

    # All initialization is generated from the supplied EOS parameters.
    # The low-pressure dense root is usually a good starting liquid.
    seed_pressure = max(1.0, 1.0e-4 * cL.pref)
    initial_roots = _density_roots(cL, seed_pressure; turns=turnsL)
    eta_seeds = Float64[]
    if !isempty(initial_roots) && last(initial_roots) > 0.08
        push!(eta_seeds, last(initial_roots))
    end
    if !isempty(turnsL)
        e = last(turnsL)
        push!(eta_seeds, min(0.95 * ETA_MAX, e + 0.035))
        push!(eta_seeds, min(0.95 * ETA_MAX, e + 0.09))
    end
    append!(eta_seeds, (0.40, 0.32, 0.48, 0.24, 0.56, 0.16))
    eta_seeds = unique(eta_seeds)

    attempts = 0
    for etaL in eta_seeds
        a, z, mu = _chemical(cL, etaL, p)
        all(isfinite, mu) || continue
        rhoL = etaL / cL.scale
        logf = [x[i] > 0.0 ? log(rhoL) + log(x[i]) + mu[i] : -Inf
                for i in eachindex(x)]
        fmax = maximum(logf)
        isfinite(fmax) || continue
        logv = fmax + log(sum(exp.(logf .- fmax)))
        q0 = binary ? clamp(logf[1] - logf[2], -600.0, 600.0) : 0.0
        y0 = binary ? _binary_composition(q0) : copy(x)
        cV0 = _prepare(T, y0, p)
        upper = min(0.20, 0.65 * etaL * cV0.scale / cL.scale)
        upper > 1.0e-17 || continue
        etaV0 = exp(clamp(logv + log(cV0.scale),
                         log(1.0e-16), log(upper)))

        for vapor_factor in (1.0, 0.35, 2.0)
            etaV = clamp(etaV0 * vapor_factor, 1.0e-16, upper)
            w = binary ? [log(etaL), log(etaV), q0] :
                         [log(etaL), log(etaV)]
            attempts += 1
            result = _coexist_newton(w, cL, x, p, active)
            if _accept_coexistence(result, cL, turnsL)
                v = result
                P = (v.pL + v.pV) / 2.0
                return (P_Pa=P, y_vapor=v.y ./ sum(v.y),
                        rho_liquid_mol_m3=v.rhoL,
                        rho_vapor_mol_m3=v.rhoV,
                        x_liquid=copy(x),
                        lnphi_liquid=v.muL .- log(v.zL),
                        lnphi_vapor=v.muV .- log(v.zV),
                        pressure_residual_relative=abs(v.pL - v.pV) / P,
                        chemical_potential_residual=v.residual[2:end],
                        converged=true, attempts=attempts,
                        message="distinct vapor-liquid phases converged")
            end
        end
    end
    return _bubble_failure(length(x), attempts)
end

end