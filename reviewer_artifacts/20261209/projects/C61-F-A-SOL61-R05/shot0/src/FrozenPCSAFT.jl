module FrozenPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_CONVERSION = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-8
const CS_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1; increasing polynomial degree.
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

function _positive_scalar(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    z = Float64(value)
    isfinite(z) && z > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return z
end

function _vector(value, label)
    value isa AbstractVector ||
        throw(ArgumentError("$label must be a vector"))
    all(z -> z isa Real, value) ||
        throw(ArgumentError("$label must contain real numbers"))
    z = Float64.(value)
    all(isfinite, z) ||
        throw(ArgumentError("$label must contain finite numbers"))
    return z
end

function _inputs(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    all(z -> z >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("all parameter vectors must match x"))
    all(z -> z > 0.0, mm) &&
    all(z -> z > 0.0, ss) &&
    all(z -> z > 0.0, ee) ||
        throw(ArgumentError("m, sigma_A, and epsilon_K must be positive"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions n by n"))
    all(z -> z isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Float64.(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            z = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = z
            kk[j, i] = z
        end
    end
    return xx, (m=mm, sigma=ss, epsilon=ee, kij=kk)
end

function _masses(masses, n)
    mass = _vector(masses, "molar_mass_g_mol")
    length(mass) == n ||
        throw(ArgumentError("molar masses must match x"))
    all(z -> z > 0.0, mass) ||
        throw(ArgumentError("molar masses must be positive"))
    return mass
end

function _poly(c, z)
    value = c[end]
    for i in (length(c) - 1):-1:1
        value = value * z + c[i]
    end
    return value
end

# This kernel deliberately accepts unconstrained complex compositions.
# Their derivatives are taken at fixed total molar density, without
# renormalizing x, as required by the residual chemical-potential identity.
function _prepare(T, x, p)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    s = [sum(x[i] * p.m[i] * d[i]^j for i in 1:n) for j in 0:3]
    mb = s[1]
    f1 = (mb - 1.0) / mb
    f2 = f1 * (mb - 2.0) / mb
    a = [A0[i] + f1 * A1[i] + f2 * A2[i] for i in 1:7]
    b = [B0[i] + f1 * B1[i] + f2 * B2[i] for i in 1:7]
    da = [i * a[i] for i in 1:7]
    db = [i * b[i] for i in 1:7]
    mix1 = zero(T + mb)
    mix2 = zero(T + mb)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) *
              (1.0 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        mix1 += weight * eij
        mix2 += weight * eij^2
    end
    v = (pi / 6.0) * NUMBER_CONVERSION * s[4]
    return (x=x, m=p.m, d=d, s=s, mb=mb, a=a, b=b,
            da=da, db=db, mix1=mix1, mix2=mix2, v=v)
end

# a = Ares/(N k T) = Ares_molar/(R T); z includes ideal gas.
# Ratios of density moments have been simplified before evaluation.
# This removes the removable singularity at zero density in A.6.
function _at(rho, q)
    eta = rho * q.v
    u = 1.0 - eta
    zeta2 = (pi / 6.0) * NUMBER_CONVERSION * rho * q.s[3]
    shape1 = 3.0 * q.s[2] * q.s[3] / (q.s[1] * q.s[4])
    shape2 = q.s[3]^3 / (q.s[1] * q.s[4]^2)

    ahs = shape1 * eta / u + shape2 * eta / u^2 +
          (shape2 - 1.0) * log1p(-eta)
    zhs = eta / u + shape1 * eta / u^2 +
          shape2 * eta^2 * (3.0 - eta) / u^3

    ahc = q.mb * ahs
    zhc = q.mb * zhs
    for i in eachindex(q.x)
        h = q.d[i] / 2.0
        g = 1.0 / u + 3.0 * h * zeta2 / u^2 +
            2.0 * h^2 * zeta2^2 / u^3
        rho_dg = eta / u^2 +
            h * (3.0 * zeta2 / u^2 + 6.0 * zeta2 * eta / u^3) +
            h^2 * (4.0 * zeta2^2 / u^3 +
                    6.0 * zeta2^2 * eta / u^4)
        chainweight = q.x[i] * (q.m[i] - 1.0)
        ahc -= chainweight * log(g)
        zhc -= chainweight * rho_dg / g
    end

    f = (8.0 * eta - 2.0 * eta^2) / u^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
         2.0 * eta^4) / (u * (2.0 - eta))^2
    c1 = 1.0 / (1.0 + q.mb * f + (1.0 - q.mb) * g)
    c2 = -c1^2 *
        (q.mb * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
         (1.0 - q.mb) *
         (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
         (u * (2.0 - eta))^3)

    i1 = _poly(q.a, eta)
    i2 = _poly(q.b, eta)
    di1 = _poly(q.da, eta)  # d(eta I1)/deta
    di2 = _poly(q.db, eta)  # d(eta I2)/deta
    number_density = rho * NUMBER_CONVERSION
    adisp = -2.0 * pi * number_density * i1 * q.mix1 -
            pi * number_density * q.mb * c1 * i2 * q.mix2
    zdisp = -2.0 * pi * number_density * di1 * q.mix1 -
            pi * number_density * q.mb *
            (c1 * di2 + c2 * eta * i2) * q.mix2
    return (a=ahc + adisp, z=1.0 + zhc + zdisp, eta=eta)
end

function _chemical(T, rho, x, p, q=_prepare(T, x, p))
    state = _at(rho, q)
    dx = Vector{Float64}(undef, length(x))
    for k in eachindex(x)
        xc = ComplexF64.(x)
        xc[k] += im * CS_STEP
        dx[k] = imag(_at(rho, _prepare(T, xc, p)).a) / CS_STEP
    end
    common = state.a + state.z - 1.0 - dot(x, dx)
    mu = [common + dx[k] for k in eachindex(x)]
    return (a=state.a, z=state.z, eta=state.eta, mu=mu)
end

function _pressure_eta(eta, T, q)
    rho = eta / q.v
    return R * T * rho * _at(rho, q).z
end

function _dp_eta(eta, T, q)
    return imag(_pressure_eta(complex(eta, CS_STEP), T, q)) / CS_STEP
end

function _bisect(f, lo, hi, flo, fhi, ftol)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) || return NaN
    for iteration in 1:180
        mid = lo + (hi - lo) / 2.0
        fm = f(mid)
        isfinite(fm) || return NaN
        if abs(fm) <= ftol ||
           hi - lo <= 2.0e-13 * max(abs(mid), 1.0e-300) ||
           mid == lo || mid == hi
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end
    return lo + (hi - lo) / 2.0
end

# Locate pressure roots, including roots separated by narrow extrema.
# Extrema split the pressure curve into additional bracketing intervals.
# Only mechanically stable positive-density roots are returned.
function _roots(T, P, q)
    top = ETA_MAX * (1.0 - 1.0e-8)
    grid = collect(range(0.0, stop=top, length=481))
    append!(grid, exp.(range(log(1.0e-14), stop=log(0.1), length=100)))
    ideal_eta = P * q.v / (R * T)
    if isfinite(ideal_eta) && ideal_eta > 0.0
        for factor in (0.01, 0.1, 0.5, 1.0, 2.0, 10.0, 100.0)
            e = factor * ideal_eta
            if isfinite(e) && 0.0 < e < top
                push!(grid, e)
            end
        end
    end
    sort!(grid)
    unique!(grid)
    slopes = [_dp_eta(e, T, q) for e in grid]
    extrema = Float64[]
    for k in 1:(length(grid) - 1)
        dl, dh = slopes[k], slopes[k + 1]
        if isfinite(dl) && isfinite(dh)
            if dl == 0.0
                push!(extrema, grid[k])
            elseif signbit(dl) != signbit(dh)
                e = _bisect(z -> _dp_eta(z, T, q),
                            grid[k], grid[k + 1], dl, dh, 0.0)
                isfinite(e) && push!(extrema, e)
            end
        end
    end
    append!(grid, extrema)
    sort!(grid)
    unique!(grid)
    residual(e) = _pressure_eta(e, T, q) - P
    values = [residual(e) for e in grid]
    found = Float64[]
    tolerance = max(1.0e-11 * P, 8.0 * eps(P))
    for k in eachindex(grid)
        if isfinite(values[k]) && values[k] == 0.0 && grid[k] > 0.0
            push!(found, grid[k])
        end
    end
    for k in 1:(length(grid) - 1)
        fl, fh = values[k], values[k + 1]
        if isfinite(fl) && isfinite(fh) &&
           signbit(fl) != signbit(fh)
            e = _bisect(residual, grid[k], grid[k + 1], fl, fh, tolerance)
            isfinite(e) && e > 0.0 && push!(found, e)
        end
    end
    sort!(found)
    densities = Float64[]
    previous = -1.0
    for e in found
        derivative = _dp_eta(e, T, q)
        if isfinite(derivative) && derivative > 0.0 &&
           (previous < 0.0 ||
            abs(e - previous) > 1.0e-7 * max(e, previous, 1.0e-300))
            push!(densities, e / q.v)
            previous = e
        end
    end
    return densities
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT at fixed molar density. Zero density returns the
ideal-gas limit. Negative EOS pressures are permitted at fixed density;
they do not assert that the state is mechanically stable.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive_scalar(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    q = _prepare(T, xx, p)
    eta = rho * q.v
    isfinite(eta) && eta < ETA_MAX ||
        throw(ArgumentError("density exceeds the admissible packing fraction"))
    z = _at(rho, q)
    P = R * T * rho * z.z
    A = R * T * z.a
    ok = isfinite(P) && isfinite(z.z) && isfinite(A)
    return (P_Pa=P, Z=z.z, Ares_J_mol=A, converged=ok)
end

function _failed_state(n, message)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, lnphi=fill(NaN, n),
            pressure_residual=NaN, converged=false, message=message)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable density root. "vapor" selects the lowest
density; "liquid" selects the highest; "stable" minimizes molar Gibbs
energy among homogeneous roots at this composition.

Sres_J_mol_K uses the fixed-density residual convention of the supplied
public table. Sres_TP_J_mol_K additionally includes R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive_scalar(T_K, "T_K")
    P = _positive_scalar(P_Pa, "P_Pa")
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    branch = lowercase(String(phase))
    branch in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    q = _prepare(T, xx, p)
    roots = _roots(T, P, q)
    isempty(roots) &&
        return _failed_state(length(xx), "No mechanically stable density root found")
    if branch == "vapor"
        rho = first(roots)
    elseif branch == "liquid"
        rho = last(roots)
    else
        gibbs = [begin
            st = _at(r, q)
            st.z > 0.0 ? st.a + st.z - 1.0 - log(st.z) : Inf
        end for r in roots]
        rho = roots[argmin(gibbs)]
    end
    st = _chemical(T, rho, xx, p, q)
    st.z > 0.0 ||
        return _failed_state(length(xx), "Selected root has nonpositive Z")
    aT = imag(_at(rho, _prepare(complex(T, CS_STEP), xx, p)).a) / CS_STEP
    A = R * T * st.a
    H = R * T * (-T * aT + st.z - 1.0)
    S = R * (-T * aT - st.a)
    STP = S + R * log(st.z)
    lnphi = st.mu .- log(st.z)
    calcP = R * T * rho * st.z
    pressure_residual = (calcP - P) / P
    ok = all(isfinite, (rho, st.z, A, H, S, STP)) &&
         all(isfinite, lnphi) &&
         abs(calcP - P) <= max(1.0e-5, 2.0e-8 * P)
    ok || return _failed_state(length(xx), "State calculation failed its residual check")
    return (rho_mol_m3=rho, rho_kg_m3=rho * dot(xx, masses) / 1000.0,
            Z=st.z, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=S, Sres_TP_J_mol_K=STP,
            lnphi=lnphi, pressure_residual=pressure_residual,
            converged=true, message="converged")
end

# A logistic pair evaluated without subtracting a number close to one.
function _vapor_composition(w)
    if w >= 0.0
        e = exp(-w)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(w)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

# Solve pressure equality and equality of component chemical potentials
# directly in log densities and vapor log odds. The ideal contribution
# is log(rho*x_i); no logarithm of a possibly negative trial pressure
# enters these equations.
function _coexist_residual(u, T, x, p, qL, scale)
    n = length(x)
    length(u) == n + 1 || return nothing
    all(isfinite, u) || return nothing
    abs(u[1]) < 700.0 && abs(u[2]) < 700.0 || return nothing
    rL, rV = exp(u[1]), exp(u[2])
    rL > 1.0001 * rV || return nothing
    y = n == 1 ? [1.0] : _vapor_composition(u[3])
    all(z -> z > 0.0 && isfinite(z), y) || return nothing
    qV = n == 1 ? qL : _prepare(T, y, p)
    etaL, etaV = rL * qL.v, rV * qV.v
    0.0 < etaL < ETA_MAX && 0.0 < etaV < ETA_MAX || return nothing
    L = _chemical(T, rL, x, p, qL)
    V = _chemical(T, rV, y, p, qV)
    PL, PV = R * T * rL * L.z, R * T * rV * V.z
    f = Vector{Float64}(undef, n + 1)
    f[1] = 10.0 * (PL - PV) / scale
    for i in 1:n
        f[i + 1] = log(x[i]) + u[1] + L.mu[i] -
                   log(y[i]) - u[2] - V.mu[i]
    end
    return all(isfinite, f) ? f : nothing
end

# Damped Newton with regularized least-squares fallbacks.
# Differencing is used only for the nonlinear solver Jacobian;
# thermodynamic first derivatives are complex-step derivatives.
function _newton(f, initial)
    u = copy(initial)
    residual = f(u)
    residual === nothing && return nothing
    n = length(u)
    for iteration in 1:100
        norm(residual, Inf) < 1.0e-9 && return u
        J = Matrix{Float64}(undef, n, n)
        for j in 1:n
            h = 1.0e-5 * max(1.0, abs(u[j]))
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            fp, fm = f(up), f(um)
            if fp !== nothing && fm !== nothing
                J[:, j] = (fp - fm) / (2.0 * h)
            elseif fp !== nothing
                J[:, j] = (fp - residual) / h
            elseif fm !== nothing
                J[:, j] = (residual - fm) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        oldnorm = norm(residual)
        accepted = false
        for lambda in (0.0, 1.0e-6, 1.0e-3, 0.1, 10.0)
            step = zeros(n)
            try
                if lambda == 0.0
                    step = -(J \ residual)
                else
                    B = transpose(J) * J
                    for j in 1:n
                        B[j, j] += lambda
                    end
                    step = -(B \ (transpose(J) * residual))
                end
            catch
                continue
            end
            all(isfinite, step) || continue
            magnitude = max(abs(step[1]), abs(step[2]))
            if n == 3
                magnitude = max(magnitude, abs(step[3]) / 3.0)
            end
            step ./= max(1.0, magnitude)
            alpha = 1.0
            for backtrack in 1:25
                trial = u + alpha * step
                ft = f(trial)
                if ft !== nothing && norm(ft) < oldnorm
                    u = trial
                    residual = ft
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return norm(residual, Inf) < 1.0e-9 ? u : nothing
end

function _seed(T, rL, x, p, qL)
    L = _chemical(T, rL, x, p, qL)
    all(isfinite, L.mu) || return nothing
    lw = [log(x[i]) + L.mu[i] for i in eachindex(x)]
    largest = maximum(lw)
    weights = exp.(lw .- largest)
    sw = sum(weights)
    sw > 0.0 && isfinite(sw) || return nothing
    y = weights ./ sw
    if length(x) == 2
        y1 = clamp(y[1], 1.0e-10, 1.0 - 1.0e-10)
        y = [y1, 1.0 - y1]
    end
    qV = _prepare(T, y, p)
    logrv = log(rL) + largest + log(sw)
    logrv = min(logrv, log(0.35 * rL), log(0.18 / qV.v))
    logrv = max(logrv, log(rL) - 25.0)
    if length(x) == 1
        return [log(rL), logrv]
    else
        return [log(rL), logrv, log(y[1]) - log(y[2])]
    end
end

function _accept_coexistence(u, T, x, p, qL, scale)
    u === nothing && return nothing
    f = _coexist_residual(u, T, x, p, qL, scale)
    f !== nothing && norm(f, Inf) < 2.0e-9 || return nothing
    rL, rV = exp(u[1]), exp(u[2])
    rL > 1.001 * rV || return nothing
    y = length(x) == 1 ? [1.0] : _vapor_composition(u[3])
    qV = _prepare(T, y, p)
    L, V = _at(rL, qL), _at(rV, qV)
    PL, PV = R * T * rL * L.z, R * T * rV * V.z
    P = (PL + PV) / 2.0
    isfinite(P) && P > 0.0 && PL > 0.0 && PV > 0.0 || return nothing
    abs(PL - PV) <= 2.0e-7 * P || return nothing
    _dp_eta(L.eta, T, qL) > 0.0 &&
    _dp_eta(V.eta, T, qV) > 0.0 || return nothing

    # Exclude intermediate roots and the trivial homogeneous solution.
    liquid_roots = _roots(T, P, qL)
    vapor_roots = _roots(T, P, qV)
    isempty(liquid_roots) && return nothing
    isempty(vapor_roots) && return nothing
    abs(rL - last(liquid_roots)) <= 2.0e-5 * rL || return nothing
    abs(rV - first(vapor_roots)) <= 2.0e-5 * rV || return nothing
    return (P=P, y=y ./ sum(y), rL=rL, rV=rV)
end

function _coexistence(T, x, p)
    qL = _prepare(T, x, p)
    scale = R * T / qL.v
    isfinite(scale) && scale > 0.0 || return nothing
    residual(u) = _coexist_residual(u, T, x, p, qL, scale)

    # Liquid-root seeds, with an ideal-vapor chemical-potential estimate.
    for fraction in (1.0e-4, 0.003, 0.02, 0.07, 0.15, 0.30)
        roots = _roots(T, fraction * scale, qL)
        isempty(roots) && continue
        rL = last(roots)
        rL * qL.v > 0.16 || continue
        initial = _seed(T, rL, x, p, qL)
        initial === nothing && continue
        solution = _accept_coexistence(
            _newton(residual, initial), T, x, p, qL, scale)
        solution !== nothing && return solution
    end

    # Additional density seeds cover liquid branches absent at low pressure.
    for etaL in (0.28, 0.36, 0.44, 0.52, 0.60)
        rL = etaL / qL.v
        initial = _seed(T, rL, x, p, qL)
        initial === nothing && continue
        solution = _accept_coexistence(
            _newton(residual, initial), T, x, p, qL, scale)
        solution !== nothing && return solution

        y = length(x) == 1 ? [1.0] : _vapor_composition(initial[3])
        qV = _prepare(T, y, p)
        for etaV in (0.002, 0.02, 0.08)
            trial = copy(initial)
            trial[2] = log(min(etaV / qV.v, 0.45 * rL))
            solution = _accept_coexistence(
                _newton(residual, trial), T, x, p, qL, scale)
            solution !== nothing && return solution
        end
        if length(x) == 2
            for y1 in (0.05, 0.50, 0.95)
                yy = [y1, 1.0 - y1]
                qq = _prepare(T, yy, p)
                trial = [log(rL), log(min(0.02 / qq.v, 0.35 * rL)),
                         log(y1) - log(1.0 - y1)]
                solution = _accept_coexistence(
                    _newton(residual, trial), T, x, p, qL, scale)
                solution !== nothing && return solution
            end
        end
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point with explicit parameters. Interior
compositions solve pressure and component chemical-potential equality.
Endpoints reduce to pure-fluid saturation. Failure to resolve distinct
stable phases returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive_scalar(T_K, "T_K")
    x, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, length(x))
    active = findall(z -> z > 0.0, x)
    if length(active) == 1
        k = active[1]
        pp = (m=[p.m[k]], sigma=[p.sigma[k]], epsilon=[p.epsilon[k]],
              kij=zeros(1, 1))
        result = _coexistence(T, [1.0], pp)
        y = zeros(2)
        y[k] = 1.0
    else
        result = _coexistence(T, x, p)
        y = result === nothing ? copy(x) : result.y
    end
    if result === nothing
        return (P_Pa=NaN, y_vapor=y, rho_liquid_mol_m3=NaN,
                rho_vapor_mol_m3=NaN, converged=false,
                message="No distinct mechanically stable bubble point resolved")
    end
    return (P_Pa=result.P, y_vapor=y ./ sum(y),
            rho_liquid_mol_m3=result.rL, rho_vapor_mol_m3=result.rV,
            converged=true, message="converged")
end

end