module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const A3_PER_M3 = 1.0e30

const A0 = [
    0.9105631445, 0.6361281449, 2.6861347891,
   -26.547362491, 97.759208784, -159.59154087,
    91.297774084
]
const A1 = [
   -0.3084016918, 0.1860531159, -2.5030047259,
    21.419793629, -65.255885330, 83.318680481,
   -33.746922930
]
const A2 = [
   -0.0906148351, 0.4527842806, 0.5962700728,
   -1.7241829131, -4.1302112531, 13.776631870,
   -8.6728470368
]
const B0 = [
    0.7240946941, 2.2382791861, -4.0025849485,
   -21.003576815, 26.855641363, 206.55133841,
   -355.60235612
]
const B1 = [
   -0.5755498075, 0.6995095521, 3.8925673390,
   -17.215471648, 192.67226447, -161.82646165,
   -165.20769346
]
const B2 = [
    0.0976883116, -0.2557574982, -9.1558561530,
    20.642075974, -38.804430052, 93.626774077,
   -29.666905585
]

struct Dual
    v::Float64
    d::Float64
end

Dual(x::Real, d::Real) = Dual(Float64(x), Float64(d))
Base.zero(::Type{Dual}) = Dual(0.0, 0.0)
Base.one(::Type{Dual}) = Dual(1.0, 0.0)

Base.:+(a::Dual, b::Dual) = Dual(a.v + b.v, a.d + b.d)
Base.:+(a::Dual, b::Real) = Dual(a.v + Float64(b), a.d)
Base.:+(a::Real, b::Dual) = Dual(Float64(a) + b.v, b.d)

Base.:-(a::Dual, b::Dual) = Dual(a.v - b.v, a.d - b.d)
Base.:-(a::Dual, b::Real) = Dual(a.v - Float64(b), a.d)
Base.:-(a::Real, b::Dual) = Dual(Float64(a) - b.v, -b.d)
Base.:-(a::Dual) = Dual(-a.v, -a.d)

Base.:*(a::Dual, b::Dual) = Dual(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::Dual, b::Real) = Dual(a.v * Float64(b), a.d * Float64(b))
Base.:*(a::Real, b::Dual) = Dual(Float64(a) * b.v, Float64(a) * b.d)

Base.inv(a::Dual) = Dual(1.0 / a.v, -a.d / a.v^2)
Base.:/(a::Dual, b::Dual) = a * inv(b)
Base.:/(a::Dual, b::Real) = Dual(a.v / Float64(b), a.d / Float64(b))
Base.:/(a::Real, b::Dual) = Float64(a) * inv(b)

function Base.:^(a::Dual, n::Integer)
    n == 0 && return Dual(1.0, 0.0)
    Dual(a.v^n, n * a.v^(n - 1) * a.d)
end

Base.exp(a::Dual) = begin
    e = exp(a.v)
    Dual(e, e * a.d)
end

Base.log(a::Dual) = Dual(log(a.v), a.d / a.v)

Base.sqrt(a::Dual) = begin
    s = sqrt(a.v)
    Dual(s, a.d / (2.0 * s))
end

function _prepare(T, x, m, sigma, epsilon, kij; M=nothing, P=nothing, rho=nothing)
    T isa Real || throw(ArgumentError("temperature must be a real scalar"))
    Tf = Float64(T)
    isfinite(Tf) && Tf > 0.0 ||
        throw(ArgumentError("temperature must be positive and finite"))

    xf = Float64.(collect(x))
    mf = Float64.(collect(m))
    sf = Float64.(collect(sigma))
    ef = Float64.(collect(epsilon))

    n = length(xf)
    n == 1 || n == 2 ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(mf) == n || throw(ArgumentError("m has the wrong length"))
    length(sf) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ef) == n || throw(ArgumentError("epsilon_K has the wrong length"))

    all(isfinite, xf) || throw(ArgumentError("composition must be finite"))
    any(v -> v < 0.0, xf) &&
        throw(ArgumentError("composition cannot be negative"))

    sx = sum(xf)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    xf ./= sx

    all(isfinite, mf) && all(>(0.0), mf) ||
        throw(ArgumentError("segment numbers must be positive and finite"))
    all(isfinite, sf) && all(>(0.0), sf) ||
        throw(ArgumentError("segment diameters must be positive and finite"))
    all(isfinite, ef) && all(>(0.0), ef) ||
        throw(ArgumentError("epsilon_K values must be positive and finite"))

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    K = Float64.(kij)
    size(K) == (n, n) || throw(ArgumentError("kij must be n by n"))
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))

    for i in 1:n
        abs(K[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij diagonal entries must be zero"))
        for j in i+1:n
            abs(K[i, j] - K[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    Mf = nothing
    if M !== nothing
        Mf = Float64.(collect(M))
        length(Mf) == n ||
            throw(ArgumentError("molar_mass_g_mol has the wrong length"))
        all(isfinite, Mf) && all(>(0.0), Mf) ||
            throw(ArgumentError("molar masses must be positive and finite"))
    end

    if P !== nothing
        Pf = Float64(P)
        isfinite(Pf) && Pf > 0.0 ||
            throw(ArgumentError("pressure must be positive and finite"))
    end

    if rho !== nothing
        rf = Float64(rho)
        isfinite(rf) && rf > 0.0 ||
            throw(ArgumentError("molar density must be positive and finite"))
    end

    (T=Tf, x=xf, m=mf, sigma=sf, epsilon=ef, kij=K, M=Mf)
end

function _diameters(T, sigma, epsilon)
    [
        sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        for i in eachindex(sigma)
    ]
end

function _gij(di, dj, z2, z3)
    q = 1.0 - z3
    a = di * dj / (di + dj)
    1.0 / q + 3.0 * a * z2 / q^2 + 2.0 * a^2 * z2^2 / q^3
end

function _rho_from_eta(eta, x, m, d)
    s = sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    rho_number = 6.0 * eta / (pi * s)
    rho_number * A3_PER_M3 / NA
end

function _coef(mbar, i, first)
    if first
        A0[i] +
        (mbar - 1.0) / mbar * A1[i] +
        (mbar - 1.0) / mbar * (mbar - 2.0) / mbar * A2[i]
    else
        B0[i] +
        (mbar - 1.0) / mbar * B1[i] +
        (mbar - 1.0) / mbar * (mbar - 2.0) / mbar * B2[i]
    end
end

function _raw_ares(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    d = Any[
        sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        for i in 1:n
    ]

    rho_number = rho * NA / A3_PER_M3
    z = Any[0.0, 0.0, 0.0, 0.0]

    for k in 0:3
        z[k + 1] = pi / 6.0 * rho_number *
                   sum(x[i] * m[i] * d[i]^k for i in 1:n)
    end

    z0, z1, z2, z3 = z
    q = 1.0 - z3

    ahs = (
        3.0 * z1 * z2 / q +
        z2^3 / (z3 * q^2) +
        (z2^3 / z3^2 - z0) * log(q)
    ) / z0

    mbar = sum(x[i] * m[i] for i in 1:n)
    ach = mbar * ahs

    for i in 1:n
        ach -= x[i] * (m[i] - 1.0) *
               log(_gij(d[i], d[i], z2, z3))
    end

    cden = 1.0 +
           mbar * (8.0 * z3 - 2.0 * z3^2) / q^4 +
           (1.0 - mbar) *
           (20.0 * z3 - 27.0 * z3^2 + 12.0 * z3^3 - 2.0 * z3^4) /
           ((1.0 - z3) * (2.0 - z3))^2
    c1 = 1.0 / cden

    I1 = 0.0
    I2 = 0.0

    for j in 0:6
        I1 += _coef(mbar, j + 1, true) * z3^j
        I2 += _coef(mbar, j + 1, false) * z3^j
    end

    s1 = 0.0
    s2 = 0.0

    for i in 1:n
        for j in 1:n
            sij = 0.5 * (sigma[i] + sigma[j])
            eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            w = x[i] * x[j] * m[i] * m[j]

            s1 += w * (eij / T) * sij^3
            s2 += w * (eij / T)^2 * sij^3
        end
    end

    adisp = -2.0 * pi * rho_number * I1 * s1 -
            pi * rho_number * mbar * c1 * I2 * s2

    ach + adisp
end

function _core(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    d = _diameters(T, sigma, epsilon)
    rho_number = rho * NA / A3_PER_M3

    z = zeros(Float64, 4)

    for k in 0:3
        z[k + 1] = pi / 6.0 * rho_number *
                   sum(x[i] * m[i] * d[i]^k for i in 1:n)
    end

    z0, z1, z2, z3 = z
    q = 1.0 - z3
    mbar = sum(x[i] * m[i] for i in 1:n)

    zhs = z3 / q +
          3.0 * z1 * z2 / (z0 * q^2) +
          (3.0 * z2^3 - z3 * z2^3) / (z0 * q^3)

    gij = zeros(Float64, n, n)
    rho_dg = zeros(Float64, n, n)

    for i in 1:n
        for j in 1:n
            di, dj = d[i], d[j]
            a = di * dj / (di + dj)

            gij[i, j] = _gij(di, dj, z2, z3)

            rho_dg[i, j] =
                z3 / q^2 +
                3.0 * a * (z2 / q^2 + 2.0 * z2 * z3 / q^3) +
                2.0 * a^2 * (
                    2.0 * z2^2 / q^3 +
                    3.0 * z2^2 * z3 / q^4
                )
        end
    end

    zhc = mbar * zhs

    for i in 1:n
        zhc -= x[i] * (m[i] - 1.0) * rho_dg[i, i] / gij[i, i]
    end

    cden = 1.0 +
           mbar * (8.0 * z3 - 2.0 * z3^2) / q^4 +
           (1.0 - mbar) *
           (20.0 * z3 - 27.0 * z3^2 + 12.0 * z3^3 - 2.0 * z3^4) /
           ((1.0 - z3) * (2.0 - z3))^2
    c1 = 1.0 / cden

    c2 = -c1^2 * (
        mbar * (-4.0 * z3^2 + 20.0 * z3 + 8.0) / (1.0 - z3)^5 +
        (1.0 - mbar) *
        (2.0 * z3^3 + 12.0 * z3^2 - 48.0 * z3 + 40.0) /
        ((1.0 - z3) * (2.0 - z3))^3
    )

    I1 = zeros(Float64, 7)
    I2 = zeros(Float64, 7)

    for j in 0:6
        I1[j + 1] = _coef(mbar, j + 1, true) * z3^j
        I2[j + 1] = _coef(mbar, j + 1, false) * z3^j
    end

    dI1 = sum((j - 1) * I1[j] for j in 2:7)
    dI2 = sum((j - 1) * I2[j] for j in 2:7)

    etaI1_deriv = sum(I1) + dI1
    etaI2_deriv = sum(I2) + dI2

    s1 = 0.0
    s2 = 0.0

    for i in 1:n
        for j in 1:n
            sij = 0.5 * (sigma[i] + sigma[j])
            eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            w = x[i] * x[j] * m[i] * m[j]

            s1 += w * (eij / T) * sij^3
            s2 += w * (eij / T)^2 * sij^3
        end
    end

    zdisp = -2.0 * pi * rho_number * etaI1_deriv * s1 -
            pi * rho_number * mbar *
            (c1 * etaI2_deriv + c2 * z3 * sum(I2)) * s2

    ares = _raw_ares(T, rho, x, m, sigma, epsilon, kij)

    (
        d=d,
        zeta=z,
        mbar=mbar,
        zhc=zhc,
        zdisp=zdisp,
        ares=ares,
        Z=1.0 + zhc + zdisp,
        c1=c1,
        c2=c2
    )
end

function _pressure_at_eta(eta, T, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    rho = _rho_from_eta(eta, x, m, d)
    rho * R * T * _core(T, rho, x, m, sigma, epsilon, kij).Z
end

function _bisect_eta(lo, hi, target, T, x, m, sigma, epsilon, kij)
    flo = _pressure_at_eta(lo, T, x, m, sigma, epsilon, kij) - target

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _pressure_at_eta(mid, T, x, m, sigma, epsilon, kij) - target

        if isfinite(fm) &&
           abs(fm) <= max(1.0e-5, abs(target) * 1.0e-11)
            return mid
        elseif !isfinite(fm) || flo * fm <= 0.0
            hi = mid
        else
            lo = mid
            flo = fm
        end
    end

    0.5 * (lo + hi)
end

function _roots(T, P, x, m, sigma, epsilon, kij)
    grid = Float64[]

    for j in 0:260
        push!(
            grid,
            10.0^(
                -13.0 +
                j * (log10(0.7404) + 13.0) / 260.0
            )
        )
    end

    for j in 1:260
        push!(grid, 0.7404 * j / 260.0)
    end

    sort!(grid)

    roots = Float64[]
    previous_eta = 0.0
    previous_f = NaN
    have_previous = false

    for eta in grid
        f = _pressure_at_eta(
            eta, T, x, m, sigma, epsilon, kij
        ) - P

        if isfinite(f)
            if abs(f) <= max(1.0e-5, abs(P) * 1.0e-10)
                push!(roots, eta)
            elseif have_previous && previous_f * f < 0.0
                push!(
                    roots,
                    _bisect_eta(
                        previous_eta, eta, P, T,
                        x, m, sigma, epsilon, kij
                    )
                )
            end

            previous_eta = eta
            previous_f = f
            have_previous = true
        end
    end

    sort!(roots)

    result = Float64[]

    for root in roots
        if isempty(result) ||
           abs(root - result[end]) > 1.0e-7 * max(1.0, root)
            push!(result, root)
        end
    end

    result
end

function _failed_state(n, phase)
    (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        converged=false,
        phase=phase
    )
end

function _state_from_eta(
    eta, T, P, x, m, sigma, epsilon, M, kij, phase
)
    d = _diameters(T, sigma, epsilon)
    rho = _rho_from_eta(eta, x, m, d)
    c = _core(T, rho, x, m, sigma, epsilon, kij)

    isfinite(c.Z) && c.Z > 0.0 && isfinite(c.ares) ||
        return _failed_state(length(x), phase)

    at = _raw_ares(
        Dual(T, 1.0), rho, x, m, sigma, epsilon, kij
    )

    da_dT = at.d
    a = c.ares

    hres = R * T * (-T * da_dT + c.Z - 1.0)
    sres = R * (-a - T * da_dT)

    partials = zeros(Float64, length(x))

    for k in eachindex(x)
        xd = Any[x[i] for i in eachindex(x)]
        xd[k] = Dual(x[k], 1.0)

        partials[k] =
            _raw_ares(
                T, rho, xd, m, sigma, epsilon, kij
            ).d
    end

    weighted = sum(
        x[i] * partials[i]
        for i in eachindex(x)
    )

    lnphi = [
        a + c.Z - 1.0 + partials[i] -
        weighted - log(c.Z)
        for i in eachindex(x)
    ]

    mass_density = NaN

    if M !== nothing
        mass_density =
            rho * sum(x[i] * M[i] for i in eachindex(x)) / 1000.0
    end

    (
        rho_mol_m3=rho,
        rho_mass_kg_m3=mass_density,
        Z=c.Z,
        Ares_J_mol=R * T * a,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        lnphi=lnphi,
        phi=exp.(lnphi),
        converged=true,
        phase=phase
    )
end

function _select_eta(roots, phase, T, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    phase == "vapor" && return minimum(roots)
    phase == "liquid" && return maximum(roots)

    best = roots[1]
    best_g = Inf

    for eta in roots
        rho = _rho_from_eta(
            eta, x, m, _diameters(T, sigma, epsilon)
        )

        c = _core(
            T, rho, x, m, sigma, epsilon, kij
        )

        if isfinite(c.Z) && c.Z > 0.0
            g = c.ares + c.Z - 1.0 - log(c.Z)

            if g < best_g
                best_g = g
                best = eta
            end
        end
    end

    best
end

function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    q = _prepare(
        T_K, x, m, sigma_A, epsilon_K, kij;
        rho=rho_mol_m3
    )

    rho = Float64(rho_mol_m3)
    c = _core(
        q.T, rho, q.x, q.m, q.sigma, q.epsilon, q.kij
    )

    P = rho * R * q.T * c.Z

    (
        P_Pa=P,
        Z=c.Z,
        Ares_J_mol=R * q.T * c.ares,
        converged=isfinite(P) && isfinite(c.Z) && c.Z > 0.0
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    ph = phase isa Symbol ? String(phase) : String(phase)

    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    q = _prepare(
        T_K, x, m, sigma_A, epsilon_K, kij;
        M=molar_mass_g_mol, P=P_Pa
    )

    P = Float64(P_Pa)

    roots = _roots(
        q.T, P, q.x, q.m, q.sigma, q.epsilon, q.kij
    )

    eta = _select_eta(
        roots, ph, q.T, q.x, q.m,
        q.sigma, q.epsilon, q.kij
    )

    eta === nothing &&
        return _failed_state(length(q.x), ph)

    _state_from_eta(
        eta, q.T, P, q.x, q.m, q.sigma,
        q.epsilon, q.M, q.kij, ph
    )
end

function _failed_bubble()
    (
        P_Pa=NaN,
        y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

function _bubble_residual(
    P, T, xl, m, sigma, epsilon, M, kij
)
    roots_l = _roots(
        T, P, xl, m, sigma, epsilon, kij
    )

    isempty(roots_l) && return nothing

    eta_l = maximum(roots_l)

    st_l = _state_from_eta(
        eta_l, T, P, xl, m, sigma,
        epsilon, M, kij, "liquid"
    )

    st_l.converged || return nothing

    y = copy(xl)
    st_v = nothing
    converged_inner = false

    for _ in 1:120
        roots_v = _roots(
            T, P, y, m, sigma, epsilon, kij
        )

        isempty(roots_v) && return nothing

        st_v = _state_from_eta(
            minimum(roots_v), T, P, y, m,
            sigma, epsilon, M, kij, "vapor"
        )

        st_v.converged || return nothing

        raw = xl .* exp.(st_l.lnphi .- st_v.lnphi)
        sr = sum(raw)

        isfinite(sr) && sr > 0.0 || return nothing

        yn = raw ./ sr

        if maximum(abs.(yn .- y)) < 1.0e-10
            y = yn
            converged_inner = true
            break
        end

        y = 0.5 .* y .+ 0.5 .* yn
    end

    converged_inner || return nothing

    roots_v = _roots(
        T, P, y, m, sigma, epsilon, kij
    )

    isempty(roots_v) && return nothing

    st_v = _state_from_eta(
        minimum(roots_v), T, P, y, m,
        sigma, epsilon, M, kij, "vapor"
    )

    st_v.converged || return nothing

    raw = xl .* exp.(st_l.lnphi .- st_v.lnphi)
    sr = sum(raw)

    isfinite(sr) && sr > 0.0 || return nothing

    (
        F=log(sr),
        y=raw ./ sr,
        liquid=st_l,
        vapor=st_v
    )
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    q = _prepare(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        M=molar_mass_g_mol
    )

    length(q.x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))

    q.x[1] > 0.0 && q.x[2] > 0.0 ||
        throw(ArgumentError("bubble composition must be interior"))

    previous_P = NaN
    previous_F = NaN
    bracket = nothing

    for j in 0:180
        P = 10.0^(-2.0 + 13.0 * j / 180.0)

        result = _bubble_residual(
            P, q.T, q.x, q.m, q.sigma,
            q.epsilon, q.M, q.kij
        )

        result === nothing && continue

        if abs(result.F) < 1.0e-9
            return (
                P_Pa=P,
                y_vapor=result.y,
                rho_liquid_mol_m3=result.liquid.rho_mol_m3,
                rho_vapor_mol_m3=result.vapor.rho_mol_m3,
                converged=true
            )
        end

        if isfinite(previous_F) &&
           previous_F * result.F < 0.0
            bracket = (
                previous_P, P,
                previous_F, result.F
            )
            break
        end

        previous_P = P
        previous_F = result.F
    end

    bracket === nothing && return _failed_bubble()

    lo, hi, flo, fhi = bracket

    for _ in 1:100
        mid = exp((log(lo) + log(hi)) / 2.0)

        result = _bubble_residual(
            mid, q.T, q.x, q.m, q.sigma,
            q.epsilon, q.M, q.kij
        )

        result === nothing && break

        if abs(result.F) < 1.0e-10
            lo = mid
            hi = mid
            break
        elseif flo * result.F <= 0.0
            hi = mid
            fhi = result.F
        else
            lo = mid
            flo = result.F
        end
    end

    Pstar = exp((log(lo) + log(hi)) / 2.0)

    result = _bubble_residual(
        Pstar, q.T, q.x, q.m, q.sigma,
        q.epsilon, q.M, q.kij
    )

    result === nothing && return _failed_bubble()

    (
        P_Pa=Pstar,
        y_vapor=result.y,
        rho_liquid_mol_m3=result.liquid.rho_mol_m3,
        rho_vapor_mol_m3=result.vapor.rho_mol_m3,
        converged=abs(result.F) < 1.0e-6
    )
end

end