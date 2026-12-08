# First-order forward differentiation, implemented locally without dependencies.
# The gradient variables for chemical potentials are unconstrained mole fractions
# at fixed molecular number density, as in Gross and Sadowski A.33.
struct D1
    v::Float64
    g::Vector{Float64}
end

value(a::D1) = a.v
value(a::Real) = Float64(a)

Base.:+(a::D1, b::D1) = D1(a.v + b.v, a.g + b.g)
Base.:+(a::D1, b::Real) = D1(a.v + b, copy(a.g))
Base.:+(a::Real, b::D1) = b + a
Base.:-(a::D1) = D1(-a.v, -a.g)
Base.:-(a::D1, b::D1) = a + (-b)
Base.:-(a::D1, b::Real) = a + (-b)
Base.:-(a::Real, b::D1) = a + (-b)
Base.:*(a::D1, b::D1) = D1(a.v * b.v, b.v * a.g + a.v * b.g)
Base.:*(a::D1, b::Real) = D1(a.v * b, a.g * b)
Base.:*(a::Real, b::D1) = b * a
Base.:/(a::D1, b::D1) = D1(a.v / b.v, (a.g - (a.v / b.v) * b.g) / b.v)
Base.:/(a::D1, b::Real) = D1(a.v / b, a.g / b)
Base.:/(a::Real, b::D1) = D1(a / b.v, (-a / b.v^2) * b.g)
function Base.:^(a::D1, n::Integer)
    n == 0 && return D1(1.0, zeros(length(a.g)))
    D1(a.v^n, (n * a.v^(n - 1)) * a.g)
end
Base.exp(a::D1) = D1(exp(a.v), exp(a.v) * a.g)
Base.log(a::D1) = D1(log(a.v), a.g / a.v)
Base.log1p(a::D1) = D1(log1p(a.v), a.g / (1 + a.v))

const UA = [
    0.9105631445 -0.3084016918 -0.0906148351
    0.6361281449 0.1860531159 0.4527842806
    2.6861347891 -2.5030047259 0.5962700728
    -26.547362491 21.419793629 -1.7241829131
    97.759208784 -65.255885330 -4.1302112531
    -159.59154087 83.318680481 13.776631870
    91.297774084 -33.746922930 -8.6728470368
]
const UB = [
    0.7240946941 -0.5755498075 0.0976883116
    2.2382791861 0.6995095521 -0.2557574982
    -4.0025849485 3.8925673390 -9.1558561530
    -21.003576815 -17.215471648 20.642075974
    26.855641363 192.67226447 -38.804430052
    206.55133841 -161.82646165 93.626774077
    -355.60235612 -165.20769346 -29.666905585
]

struct Model
    x::Vector{Float64}
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass::Vector{Float64} # g/mol
    kij::Matrix{Float64}
end

function positive(v, name)
    u = Float64(v)
    isfinite(u) && u > 0 || throw(ArgumentError("$name must be finite and positive"))
    u
end

function composition(x, n)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    length(x) == n && n > 0 || throw(ArgumentError("inconsistent or empty composition"))
    z = Float64.(x)
    all(isfinite, z) && all(t -> t >= 0, z) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    s = sum(z)
    abs(s - 1) <= 1.0e-8 || throw(ArgumentError("mole fractions must sum to one"))
    z / s
end

function make_model(x, m, sigma, epsilon, mass, kij)
    m isa AbstractVector || throw(ArgumentError("m must be a vector"))
    n = length(m)
    all(v -> v isa AbstractVector && length(v) == n, (sigma, epsilon, mass)) ||
        throw(ArgumentError("parameter vectors must have equal lengths"))
    kij isa AbstractMatrix && size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    xx = composition(x, n)
    mm, ss, ee, ww = Float64.(m), Float64.(sigma), Float64.(epsilon), Float64.(mass)
    all(v -> all(t -> isfinite(t) && t > 0, v), (mm, ss, ee, ww)) ||
        throw(ArgumentError("m, sigma_A, epsilon_K and molar masses must be positive"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("nonfinite kij"))
    maximum(abs.(kk - transpose(kk))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(kk[i, i]) <= 1.0e-12, 1:n) ||
        throw(ArgumentError("kij diagonal must be zero"))
    # Symmetrize only numerical roundoff accepted by the input tolerance.
    kk = (kk + transpose(kk)) / 2
    for i in 1:n
        kk[i, i] = 0.0
    end
    Model(xx, mm, ss, ee, ww, kk)
end

with_x(a::Model, x) = Model(collect(x), a.m, a.sigma, a.epsilon, a.mass, a.kij)
meanmass(a::Model) = sum(a.x .* a.mass) / 1000
diameters(T, a::Model) = [a.sigma[i] * (1 - 0.12 * exp(-3 * a.epsilon[i] / T)) for i in eachindex(a.m)]
volume_factor(T, a::Model) = pi / 6 * N_A * ANGSTROM3 * sum(a.x .* a.m .* diameters(T, a).^3)

# r is molecular number density in angstrom^-3. Generic scalar arithmetic
# allows exactly the same Helmholtz expression to supply its derivatives.
function eos(T, r, x, a::Model)
    n = length(x)
    d = diameters(T, a)
    s = [sum(x[i] * a.m[i] * d[i]^j for i in 1:n) for j in 0:3]
    mb = s[1]
    eta = pi / 6 * r * s[4]
    u = 1 - eta
    z2 = pi / 6 * r * s[3]
    aa = s[2] * s[3] / (s[1] * s[4])
    bb = s[3]^3 / (s[1] * s[4]^2)

    # Algebraic rearrangement of A.6 avoids divisions by small density.
    ahs = 3 * eta * aa / u + eta * bb / u^2 + (bb - 1) * log1p(-eta)
    zhs = eta / u + 3 * eta * aa / u^2 + eta^2 * (3 - eta) * bb / u^3

    g = [1 / u + 3 * (d[i] / 2) * z2 / u^2 +
         2 * (d[i] / 2)^2 * z2^2 / u^3 for i in 1:n]
    rg = [eta / u^2 + (d[i] / 2) * (3 * z2 / u^2 + 6 * z2 * eta / u^3) +
          (d[i] / 2)^2 * (4 * z2^2 / u^3 + 6 * z2^2 * eta / u^4) for i in 1:n]
    ahc = mb * ahs - sum(x[i] * (a.m[i] - 1) * log(g[i]) for i in 1:n)
    zhc = mb * zhs - sum(x[i] * (a.m[i] - 1) * rg[i] / g[i] for i in 1:n)

    f1 = (mb - 1) / mb
    f2 = f1 * (mb - 2) / mb
    ac = [UA[i, 1] + f1 * UA[i, 2] + f2 * UA[i, 3] for i in 1:7]
    bc = [UB[i, 1] + f1 * UB[i, 2] + f2 * UB[i, 3] for i in 1:7]
    i1 = sum(ac[j + 1] * eta^j for j in 0:6)
    i2 = sum(bc[j + 1] * eta^j for j in 0:6)
    di1 = sum((j + 1) * ac[j + 1] * eta^j for j in 0:6)
    di2 = sum((j + 1) * bc[j + 1] * eta^j for j in 0:6)
    c1 = 1 / (1 + mb * (8 * eta - 2 * eta^2) / u^4 +
              (1 - mb) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
              (u^2 * (2 - eta)^2))
    c2 = -c1^2 * (mb * (-4 * eta^2 + 20 * eta + 8) / u^5 +
                  (1 - mb) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
                  (u^3 * (2 - eta)^3))
    eij(i, j) = sqrt(a.epsilon[i] * a.epsilon[j]) * (1 - a.kij[i, j]) / T
    sij(i, j) = (a.sigma[i] + a.sigma[j]) / 2
    mix1 = sum(x[i] * x[j] * a.m[i] * a.m[j] * eij(i, j) * sij(i, j)^3
               for i in 1:n, j in 1:n)
    mix2 = sum(x[i] * x[j] * a.m[i] * a.m[j] * eij(i, j)^2 * sij(i, j)^3
               for i in 1:n, j in 1:n)
    adisp = -2 * pi * r * i1 * mix1 - pi * r * mb * c1 * i2 * mix2
    zdisp = -2 * pi * r * di1 * mix1 -
            pi * r * mb * (c1 * di2 + c2 * eta * i2) * mix2
    (a=ahc + adisp, Z=1 + zhc + zdisp, eta=eta,
     a_hs=ahs, a_hc=ahc, a_disp=adisp, Z_hc=zhc, Z_disp=zdisp)
end

function check_density(T, rho, a::Model)
    rr = positive(rho, "rho_mol_m3")
    eta = rr * volume_factor(T, a)
    0 < eta < MAXETA || throw(ArgumentError("packing fraction outside (0, pi/(3sqrt(2)))"))
    rr
end

function pressure_at(T, rho, a::Model)
    v = eos(T, rho * N_A * ANGSTROM3, a.x, a)
    (P=R * T * rho * v.Z, Z=v.Z, a=v.a, eta=v.eta)
end

function slope_at(T, rho, a::Model)
    r = rho * N_A * ANGSTROM3
    v = eos(T, D1(r, [r]), a.x, a)
    R * T * (v.Z.v + v.Z.g[1])
end

function thermo_at(T, rho, a::Model)
    n = length(a.x)
    seed = zeros(n + 1)
    seed[1] = 1
    tt = D1(T, seed)
    xx = [D1(a.x[i], [j == i + 1 ? 1.0 : 0.0 for j in 1:n+1]) for i in 1:n]
    v = eos(tt, rho * N_A * ANGSTROM3, xx, a)
    ar = v.a.v
    z = v.Z.v
    ax = v.a.g[2:end]
    mu = ar + z - 1 .+ ax .- sum(a.x .* ax)
    lp = z > 0 ? mu .- log(z) : fill(NaN, n)
    h = R * T * (-T * v.a.g[1] + z - 1)
    # The supplied public entropy uses the ideal gas at the same T and density:
    # Sres(T,rho) = -(d(R*T*a)/dT)_rho,x.
    # A.47 converts this to the same-T,P reference by adding R*log(Z).
    sr = R * (-T * v.a.g[1] - ar)
    sr_pt = z > 0 ? sr + R * log(z) : NaN
    (rho_mol_m3=rho, rho_kg_m3=rho * meanmass(a),
     P_Pa=R * T * rho * z, T_K=T, Z=z, eta=v.eta.v,
     Ares_J_mol=R * T * ar, Hres_J_mol=h, Sres_J_mol_K=sr,
     Sres_PT_J_mol_K=sr_pt,
     lnphi=lp, phi=exp.(lp), muskT_k=mu, a_reduced=ar,
     da_dT=v.a.g[1], da_dx=ax)
end

function bisect(f, lo, hi; ftol=1.0e-8, maxiter=120)
    fl, fh = f(lo), f(hi)
    isfinite(fl) && isfinite(fh) || return (NaN, false)
    abs(fl) <= ftol && return (lo, true)
    abs(fh) <= ftol && return (hi, true)
    signbit(fl) != signbit(fh) || return (NaN, false)
    mid = (lo + hi) / 2
    for _ in 1:maxiter
        mid = (lo + hi) / 2
        fm = f(mid)
        isfinite(fm) || return (NaN, false)
        abs(fm) <= ftol && return (mid, true)
        if mid == lo || mid == hi
            return (mid, abs(fm) <= 10 * ftol)
        end
        if signbit(fm) == signbit(fl)
            lo, fl = mid, fm
        else
            hi, fh = mid, fm
        end
    end
    (mid, false)
end

function density_roots(T, P, a::Model)
    c = volume_factor(T, a)
    idealeta = P / (R * T) * c
    low = max(floatmin(Float64), min(1.0e-14, idealeta * 1.0e-5))
    grid = sort!(unique!(vcat(
        exp.(range(log(low), log(0.1), length=180)),
        collect(range(0.001, MAXETA, length=540)))))
    fp(e) = pressure_at(T, e / c, a).P - P
    vals = fp.(grid)

    # Find local extrema as well as ordinary sign brackets. Inserting extrema
    # makes pairs of roots near a spinodal less likely to be missed.
    extra = Float64[]
    for i in 2:length(grid)-1
        if isfinite(vals[i-1]) && isfinite(vals[i]) && isfinite(vals[i+1])
            dl = vals[i] - vals[i-1]
            dr = vals[i+1] - vals[i]
            if dl * dr < 0
                fder(e) = slope_at(T, e / c, a)
                r, ok = bisect(fder, grid[i-1], grid[i+1]; ftol=1.0e-7)
                ok && push!(extra, r)
            end
        end
    end
    append!(grid, extra)
    sort!(unique!(grid))
    vals = fp.(grid)
    roots = Float64[]
    tol = max(1.0e-7, P * 1.0e-10)
    for i in 1:length(grid)-1
        fl, fh = vals[i], vals[i+1]
        isfinite(fl) && isfinite(fh) || continue
        if abs(fl) <= tol || signbit(fl) != signbit(fh)
            e, ok = bisect(fp, grid[i], grid[i+1]; ftol=tol)
            if ok
                rho = e / c
                if slope_at(T, rho, a) > 0 &&
                   all(r -> abs(rho - r) > 1.0e-7 * max(rho, r), roots)
                    push!(roots, rho)
                end
            end
        end
    end
    sort!(roots)
end

function failed_state(n, T, P, message)
    (rho_mol_m3=NaN, rho_kg_m3=NaN, P_Pa=P, T_K=T, Z=NaN, eta=NaN,
     Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
     Sres_PT_J_mol_K=NaN,
     lnphi=fill(NaN, n), phi=fill(NaN, n), muskT_k=fill(NaN, n),
     a_reduced=NaN, da_dT=NaN, da_dx=fill(NaN, n),
     converged=false, message=message, root_count=0)
end

function state_at(T, P, a::Model, phase)
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    rr = density_roots(T, P, a)
    isempty(rr) && return failed_state(length(a.x), T, P, "No mechanically stable density root was bracketed")
    if phase == "stable"
        states = [thermo_at(T, r, a) for r in rr]
        k = argmin([sum(a.x .* s.lnphi) for s in states])
        s = states[k]
    else
        s = thermo_at(T, phase == "vapor" ? first(rr) : last(rr), a)
    end
    ok = isfinite(s.Ares_J_mol) && isfinite(s.Hres_J_mol) &&
         all(isfinite, s.lnphi) && abs(s.P_Pa - P) <= max(1.0e-5, 1.0e-8 * P)
    merge(s, (converged=ok, message=ok ? "ok" : "Nonfinite result or pressure residual", root_count=length(rr)))
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)
    T, P = positive(T_K, "T_K"), positive(P_Pa, "P_Pa")
    a = make_model(x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    state_at(T, P, a, String(phase))
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive(T_K, "T_K")
    a = make_model(x, m, sigma_A, epsilon_K, ones(length(m)), kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 || throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    if rho == 0
        return (P_Pa=0.0, Z=1.0, Ares_J_mol=0.0, eta=0.0, converged=true)
    end
    check_density(T, rho, a)
    v = pressure_at(T, rho, a)
    (P_Pa=v.P, Z=v.Z, Ares_J_mol=R*T*v.a, eta=v.eta,
     converged=all(isfinite, (v.P, v.Z, v.a)))
end