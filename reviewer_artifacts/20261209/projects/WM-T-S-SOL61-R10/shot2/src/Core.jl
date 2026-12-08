# First derivatives of the actual Helmholtz expression. Independent composition
# coordinates are unconstrained, as required by Gross A.33.
struct Jet <: Number
    v::Float64
    d::Vector{Float64}
end

Base.broadcastable(a::Jet) = Ref(a)
Base.zero(a::Jet) = Jet(0.0, zeros(length(a.d)))
Base.one(a::Jet) = Jet(1.0, zeros(length(a.d)))
Base.isfinite(a::Jet) = isfinite(a.v) && all(isfinite, a.d)
Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d + b.d)
Base.:+(a::Jet, b::Real) = Jet(a.v + b, copy(a.d))
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, -a.d)
Base.:-(a::Jet, b::Jet) = Jet(a.v - b.v, a.d - b.d)
Base.:-(a::Jet, b::Real) = Jet(a.v - b, copy(a.d))
Base.:-(a::Real, b::Jet) = Jet(a - b.v, -b.d)
Base.:*(a::Jet, b::Jet) = Jet(a.v * b.v, a.d * b.v + b.d * a.v)
Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.d * b)
Base.:*(a::Real, b::Jet) = b * a
Base.:/(a::Jet, b::Jet) =
    Jet(a.v / b.v, (a.d * b.v - b.d * a.v) / b.v^2)
Base.:/(a::Jet, b::Real) = Jet(a.v / b, a.d / b)
Base.:/(a::Real, b::Jet) = Jet(a / b.v, (-a / b.v^2) * b.d)
Base.inv(a::Jet) = Jet(inv(a.v), (-inv(a.v)^2) * a.d)
function Base.:^(a::Jet, n::Integer)
    n == 0 && return one(a)
    Jet(a.v^n, (n * a.v^(n - 1)) * a.d)
end
Base.literal_pow(::typeof(^), a::Jet, ::Val{N}) where {N} = a^N
Base.exp(a::Jet) = Jet(exp(a.v), exp(a.v) * a.d)
Base.log(a::Jet) = Jet(log(a.v), a.d / a.v)
Base.log1p(a::Jet) = Jet(log1p(a.v), a.d / (1 + a.v))
Base.sqrt(a::Jet) = Jet(sqrt(a.v), a.d / (2 * sqrt(a.v)))

const A_UNIVERSAL = [
    0.9105631445 0.6361281449 2.6861347891 -26.547362491 97.759208784 -159.59154087 91.297774084;
    -0.3084016918 0.1860531159 -2.5030047259 21.419793629 -65.255885330 83.318680481 -33.746922930;
    -0.0906148351 0.4527842806 0.5962700728 -1.7241829131 -4.1302112531 13.776631870 -8.6728470368
]
const B_UNIVERSAL = [
    0.7240946941 2.2382791861 -4.0025849485 -21.003576815 26.855641363 206.55133841 -355.60235612;
    -0.5755498075 0.6995095521 3.8925673390 -17.215471648 192.67226447 -161.82646165 -165.20769346;
    0.0976883116 -0.2557574982 -9.1558561530 20.642075974 -38.804430052 93.626774077 -29.666905585
]

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    M::Vector{Float64}             # kg/mol
    a::Matrix{Float64}             # kij = a + b*1e-4*T
    b::Matrix{Float64}
    Re::Float64                   # dimensional Helmholtz conversion
    Rp::Float64                   # pressure conversion
end

function positive(value, name)
    v = Float64(value)
    isfinite(v) && v > 0 || throw(ArgumentError("$name must be finite and positive"))
    v
end

function composition(x, n)
    xx = Float64.(collect(x))
    length(xx) == n || throw(ArgumentError("composition and parameter dimensions differ"))
    all(isfinite, xx) && all(t -> t >= 0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    s = sum(xx)
    abs(s - 1) <= 1e-10 ||
        throw(ArgumentError("mole fractions must sum to one; received $s"))
    xx / s
end

function model(m, sigma, epsilon, mass_g_mol, kij;
               b=nothing, Re=R, Rp=R)
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))
    masses = Float64.(collect(mass_g_mol)) / 1000
    n = length(mm)
    n > 0 || throw(ArgumentError("at least one component is required"))
    length(ss) == n && length(ee) == n && length(masses) == n ||
        throw(ArgumentError("component parameter vectors have different lengths"))
    all(isfinite, mm) && all(t -> t > 0, mm) ||
        throw(ArgumentError("segment numbers must be finite and positive"))
    all(isfinite, ss) && all(t -> t > 0, ss) ||
        throw(ArgumentError("segment diameters must be finite and positive"))
    all(isfinite, ee) && all(t -> t >= 0, ee) ||
        throw(ArgumentError("segment energies must be finite and nonnegative"))
    all(isfinite, masses) && all(t -> t > 0, masses) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    aa = Matrix{Float64}(kij)
    bb = b === nothing ? zeros(n, n) : Matrix{Float64}(b)
    for (matrix, name) in ((aa, "kij"), (bb, "interaction slope"))
        size(matrix) == (n, n) || throw(ArgumentError("$name must be an n by n matrix"))
        all(isfinite, matrix) || throw(ArgumentError("$name must be finite"))
        maximum(abs.(matrix - transpose(matrix))) <= 1e-12 ||
            throw(ArgumentError("$name must be symmetric"))
        all(i -> abs(matrix[i, i]) <= 1e-12, 1:n) ||
            throw(ArgumentError("$name must have a zero diagonal"))
        for i in 1:n
            matrix[i, i] = 0.0
            for j in (i + 1):n
                matrix[i, j] = matrix[j, i] = (matrix[i, j] + matrix[j, i]) / 2
            end
        end
    end
    Model(mm, ss, ee, masses, aa, bb, Float64(Re), Float64(Rp))
end

function diameter_moment(T, x, p::Model)
    sum(x[i] * p.m[i] *
        (p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T)))^3
        for i in eachindex(x))
end

# rho is molecular number density in A^-3, not mass or molar density.
# The scalar Z expression is retained for fast root searches.
function kernel(T, rho, x, p::Model)
    nc = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
         for i in 1:nc]
    zeta = [begin
        acc = 0.0
        for i in 1:nc
            acc = acc + x[i] * p.m[i] * d[i]^n
        end
        pi / 6 * rho * acc
    end for n in 0:3]
    z0, z1, z2, eta = zeta
    u = 1 - eta
    mbar = 0.0
    for i in 1:nc
        mbar = mbar + x[i] * p.m[i]
    end
    g = [1 / u + (d[i] / 2) * 3 * z2 / u^2 +
         (d[i] / 2)^2 * 2 * z2^2 / u^3 for i in 1:nc]
    rho_dg = [eta / u^2 + (d[i] / 2) *
              (3 * z2 / u^2 + 6 * z2 * eta / u^3) +
              (d[i] / 2)^2 * (4 * z2^2 / u^3 + 6 * z2^2 * eta / u^4)
              for i in 1:nc]
    ahs = (3 * z1 * z2 / u + z2^3 / (eta * u^2) +
           (z2^3 / eta^2 - z0) * log1p(-eta)) / z0
    ahc = mbar * ahs
    Zhs = eta / u + 3 * z1 * z2 / (z0 * u^2) +
          (3 - eta) * z2^3 / (z0 * u^3)
    Zhc = mbar * Zhs
    for i in 1:nc
        ahc = ahc - x[i] * (p.m[i] - 1) * log(g[i])
        Zhc = Zhc - x[i] * (p.m[i] - 1) * rho_dg[i] / g[i]
    end
    f1 = (8 * eta - 2 * eta^2) / u^4
    f2 = (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
         (u^2 * (2 - eta)^2)
    C1 = 1 / (1 + mbar * f1 + (1 - mbar) * f2)
    C2 = -C1^2 * (mbar * (-4 * eta^2 + 20 * eta + 8) / u^5 +
          (1 - mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
          (u^3 * (2 - eta)^3))
    I1 = 0.0
    I2 = 0.0
    D1 = 0.0
    D2 = 0.0
    for j in 0:6
        aj = A_UNIVERSAL[1, j + 1] +
             (mbar - 1) / mbar * A_UNIVERSAL[2, j + 1] +
             (mbar - 1) * (mbar - 2) / mbar^2 * A_UNIVERSAL[3, j + 1]
        bj = B_UNIVERSAL[1, j + 1] +
             (mbar - 1) / mbar * B_UNIVERSAL[2, j + 1] +
             (mbar - 1) * (mbar - 2) / mbar^2 * B_UNIVERSAL[3, j + 1]
        I1 = I1 + aj * eta^j
        I2 = I2 + bj * eta^j
        D1 = D1 + (j + 1) * aj * eta^j
        D2 = D2 + (j + 1) * bj * eta^j
    end
    E1 = 0.0
    E2 = 0.0
    for i in 1:nc, j in 1:nc
        sig = (p.sigma[i] + p.sigma[j]) / 2
        epsij = sqrt(p.epsilon[i] * p.epsilon[j]) *
                (1 - p.a[i, j] - 1e-4 * p.b[i, j] * T)
        common = x[i] * x[j] * p.m[i] * p.m[j] * sig^3
        E1 = E1 + common * epsij / T
        E2 = E2 + common * (epsij / T)^2
    end
    adisp = -2 * pi * rho * I1 * E1 - pi * rho * mbar * C1 * I2 * E2
    Zdisp = -2 * pi * rho * D1 * E1 -
            pi * rho * mbar * (C1 * D2 + C2 * eta * I2) * E2
    (a=ahc + adisp, Z=1 + Zhc + Zdisp, eta=eta, ahc=ahc, adisp=adisp)
end

function raw_density(T, c, x, p::Model)
    rho = c * Navo * 1e-30
    eta = pi / 6 * rho * diameter_moment(T, x, p)
    0 < eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must lie in (0, pi/(3sqrt(2)))"))
    r = kernel(T, rho, x, p)
    all(isfinite, (r.a, r.Z, r.eta)) ||
        throw(ConvergenceError("nonfinite PC-SAFT evaluation"))
    (P=p.Rp * T * c * r.Z, a=r.a, Z=r.Z, eta=r.eta)
end

function full_density(T, c, x, p::Model)
    raw_density(T, c, x, p)
    nc = length(x)
    nd = nc + 2
    rho = c * Navo * 1e-30
    drho = zeros(nd)
    drho[1] = rho             # differentiation with respect to log(rho)
    dT = zeros(nd)
    dT[2] = 1.0
    xx = [begin
        dx = zeros(nd)
        dx[i + 2] = 1.0
        Jet(x[i], dx)
    end for i in 1:nc]
    r = kernel(Jet(T, dT), Jet(rho, drho), xx, p)
    a = r.a.v
    Z = 1 + r.a.d[1]
    ax = r.a.d[3:end]
    weighted_ax = sum(x .* ax)
    mu = [a + (Z - 1) + ax[i] - weighted_ax for i in 1:nc]
    valid = isfinite(Z) && Z > 0
    lnphi = valid ? mu .- log(Z) : fill(NaN, nc)
    H = p.Re * T * (-T * r.a.d[2] + Z - 1)
    # The disclosed public entropy uses the ideal-gas reference at equal T,v:
    # Sres(T,v) = -(d Ares/dT)_(v,x) = R*(-a - T*a_T).
    # Gross A.47 converts this to the equal-T,P reference by adding R*log(Z).
    # Expose both conventions; do not mix them in Gibbs identities.
    S_V = p.Re * (-T * r.a.d[2] - a)
    S_PT = valid ? S_V + p.Re * log(Z) : NaN
    mass_density = c * sum(x .* p.M)
    finite_result = valid && all(isfinite, mu) &&
                    all(isfinite, (a, H, S_V, S_PT, mass_density))
    (rho_mol_m3=c, molar_density_mol_m3=c,
     rho_kg_m3=mass_density, mass_density_kg_m3=mass_density,
     T_K=T, P_Pa=p.Rp * T * c * Z, Z=Z,
     Ares_J_mol=p.Re * T * a, Hres_J_mol=H,
     Sres_J_mol_K=S_V, Sres_V_J_mol_K=S_V, Sres_PT_J_mol_K=S_PT,
     entropy_reference="ideal gas at equal temperature and molar volume",
     lnphi=lnphi, muskT_k=mu, a_reduced=a, eta=r.eta.v,
     converged=finite_result,
     status=finite_result ? "evaluated" : "nonfinite state or nonpositive Z")
end

function density_roots(T, P, x, p::Model)
    moment = diameter_moment(T, x, p)
    scale = 6 / (pi * moment * Navo * 1e-30)
    peta(e) = begin
        rho = 6 * e / (pi * moment)
        z = kernel(T, rho, x, p).Z
        p.Rp * T * (rho / (Navo * 1e-30)) * z
    end
    idealeta = P / (p.Rp * T * scale)
    lo = max(1e-20, min(1e-12, idealeta * 1e-6))
    hi = ETA_MAX * (1 - 1e-9)
    mesh = sort!(unique!(vcat(
        exp.(collect(range(log(lo), log(hi), length=180))),
        collect(range(0.0005, hi, length=460)))))
    roots = Float64[]
    e0 = first(mesh)
    f0 = peta(e0) - P
    for e1 in mesh[2:end]
        f1 = peta(e1) - P
        # Negative-to-positive crossings have positive isothermal stiffness.
        if isfinite(f0) && isfinite(f1) && f0 <= 0 && f1 >= 0
            left, right = e0, e1
            e = (left + right) / 2
            for iteration in 1:120
                e = (left + right) / 2
                f = peta(e) - P
                abs(f) <= max(1e-7, 1e-10 * P) && break
                if f > 0
                    right = e
                else
                    left = e
                end
                right - left <= 4 * eps(e) && break
            end
            err = peta(e) - P
            h = e * 1e-5
            slope = (peta(min(e + h, hi)) - peta(e - h)) /
                    (min(e + h, hi) - (e - h))
            if slope > 0 && abs(err) <= max(1e-5, 1e-7 * P)
                if isempty(roots) || abs(e - roots[end]) > 1e-7 * max(e, roots[end])
                    push!(roots, e)
                end
            end
        end
        e0, f0 = e1, f1
    end
    isempty(roots) && throw(ConvergenceError(
        "no resolved mechanically stable density root in the physical packing interval"))
    scale .* roots
end

function state_model(T, P, x, p::Model, phase)
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    roots = density_roots(T, P, x, p)
    c = phase == "vapor" ? first(roots) : last(roots)
    if phase == "stable"
        gibbs = [begin
            r = raw_density(T, cc, x, p)
            r.a + r.Z - 1 - log(r.Z)
        end for cc in roots]
        c = roots[argmin(gibbs)]
    end
    r = full_density(T, c, x, p)
    r.converged || throw(ConvergenceError(r.status))
    merge(r, (phase=String(phase), pressure_residual_Pa=r.P_Pa - P,
              density_root_count=length(roots), status="converged"))
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive(T_K, "T_K")
    c = positive(rho_mol_m3, "rho_mol_m3")
    p = model(m, sigma_A, epsilon_K, ones(length(m)), kij)
    xx = composition(x, length(p.m))
    r = raw_density(T, c, xx, p)
    (P_Pa=r.P, Z=r.Z, Ares_J_mol=p.Re * T * r.a,
     eta=r.eta, converged=true)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = positive(T_K, "T_K")
    P = positive(P_Pa, "P_Pa")
    p = model(m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    xx = composition(x, length(p.m))
    state_model(T, P, xx, p, String(phase))
end

logistic(w) = w >= 0 ? 1 / (1 + exp(-w)) : exp(w) / (1 + exp(w))
logit(y) = log(y) - log1p(-y)
function logsumexp(v)
    a = maximum(v)
    a + log(sum(exp.(v .- a)))
end

function bubble_residual(T, x, p, z)
    P = exp(z[1])
    y1 = logistic(z[2])
    0 < y1 < 1 || throw(ConvergenceError("vapor composition reached an endpoint"))
    y = [y1, 1 - y1]
    L = state_model(T, P, x, p, "liquid")
    V = state_model(T, P, y, p, "vapor")
    L.rho_mol_m3 > V.rho_mol_m3 * (1 + 1e-4) ||
        throw(ConvergenceError("liquid and vapor roots merged; no resolved two-phase bubble"))
    F = log.(x) .+ L.lnphi .- log.(y) .- V.lnphi
    (F=F, L=L, V=V, y=y, P=P)
end

function bubble_result(r, iterations)
    (P_Pa=r.P, y_vapor=r.y,
     rho_liquid_mol_m3=r.L.rho_mol_m3,
     rho_vapor_mol_m3=r.V.rho_mol_m3,
     lnphi_liquid=r.L.lnphi, lnphi_vapor=r.V.lnphi,
     residual=maximum(abs.(r.F)), iterations=iterations,
     converged=true, status="converged")
end

function pure_bubble(T, x, p)
    active = argmax(x)
    function residual(P)
        L = state_model(T, P, x, p, "liquid")
        V = state_model(T, P, x, p, "vapor")
        L.rho_mol_m3 > V.rho_mol_m3 * (1 + 1e-4) ||
            throw(ConvergenceError("unresolved distinct saturation roots"))
        (F=[L.lnphi[active] - V.lnphi[active]], L=L, V=V, y=copy(x), P=P)
    end
    previous = nothing
    for lp in range(log(1e-4), log(1e9), length=160)
        r = try
            residual(exp(lp))
        catch e
            (e isa ConvergenceError || e isa DomainError) || rethrow()
            previous = nothing
            continue
        end
        abs(r.F[1]) < 1e-8 && return bubble_result(r, 0)
        if previous !== nothing && previous.F[1] * r.F[1] < 0
            left, right = log(previous.P), lp
            fl = previous.F[1]
            for iteration in 1:100
                mid = (left + right) / 2
                rr = residual(exp(mid))
                abs(rr.F[1]) < 1e-9 && return bubble_result(rr, iteration)
                if fl * rr.F[1] <= 0
                    right = mid
                else
                    left = mid
                    fl = rr.F[1]
                end
            end
        end
        previous = r
    end
    (P_Pa=NaN, y_vapor=copy(x), rho_liquid_mol_m3=NaN,
     rho_vapor_mol_m3=NaN, converged=false,
     status="no resolved pure saturation point in pressure search interval")
end

function bubble_model(T, x, p::Model; initial=nothing)
    length(x) == 2 || throw(ArgumentError("bubble_point requires exactly two components"))
    any(==(0.0), x) && return pure_bubble(T, x, p)
    guesses = Vector{Vector{Float64}}()
    if initial !== nothing
        P0, y0 = initial
        if isfinite(P0) && P0 > 0 && 0 < y0[1] < 1
            push!(guesses, [log(P0), logit(y0[1])])
        end
    end
    # Liquid fugacities at low pressure provide an EOS-derived initial estimate.
    for seedP in (100.0, 1.0, 1e4)
        L = try
            state_model(T, seedP, x, p, "liquid")
        catch e
            (e isa ConvergenceError || e isa DomainError) || rethrow()
            continue
        end
        logf = log.(x) .+ L.lnphi .+ log(seedP)
        lp = logsumexp(logf)
        yy = clamp(exp(logf[1] - lp), 1e-8, 1 - 1e-8)
        for factor in (1.0, 0.3, 3.0)
            push!(guesses, [lp + log(factor), logit(yy)])
        end
    end
    push!(guesses, [log(100.0), logit(0.99999)])
    best = Inf
    for guess in guesses
        z = copy(guess)
        for iteration in 1:70
            r = try
                bubble_residual(T, x, p, z)
            catch e
                (e isa ConvergenceError || e isa DomainError) || rethrow()
                break
            end
            normF = maximum(abs.(r.F))
            best = min(best, normF)
            normF < 1e-8 && return bubble_result(r, iteration)
            h = 1e-4
            J = zeros(2, 2)
            jacobian_ok = true
            for j in 1:2
                plus = copy(z)
                minus = copy(z)
                plus[j] += h
                minus[j] -= h
                pair = try
                    (bubble_residual(T, x, p, plus).F,
                     bubble_residual(T, x, p, minus).F)
                catch e
                    (e isa ConvergenceError || e isa DomainError) || rethrow()
                    jacobian_ok = false
                    break
                end
                J[:, j] = (pair[1] - pair[2]) / (2 * h)
            end
            jacobian_ok || break
            det = J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1]
            isfinite(det) && abs(det) > 1e-14 || break
            step = [
                (-r.F[1] * J[2, 2] + r.F[2] * J[1, 2]) / det,
                (-J[1, 1] * r.F[2] + J[2, 1] * r.F[1]) / det
            ]
            scale = max(1.0, abs(step[1]), abs(step[2]) / 3)
            step /= scale
            accepted = false
            for ls in 0:14
                trial = z + (0.5^ls) * step
                abs(trial[1]) < 60 && abs(trial[2]) < 35 || continue
                rt = try
                    bubble_residual(T, x, p, trial)
                catch e
                    (e isa ConvergenceError || e isa DomainError) || rethrow()
                    continue
                end
                if maximum(abs.(rt.F)) < normF
                    z = trial
                    accepted = true
                    break
                end
            end
            accepted || break
        end
    end
    (P_Pa=NaN, y_vapor=fill(NaN, 2), rho_liquid_mol_m3=NaN,
     rho_vapor_mol_m3=NaN, residual=best, converged=false,
     status="bubble solver did not resolve a nontrivial two-phase equilibrium")
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = positive(T_K, "T_K")
    p = model(m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    xx = composition(x_liquid, length(p.m))
    bubble_model(T, xx, p)
end