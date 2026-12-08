module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho
export alphaV, cpcv_ssound, cp_solid, cp0_idealgas_joback
export read_database_pcsaft, extract_species_prop, univ_cst
export intext_linear, resol_sys2x2, binary_N2CH4_demo, pcsaft_demo
export alkane_parameters

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const ANGSTROM = 1.0e-10
const NUMBER_CONVERSION = NA * 1.0e-30
const ETA_MAX = pi / (3sqrt(2.0))
const CS_STEP = 1.0e-20

const A = [
    0.9105631445 -0.3084016918 -0.0906148351
    0.6361281449  0.1860531159  0.4527842806
    2.6861347891 -2.5030047259  0.5962700728
   -26.547362491 21.419793629 -1.7241829131
    97.759208784 -65.255885330 -4.1302112531
   -159.59154087 83.318680481 13.776631870
    91.297774084 -33.746922930 -8.6728470368
]
const B = [
    0.7240946941 -0.5755498075  0.0976883116
    2.2382791861  0.6995095521 -0.2557574982
   -4.0025849485  3.8925673390 -9.1558561530
   -21.003576815 -17.215471648 20.642075974
    26.855641363 192.67226447 -38.804430052
    206.55133841 -161.82646165 93.626774077
   -355.60235612 -165.20769346 -29.666905585
]

struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

struct Model
    x::Vector{Float64}
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass::Vector{Float64}
    kij::Matrix{Float64}
end

function positive(v, name)
    v isa Real || throw(ArgumentError("$name must be real"))
    isfinite(v) && v > 0 || throw(ArgumentError("$name must be finite and positive"))
    Float64(v)
end

function composition(x, n)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    length(x) == n || throw(ArgumentError("composition dimension mismatch"))
    z = Float64.(x)
    all(isfinite, z) && all(t -> t >= 0, z) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    abs(sum(z) - 1) <= 1e-10 ||
        throw(ArgumentError("mole fractions must sum to one; no implicit normalization"))
    z
end

function model(x, m, s, e, M, k)
    all(v -> v isa AbstractVector, (m, s, e, M)) ||
        throw(ArgumentError("component parameters must be vectors"))
    n = length(m)
    n > 0 || throw(ArgumentError("at least one component is required"))
    all(v -> length(v) == n, (s, e, M)) ||
        throw(ArgumentError("component parameter dimension mismatch"))
    xx = composition(x, n)
    mm, ss, ee, masses = Float64.(m), Float64.(s), Float64.(e), Float64.(M)
    all(v -> all(t -> isfinite(t) && t > 0, v), (mm, ss, ee, masses)) ||
        throw(ArgumentError("m, sigma_A, epsilon_K and molar mass must be positive and finite"))
    k isa AbstractMatrix && size(k) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    kk = Float64.(k)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(kk - transpose(kk))) <= 1e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs(kk[i, i]) for i in 1:n) <= 1e-12 ||
        throw(ArgumentError("kij diagonal must be zero"))
    Model(xx, mm, ss, ee, masses, kk)
end

withx(p::Model, x) = Model(Float64.(x), p.m, p.sigma, p.epsilon, p.mass, p.kij)
meanmass(p::Model) = sum(p.x .* p.mass) / 1000

function checkphase(phase; stable=true)
    allowed = stable ? ("liquid", "vapor", "stable") : ("liquid", "vapor")
    phase in allowed || throw(ArgumentError("phase must be one of $(allowed)"))
    String(phase)
end

diameters(T, p::Model) = [p.sigma[i] * (1 - 0.12exp(-3p.epsilon[i] / T))
                          for i in eachindex(p.m)]

function density_scale(T, p::Model)
    d = diameters(T, p)
    pi / 6 * NUMBER_CONVERSION * sum(p.x .* p.m .* d.^3)
end

# Generic analytic kernel. Complex arguments are used only for differentiation.
# rho is mol/m^3. Composition derivatives hold molecular number density fixed.
function kernel(T, rho, x, p::Model)
    n = length(x)
    d = diameters(T, p)
    s0 = sum(x[i] * p.m[i] for i in 1:n)
    s1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    s2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    s3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)
    rn = rho * NUMBER_CONVERSION
    z2 = pi / 6 * rn * s2
    eta = pi / 6 * rn * s3
    den = 1 - eta
    u = s1 * s2 / (s0 * s3)
    v = s2^3 / (s0 * s3^2)

    # Algebraically equivalent to A.6; avoids divisions by small density moments.
    ahs = 3u * eta / den + v * eta / den^2 + (v - 1) * log1p(-eta)
    zhs = eta / den + 3u * eta / den^2 + v * eta^2 * (3 - eta) / den^3
    ahc = s0 * ahs
    zhc = s0 * zhs
    for i in 1:n
        h = d[i] / 2
        g = 1 / den + h * 3z2 / den^2 + h^2 * 2z2^2 / den^3
        rdg = eta / den^2 +
              h * (3z2 / den^2 + 6z2 * eta / den^3) +
              h^2 * (4z2^2 / den^3 + 6z2^2 * eta / den^4)
        ahc -= x[i] * (p.m[i] - 1) * log(g)
        zhc -= x[i] * (p.m[i] - 1) * rdg / g
    end

    f1 = (s0 - 1) / s0
    f2 = (s0 - 1) * (s0 - 2) / s0^2
    av = [A[j, 1] + f1 * A[j, 2] + f2 * A[j, 3] for j in 1:7]
    bv = [B[j, 1] + f1 * B[j, 2] + f2 * B[j, 3] for j in 1:7]
    I1 = sum(av[j] * eta^(j - 1) for j in 1:7)
    I2 = sum(bv[j] * eta^(j - 1) for j in 1:7)
    J1 = sum(j * av[j] * eta^(j - 1) for j in 1:7)
    J2 = sum(j * bv[j] * eta^(j - 1) for j in 1:7)
    c1 = 1 / (1 + s0 * (8eta - 2eta^2) / den^4 +
              (1 - s0) * (20eta - 27eta^2 + 12eta^3 - 2eta^4) /
              (den^2 * (2 - eta)^2))
    c2 = -c1^2 * (s0 * (-4eta^2 + 20eta + 8) / den^5 +
          (1 - s0) * (2eta^3 + 12eta^2 - 48eta + 40) /
          (den^3 * (2 - eta)^3))
    sdisp1 = zero(T + rho + x[1])
    sdisp2 = zero(sdisp1)
    for i in 1:n, j in 1:n
        sig = (p.sigma[i] + p.sigma[j]) / 2
        epsij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sig^3
        sdisp1 += w * epsij
        sdisp2 += w * epsij^2
    end
    adisp = -2pi * rn * I1 * sdisp1 - pi * rn * s0 * c1 * I2 * sdisp2
    zdisp = -2pi * rn * J1 * sdisp1 -
             pi * rn * s0 * (c1 * J2 + c2 * eta * I2) * sdisp2
    (a=ahc + adisp, Z=1 + zhc + zdisp, eta=eta, a_hc=ahc, a_disp=adisp)
end

function checkdensity(T, rho, p)
    positive(rho, "rho_mol_m3")
    eta = rho * density_scale(T, p)
    0 < eta < ETA_MAX ||
        throw(ArgumentError("density must give 0 < packing fraction < pi/(3sqrt(2))"))
    eta
end

function pressure_value(T, rho, p)
    k = kernel(T, rho, p.x, p)
    rho * R * T * k.Z
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive(T_K, "T_K")
    rho = positive(rho_mol_m3, "rho_mol_m3")
    p = model(x, m, sigma_A, epsilon_K, ones(length(m)), kij)
    checkdensity(T, rho, p)
    k = kernel(T, rho, p.x, p)
    P = rho * R * T * k.Z
    ok = all(isfinite, (P, k.Z, k.a))
    (P_Pa=P, Z=k.Z, Ares_J_mol=R*T*k.a, converged=ok,
     eta=k.eta, message=ok ? "evaluated" : "nonfinite equation of state")
end

function bisect_root(f, lo, hi; ftol=1e-7, rtol=2e-13, maxiter=100)
    flo, fhi = f(lo), f(hi)
    isfinite(flo) && isfinite(fhi) ||
        throw(ConvergenceError("nonfinite bracket"))
    abs(flo) <= ftol && return lo
    abs(fhi) <= ftol && return hi
    signbit(flo) != signbit(fhi) || throw(ConvergenceError("root is not bracketed"))
    for iteration in 1:maxiter
        mid = (lo + hi) / 2
        fm = f(mid)
        isfinite(fm) || throw(ConvergenceError("nonfinite root residual"))
        if abs(fm) <= ftol
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
        if hi - lo <= rtol * max(abs(mid), 1e-20)
            abs(fm) <= max(10ftol, 1e-5) && return mid
        end
    end
    throw(ConvergenceError("bisection iteration limit"))
end

# Finds increasing pressure crossings. The grid contains both logarithmic vapor
# and linear dense-fluid portions; it is not a global phase-stability proof.
function density_roots(T, P, p::Model)
    scale = density_scale(T, p)
    idealeta = P / (R * T) * scale
    low = max(min(idealeta * 1e-5, 1e-13), 1e-30)
    high = ETA_MAX * (1 - 1e-10)
    grid = sort!(unique!(vcat(
        exp.(range(log(low), log(high), length=110)),
        collect(range(0.001, high, length=640)),
        [clamp(idealeta, low, high)])))
    f(eta) = pressure_value(T, eta / scale, p) - P
    roots = Float64[]
    lasteta = grid[1]
    lastf = f(lasteta)
    tol = max(1e-7, P * 2e-11)
    for eta in grid[2:end]
        fv = f(eta)
        if isfinite(lastf) && isfinite(fv) && lastf <= 0 && fv >= 0
            root = bisect_root(f, lasteta, eta; ftol=tol)
            rho = root / scale
            if isempty(roots) || abs(rho - roots[end]) > 1e-8 * max(rho, 1)
                push!(roots, rho)
            end
        end
        lasteta, lastf = eta, fv
    end
    roots
end

function select_density(T, P, p, phase)
    rr = density_roots(T, P, p)
    isempty(rr) && throw(ConvergenceError("no mechanically stable density root was resolved"))
    if phase == "vapor"
        return first(rr), length(rr)
    elseif phase == "liquid"
        return last(rr), length(rr)
    end
    gg = [begin
        k = kernel(T, r, p.x, p)
        k.a + k.Z - 1 - log(k.Z)
    end for r in rr]
    rr[argmin(gg)], length(rr)
end

function properties(T, rho, p::Model)
    k = kernel(T, rho, p.x, p)
    isfinite(k.a) && isfinite(k.Z) && k.Z > 0 ||
        throw(ConvergenceError("fugacity requires a finite positive Z"))
    ax = zeros(length(p.x))
    for i in eachindex(ax)
        xx = ComplexF64.(p.x)
        xx[i] += CS_STEP * im
        ax[i] = imag(kernel(T, rho, xx, p).a) / CS_STEP
    end
    mu = k.a + k.Z - 1 .+ ax .- sum(p.x .* ax)
    lnphi = mu .- log(k.Z)
    at = imag(kernel(T + CS_STEP * im, rho, p.x, p).a) / CS_STEP
    h = -T * at + k.Z - 1
    # The supplied public entropy is relative to ideal gas at the same T,rho.
    # A.47 converts it to the same-T,P departure by adding R*log(Z).
    s = -T * at - k.a
    spt = s + log(k.Z)
    all(isfinite, lnphi) && all(isfinite, (h, s, spt)) ||
        throw(ConvergenceError("nonfinite thermodynamic derivative"))
    (rho_mol_m3=rho, rho_kg_m3=rho*meanmass(p), Z=k.Z,
     Ares_J_mol=R*T*k.a, Hres_J_mol=R*T*h, Sres_J_mol_K=R*s,
     Sres_PT_J_mol_K=R*spt,
     lnphi=lnphi, muskT_k=mu, eta=k.eta, a_reduced=k.a,
     P_Pa=rho*R*T*k.Z, T_K=T, converged=true)
end

function state_failure(n, message)
    (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN, Ares_J_mol=NaN,
     Hres_J_mol=NaN, Sres_J_mol_K=NaN, Sres_PT_J_mol_K=NaN,
     lnphi=fill(NaN, n),
     muskT_k=fill(NaN, n), eta=NaN, a_reduced=NaN,
     P_Pa=NaN, T_K=NaN, converged=false, root_count=0,
     pressure_residual_Pa=NaN, message=message)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, P = positive(T_K, "T_K"), positive(P_Pa, "P_Pa")
    ph = checkphase(phase)
    p = model(x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    try
        rho, nr = select_density(T, P, p, ph)
        st = properties(T, rho, p)
        merge(st, (root_count=nr, pressure_residual_Pa=st.P_Pa-P,
                   message="converged"))
    catch err
        err isa ConvergenceError || rethrow()
        state_failure(length(p.x), err.message)
    end
end

logistic(z) = z >= 0 ? 1 / (1 + exp(-z)) : exp(z) / (1 + exp(z))
logit(y) = log(y / (1 - y))

function equilibrium_residual(T, p, logP, z)
    P = exp(logP)
    y1 = logistic(z)
    y = [y1, 1 - y1]
    pv = withx(p, y)
    rl, _ = select_density(T, P, p, "liquid")
    rv, _ = select_density(T, P, pv, "vapor")
    rl > rv * (1 + 1e-5) ||
        throw(ConvergenceError("liquid and vapor branches have merged"))
    l, v = properties(T, rl, p), properties(T, rv, pv)
    f = log.(p.x) .+ l.lnphi .- log.(y) .- v.lnphi
    f, l, v, y
end

function try_equilibrium(T, p, P0, y0)
    u, z = log(P0), logit(clamp(y0, 1e-10, 1-1e-10))
    for iteration in 1:65
        f, l, v, y = equilibrium_residual(T, p, u, z)
        normf = maximum(abs, f)
        if normf < 2e-8
            return (P_Pa=exp(u), y_vapor=y,
                    rho_liquid_mol_m3=l.rho_mol_m3,
                    rho_vapor_mol_m3=v.rho_mol_m3,
                    lnphi_liquid=l.lnphi, lnphi_vapor=v.lnphi,
                    converged=true, iterations=iteration,
                    fugacity_log_residual=f, message="converged")
        end
        J = zeros(2, 2)
        for j in 1:2
            h = 1e-4
            up, zp = u + (j == 1 ? h : 0), z + (j == 2 ? h : 0)
            um, zm = u - (j == 1 ? h : 0), z - (j == 2 ? h : 0)
            fp = try
                equilibrium_residual(T, p, up, zp)[1]
            catch err
                err isa ConvergenceError || rethrow()
                nothing
            end
            fm = try
                equilibrium_residual(T, p, um, zm)[1]
            catch err
                err isa ConvergenceError || rethrow()
                nothing
            end
            if fp !== nothing && fm !== nothing
                J[:, j] = (fp - fm) / (2h)
            elseif fp !== nothing
                J[:, j] = (fp - f) / h
            elseif fm !== nothing
                J[:, j] = (f - fm) / h
            else
                throw(ConvergenceError("bubble Jacobian leaves resolved phase branches"))
            end
        end
        det = J[1,1]*J[2,2] - J[1,2]*J[2,1]
        abs(det) > 1e-16 || throw(ConvergenceError("singular bubble Jacobian"))
        du = (-f[1]*J[2,2] + f[2]*J[1,2]) / det
        dz = (-J[1,1]*f[2] + J[2,1]*f[1]) / det
        factor = min(1.0, 2/max(abs(du), 1e-30), 4/max(abs(dz), 1e-30))
        accepted = false
        for trial in 1:22
            un = clamp(u + factor*du, log(1e-12), log(1e13))
            zn = clamp(z + factor*dz, -30.0, 30.0)
            fn = try
                equilibrium_residual(T, p, un, zn)[1]
            catch err
                err isa ConvergenceError || rethrow()
                nothing
            end
            if fn !== nothing && maximum(abs, fn) < normf
                u, z = un, zn
                accepted = true
                break
            end
            factor /= 2
        end
        accepted || throw(ConvergenceError("bubble line search failed"))
    end
    throw(ConvergenceError("bubble iteration limit"))
end

function pure_saturation(T, p::Model)
    length(p.x) == 1 || throw(ArgumentError("pure_saturation requires one component"))
    scale = density_scale(T, p)
    eta = collect(range(1e-6, ETA_MAX*(1-1e-8), length=1000))
    pp = [pressure_value(T, e/scale, p) for e in eta]
    maxima = [pp[i] for i in 2:length(pp)-1 if pp[i] > pp[i-1] && pp[i] > pp[i+1]]
    minima = [pp[i] for i in 2:length(pp)-1 if pp[i] < pp[i-1] && pp[i] < pp[i+1]]
    isempty(maxima) && throw(ConvergenceError("no pure-fluid coexistence loop resolved"))
    isempty(minima) && throw(ConvergenceError("no pure-fluid liquid spinodal resolved"))
    hi = maximum(maxima) * (1-1e-7)
    hi > 0 || throw(ConvergenceError("no positive coexistence pressure interval"))
    lo = max(hi*1e-10, minimum(minima)*(1+1e-7))
    lo < hi || throw(ConvergenceError("empty coexistence pressure interval"))
    function residual(logP)
        rr = density_roots(T, exp(logP), p)
        length(rr) >= 2 && last(rr) > first(rr)*(1+1e-5) ||
            throw(ConvergenceError("distinct pure-fluid phases not resolved"))
        l = properties(T, last(rr), p)
        v = properties(T, first(rr), p)
        l.lnphi[1] - v.lnphi[1]
    end
    grid = sort!(unique!(vcat(collect(range(log(lo), log(hi), length=100)),
                             log.(collect(range(lo, hi, length=100))))))
    previous = nothing
    for u in grid
        f = try
            residual(u)
        catch err
            err isa ConvergenceError || rethrow()
            nothing
        end
        if f !== nothing
            if abs(f) < 1e-10
                return exp(u)
            elseif previous !== nothing && signbit(f) != signbit(previous[2])
                root = bisect_root(residual, previous[1], u; ftol=1e-10)
                return exp(root)
            end
            previous = (u, f)
        end
    end
    throw(ConvergenceError("pure saturation fugacity equality was not bracketed"))
end

function bubble_failure(message)
    (P_Pa=NaN, y_vapor=fill(NaN,2), rho_liquid_mol_m3=NaN,
     rho_vapor_mol_m3=NaN, lnphi_liquid=fill(NaN,2),
     lnphi_vapor=fill(NaN,2), converged=false, iterations=0,
     fugacity_log_residual=fill(NaN,2), message=message)
end

function bubble_solve(T, p::Model; initial=nothing)
    length(p.x) == 2 || throw(ArgumentError("bubble point is binary"))
    if minimum(p.x) == 0
        i = argmax(p.x)
        pure = model([1.0], [p.m[i]], [p.sigma[i]], [p.epsilon[i]], [p.mass[i]], zeros(1,1))
        P = pure_saturation(T, pure)
        rr = density_roots(T, P, pure)
        l, v = properties(T, last(rr), p), properties(T, first(rr), p)
        return (P_Pa=P, y_vapor=copy(p.x), rho_liquid_mol_m3=last(rr),
                rho_vapor_mol_m3=first(rr), lnphi_liquid=l.lnphi,
                lnphi_vapor=v.lnphi, converged=true, iterations=0,
                fugacity_log_residual=[0.0,0.0],
                message="pure-component endpoint; absent-component equality is inapplicable")
    end
    guesses = Tuple{Float64,Float64}[]
    initial !== nothing && push!(guesses, (Float64(initial[1]), Float64(initial[2])))
    pscale = R*T / (NUMBER_CONVERSION * sum(p.x .* p.m .* p.sigma.^3))
    # Liquid fugacities furnish an initialization, not an additional correlation.
    for fraction in (1e-7, 1e-4, 0.001, 0.005, 0.02, 0.05, 0.1)
        pref = pscale*fraction
        rr = density_roots(T, pref, p)
        if !isempty(rr) && last(rr)*density_scale(T,p) > 0.12
            l = properties(T, last(rr), p)
            weights = p.x .* exp.(clamp.(l.lnphi, -600.0, 600.0)) .* pref
            estimate = sum(weights)
            if isfinite(estimate) && estimate > 0
                push!(guesses, (estimate, weights[1]/estimate))
            end
        end
    end
    for fraction in (0.0001, 0.001, 0.005, 0.015, 0.03, 0.06, 0.12)
        for y in (p.x[1], 0.05, 0.5, 0.95)
            push!(guesses, (pscale*fraction, y))
        end
    end
    lastmessage = "no suitable bubble-point initialization"
    for (P0, y0) in guesses
        try
            return try_equilibrium(T, p, P0, y0)
        catch err
            err isa ConvergenceError || rethrow()
            lastmessage = err.message
        end
    end
    throw(ConvergenceError("binary bubble solve failed: "*lastmessage))
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    T = positive(T_K, "T_K")
    p = model(x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    length(p.x) == 2 || throw(ArgumentError("bubble point requires two components"))
    try
        bubble_solve(T, p)
    catch err
        err isa ConvergenceError || rethrow()
        bubble_failure(err.message)
    end
end

include("Database.jl")
include("Correlations.jl")
include("SourceInterfaces.jl")

end