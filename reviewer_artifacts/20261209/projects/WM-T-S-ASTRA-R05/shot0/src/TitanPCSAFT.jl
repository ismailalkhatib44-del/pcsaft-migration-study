module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point,
       pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta,
       Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho,
       read_database_pcsaft, extract_species_prop, alphaV,
       cp_solid, cp0_idealgas_joback, cpcv_ssound,
       intext_linear, resol_sys2x2, univ_cst,
       binary_N2CH4_demo, pcsaft_demo, alkane_correlation

const R = 8.31446261815324
const NA = 6.02214076e23
const kB = R / NA
const ANGSTROM = 1.0e-10
const NUMBER_PER_MOLAR_DENSITY = NA * 1.0e-30
const ETAMAX = pi / (3 * sqrt(2.0)) - 1.0e-8
const DERIVATIVE_STEP = 1.0e-20
const DATABASE_DIR = normpath(joinpath(@__DIR__, "..", "DATABASE_PCSAFT"))

# Rows correspond to i=0:6; columns to coefficients 0,1,2.
const A = [
    0.9105631445 -0.3084016918 -0.0906148351;
    0.6361281449  0.1860531159  0.4527842806;
    2.6861347891 -2.5030047259  0.5962700728;
  -26.547362491  21.419793629  -1.7241829131;
   97.759208784 -65.255885330  -4.1302112531;
 -159.59154087   83.318680481  13.776631870;
   91.297774084 -33.746922930  -8.6728470368
]
const B = [
    0.7240946941 -0.5755498075  0.0976883116;
    2.2382791861  0.6995095521 -0.2557574982;
   -4.0025849485  3.8925673390 -9.1558561530;
  -21.003576815 -17.215471648  20.642075974;
   26.855641363 192.67226447  -38.804430052;
  206.55133841 -161.82646165   93.626774077;
 -355.60235612 -165.20769346  -29.666905585
]

positive(v, label) = (isfinite(v) && v > 0) ||
    throw(ArgumentError("$label must be finite and positive"))

function checkphase(phase; stable=true)
    allowed = stable ? ("liquid", "vapor", "stable") : ("liquid", "vapor")
    phase in allowed || throw(ArgumentError("phase must be one of $allowed"))
    return String(phase)
end

function parameters(x, m, sigma, epsilon, kij; mass=ones(length(m)))
    n = length(m)
    n > 0 || throw(ArgumentError("empty component list"))
    all(length(v) == n for v in (x, sigma, epsilon, mass)) ||
        throw(ArgumentError("component vectors have different lengths"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))
    ww = Float64.(collect(mass))
    kk = Matrix{Float64}(kij)
    all(isfinite, xx) && all(xx .>= 0) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    abs(sum(xx) - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one (tolerance 1e-10)"))
    xx ./= sum(xx)
    for (v, label) in ((mm, "m"), (ss, "sigma_A"),
                       (ee, "epsilon_K"), (ww, "molar_mass_g_mol"))
        all(isfinite, v) && all(v .> 0) ||
            throw(ArgumentError("$label must contain finite positive values"))
    end
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(kk - transpose(kk))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diagvalues(kk))) <= 1.0e-12 ||
        throw(ArgumentError("kij must have zero diagonal"))
    kk = (kk + transpose(kk)) / 2
    for i in 1:n
        kk[i, i] = 0.0
    end
    return xx, (m=mm, sigma=ss, epsilon=ee, kij=kk, mass=ww)
end

diagvalues(a) = [a[i, i] for i in axes(a, 1)]

# This kernel intentionally accepts complex T and unconstrained complex x.
# The latter are used ONLY for partial derivatives at fixed number density.
function pack(T, x, model)
    n = length(x)
    d = model.sigma .* (1 .- 0.12 .* exp.(-3 .* model.epsilon ./ T))
    moments = [sum(x[i] * model.m[i] * d[i]^j for i in 1:n) for j in 0:3]
    mb = moments[1]
    f1 = (mb - 1) / mb
    f2 = f1 * (mb - 2) / mb
    ai = [A[j, 1] + f1 * A[j, 2] + f2 * A[j, 3] for j in 1:7]
    bi = [B[j, 1] + f1 * B[j, 2] + f2 * B[j, 3] for j in 1:7]
    q1 = zero(T + x[1])
    q2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sigmaij = (model.sigma[i] + model.sigma[j]) / 2
        eij = sqrt(model.epsilon[i] * model.epsilon[j]) *
              (1 - model.kij[i, j]) / T
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sigmaij^3
        q1 += weight * eij
        q2 += weight * eij^2
    end
    return (T=T, x=x, m=model.m, d=d, S=moments, mb=mb,
            ai=ai, bi=bi, q1=q1, q2=q2)
end

# Gross and Sadowski Appendix A and Cordier's implemented chain correction.
function at_eta(eta, p)
    u = 1 - eta
    r0, r1, r2 = p.S[1] / p.S[4], p.S[2] / p.S[4], p.S[3] / p.S[4]
    z0, z1, z2 = eta * r0, eta * r1, eta * r2
    number_density = 6 * eta / (pi * p.S[4])

    # Algebraically equivalent to A.6, with the small-density factors cancelled.
    ahs = (3 * r1 * r2 * eta / u +
           r2^3 * eta / u^2 +
           (r2^3 - r0) * log1p(-eta)) / r0
    zhs = eta / u + 3 * z1 * z2 / (z0 * u^2) +
          (3 - eta) * z2^3 / (z0 * u^3)

    ahc = p.mb * ahs
    zhc = p.mb * zhs
    for i in eachindex(p.x)
        h = p.d[i] / 2
        gm1 = eta / u + h * 3 * z2 / u^2 + h^2 * 2 * z2^2 / u^3
        g = 1 + gm1
        rhodg = eta / u^2 +
                h * (3 * z2 / u^2 + 6 * z2 * eta / u^3) +
                h^2 * (4 * z2^2 / u^3 + 6 * z2^2 * eta / u^4)
        ahc -= p.x[i] * (p.m[i] - 1) * log1p(gm1)
        zhc -= p.x[i] * (p.m[i] - 1) * rhodg / g
    end

    c1 = 1 / (1 + p.mb * (8 * eta - 2 * eta^2) / u^4 +
              (1 - p.mb) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
              (u^2 * (2 - eta)^2))
    c2 = -c1^2 * (p.mb * (-4 * eta^2 + 20 * eta + 8) / u^5 +
                  (1 - p.mb) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
                  (u^3 * (2 - eta)^3))
    i1 = zero(eta + p.mb)
    i2 = zero(eta + p.mb)
    j1 = zero(eta + p.mb)
    j2 = zero(eta + p.mb)
    epower = one(eta)
    for j in 1:7
        i1 += p.ai[j] * epower
        i2 += p.bi[j] * epower
        j1 += j * p.ai[j] * epower
        j2 += j * p.bi[j] * epower
        epower *= eta
    end
    adisp = -2 * pi * number_density * i1 * p.q1 -
            pi * number_density * p.mb * c1 * i2 * p.q2
    zdisp = -2 * pi * number_density * j1 * p.q1 -
            pi * number_density * p.mb * (c1 * j2 + c2 * eta * i2) * p.q2
    Z = 1 + zhc + zdisp
    rho = number_density / NUMBER_PER_MOLAR_DENSITY
    return (a=ahc + adisp, Z=Z, P=Z * R * p.T * rho,
            rho=rho, eta=eta, ahc=ahc, adisp=adisp)
end

function at_rho(T, rho, x, model)
    p = pack(T, x, model)
    eta = pi / 6 * rho * NUMBER_PER_MOLAR_DENSITY * p.S[4]
    return at_eta(eta, p)
end

function checked_rho(T, rho, x, model)
    positive(T, "T_K")
    positive(rho, "rho_mol_m3")
    p = pack(T, x, model)
    eta = pi / 6 * rho * NUMBER_PER_MOLAR_DENSITY * p.S[4]
    0 < eta < ETAMAX ||
        throw(DomainError(eta, "packing fraction outside (0, pi/(3sqrt(2)))"))
    return at_eta(eta, p)
end

pressure_eta(eta, p) = at_eta(eta, p).P
slope_eta(eta, p) = imag(pressure_eta(eta + im * DERIVATIVE_STEP, p)) / DERIVATIVE_STEP

function bisect_zero(f, left, right; maxiter=100)
    fl, fr = f(left), f(right)
    isfinite(fl) && isfinite(fr) ||
        return (value=NaN, converged=false, iterations=0)
    fl == 0 && return (value=left, converged=true, iterations=0)
    fr == 0 && return (value=right, converged=true, iterations=0)
    signbit(fl) != signbit(fr) ||
        return (value=NaN, converged=false, iterations=0)
    mid = (left + right) / 2
    for it in 1:maxiter
        mid = (left + right) / 2
        fm = f(mid)
        isfinite(fm) || return (value=mid, converged=false, iterations=it)
        if fm == 0 || right - left <= 2e-13 * max(abs(mid), 1e-10)
            return (value=mid, converged=true, iterations=it)
        end
        if signbit(fm) == signbit(fl)
            left, fl = mid, fm
        else
            right = mid
        end
    end
    return (value=mid, converged=false, iterations=maxiter)
end

# Locate stationary pressures, then bracket roots on increasing branches.
# No empirical critical-property or vapor-pressure correlation is used.
function density_partitions(p)
    grid = vcat(exp.(range(log(1e-14), log(0.02), length=100)),
                collect(range(0.02, ETAMAX, length=701))[2:end])
    bounds = Float64[1e-16]
    previous = grid[1]
    old = slope_eta(previous, p)
    for eta in grid[2:end]
        new = slope_eta(eta, p)
        if isfinite(old) && isfinite(new) && signbit(old) != signbit(new)
            root = bisect_zero(z -> slope_eta(z, p), previous, eta)
            if root.converged && root.value > bounds[end] + 1e-12
                push!(bounds, root.value)
            end
        end
        previous, old = eta, new
    end
    push!(bounds, ETAMAX)
    return bounds
end

function density_roots(p, P; partitions=nothing)
    bounds = partitions === nothing ? density_partitions(p) : partitions
    roots = Float64[]
    iterations = 0
    # Adapt the lower bound to very low but positive requested pressures.
    scale = 6 * R * real(p.T) / (pi * real(p.S[4]) * NUMBER_PER_MOLAR_DENSITY)
    lower = max(floatmin(Float64), min(bounds[1], P / scale * 1e-4))
    for i in 1:length(bounds)-1
        left = i == 1 ? lower : bounds[i]
        right = bounds[i+1]
        slope_eta((left + right) / 2, p) > 0 || continue
        pl, pr = pressure_eta(left, p), pressure_eta(right, p)
        isfinite(pl) && isfinite(pr) && pl <= P <= pr || continue
        eta = (left + right) / 2
        ok = false
        for it in 1:120
            iterations += 1
            eta = (left + right) / 2
            value = pressure_eta(eta, p)
            if abs(value - P) <= max(1e-8, 1e-10 * P)
                ok = true
                break
            end
            if value < P
                left = eta
            else
                right = eta
            end
        end
        if ok && slope_eta(eta, p) > 0
            if isempty(roots) || abs(eta - roots[end]) > 1e-10 * max(eta, 1e-8)
                push!(roots, eta)
            end
        end
    end
    return (roots=roots, iterations=iterations)
end

function failed_state(n, message)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), muskT_k=fill(NaN, n),
            eta=NaN, a_reduced=NaN, P_Pa=NaN, T_K=NaN,
            converged=false, iterations=0, root_count=0, message=message)
end

function thermo_at(T, rho, x, model)
    value = checked_rho(T, rho, x, model)
    n = length(x)
    gradient = zeros(n)
    for i in 1:n
        xc = ComplexF64.(x)
        xc[i] += im * DERIVATIVE_STEP
        gradient[i] = imag(at_rho(T, rho, xc, model).a) / DERIVATIVE_STEP
    end
    at = imag(at_rho(T + im * DERIVATIVE_STEP, rho, x, model).a) / DERIVATIVE_STEP
    mu = value.a .+ (value.Z - 1) .+ gradient .- sum(x .* gradient)
    lnphi = value.Z > 0 ? mu .- log(value.Z) : fill(NaN, n)
    a = R * T * value.a
    h = R * T * (-T * at + value.Z - 1)
    # The supplied public table reports entropy relative to the ideal gas
    # at the SAME T and density. Also expose the T,P reference explicitly.
    s = -R * (value.a + T * at)
    stp = value.Z > 0 ? s + R * log(value.Z) : NaN
    g = value.Z > 0 ? R * T * (value.a + value.Z - 1 - log(value.Z)) : NaN
    finite = all(isfinite, (value.P, value.Z, a, h, s)) &&
             value.Z > 0 && all(isfinite, lnphi)
    return (rho_mol_m3=rho, rho_kg_m3=rho * sum(x .* model.mass) / 1000,
            Z=value.Z, Ares_J_mol=a, Hres_J_mol=h, Sres_J_mol_K=s,
            Sres_TP_J_mol_K=stp, Gres_J_mol=g,
            lnphi=lnphi, muskT_k=mu, eta=value.eta, a_reduced=value.a,
            P_Pa=value.P, T_K=T, converged=finite, iterations=0,
            root_count=1, message=finite ? "ok" : "nonpositive Z or nonfinite result")
end

function solve_state(T, P, x, model, phase; partitions=nothing)
    p = pack(T, x, model)
    found = density_roots(p, P; partitions=partitions)
    isempty(found.roots) && return failed_state(length(x), "no resolved mechanically stable density root")
    selected = if phase == "vapor"
        first(found.roots)
    elseif phase == "liquid"
        last(found.roots)
    else
        g = [begin
                 v = at_eta(e, p)
                 v.a + v.Z - 1 - log(v.Z)
             end for e in found.roots]
        found.roots[argmin(g)]
    end
    rho = at_eta(selected, p).rho
    result = thermo_at(T, rho, x, model)
    return merge(result, (iterations=found.iterations, root_count=length(found.roots)))
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    positive(T_K, "T_K")
    positive(P_Pa, "P_Pa")
    checkphase(phase)
    xx, model = parameters(x, m, sigma_A, epsilon_K, kij; mass=molar_mass_g_mol)
    return solve_state(Float64(T_K), Float64(P_Pa), xx, model, phase)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    xx, model = parameters(x, m, sigma_A, epsilon_K, kij)
    v = checked_rho(Float64(T_K), Float64(rho_mol_m3), xx, model)
    ok = all(isfinite, (v.P, v.Z, v.a))
    return (P_Pa=v.P, Z=v.Z, Ares_J_mol=R * T_K * v.a,
            eta=v.eta, converged=ok,
            message=ok ? "ok; homogeneous pressure, stability not imposed" : "nonfinite result")
end

function failed_bubble(message; iterations=0)
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, iterations=iterations, residual=Inf, message=message)
end

function bubble_value(T, P, y1, x, model, lparts)
    0 < y1 < 1 || return nothing
    P > 0 && isfinite(P) || return nothing
    liquid = solve_state(T, P, x, model, "liquid"; partitions=lparts)
    liquid.converged || return nothing
    y = [y1, 1-y1]
    vapor = solve_state(T, P, y, model, "vapor")
    vapor.converged || return nothing
    liquid.rho_mol_m3 > vapor.rho_mol_m3 * 1.00001 || return nothing
    f = log.(x) .+ liquid.lnphi .- log.(y) .- vapor.lnphi
    return (f=f, liquid=liquid, vapor=vapor, y=y)
end

logistic(z) = z >= 0 ? 1 / (1 + exp(-z)) : exp(z) / (1 + exp(z))

function pure_bubble(T, x, model)
    p = pack(T, x, model)
    parts = density_partitions(p)
    length(parts) >= 4 || return failed_bubble("no resolved vapor-liquid region")
    turning_pressures = [pressure_eta(e, p) for e in parts[2:end-1]]
    upper = maximum(turning_pressures)
    upper > 0 || return failed_bubble("no positive saturation-pressure bracket")
    lower = max(upper * 1e-12, minimum(turning_pressures) * (1 + 1e-9))
    lower < upper || return failed_bubble("empty saturation-pressure interval")
    active = argmax(x)
    function residual(P)
        liquid = solve_state(T, P, x, model, "liquid"; partitions=parts)
        vapor = solve_state(T, P, x, model, "vapor"; partitions=parts)
        if !(liquid.converged && vapor.converged &&
             liquid.rho_mol_m3 > 1.00001 * vapor.rho_mol_m3)
            return NaN
        end
        return liquid.lnphi[active] - vapor.lnphi[active]
    end
    previousP, previousF = NaN, NaN
    for P in exp.(range(log(lower), log(upper * (1-1e-10)), length=100))
        f = residual(P)
        if isfinite(f) && isfinite(previousF) && signbit(f) != signbit(previousF)
            root = bisect_zero(z -> residual(exp(z)), log(previousP), log(P))
            root.converged || return failed_bubble("saturation bisection failed")
            psat = exp(root.value)
            liquid = solve_state(T, psat, x, model, "liquid"; partitions=parts)
            vapor = solve_state(T, psat, x, model, "vapor"; partitions=parts)
            return (P_Pa=psat, y_vapor=copy(x),
                    rho_liquid_mol_m3=liquid.rho_mol_m3,
                    rho_vapor_mol_m3=vapor.rho_mol_m3,
                    converged=true, iterations=root.iterations,
                    residual=abs(residual(psat)), message="pure-component endpoint")
        end
        if isfinite(f)
            previousP, previousF = P, f
        end
    end
    return failed_bubble("could not bracket saturation pressure")
end

function bubble_impl(T, x, model; initial=nothing)
    length(x) == 2 || throw(ArgumentError("bubble_point requires exactly two components"))
    any(x .== 0) && return pure_bubble(T, x, model)
    lp = pack(T, x, model)
    lparts = density_partitions(lp)
    scale = R * T / (NUMBER_PER_MOLAR_DENSITY * sum(x .* model.sigma.^3))
    # Numerical starting guesses only; these are not vapor-pressure correlations.
    preferred = model.m[1] * model.epsilon[1] < model.m[2] * model.epsilon[2] ? 0.99 : 0.01
    seeds = Tuple{Float64,Float64}[]
    if initial !== nothing
        positive(initial[1], "initial bubble pressure")
        0 < initial[2] < 1 || throw(ArgumentError("initial vapor fraction must lie in (0,1)"))
        push!(seeds, (Float64(initial[1]), Float64(initial[2])))
    end
    for factor in (1e-5, 1e-3, 1e-2, 0.1, 0.5)
        for yy in (preferred, 0.5, 1-preferred)
            push!(seeds, (scale * factor, yy))
        end
    end
    total_iterations = 0
    for (pressure0, y0) in seeds
        z = [log(pressure0), log(y0 / (1-y0))]
        for iteration in 1:65
            total_iterations += 1
            current = bubble_value(T, exp(z[1]), logistic(z[2]), x, model, lparts)
            current === nothing && break
            f = current.f
            err = maximum(abs.(f))
            if err < 2e-9
                return (P_Pa=exp(z[1]), y_vapor=current.y,
                        rho_liquid_mol_m3=current.liquid.rho_mol_m3,
                        rho_vapor_mol_m3=current.vapor.rho_mol_m3,
                        converged=true, iterations=total_iterations, residual=err,
                        message="equal component fugacities; distinct density branches")
            end
            jac = zeros(2, 2)
            valid = true
            h = 1e-4
            for j in 1:2
                zm, zp = copy(z), copy(z)
                zm[j] -= h
                zp[j] += h
                vm = bubble_value(T, exp(zm[1]), logistic(zm[2]), x, model, lparts)
                vp = bubble_value(T, exp(zp[1]), logistic(zp[2]), x, model, lparts)
                if vm === nothing || vp === nothing
                    valid = false
                    break
                end
                jac[:, j] = (vp.f - vm.f) / (2*h)
            end
            valid || break
            det = jac[1,1]*jac[2,2] - jac[2,1]*jac[1,2]
            isfinite(det) && abs(det) > 1e-14 || break
            step = [(-f[1]*jac[2,2] + f[2]*jac[1,2]) / det,
                    (-jac[1,1]*f[2] + jac[2,1]*f[1]) / det]
            all(isfinite, step) || break
            step ./= max(1.0, maximum(abs.(step)) / 4)
            accepted = false
            for ls in 0:16
                trialz = z + step * 0.5^ls
                abs(trialz[2]) < 32 && abs(trialz[1]) < 650 || continue
                trial = bubble_value(T, exp(trialz[1]), logistic(trialz[2]), x, model, lparts)
                if trial !== nothing && maximum(abs.(trial.f)) < err
                    z = trialz
                    accepted = true
                    break
                end
            end
            accepted || break
        end
    end
    return failed_bubble("bubble iteration exhausted; no distinct-phase solution resolved",
                         iterations=total_iterations)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    positive(T_K, "T_K")
    x, model = parameters(x_liquid, m, sigma_A, epsilon_K, kij; mass=molar_mass_g_mol)
    return bubble_impl(Float64(T_K), x, model)
end

include("database.jl")
include("correlations.jl")
include("source_interfaces.jl")

end