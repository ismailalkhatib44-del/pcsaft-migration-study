module PCSAFTModern

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_LIMIT = 0.74048

# Rows are a0i, a1i, a2i; columns correspond to i = 0:6.
const ACOEF = [
     0.9105631445     0.6361281449     2.6861347891   -26.547362491    97.759208784   -159.59154087     91.297774084;
    -0.3084016918     0.1860531159    -2.5030047259    21.419793629   -65.255885330     83.318680481   -33.746922930;
    -0.0906148351     0.4527842806     0.5962700728    -1.7241829131   -4.1302112531     13.776631870    -8.6728470368
]

# Rows are b0i, b1i, b2i; columns correspond to i = 0:6.
const BCOEF = [
      0.7240946941     2.2382791861    -4.0025849485   -21.003576815     26.855641363    206.55133841   -355.60235612;
     -0.5755498075     0.6995095521     3.8925673390   -17.215471648    192.67226447    -161.82646165   -165.20769346;
      0.0976883116    -0.2557574982    -9.1558561530    20.642075974    -38.804430052     93.626774077   -29.666905585
]

function _validate_inputs(T, x, m, sigma, epsilon, kij; molmass=nothing)
    isfinite(T) && T > 0 || throw(ArgumentError("temperature must be finite and positive"))

    n = length(x)
    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(m) == n || throw(DimensionMismatch("m must have one value per component"))
    length(sigma) == n || throw(DimensionMismatch("sigma_A must have one value per component"))
    length(epsilon) == n || throw(DimensionMismatch("epsilon_K must have one value per component"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be an n by n matrix"))

    xx = Float64.(x)
    mm = Float64.(m)
    ss = Float64.(sigma)
    ee = Float64.(epsilon)
    kk = Matrix{Float64}(kij)

    all(isfinite, xx) || throw(ArgumentError("composition contains a non-finite value"))
    all(v -> v >= 0.0, xx) || throw(ArgumentError("mole fractions must be nonnegative"))
    abs(sum(xx) - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    all(v -> isfinite(v) && v > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, ee) ||
        throw(ArgumentError("segment energies must be finite and positive"))
    all(isfinite, kk) || throw(ArgumentError("kij contains a non-finite value"))
    maximum(abs.(kk - transpose(kk))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag_values(kk))) <= 1.0e-12 ||
        throw(ArgumentError("the diagonal of kij must be zero"))

    masses = nothing
    if molmass !== nothing
        length(molmass) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must have one value per component"))
        masses = Float64.(molmass)
        all(v -> isfinite(v) && v > 0.0, masses) ||
            throw(ArgumentError("molar masses must be finite and positive"))
    end

    return xx, mm, ss, ee, kk, masses
end

diag_values(a) = [a[i, i] for i in axes(a, 1)]

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _eta_scale(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    return (pi / 6.0) * N_A / ANGSTROM3_PER_M3 * sum(x .* m .* d.^3)
end

"""
Return the dimensionless residual Helmholtz energy, compressibility
factor, pressure, and packing fraction at a specified molar density.
"""
function _core(T, rho_mol, x, m, sigma, epsilon, kij)
    isfinite(rho_mol) && rho_mol > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    nc = length(x)
    rhoN = rho_mol * N_A / ANGSTROM3_PER_M3
    d = _diameters(T, sigma, epsilon)
    mbar = sum(x .* m)

    zeta = zeros(Float64, 4)
    for n in 0:3
        zeta[n + 1] = (pi / 6.0) * rhoN * sum(x .* m .* d.^n)
    end
    z0, z1, z2, eta = zeta
    eta < ETA_LIMIT ||
        throw(DomainError(eta, "packing fraction is at or above the PC-SAFT physical limit"))
    eta > 0.0 || throw(DomainError(eta, "packing fraction must be positive"))

    om = 1.0 - eta

    gii = similar(x)
    for i in 1:nc
        q = d[i] / 2.0
        gii[i] = 1.0 / om +
                 q * 3.0 * z2 / om^2 +
                 q^2 * 2.0 * z2^2 / om^3
    end

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0
    ahc = mbar * ahs - sum(x .* (m .- 1.0) .* log.(gii))

    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    ai = [ACOEF[1, j] + f1 * ACOEF[2, j] + f2 * ACOEF[3, j] for j in 1:7]
    bi = [BCOEF[1, j] + f1 * BCOEF[2, j] + f2 * BCOEF[3, j] for j in 1:7]

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    for j in 0:6
        ep = eta^j
        I1 += ai[j + 1] * ep
        I2 += bi[j + 1] * ep
        d_eta_I1 += ai[j + 1] * (j + 1) * ep
        d_eta_I2 += bi[j + 1] * (j + 1) * ep
    end

    C1 = inv(
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om^2 * (2.0 - eta)^2)
    )

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:nc, j in 1:nc
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        common = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        eT = epsilonij / T
        mix1 += common * eT
        mix2 += common * eT^2
    end

    adisp = -2.0 * pi * rhoN * I1 * mix1 -
            pi * rhoN * mbar * C1 * I2 * mix2
    ares = ahc + adisp

    Zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3.0 - eta) / (z0 * om^3)

    rho_dg = similar(x)
    for i in 1:nc
        q = d[i] / 2.0
        rho_dg[i] = eta / om^2 +
                    q * (3.0 * z2 / om^2 + 6.0 * z2 * eta / om^3) +
                    q^2 * (4.0 * z2^2 / om^3 + 6.0 * z2^2 * eta / om^4)
    end

    Zhc = mbar * Zhs - sum(x .* (m .- 1.0) .* rho_dg ./ gii)
    Zdisp = -2.0 * pi * rhoN * d_eta_I1 * mix1 -
            pi * rhoN * mbar * (C1 * d_eta_I2 + C2 * eta * I2) * mix2
    Z = 1.0 + Zhc + Zdisp
    P = Z * R * T * rho_mol

    return (ares=ares, Z=Z, P=P, eta=eta)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    scale = _eta_scale(T, x, m, sigma, epsilon)
    scale > 0.0 || return Float64[]

    etas = [10.0^v for v in range(-12.0, log10(0.03), length=180)]
    append!(etas, collect(range(0.031, 0.7404, length=560)))

    values = Vector{Float64}(undef, length(etas))
    for i in eachindex(etas)
        rho = etas[i] / scale
        values[i] = try
            _core(T, rho, x, m, sigma, epsilon, kij).P - P
        catch
            NaN
        end
    end

    roots_eta = Float64[]
    for i in 1:(length(etas) - 1)
        lo = etas[i]
        hi = etas[i + 1]
        flo = values[i]
        fhi = values[i + 1]
        isfinite(flo) && isfinite(fhi) || continue

        root = NaN
        if flo == 0.0
            root = lo
        elseif fhi == 0.0
            root = hi
        elseif signbit(flo) != signbit(fhi)
            left, right = lo, hi
            fl = flo
            for _ in 1:100
                mid = 0.5 * (left + right)
                fm = _core(T, mid / scale, x, m, sigma, epsilon, kij).P - P
                if fm == 0.0 ||
                   abs(right - left) <= 2.0e-12 * max(mid, 1.0e-10)
                    left = mid
                    right = mid
                    break
                elseif signbit(fl) != signbit(fm)
                    right = mid
                else
                    left = mid
                    fl = fm
                end
            end
            root = 0.5 * (left + right)
        end

        if isfinite(root) &&
           all(r -> abs(root - r) > 1.0e-8 * max(root, r, 1.0e-8), roots_eta)
            push!(roots_eta, root)
        end
    end

    sort!(roots_eta)
    return roots_eta ./ scale
end

function _select_density(roots, phase, T, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    scores = Float64[]
    for rho in roots
        c = _core(T, rho, x, m, sigma, epsilon, kij)
        # Root-dependent part of molar Gibbs energy divided by RT.
        push!(scores, log(rho) + c.ares + c.Z)
    end
    return roots[argmin(scores)]
end

function _mures_RT(T, rho, x, m, sigma, epsilon, kij)
    n = rho .* x                 # choose a one-cubic-metre reference volume
    ntotal = sum(n)
    base = ntotal * _core(T, ntotal, x, m, sigma, epsilon, kij).ares
    result = zeros(Float64, length(x))

    function extensive_a(ntrial)
        total = sum(ntrial)
        xt = ntrial ./ total
        return total * _core(T, total, xt, m, sigma, epsilon, kij).ares
    end

    for k in eachindex(x)
        h = max(ntotal * 1.0e-6, abs(n[k]) * 1.0e-5)
        if n[k] > 1.1 * h
            np = copy(n)
            nm = copy(n)
            np[k] += h
            nm[k] -= h
            result[k] = (extensive_a(np) - extensive_a(nm)) / (2.0 * h)
        else
            n1 = copy(n)
            n2 = copy(n)
            n1[k] += h
            n2[k] += 2.0 * h
            result[k] = (-3.0 * base + 4.0 * extensive_a(n1) - extensive_a(n2)) /
                        (2.0 * h)
        end
    end
    return result
end

function _state_at_density(T, rho, x, m, sigma, epsilon, masses, kij)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    dt = max(T * 1.0e-4, 1.0e-5)
    aminus = _core(T - dt, rho, x, m, sigma, epsilon, kij).ares
    aplus = _core(T + dt, rho, x, m, sigma, epsilon, kij).ares
    da_dT = (aplus - aminus) / (2.0 * dt)

    Ares = R * T * c.ares
    Hres = R * T * (-T * da_dT + c.Z - 1.0)
    Sres = R * (-T * da_dT - c.ares)
    mures = _mures_RT(T, rho, x, m, sigma, epsilon, kij)
    lnphi = mures .- log(c.Z)
    rho_mass = rho * sum(x .* masses) / 1000.0

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho_mass,
        Z=c.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        converged=true
    )
end

function _failed_state(n)
    return (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        converged=false
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed temperature and molar density.
External units are K, mol/m³, Pa, and J/mol; `sigma_A` is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    xx, mm, ss, ee, kk, _ =
        _validate_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    c = _core(Float64(T_K), Float64(rho_mol_m3), xx, mm, ss, ee, kk)
    return (
        P_Pa=c.P,
        Z=c.Z,
        Ares_J_mol=R * Float64(T_K) * c.ares,
        converged=isfinite(c.P) && isfinite(c.Z) && c.Z > 0.0
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve density and return a homogeneous PC-SAFT state. `phase` is
`"stable"`, `"vapor"`, or `"liquid"`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    xx, mm, ss, ee, kk, masses =
        _validate_inputs(T_K, x, m, sigma_A, epsilon_K, kij;
                         molmass=molar_mass_g_mol)
    isfinite(P_Pa) && P_Pa > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    selected_phase = lowercase(String(phase))
    selected_phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    roots = _density_roots(Float64(T_K), Float64(P_Pa),
                           xx, mm, ss, ee, kk)
    rho = _select_density(roots, selected_phase, Float64(T_K),
                          xx, mm, ss, ee, kk)
    rho === nothing && return _failed_state(length(xx))

    return try
        _state_at_density(Float64(T_K), rho, xx, mm, ss, ee, masses, kk)
    catch
        _failed_state(length(xx))
    end
end

function _basic_phase(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    rho = _select_density(roots, phase, T, x, m, sigma, epsilon, kij)
    rho === nothing && return nothing
    return try
        c = _core(T, rho, x, m, sigma, epsilon, kij)
        c.Z > 0.0 || return nothing
        mu = _mures_RT(T, rho, x, m, sigma, epsilon, kij)
        (rho=rho, Z=c.Z, lnphi=mu .- log(c.Z))
    catch
        nothing
    end
end

function _logsumexp(values)
    vmax = maximum(values)
    return vmax + log(sum(exp.(values .- vmax)))
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij)
    liquid = _basic_phase(T, P, x, m, sigma, epsilon, kij, "liquid")
    liquid === nothing && return nothing

    y = copy(x)
    vapor = nothing
    for _ in 1:80
        vapor = _basic_phase(T, P, y, m, sigma, epsilon, kij, "vapor")
        vapor === nothing && return nothing
        liquid.rho > 1.0001 * vapor.rho || return nothing

        logweights = log.(x) .+ liquid.lnphi .- vapor.lnphi
        logsum = _logsumexp(logweights)
        ynew = exp.(logweights .- logsum)

        if maximum(abs.(ynew .- y)) < 2.0e-10
            vapor2 = _basic_phase(T, P, ynew, m, sigma, epsilon, kij, "vapor")
            vapor2 === nothing && return nothing
            liquid.rho > 1.0001 * vapor2.rho || return nothing
            lw = log.(x) .+ liquid.lnphi .- vapor2.lnphi
            return (_logsumexp(lw), ynew, liquid.rho, vapor2.rho)
        end
        y .= 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)
    end

    vapor === nothing && return nothing
    logweights = log.(x) .+ liquid.lnphi .- vapor.lnphi
    logsum = _logsumexp(logweights)
    yfinal = exp.(logweights .- logsum)
    return (logsum, yfinal, liquid.rho, vapor.rho)
end

function _failed_bubble(x)
    return (
        P_Pa=NaN,
        y_vapor=copy(x),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equating component
fugacities in distinct liquid and vapor density roots.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    x, mm, ss, ee, kk, _ =
        _validate_inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                         molmass=molar_mass_g_mol)
    length(x) == 2 || throw(ArgumentError("bubble_point requires a binary system"))
    all(v -> v > 0.0, x) ||
        throw(ArgumentError("both liquid mole fractions must be positive"))

    T = Float64(T_K)
    previous = nothing
    bracket = nothing
    exact = nothing

    for logP in range(log(1.0), log(1.0e9), length=100)
        P = exp(logP)
        trial = _bubble_residual(T, P, x, mm, ss, ee, kk)
        trial === nothing && continue
        f = trial[1]
        isfinite(f) || continue

        if abs(f) < 2.0e-9
            exact = (P, trial)
            break
        end
        if previous !== nothing && signbit(previous[2]) != signbit(f)
            bracket = (previous[1], logP)
            break
        end
        previous = (logP, f)
    end

    result = nothing
    Presult = NaN

    if exact !== nothing
        Presult, result = exact
    elseif bracket !== nothing
        lo, hi = bracket
        left = _bubble_residual(T, exp(lo), x, mm, ss, ee, kk)
        left === nothing && return _failed_bubble(x)
        flo = left[1]
        mid = 0.5 * (lo + hi)

        for _ in 1:80
            mid = 0.5 * (lo + hi)
            middle = _bubble_residual(T, exp(mid), x, mm, ss, ee, kk)
            middle === nothing && return _failed_bubble(x)
            fm = middle[1]

            if abs(fm) < 1.0e-9 || abs(hi - lo) < 2.0e-10
                result = middle
                break
            elseif signbit(flo) != signbit(fm)
                hi = mid
            else
                lo = mid
                flo = fm
            end
        end
        result === nothing &&
            (result = _bubble_residual(T, exp(mid), x, mm, ss, ee, kk))
        Presult = exp(mid)
    else
        return _failed_bubble(x)
    end

    result === nothing && return _failed_bubble(x)
    y = result[2] ./ sum(result[2])
    return (
        P_Pa=Presult,
        y_vapor=y,
        rho_liquid_mol_m3=result[3],
        rho_vapor_mol_m3=result[4],
        converged=isfinite(Presult) && abs(result[1]) < 2.0e-7
    )
end

end # module