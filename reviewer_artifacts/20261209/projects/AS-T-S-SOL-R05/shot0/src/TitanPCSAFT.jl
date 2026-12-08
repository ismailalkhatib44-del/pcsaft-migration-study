module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const MAX_ETA = 0.7405

# Gross and Sadowski (2001), Table 1. Rows correspond to powers 0:6,
# columns to the 0, 1, and 2 chain-length coefficients.
const ACOEF = [
     0.9105631445    -0.3084016918    -0.0906148351;
     0.6361281449     0.1860531159     0.4527842806;
     2.6861347891    -2.5030047259     0.5962700728;
   -26.547362491     21.419793629     -1.7241829131;
    97.759208784    -65.255885330     -4.1302112531;
  -159.59154087      83.318680481     13.776631870;
    91.297774084    -33.746922930     -8.6728470368
]

const BCOEF = [
     0.7240946941    -0.5755498075     0.0976883116;
     2.2382791861     0.6995095521    -0.2557574982;
    -4.0025849485     3.8925673390    -9.1558561530;
   -21.003576815    -17.215471648     20.642075974;
    26.855641363    192.67226447     -38.804430052;
   206.55133841    -161.82646165      93.626774077;
  -355.60235612    -165.20769346     -29.666905585
]

function _vectors(x, m, sigma_A, epsilon_K)
    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mv) == n || throw(DimensionMismatch("m must have the same length as x"))
    length(sv) == n || throw(DimensionMismatch("sigma_A must have the same length as x"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K must have the same length as x"))
    all(isfinite, xv) || throw(ArgumentError("x must contain finite values"))
    all(v -> v >= 0.0, xv) || throw(ArgumentError("mole fractions must be nonnegative"))
    abs(sum(xv) - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers m must be positive"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError("all segment diameters sigma_A must be positive"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be positive"))

    xv ./= sum(xv)
    return xv, mv, sv, ev
end

function _kij_matrix(kij, n)
    kv = Float64.(kij)
    size(kv) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    all(isfinite, kv) || throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(kv .- transpose(kv))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(kv))) <= 1.0e-10 ||
        throw(ArgumentError("kij must have a zero diagonal"))
    return 0.5 .* (kv .+ transpose(kv))
end

function _validate_temperature(T)
    Tf = Float64(T)
    isfinite(Tf) && Tf > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))
    return Tf
end

function _validate_pressure(P)
    Pf = Float64(P)
    isfinite(Pf) && Pf > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))
    return Pf
end

# Dimensionless residual Helmholtz energy and analytic compressibility
# factor at a specified molar density.
function _core(T, rho_mol, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    rho_mol > 0.0 || throw(DomainError(rho_mol, "molar density must be positive"))

    # Molecular number density in inverse cubic angstrom.
    rho = rho_mol * N_A / ANGSTROM3_PER_M3
    d = similar(sigma)
    @inbounds for i in 1:ncomp
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    mbar = dot(x, m)
    sums = zeros(Float64, 4)
    @inbounds for i in 1:ncomp
        xm = x[i] * m[i]
        sums[1] += xm
        sums[2] += xm * d[i]
        sums[3] += xm * d[i]^2
        sums[4] += xm * d[i]^3
    end

    zeta = (pi / 6.0) .* rho .* sums
    z0, z1, z2, eta = zeta
    0.0 < eta < MAX_ETA ||
        throw(DomainError(eta, "packing fraction must lie between zero and 0.7405"))
    om = 1.0 - eta

    Zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3.0 - eta) / (z0 * om^3)

    gii = similar(x)
    rhodg = similar(x)
    @inbounds for i in 1:ncomp
        q = d[i] / 2.0
        gii[i] = 1.0 / om + q * 3.0 * z2 / om^2 +
                 q^2 * 2.0 * z2^2 / om^3
        rhodg[i] = eta / om^2 +
                   q * (3.0 * z2 / om^2 + 6.0 * z2 * eta / om^3) +
                   q^2 * (4.0 * z2^2 / om^3 +
                          6.0 * z2^2 * eta / om^4)
    end

    Zhc = mbar * Zhs
    @inbounds for i in 1:ncomp
        Zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    chain1 = (mbar - 1.0) / mbar
    chain2 = chain1 * (mbar - 2.0) / mbar
    ai = Vector{Float64}(undef, 7)
    bi = Vector{Float64}(undef, 7)
    @inbounds for q in 1:7
        ai[q] = ACOEF[q, 1] + chain1 * ACOEF[q, 2] +
                chain2 * ACOEF[q, 3]
        bi[q] = BCOEF[q, 1] + chain1 * BCOEF[q, 2] +
                chain2 * BCOEF[q, 3]
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    epow = 1.0
    @inbounds for q in 1:7
        I1 += ai[q] * epow
        I2 += bi[q] * epow
        d_eta_I1 += q * ai[q] * epow
        d_eta_I2 += q * bi[q] * epow
        epow *= eta
    end

    C1den = 1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om^2 * (2.0 - eta)^2)
    C1 = 1.0 / C1den
    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    E1 = 0.0
    E2 = 0.0
    @inbounds for i in 1:ncomp, j in 1:ncomp
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        eT = epsilonij / T
        E1 += weight * eT
        E2 += weight * eT^2
    end

    Zdisp = -2.0 * pi * rho * d_eta_I1 * E1 -
            pi * rho * mbar *
            (C1 * d_eta_I2 + C2 * eta * I2) * E2
    Z = 1.0 + Zhc + Zdisp

    # BMCSL hard-sphere residual Helmholtz energy per segment.
    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log1p(-eta)
    ) / z0

    ahc = mbar * ahs
    @inbounds for i in 1:ncomp
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * pi * rho * I1 * E1 -
            pi * rho * mbar * C1 * I2 * E2
    ares = ahc + adisp
    P = Z * rho_mol * R * T

    return (ares=ares, Z=Z, P=P, eta=eta)
end

function _eta_scale(T, x, m, sigma, epsilon)
    d3sum = 0.0
    @inbounds for i in eachindex(x)
        d = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        d3sum += x[i] * m[i] * d^3
    end
    return (pi / 6.0) * (N_A / ANGSTROM3_PER_M3) * d3sum
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    eta / _eta_scale(T, x, m, sigma, epsilon)
end

function _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    return _core(T, rho, x, m, sigma, epsilon, kij).P
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    lowgrid = 10.0 .^ collect(range(-10.0, -3.0; length=145))
    highgrid = collect(range(0.00101, 0.74035; length=430))
    grid = vcat(lowgrid, highgrid)
    roots = Float64[]

    eta1 = grid[1]
    f1 = try
        _pressure_at_eta(T, eta1, x, m, sigma, epsilon, kij) - Ptarget
    catch
        NaN
    end

    for q in 2:length(grid)
        eta2 = grid[q]
        f2 = try
            _pressure_at_eta(T, eta2, x, m, sigma, epsilon, kij) - Ptarget
        catch
            NaN
        end

        if isfinite(f1) && isfinite(f2) && (f1 == 0.0 || signbit(f1) != signbit(f2))
            lo, hi = eta1, eta2
            flo, fhi = f1, f2
            if f1 == 0.0
                rooteta = eta1
            else
                for iter in 1:90
                    mid = 0.5 * (lo + hi)
                    fm = _pressure_at_eta(T, mid, x, m, sigma, epsilon, kij) - Ptarget
                    if abs(fm) <= max(1.0e-8 * Ptarget, 1.0e-5)
                        lo = hi = mid
                        break
                    elseif signbit(flo) != signbit(fm)
                        hi, fhi = mid, fm
                    else
                        lo, flo = mid, fm
                    end
                end
                rooteta = 0.5 * (lo + hi)
            end
            rho = _rho_from_eta(T, rooteta, x, m, sigma, epsilon)
            if isempty(roots) || abs(rho - roots[end]) > 1.0e-7 * max(rho, roots[end])
                push!(roots, rho)
            end
        end

        eta1, f1 = eta2, f2
    end
    sort!(roots)
    return roots
end

function _select_root(T, roots, x, m, sigma, epsilon, kij, phase)
    isempty(roots) && return NaN
    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    best = first(roots)
    bestg = Inf
    for rho in roots
        c = _core(T, rho, x, m, sigma, epsilon, kij)
        # Terms independent of density are omitted. This is the total
        # molar Gibbs energy divided by RT, up to an additive constant.
        g = log(rho) + c.ares + c.Z
        if g < bestg
            bestg = g
            best = rho
        end
    end
    return best
end

# Residual chemical potentials are evaluated as derivatives of
# N*a_res with respect to component mole number at fixed T and V.
# This directly enforces the thermodynamic definition and remains
# valid for arbitrary mixtures and trace components.
function _residual_chemical_potentials(T, rho_mol, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    n0 = copy(x)                 # total amount is one mole
    V = 1.0 / rho_mol
    result = Vector{Float64}(undef, ncomp)

    function total_residual(nvec)
        nt = sum(nvec)
        xx = nvec ./ nt
        rr = nt / V
        return nt * _core(T, rr, xx, m, sigma, epsilon, kij).ares
    end

    f0 = total_residual(n0)
    h = 1.0e-4
    @inbounds for k in 1:ncomp
        if n0[k] > 2.1h
            nm2 = copy(n0); nm2[k] -= 2.0h
            nm1 = copy(n0); nm1[k] -= h
            np1 = copy(n0); np1[k] += h
            np2 = copy(n0); np2[k] += 2.0h
            result[k] = (
                total_residual(nm2) - 8.0 * total_residual(nm1) +
                8.0 * total_residual(np1) - total_residual(np2)
            ) / (12.0h)
        else
            np1 = copy(n0); np1[k] += h
            np2 = copy(n0); np2[k] += 2.0h
            np3 = copy(n0); np3[k] += 3.0h
            np4 = copy(n0); np4[k] += 4.0h
            result[k] = (
                -25.0 * f0 + 48.0 * total_residual(np1) -
                36.0 * total_residual(np2) +
                16.0 * total_residual(np3) -
                3.0 * total_residual(np4)
            ) / (12.0h)
        end
    end
    return result
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    c.Z > 0.0 || throw(DomainError(c.Z, "fugacity requires positive Z"))
    mu = _residual_chemical_potentials(T, rho, x, m, sigma, epsilon, kij)
    return mu .- log(c.Z)
end

function _temperature_derivative_ares(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-4, 1.0e-3 * T)
    T > 2.1h || (h = T / 5.0)
    fm2 = _core(T - 2.0h, rho, x, m, sigma, epsilon, kij).ares
    fm1 = _core(T - h, rho, x, m, sigma, epsilon, kij).ares
    fp1 = _core(T + h, rho, x, m, sigma, epsilon, kij).ares
    fp2 = _core(T + 2.0h, rho, x, m, sigma, epsilon, kij).ares
    return (fm2 - 8.0fm1 + 8.0fp1 - fp2) / (12.0h)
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
        phi=fill(NaN, n),
        converged=false
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed temperature and molar density.
External units are K and mol/m^3; `sigma_A` is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _validate_temperature(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))
    xv, mv, sv, ev = _vectors(x, m, sigma_A, epsilon_K)
    kv = _kij_matrix(kij, length(xv))

    try
        c = _core(T, rho, xv, mv, sv, ev, kv)
        return (
            P_Pa=c.P,
            Z=c.Z,
            Ares_J_mol=R * T * c.ares,
            converged=all(isfinite, (c.P, c.Z, c.ares))
        )
    catch err
        if err isa DomainError
            return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
        end
        rethrow()
    end
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _validate_temperature(T_K)
    P = _validate_pressure(P_Pa)
    xv, mv, sv, ev = _vectors(x, m, sigma_A, epsilon_K)
    ncomp = length(xv)
    masses = Float64.(collect(molar_mass_g_mol))
    length(masses) == ncomp ||
        throw(DimensionMismatch("molar_mass_g_mol must have the same length as x"))
    all(v -> isfinite(v) && v > 0.0, masses) ||
        throw(ArgumentError("all molar masses must be positive"))
    kv = _kij_matrix(kij, ncomp)
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T, P, xv, mv, sv, ev, kv)
    rho = _select_root(T, roots, xv, mv, sv, ev, kv, ph)
    isfinite(rho) || return _failed_state(ncomp)

    try
        c = _core(T, rho, xv, mv, sv, ev, kv)
        da_dT = _temperature_derivative_ares(T, rho, xv, mv, sv, ev, kv)
        Ares = R * T * c.ares
        Hres = R * T * (-T * da_dT + c.Z - 1.0)
        # Residual entropy relative to the ideal gas at the same T and
        # molar density, consistent with the Helmholtz formulation.
        Sres = -R * (T * da_dT + c.ares)
        lnphi = _lnphi(T, rho, xv, mv, sv, ev, kv)
        mass_density = rho * dot(xv, masses) / 1000.0
        ok = all(isfinite, lnphi) &&
             all(isfinite, (rho, c.Z, Ares, Hres, Sres)) &&
             c.Z > 0.0
        return (
            rho_mol_m3=rho,
            rho_mass_kg_m3=mass_density,
            Z=c.Z,
            Ares_J_mol=Ares,
            Hres_J_mol=Hres,
            Sres_J_mol_K=Sres,
            lnphi=lnphi,
            phi=exp.(lnphi),
            converged=ok
        )
    catch err
        if err isa DomainError || err isa OverflowError
            return _failed_state(ncomp)
        end
        rethrow()
    end
end

function _phase_data(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing
    rho = phase == "liquid" ? last(roots) : first(roots)
    try
        lp = _lnphi(T, rho, x, m, sigma, epsilon, kij)
        all(isfinite, lp) || return nothing
        return (rho=rho, lnphi=lp, roots=roots)
    catch
        return nothing
    end
end

function _bubble_at_pressure(T, P, x, m, sigma, epsilon, kij)
    liquid = _phase_data(T, P, x, m, sigma, epsilon, kij, "liquid")
    liquid === nothing && return nothing

    # A mild volatility estimate gives the fixed-point iteration a
    # useful starting point without introducing critical-property data.
    score = epsilon .* m
    y = x .* exp.(-score ./ T)
    sum(y) > 0.0 || (y = copy(x))
    y ./= sum(y)

    vapor = nothing
    logsumK = NaN
    converged = false
    for iter in 1:100
        vapor = _phase_data(T, P, y, m, sigma, epsilon, kij, "vapor")
        vapor === nothing && return nothing
        lterms = log.(max.(x, 1.0e-300)) .+
                 liquid.lnphi .- vapor.lnphi
        lm = maximum(lterms)
        logsumK = lm + log(sum(exp.(lterms .- lm)))
        ynew = exp.(lterms .- logsumK)
        if maximum(abs.(ynew .- y)) < 2.0e-9
            y = ynew
            converged = true
            break
        end
        y .= 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)
    end
    converged || return nothing

    vapor = _phase_data(T, P, y, m, sigma, epsilon, kij, "vapor")
    vapor === nothing && return nothing
    liquid.rho > 1.05 * vapor.rho || return nothing

    lterms = log.(max.(x, 1.0e-300)) .+
             liquid.lnphi .- vapor.lnphi
    lm = maximum(lterms)
    logsumK = lm + log(sum(exp.(lterms .- lm)))
    objective = if logsumK > 50.0
        exp(50.0)
    elseif logsumK < -50.0
        -1.0
    else
        exp(logsumK) - 1.0
    end
    y = exp.(lterms .- logsumK)
    y ./= sum(y)
    return (
        objective=objective,
        y=y,
        rho_liquid=liquid.rho,
        rho_vapor=vapor.rho
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate the isothermal bubble point of a binary, non-associating
mixture by equality of component fugacities.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _validate_temperature(T_K)
    x, mv, sv, ev = _vectors(x_liquid, m, sigma_A, epsilon_K)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point currently requires exactly two components"))
    all(v -> v > 0.0, x) ||
        throw(ArgumentError("binary bubble-point mole fractions must both be positive"))
    masses = Float64.(collect(molar_mass_g_mol))
    length(masses) == 2 ||
        throw(DimensionMismatch("molar_mass_g_mol must have two entries"))
    all(v -> isfinite(v) && v > 0.0, masses) ||
        throw(ArgumentError("all molar masses must be positive"))
    kv = _kij_matrix(kij, 2)

    pressures = 10.0 .^ collect(range(2.0, 9.0; length=113))
    previous = nothing
    bracket = nothing

    for P in pressures
        value = _bubble_at_pressure(T, P, x, mv, sv, ev, kv)
        value === nothing && continue
        if abs(value.objective) < 1.0e-8
            return (
                P_Pa=P,
                y_vapor=value.y,
                rho_liquid_mol_m3=value.rho_liquid,
                rho_vapor_mol_m3=value.rho_vapor,
                converged=true
            )
        end
        if previous !== nothing &&
           signbit(previous.value.objective) != signbit(value.objective)
            bracket = (previous.P, P, previous.value, value)
            break
        end
        previous = (P=P, value=value)
    end

    if bracket === nothing
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    Plo, Phi, vlo, vhi = bracket
    best = abs(vlo.objective) < abs(vhi.objective) ? vlo : vhi
    Pbest = abs(vlo.objective) < abs(vhi.objective) ? Plo : Phi

    for iter in 1:70
        Pmid = sqrt(Plo * Phi)
        vmid = _bubble_at_pressure(T, Pmid, x, mv, sv, ev, kv)
        if vmid === nothing
            return (
                P_Pa=NaN,
                y_vapor=fill(NaN, 2),
                rho_liquid_mol_m3=NaN,
                rho_vapor_mol_m3=NaN,
                converged=false
            )
        end
        if abs(vmid.objective) < abs(best.objective)
            best, Pbest = vmid, Pmid
        end
        if abs(vmid.objective) < 2.0e-8 ||
           abs(log(Phi / Plo)) < 2.0e-9
            best, Pbest = vmid, Pmid
            break
        elseif signbit(vlo.objective) != signbit(vmid.objective)
            Phi, vhi = Pmid, vmid
        else
            Plo, vlo = Pmid, vmid
        end
    end

    return (
        P_Pa=Pbest,
        y_vapor=best.y,
        rho_liquid_mol_m3=best.rho_liquid,
        rho_vapor_mol_m3=best.rho_vapor,
        converged=isfinite(Pbest) && abs(best.objective) < 2.0e-6
    )
end

end