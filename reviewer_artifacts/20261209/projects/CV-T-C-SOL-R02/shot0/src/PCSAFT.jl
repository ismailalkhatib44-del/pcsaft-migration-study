module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.7404

# Rows are the a0, a1, a2 and b0, b1, b2 coefficient families;
# columns correspond to polynomial powers 0:6.
const ACOEF = [
     0.9105631445    0.6361281449    2.6861347891   -26.547362491    97.759208784   -159.59154087    91.297774084;
    -0.3084016918    0.1860531159   -2.5030047259    21.419793629   -65.255885330     83.318680481  -33.746922930;
    -0.0906148351    0.4527842806    0.5962700728    -1.7241829131   -4.1302112531    13.776631870   -8.6728470368
]

const BCOEF = [
     0.7240946941    2.2382791861   -4.0025849485   -21.003576815    26.855641363    206.55133841   -355.60235612;
    -0.5755498075    0.6995095521    3.8925673390   -17.215471648   192.67226447    -161.82646165   -165.20769346;
     0.0976883116   -0.2557574982   -9.1558561530    20.642075974   -38.804430052     93.626774077   -29.666905585
]

const ETA_GRID = let
    low = collect(10.0 .^ range(-12.0, -2.0; length=120))
    high = collect(range(0.01005, ETA_MAX; length=360))
    vcat(low, high)
end

function _thermo_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(DomainError(T_K, "temperature must be finite and positive"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))
    all(isfinite, xv) && all(isfinite, mv) &&
        all(isfinite, sv) && all(isfinite, ev) ||
        throw(ArgumentError("all component inputs must be finite"))
    any(v -> v < 0.0, xv) &&
        throw(DomainError(x, "mole fractions cannot be negative"))
    all(v -> v > 0.0, mv) ||
        throw(DomainError(m, "segment numbers must be positive"))
    all(v -> v > 0.0, sv) ||
        throw(DomainError(sigma_A, "segment diameters must be positive"))
    all(v -> v > 0.0, ev) ||
        throw(DomainError(epsilon_K, "epsilon/k values must be positive"))

    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(DomainError(x, "composition must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(DomainError(x, "mole fractions must sum to one"))
    xv ./= sx

    K = Matrix{Float64}(kij)
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, K) ||
        throw(ArgumentError("kij entries must be finite"))
    maximum(abs.(K .- transpose(K))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        K[i, i] = 0.0
    end
    any(v -> v >= 1.0, K) &&
        throw(DomainError(kij, "off-diagonal kij values must be less than one"))

    return T, xv, mv, sv, ev, K
end

function _state_inputs(T_K, x, m, sigma_A, epsilon_K,
                       molar_mass_g_mol, kij)
    T, xv, mv, sv, ev, K =
        _thermo_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    M = Float64.(collect(molar_mass_g_mol))
    length(M) == length(xv) ||
        throw(DimensionMismatch("molar_mass_g_mol must match the component count"))
    all(isfinite, M) && all(v -> v > 0.0, M) ||
        throw(DomainError(molar_mass_g_mol,
                          "molar masses must be finite and positive"))
    return T, xv, mv, sv, ev, M, K
end

function _ares_z(T, rho_mol, x, m, sigma, epsilon, kij)
    isfinite(rho_mol) && rho_mol > 0.0 ||
        throw(DomainError(rho_mol, "molar density must be finite and positive"))

    nc = length(x)
    rhoN = rho_mol * N_A / ANGSTROM3_PER_M3
    d = similar(sigma)
    for i in eachindex(d)
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    sums = zeros(4)
    for p in 0:3
        for i in 1:nc
            sums[p + 1] += x[i] * m[i] * d[i]^p
        end
    end
    zeta = (π / 6.0) .* rhoN .* sums
    eta = zeta[4]
    0.0 < eta < 1.0 ||
        throw(DomainError(eta, "packing fraction lies outside the PC-SAFT domain"))

    om = 1.0 - eta
    mbar = sum(x .* m)

    Zhs = eta / om +
          3.0 * zeta[2] * zeta[3] / (zeta[1] * om^2) +
          (3.0 - eta) * zeta[3]^3 / (zeta[1] * om^3)

    gii = zeros(nc)
    rho_dgii = zeros(nc)
    for i in 1:nc
        q = d[i] / 2.0
        gii[i] = 1.0 / om +
                 q * 3.0 * zeta[3] / om^2 +
                 q^2 * 2.0 * zeta[3]^2 / om^3
        rho_dgii[i] = eta / om^2 +
                       q * (3.0 * zeta[3] / om^2 +
                            6.0 * zeta[3] * eta / om^3) +
                       q^2 * (4.0 * zeta[3]^2 / om^3 +
                              6.0 * zeta[3]^2 * eta / om^4)
    end

    Zhc = mbar * Zhs
    for i in 1:nc
        Zhc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    ahs = (3.0 * zeta[2] * zeta[3] / om +
           zeta[3]^3 / (eta * om^2) +
           (zeta[3]^3 / eta^2 - zeta[1]) * log(om)) / zeta[1]

    ahc = mbar * ahs
    for i in 1:nc
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    C1den = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
            (1.0 - mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            (om^2 * (2.0 - eta)^2)
    C1 = inv(C1den)

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    ai = zeros(7)
    bi = zeros(7)
    chain1 = (mbar - 1.0) / mbar
    chain2 = chain1 * (mbar - 2.0) / mbar
    for j in 1:7
        ai[j] = ACOEF[1, j] + chain1 * ACOEF[2, j] +
                chain2 * ACOEF[3, j]
        bi[j] = BCOEF[1, j] + chain1 * BCOEF[2, j] +
                chain2 * BCOEF[3, j]
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    for j in 0:6
        ep = eta^j
        I1 += ai[j + 1] * ep
        I2 += bi[j + 1] * ep
        d_eta_I1 += (j + 1.0) * ai[j + 1] * ep
        d_eta_I2 += (j + 1.0) * bi[j + 1] * ep
    end

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:nc, j in 1:nc
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        mix1 += weight * eij / T
        mix2 += weight * (eij / T)^2
    end

    adisp = -2.0 * π * rhoN * I1 * mix1 -
            π * rhoN * mbar * C1 * I2 * mix2

    Zdisp = -2.0 * π * rhoN * d_eta_I1 * mix1 -
            π * rhoN * mbar *
            (C1 * d_eta_I2 + C2 * eta * I2) * mix2

    ares = ahc + adisp
    Z = 1.0 + Zhc + Zdisp
    return (a=ares, Z=Z, eta=eta, ahc=ahc, adisp=adisp)
end

function _pressure_at(T, rho, x, m, sigma, epsilon, kij)
    q = _ares_z(T, rho, x, m, sigma, epsilon, kij)
    return q.Z * R * T * rho, q
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-3, 1.0e-5 * T)
    h = min(h, 0.2 * T)
    am2 = _ares_z(T - 2.0h, rho, x, m, sigma, epsilon, kij).a
    am1 = _ares_z(T - h, rho, x, m, sigma, epsilon, kij).a
    ap1 = _ares_z(T + h, rho, x, m, sigma, epsilon, kij).a
    ap2 = _ares_z(T + 2.0h, rho, x, m, sigma, epsilon, kij).a
    return (am2 - 8.0 * am1 + 8.0 * ap1 - ap2) / (12.0 * h)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    base = _ares_z(T, rho, x, m, sigma, epsilon, kij)
    base.Z > 0.0 ||
        throw(DomainError(base.Z, "fugacity is undefined for nonpositive Z"))

    nc = length(x)
    result = zeros(nc)
    V = inv(rho)
    h0 = 1.0e-5

    function extensive_a(nvec)
        nt = sum(nvec)
        xt = nvec ./ nt
        rhot = nt / V
        return nt * _ares_z(T, rhot, xt, m, sigma, epsilon, kij).a
    end

    F0 = base.a
    for k in 1:nc
        if x[k] > 2.0h0
            np = copy(x)
            nm = copy(x)
            np[k] += h0
            nm[k] -= h0
            mu_res = (extensive_a(np) - extensive_a(nm)) / (2.0h0)
        else
            n1 = copy(x)
            n2 = copy(x)
            n1[k] += h0
            n2[k] += 2.0h0
            mu_res = (-3.0 * F0 + 4.0 * extensive_a(n1) -
                      extensive_a(n2)) / (2.0h0)
        end
        result[k] = mu_res - log(base.Z)
    end
    return result
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    s3 = sum(x .* m .* d.^3)

    rho_of_eta(eta) =
        (6.0 * eta / (π * s3)) * ANGSTROM3_PER_M3 / N_A

    function residual(eta)
        rho = rho_of_eta(eta)
        pcalc, _ = _pressure_at(T, rho, x, m, sigma, epsilon, kij)
        return pcalc - P
    end

    roots_eta = Float64[]
    ep = ETA_GRID[1]
    fp = residual(ep)

    for idx in 2:length(ETA_GRID)
        ec = ETA_GRID[idx]
        fc = residual(ec)

        if isfinite(fp) && fp == 0.0
            push!(roots_eta, ep)
        elseif isfinite(fp) && isfinite(fc) && signbit(fp) != signbit(fc)
            lo, hi = ep, ec
            flo, fhi = fp, fc
            mid = 0.5 * (lo + hi)
            for _ in 1:100
                mid = 0.5 * (lo + hi)
                fm = residual(mid)
                if abs(fm) <= max(1.0e-7, 1.0e-11 * P) ||
                   (hi - lo) <= 1.0e-13 * max(1.0, mid)
                    break
                end
                if signbit(flo) != signbit(fm)
                    hi, fhi = mid, fm
                else
                    lo, flo = mid, fm
                end
            end
            push!(roots_eta, mid)
        end
        ep, fp = ec, fc
    end

    if isfinite(fp) && fp == 0.0
        push!(roots_eta, ep)
    end
    sort!(roots_eta)

    roots = Float64[]
    for eta in roots_eta
        rho = rho_of_eta(eta)
        if isempty(roots) || abs(rho - roots[end]) >
                             1.0e-8 * max(1.0, rho)
            push!(roots, rho)
        end
    end
    return roots
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    elseif phase == "stable"
        scores = Float64[]
        for rho in roots
            q = _ares_z(T, rho, x, m, sigma, epsilon, kij)
            push!(scores, q.a + q.Z - 1.0 - log(q.Z))
        end
        return roots[argmin(scores)]
    end
    throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
end

function _phase_props(T, P, x, m, sigma, epsilon, kij, phase)
    rho = _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    rho === nothing && return nothing
    q = _ares_z(T, rho, x, m, sigma, epsilon, kij)
    q.Z > 0.0 || return nothing
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij)
    return (rho=rho, Z=q.Z, a=q.a, lnphi=lnphi)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed temperature and molar density.
External units are K, mol/m³, Pa, and J/mol; `sigma_A` is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A,
                           epsilon_K, kij)
    T, xv, mv, sv, ev, K =
        _thermo_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(DomainError(rho_mol_m3,
                          "molar density must be finite and positive"))

    P, q = _pressure_at(T, rho, xv, mv, sv, ev, K)
    ok = isfinite(P) && P > 0.0 && isfinite(q.Z) && q.Z > 0.0
    return (
        P_Pa=P,
        Z=q.Z,
        Ares_J_mol=R * T * q.a,
        rho_mol_m3=rho,
        converged=ok
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, mv, sv, ev, M, K =
        _state_inputs(T_K, x, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(DomainError(P_Pa, "pressure must be finite and positive"))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    rho = _select_density(T, P, xv, mv, sv, ev, K, ph)
    if rho === nothing
        return (
            rho_mol_m3=NaN,
            rho_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=fill(NaN, length(xv)),
            converged=false
        )
    end

    q = _ares_z(T, rho, xv, mv, sv, ev, K)
    dadt = _temperature_derivative(T, rho, xv, mv, sv, ev, K)
    lnphi = _lnphi(T, rho, xv, mv, sv, ev, K)

    Ares = R * T * q.a
    Hres = R * T * (-T * dadt + q.Z - 1.0)
    # Residual entropy uses the same-density ideal-gas reference,
    # consistent with the supplied benchmark convention.
    Sres = -R * (q.a + T * dadt)
    rho_mass = rho * sum(xv .* M) / 1000.0

    ok = all(isfinite, (rho, q.Z, Ares, Hres, Sres)) &&
         q.Z > 0.0 && all(isfinite, lnphi)

    return (
        rho_mol_m3=rho,
        rho_kg_m3=rho_mass,
        Z=q.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        converged=ok
    )
end

function _vle_at_pressure(T, P, x, m, sigma, epsilon, kij, y0)
    liq = _phase_props(T, P, x, m, sigma, epsilon, kij, "liquid")
    liq === nothing && return (ok=false,)

    y = copy(y0)
    sy = sum(y)
    sy > 0.0 || (y .= 0.5)
    y ./= sum(y)

    vapor = nothing
    converged_y = false
    for _ in 1:40
        vapor = _phase_props(T, P, y, m, sigma, epsilon, kij, "vapor")
        vapor === nothing && return (ok=false,)
        liq.rho > 1.005 * vapor.rho || return (ok=false,)

        logw = fill(-Inf, length(x))
        for i in eachindex(x)
            if x[i] > 0.0
                logw[i] = log(x[i]) + liq.lnphi[i] - vapor.lnphi[i]
            end
        end
        shift = maximum(logw)
        isfinite(shift) || return (ok=false,)
        ynew = exp.(logw .- shift)
        ynew ./= sum(ynew)

        if maximum(abs.(ynew .- y)) < 2.0e-10
            y = ynew
            converged_y = true
            break
        end
        y .= 0.45 .* y .+ 0.55 .* ynew
        y ./= sum(y)
    end

    vapor = _phase_props(T, P, y, m, sigma, epsilon, kij, "vapor")
    vapor === nothing && return (ok=false,)
    liq.rho > 1.005 * vapor.rho || return (ok=false,)

    logterms = fill(-Inf, length(x))
    for i in eachindex(x)
        if x[i] > 0.0
            logterms[i] = log(x[i]) + liq.lnphi[i] - vapor.lnphi[i]
        end
    end
    shift = maximum(logterms)
    logS = shift + log(sum(exp.(logterms .- shift)))

    return (
        ok=true,
        f=logS,
        y=y,
        rhoL=liq.rho,
        rhoV=vapor.rho,
        yconverged=converged_y
    )
end

_bubble_result(P, sol, converged) = (
    P_Pa=P,
    y_vapor=sol.y ./ sum(sol.y),
    rho_liquid_mol_m3=sol.rhoL,
    rho_vapor_mol_m3=sol.rhoV,
    converged=converged
)

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point from equality of component
fugacities in the liquid and vapor phases.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mv, sv, ev, M, K =
        _state_inputs(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    yguess = copy(x)
    if count(v -> v > 0.0, yguess) == 1
        yguess .= x
    elseif maximum(yguess) - minimum(yguess) < 1.0e-14
        yguess .= (0.55, 0.45)
    end
    yguess ./= sum(yguess)

    last = nothing
    bracket = nothing
    pressures = 10.0 .^ range(1.0, 9.0; length=90)

    for P in pressures
        sol = _vle_at_pressure(T, P, x, mv, sv, ev, K, yguess)
        if !sol.ok
            last = nothing
            continue
        end

        if abs(sol.f) < 1.0e-8
            return _bubble_result(P, sol, sol.yconverged)
        end

        rec = (P=P, f=sol.f, y=sol.y, sol=sol)
        if last !== nothing && signbit(last.f) != signbit(rec.f)
            bracket = (last, rec)
            break
        end
        last = rec
        yguess = sol.y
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

    lo, hi = bracket
    for _ in 1:70
        Pmid = sqrt(lo.P * hi.P)
        y0 = 0.5 .* (lo.y .+ hi.y)
        sol = _vle_at_pressure(T, Pmid, x, mv, sv, ev, K, y0)
        if !sol.ok
            return (
                P_Pa=NaN,
                y_vapor=fill(NaN, 2),
                rho_liquid_mol_m3=NaN,
                rho_vapor_mol_m3=NaN,
                converged=false
            )
        end

        mid = (P=Pmid, f=sol.f, y=sol.y, sol=sol)
        if abs(mid.f) < 1.0e-9 ||
           abs(log(hi.P / lo.P)) < 1.0e-10
            return _bubble_result(Pmid, sol, sol.yconverged)
        end

        if signbit(lo.f) != signbit(mid.f)
            hi = mid
        else
            lo = mid
        end
    end

    best = abs(lo.f) < abs(hi.f) ? lo : hi
    return _bubble_result(best.P, best.sol,
                          best.sol.yconverged && abs(best.f) < 1.0e-7)
end

end # module