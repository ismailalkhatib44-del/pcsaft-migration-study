module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_LIMIT = 0.7404

const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891,
   -26.547362491, 97.759208784, -159.59154087,
    91.297774084
)
const A1 = (
   -0.3084016918, 0.1860531159, -2.5030047259,
    21.419793629, -65.255885330, 83.318680481,
   -33.746922930
)
const A2 = (
   -0.0906148351, 0.4527842806, 0.5962700728,
   -1.7241829131, -4.1302112531, 13.776631870,
   -8.6728470368
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485,
   -21.003576815, 26.855641363, 206.55133841,
   -355.60235612
)
const B1 = (
   -0.5755498075, 0.6995095521, 3.8925673390,
   -17.215471648, 192.67226447, -161.82646165,
   -165.20769346
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530,
    20.642075974, -38.804430052, 93.626774077,
   -29.666905585
)

function _inputs(T, x, m, sigma, epsilon, kij; pressure=nothing,
                 density=nothing, molar_mass=nothing)
    T = Float64(T)
    isfinite(T) && T > 0 || throw(ArgumentError("temperature must be positive and finite"))

    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))
    n = length(xx)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))
    all(isfinite, xx) && all(v -> v >= 0, xx) ||
        throw(ArgumentError("composition entries must be finite and nonnegative"))
    sx = sum(xx)
    isfinite(sx) && sx > 0 || throw(ArgumentError("composition must have a positive sum"))
    xx ./= sx

    all(v -> isfinite(v) && v > 0, mm) ||
        throw(ArgumentError("all segment numbers m must be positive and finite"))
    all(v -> isfinite(v) && v > 0, ss) ||
        throw(ArgumentError("all sigma_A values must be positive and finite"))
    all(v -> isfinite(v) && v > 0, ee) ||
        throw(ArgumentError("all epsilon_K values must be positive and finite"))

    kk = Float64.(Matrix(kij))
    size(kk) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-component square matrix"))
    all(isfinite, kk) || throw(ArgumentError("kij entries must be finite"))
    maximum(abs.(kk .- transpose(kk))) <= 1e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(kk[i, i]) <= 1e-12, 1:n) ||
        throw(ArgumentError("kij must have a zero diagonal"))
    all(1 - kk[i, j] > 0 for i in 1:n for j in 1:n) ||
        throw(ArgumentError("all unlike energy factors 1-kij must be positive"))

    if pressure !== nothing
        p = Float64(pressure)
        isfinite(p) && p > 0 ||
            throw(ArgumentError("pressure must be positive and finite"))
    end
    if density !== nothing
        r = Float64(density)
        isfinite(r) && r > 0 ||
            throw(ArgumentError("molar density must be positive and finite"))
    end
    if molar_mass !== nothing
        mw = Float64.(collect(molar_mass))
        length(mw) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must have one entry per component"))
        all(v -> isfinite(v) && v > 0, mw) ||
            throw(ArgumentError("molar masses must be positive and finite"))
    end

    return T, xx, mm, ss, ee, kk
end

@inline function _diameters(T, sigma, epsilon)
    return sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))
end

function _coefficients(mbar)
    f1 = (mbar - 1) / mbar
    f2 = f1 * (mbar - 2) / mbar
    aa = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bb = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    return aa, bb
end

@inline function _poly(c, eta)
    value = c[7]
    for i in 6:-1:1
        value = muladd(value, eta, c[i])
    end
    return value
end

"""
Dimensionless residual Helmholtz energy Ares/(NRT).
`x` is normally normalized. The implementation contains no compound lookup.
"""
function _ares(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_num = rho_mol * N_A * 1e-30
    d = _diameters(T, sigma, epsilon)
    mbar = sum(x .* m)

    z0 = (pi / 6) * rho_num * sum(x .* m)
    z1 = (pi / 6) * rho_num * sum(x .* m .* d)
    z2 = (pi / 6) * rho_num * sum(x .* m .* d.^2)
    z3 = (pi / 6) * rho_num * sum(x .* m .* d.^3)

    (z0 > 0 && z3 > 0 && z3 < 1) || return NaN

    om = 1 - z3
    z23 = z2^3
    ahs = (
        3z1 * z2 / om +
        z23 / (z3 * om^2) +
        (z23 / z3^2 - z0) * log(om)
    ) / z0

    chain = 0.0
    for i in eachindex(x)
        q = d[i] / 2
        gii = 1 / om + q * 3z2 / om^2 + q^2 * 2z2^2 / om^3
        gii > 0 || return NaN
        chain += x[i] * (m[i] - 1) * log(gii)
    end
    ahc = mbar * ahs - chain

    aa, bb = _coefficients(mbar)
    I1 = _poly(aa, z3)
    I2 = _poly(bb, z3)

    cden = 1 +
        mbar * (8z3 - 2z3^2) / om^4 +
        (1 - mbar) *
        (20z3 - 27z3^2 + 12z3^3 - 2z3^4) /
        ((1 - z3) * (2 - z3))^2
    C1 = inv(cden)

    M1 = 0.0
    M2 = 0.0
    for i in eachindex(x), j in eachindex(x)
        sigmaij = (sigma[i] + sigma[j]) / 2
        eijT = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        M1 += weight * eijT
        M2 += weight * eijT^2
    end

    adisp = -2pi * rho_num * I1 * M1 -
             pi * rho_num * mbar * C1 * I2 * M2
    return ahc + adisp
end

function _zfactor(T, rho, x, m, sigma, epsilon, kij)
    h = 2.0e-5
    am2 = _ares(T, rho * exp(-2h), x, m, sigma, epsilon, kij)
    am1 = _ares(T, rho * exp(-h),  x, m, sigma, epsilon, kij)
    ap1 = _ares(T, rho * exp(h),   x, m, sigma, epsilon, kij)
    ap2 = _ares(T, rho * exp(2h),  x, m, sigma, epsilon, kij)
    derivative = (am2 - 8am1 + 8ap1 - ap2) / (12h)
    return 1 + derivative
end

function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    Z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
    return rho * R * T * Z, Z
end

function _eta(T, rho, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    return (pi / 6) * rho * N_A * 1e-30 * sum(x .* m .* d.^3)
end

function _rho_max(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    denom = sum(x .* m .* d.^3)
    return ETA_LIMIT * 6 / (pi * denom) * 1e30 / N_A
end

function _bisect_density(T, P, lo, hi, x, m, sigma, epsilon, kij)
    flo = first(_pressure_raw(T, lo, x, m, sigma, epsilon, kij)) - P
    fhi = first(_pressure_raw(T, hi, x, m, sigma, epsilon, kij)) - P
    isfinite(flo) && isfinite(fhi) && flo * fhi <= 0 || return NaN

    for _ in 1:100
        mid = (lo + hi) / 2
        fmid = first(_pressure_raw(T, mid, x, m, sigma, epsilon, kij)) - P
        isfinite(fmid) || return NaN
        if abs(fmid) <= max(1e-6, 1e-11 * P) ||
           hi - lo <= 1e-11 * max(mid, 1.0)
            return mid
        end
        if flo * fmid <= 0
            hi = mid
            fhi = fmid
        else
            lo = mid
            flo = fmid
        end
    end
    return (lo + hi) / 2
end

function _phase_root(T, P, x, m, sigma, epsilon, kij, phase)
    hi = _rho_max(T, x, m, sigma, epsilon)
    ideal = P / (R * T)
    lo = max(ideal * 1e-9, 1e-12)
    lo < hi || return NaN

    grid = exp.(range(log(lo), log(hi), length=260))

    if phase == :vapor
        rprev = grid[1]
        fprev = first(_pressure_raw(T, rprev, x, m, sigma, epsilon, kij)) - P
        for q in 2:length(grid)
            r = grid[q]
            f = first(_pressure_raw(T, r, x, m, sigma, epsilon, kij)) - P
            if isfinite(fprev) && isfinite(f) && fprev * f <= 0
                return _bisect_density(T, P, rprev, r, x, m, sigma, epsilon, kij)
            end
            rprev, fprev = r, f
        end
    else
        rprev = grid[end]
        fprev = first(_pressure_raw(T, rprev, x, m, sigma, epsilon, kij)) - P
        for q in (length(grid)-1):-1:1
            r = grid[q]
            f = first(_pressure_raw(T, r, x, m, sigma, epsilon, kij)) - P
            if isfinite(fprev) && isfinite(f) && fprev * f <= 0
                return _bisect_density(T, P, r, rprev, x, m, sigma, epsilon, kij)
            end
            rprev, fprev = r, f
        end
    end
    return NaN
end

function _all_roots(T, P, x, m, sigma, epsilon, kij)
    hi = _rho_max(T, x, m, sigma, epsilon)
    ideal = P / (R * T)
    lo = max(ideal * 1e-9, 1e-12)
    lo < hi || return Float64[]

    grid = exp.(range(log(lo), log(hi), length=360))
    roots = Float64[]
    rprev = grid[1]
    fprev = first(_pressure_raw(T, rprev, x, m, sigma, epsilon, kij)) - P

    for q in 2:length(grid)
        r = grid[q]
        f = first(_pressure_raw(T, r, x, m, sigma, epsilon, kij)) - P
        if isfinite(fprev) && isfinite(f) && fprev * f <= 0
            root = _bisect_density(T, P, rprev, r, x, m, sigma, epsilon, kij)
            if isfinite(root) &&
               (isempty(roots) || abs(root - roots[end]) > 1e-7 * max(root, 1.0))
                push!(roots, root)
            end
        end
        rprev, fprev = r, f
    end
    return roots
end

function _select_root(T, P, x, m, sigma, epsilon, kij, phase)
    if phase == :vapor || phase == :liquid
        return _phase_root(T, P, x, m, sigma, epsilon, kij, phase)
    end

    roots = _all_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN
    length(roots) == 1 && return roots[1]

    best = roots[1]
    bestg = Inf
    for rho in roots
        a = _ares(T, rho, x, m, sigma, epsilon, kij)
        Z = P / (rho * R * T)
        g = log(rho) + a + Z
        if isfinite(g) && g < bestg
            bestg = g
            best = rho
        end
    end
    return best
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = 1e-4 * T
    fm2 = _ares(T - 2h, rho, x, m, sigma, epsilon, kij)
    fm1 = _ares(T - h,  rho, x, m, sigma, epsilon, kij)
    fp1 = _ares(T + h,  rho, x, m, sigma, epsilon, kij)
    fp2 = _ares(T + 2h, rho, x, m, sigma, epsilon, kij)
    return (fm2 - 8fm1 + 8fp1 - fp2) / (12h)
end

function _total_ares(T, rho0, nvec, m, sigma, epsilon, kij)
    nt = sum(nvec)
    nt > 0 || return NaN
    xx = nvec ./ nt
    return nt * _ares(T, rho0 * nt, xx, m, sigma, epsilon, kij)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    ncomp = length(x)
    values = Vector{Float64}(undef, ncomp)
    h = 2e-5

    for k in 1:ncomp
        if x[k] > 2h
            nm2 = copy(x); nm2[k] -= 2h
            nm1 = copy(x); nm1[k] -= h
            np1 = copy(x); np1[k] += h
            np2 = copy(x); np2[k] += 2h
            fm2 = _total_ares(T, rho, nm2, m, sigma, epsilon, kij)
            fm1 = _total_ares(T, rho, nm1, m, sigma, epsilon, kij)
            fp1 = _total_ares(T, rho, np1, m, sigma, epsilon, kij)
            fp2 = _total_ares(T, rho, np2, m, sigma, epsilon, kij)
            mu = (fm2 - 8fm1 + 8fp1 - fp2) / (12h)
        else
            n0 = copy(x)
            n1 = copy(x); n1[k] += h
            n2 = copy(x); n2[k] += 2h
            f0 = _total_ares(T, rho, n0, m, sigma, epsilon, kij)
            f1 = _total_ares(T, rho, n1, m, sigma, epsilon, kij)
            f2 = _total_ares(T, rho, n2, m, sigma, epsilon, kij)
            mu = (-3f0 + 4f1 - f2) / (2h)
        end
        values[k] = mu - log(Z)
    end
    return values
end

function _state_at_density(T, rho, x, m, sigma, epsilon, kij)
    P, Z = _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    a = _ares(T, rho, x, m, sigma, epsilon, kij)
    daT = _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)

    valid = all(isfinite, (P, Z, a, daT)) &&
            P > 0 && Z > 0 &&
            _eta(T, rho, x, m, sigma, epsilon) < ETA_LIMIT

    if !valid
        return (
            rho_mol_m3=rho, Z=Z, Ares_J_mol=NaN,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            lnphi=fill(NaN, length(x)), converged=false
        )
    end

    Ares = R * T * a
    Hres = R * T * (-T * daT + Z - 1)
    Sres = R * (-T * daT - a + log(Z))
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    valid &= all(isfinite, lnphi)

    return (
        rho_mol_m3=rho,
        Z=Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        converged=valid
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a fixed molar density. External units are
K, mol/m^3, Pa, and J/mol. Segment diameters are supplied in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, mm, ss, ee, kk = _inputs(
        T_K, x, m, sigma_A, epsilon_K, kij; density=rho_mol_m3
    )
    rho = Float64(rho_mol_m3)
    state = _state_at_density(T, rho, xx, mm, ss, ee, kk)
    P = rho * R * T * state.Z
    return (
        P_Pa=P,
        Z=state.Z,
        Ares_J_mol=state.Ares_J_mol,
        converged=state.converged
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is `"vapor"`, `"liquid"`, or `"stable"`.
The stable choice minimizes molar Gibbs energy among the discovered roots.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, mm, ss, ee, kk = _inputs(
        T_K, x, m, sigma_A, epsilon_K, kij;
        pressure=P_Pa, molar_mass=molar_mass_g_mol
    )
    p = lowercase(String(phase))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    psym = p == "stable" ? :stable : (p == "vapor" ? :vapor : :liquid)

    rho = _select_root(T, Float64(P_Pa), xx, mm, ss, ee, kk, psym)
    if !isfinite(rho)
        return (
            rho_mol_m3=NaN, Z=NaN, Ares_J_mol=NaN,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            lnphi=fill(NaN, length(xx)), converged=false
        )
    end
    return _state_at_density(T, rho, xx, mm, ss, ee, kk)
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij; initial_y=nothing)
    rhoL = _phase_root(T, P, x, m, sigma, epsilon, kij, :liquid)
    isfinite(rhoL) || return (valid=false, f=NaN, y=fill(NaN, 2), rhoL=NaN, rhoV=NaN)

    PL, ZL = _pressure_raw(T, rhoL, x, m, sigma, epsilon, kij)
    isfinite(ZL) && ZL > 0 ||
        return (valid=false, f=NaN, y=fill(NaN, 2), rhoL=NaN, rhoV=NaN)
    lnphiL = _lnphi(T, rhoL, x, m, sigma, epsilon, kij, ZL)

    y = initial_y === nothing ? copy(x) : copy(initial_y)
    y .= max.(y, 1e-14)
    y ./= sum(y)
    converged = false
    rhoV = NaN

    for _ in 1:70
        rhoV = _phase_root(T, P, y, m, sigma, epsilon, kij, :vapor)
        isfinite(rhoV) ||
            return (valid=false, f=NaN, y=y, rhoL=rhoL, rhoV=NaN)
        PV, ZV = _pressure_raw(T, rhoV, y, m, sigma, epsilon, kij)
        isfinite(ZV) && ZV > 0 ||
            return (valid=false, f=NaN, y=y, rhoL=rhoL, rhoV=rhoV)
        lnphiV = _lnphi(T, rhoV, y, m, sigma, epsilon, kij, ZV)
        kval = exp.(clamp.(lnphiL .- lnphiV, -50.0, 50.0))
        trial = x .* kval
        st = sum(trial)
        isfinite(st) && st > 0 ||
            return (valid=false, f=NaN, y=y, rhoL=rhoL, rhoV=rhoV)
        trial ./= st
        err = maximum(abs.(trial .- y))
        y .= 0.75 .* trial .+ 0.25 .* y
        y ./= sum(y)
        if err < 2e-10
            converged = true
            break
        end
    end

    converged ||
        return (valid=false, f=NaN, y=y, rhoL=rhoL, rhoV=rhoV)

    rhoV = _phase_root(T, P, y, m, sigma, epsilon, kij, :vapor)
    isfinite(rhoV) ||
        return (valid=false, f=NaN, y=y, rhoL=rhoL, rhoV=NaN)
    _, ZV = _pressure_raw(T, rhoV, y, m, sigma, epsilon, kij)
    lnphiV = _lnphi(T, rhoV, y, m, sigma, epsilon, kij, ZV)
    kval = exp.(clamp.(lnphiL .- lnphiV, -50.0, 50.0))
    s = sum(x .* kval)
    yfinal = x .* kval
    yfinal ./= sum(yfinal)

    separated = rhoL > 1.001 * rhoV
    valid = separated && isfinite(s) && s > 0 &&
            all(isfinite, yfinal) && all(isfinite, lnphiL) && all(isfinite, lnphiV)
    return (valid=valid, f=log(s), y=yfinal, rhoL=rhoL, rhoV=rhoV)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equality of component
fugacities. Returns pressure, normalized vapor composition, and both molar
densities. A non-two-phase or failed calculation is reported with
`converged=false`.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mm, ss, ee, kk = _inputs(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol
    )
    length(x) == 2 ||
        throw(ArgumentError("bubble_point supports exactly two components"))

    pressures = exp.(range(log(10.0), log(1.0e9), length=72))
    have_prev = false
    prevP = NaN
    prevR = nothing
    lowerP = NaN
    upperP = NaN
    lowerR = nothing
    upperR = nothing
    yguess = copy(x)

    for P in pressures
        result = _bubble_residual(T, P, x, mm, ss, ee, kk; initial_y=yguess)
        if result.valid
            yguess = result.y
            if have_prev && prevR.f * result.f <= 0
                lowerP, upperP = prevP, P
                lowerR, upperR = prevR, result
                break
            end
            have_prev = true
            prevP = P
            prevR = result
        else
            have_prev = false
        end
    end

    if !isfinite(lowerP)
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    best = abs(lowerR.f) < abs(upperR.f) ? lowerR : upperR
    bestP = abs(lowerR.f) < abs(upperR.f) ? lowerP : upperP

    for _ in 1:55
        midP = exp((log(lowerP) + log(upperP)) / 2)
        guess = (lowerR.y .+ upperR.y) ./ 2
        midR = _bubble_residual(T, midP, x, mm, ss, ee, kk; initial_y=guess)
        midR.valid || break

        if abs(midR.f) < abs(best.f)
            best = midR
            bestP = midP
        end
        if abs(midR.f) < 2e-9 ||
           abs(log(upperP / lowerP)) < 2e-9
            best = midR
            bestP = midP
            break
        end
        if lowerR.f * midR.f <= 0
            upperP, upperR = midP, midR
        else
            lowerP, lowerR = midP, midR
        end
    end

    ok = best.valid && abs(best.f) < 2e-6
    return (
        P_Pa=bestP,
        y_vapor=best.y ./ sum(best.y),
        rho_liquid_mol_m3=best.rhoL,
        rho_vapor_mol_m3=best.rhoV,
        converged=ok
    )
end

end