module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ETA_MAX = 0.7404
const PI6 = π / 6.0

const A0 = [
    0.91056314451539, 0.63612814494991, 2.68613478913903,
   -26.5473624914884, 97.7592087835073, -159.591540865600,
    91.2977740839123
]
const A1 = [
   -0.30840169182720, 0.18605311591713, -2.50300472586548,
    21.4197936296668, -65.2558853303492, 83.3186804808856,
   -33.7469229297323
]
const A2 = [
   -0.09061483509767, 0.45278428063920, 0.59627007280101,
   -1.72418291311787, -4.13021125311661, 13.7766318697211,
   -8.67284703679646
]
const B0 = [
    0.72409469413165, 2.23827918609380, -4.00258494897342,
   -21.0035768148465, 26.8556413627132, 206.551338406619,
   -355.602356120146
]
const B1 = [
   -0.57554980753450, 0.69950955214436, 3.89256733821607,
   -17.2154716477721, 192.672264469745, -161.826461651658,
   -165.207693460561
]
const B2 = [
    0.09768831158356, -0.25575749816100, -9.15585615397321,
    20.6420759743724, -38.804430052, 93.626774077,
    -29.6669055851473
]

function _as_phase(phase)
    s = lowercase(String(phase))
    s in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    return Symbol(s)
end

function _validate(T, P, x, m, sigma, epsilon, molar_mass, kij;
                   require_pressure=true)
    T isa Real && isfinite(T) && T > 0 ||
        throw(ArgumentError("temperature must be positive"))

    if require_pressure
        P isa Real && isfinite(P) && P > 0 ||
            throw(ArgumentError("pressure must be positive"))
    end

    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))
    mw = Float64.(collect(molar_mass))
    kk = Float64.(kij)

    n = length(xx)
    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mm) == n || throw(ArgumentError("m has the wrong length"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(mw) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    size(kk) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))

    all(isfinite, xx) && all(isfinite, mm) && all(isfinite, ss) &&
    all(isfinite, ee) && all(isfinite, mw) && all(isfinite, kk) ||
        throw(ArgumentError("all inputs must be finite"))

    all(xx .>= 0.0) || throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-7 ||
        throw(ArgumentError("composition must be sum-normalized"))
    xx ./= sx

    all(mm .> 0.0) || throw(ArgumentError("segment numbers must be positive"))
    all(ss .> 0.0) || throw(ArgumentError("segment diameters must be positive"))
    all(ee .> 0.0) || throw(ArgumentError("epsilon_K values must be positive"))
    all(mw .> 0.0) || throw(ArgumentError("molar masses must be positive"))

    maximum(abs.(kk .- kk')) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))

    for i in 1:n
        abs(kk[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
    end

    return Float64(T), (require_pressure ? Float64(P) : 0.0),
           xx, mm, ss, ee, mw, kk
end

function _model(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    sigij = Matrix{Float64}(undef, n, n)
    uij = Matrix{Float64}(undef, n, n)
    dab = Matrix{Float64}(undef, n, n)

    for i in 1:n, j in 1:n
        sigij[i, j] = 0.5 * (sigma[i] + sigma[j])
        uij[i, j] = (1.0 - kij[i, j]) * sqrt(epsilon[i] * epsilon[j])
        dab[i, j] = d[i] * d[j] / (d[i] + d[j])
    end

    mbar = sum(x .* m)
    z0t = PI6 * sum(x .* m)
    z1t = PI6 * sum(x .* m .* d)
    z2t = PI6 * sum(x .* m .* d.^2)
    z3t = PI6 * sum(x .* m .* d.^3)

    q1 = 1.0 - 1.0 / mbar
    q2 = 1.0 - 2.0 / mbar
    apar = A0 .+ q1 .* A1 .+ q1 * q2 .* A2
    bpar = B0 .+ q1 .* B1 .+ q1 * q2 .* B2

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        w = x[i] * x[j] * m[i] * m[j] * sigij[i, j]^3
        order1 += w * uij[i, j] / T
        order2 += w * (uij[i, j] / T)^2
    end

    return (; x, m, d, sigij, uij, dab, mbar, z0t, z1t, z2t, z3t,
            apar, bpar, order1, order2)
end

function _thermo(model, eta, T)
    eta > 0.0 && eta < 1.0 ||
        throw(DomainError(eta, "packing fraction must lie between zero and one"))

    zms = 1.0 - eta
    rho = eta / model.z3t
    z0 = model.z0t * rho
    z1 = model.z1t * rho
    z2 = model.z2t * rho
    z3 = eta

    n = length(model.d)
    gij = Matrix{Float64}(undef, n, n)
    dg = Matrix{Float64}(undef, n, n)

    for i in 1:n, j in 1:n
        q = model.dab[i, j] * (model.z2t / model.z3t)
        gij[i, j] = 1.0 / zms + 3.0 * q * eta / zms^2 +
                    2.0 * (q * eta)^2 / zms^3
        dg[i, j] = 1.0 / zms^2 +
                   3.0 * q * (1.0 + eta) / zms^3 +
                   q^2 * eta * (4.0 + 2.0 * eta) / zms^4
    end

    zhs = model.mbar * (eta / zms +
          3.0 * z1 * z2 / (z0 * zms^2) +
          z2^3 / z0 * (3.0 - eta) / zms^3)

    zhc = 0.0
    for i in 1:n
        zhc += xterm = model.x[i] * (1.0 - model.m[i]) *
               eta / gij[i, i] * dg[i, i]
    end

    cden = 1.0 +
           model.mbar * (8.0 * eta - 2.0 * eta^2) / zms^4 +
           (1.0 - model.mbar) *
           (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
           (zms * (2.0 - eta))^2
    c1 = 1.0 / cden
    c2 = -c1^2 *
         (model.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / zms^5 +
          (1.0 - model.mbar) *
          (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (zms * (2.0 - eta))^3)

    i1 = 0.0
    i2 = 0.0
    ed1 = 0.0
    ed2 = 0.0

    for j in 0:6
        p = eta^j
        i1 += model.apar[j + 1] * p
        i2 += model.bpar[j + 1] * p
        ed1 += model.apar[j + 1] * (j + 1) * p
        ed2 += model.bpar[j + 1] * (j + 1) * p
    end

    zdsp = -2.0 * π * rho * ed1 * model.order1 -
           π * rho * model.order2 * model.mbar *
           (c2 * eta * i2 + c1 * ed2)

    fhs = model.mbar / z0 *
          (3.0 * z1 * z2 / zms +
           z2^3 / z3 / zms^2 +
           (z2^3 / z3^2 - z0) * log(zms))

    fhc = 0.0
    for i in 1:n
        fhc += model.x[i] * (1.0 - model.m[i]) * log(gij[i, i])
    end

    fdsp = -2.0 * π * rho * i1 * model.order1 -
           π * rho * c1 * model.mbar * i2 * model.order2

    fres = fhs + fhc + fdsp
    Z = 1.0 + zhs + zhc + zdsp

    return (; eta, rho, z0, z1, z2, z3, zms, gij, dg,
            zhs, zhc, zdsp, Z, fres)
end

function _pressure_eta(model, eta, T)
    th = _thermo(model, eta, T)
    rho_m3 = th.rho * 1.0e30 / NA
    return th.Z * R * T * rho_m3
end

function _root_refine(model, T, P, lo, hi)
    flo = _pressure_eta(model, lo, T) - P
    fhi = _pressure_eta(model, hi, T) - P
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    flo * fhi > 0.0 && return nothing

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _pressure_eta(model, mid, T) - P
        if abs(fm) <= max(1.0e-8 * P, 1.0e-5) ||
           abs(hi - lo) <= 1.0e-12
            return mid
        end
        if flo * fm <= 0.0
            hi = mid
            fhi = fm
        else
            lo = mid
            flo = fm
        end
    end

    return 0.5 * (lo + hi)
end

function _density_roots(model, T, P)
    grid = vcat(10.0 .^ collect(range(-12.0, -3.0, length=180)),
                collect(range(1.0e-3, ETA_MAX, length=800)))
    roots = Float64[]
    prev_eta = grid[1]
    prev_f = _pressure_eta(model, prev_eta, T) - P

    for eta in grid[2:end]
        f = _pressure_eta(model, eta, T) - P
        if isfinite(prev_f) && isfinite(f)
            if f == 0.0
                push!(roots, eta)
            elseif prev_f * f < 0.0
                r = _root_refine(model, T, P, prev_eta, eta)
                r !== nothing && push!(roots, r)
            end
        end
        prev_eta = eta
        prev_f = f
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        isempty(unique_roots) || abs(r - unique_roots[end]) > 1.0e-7 ||
            continue
        push!(unique_roots, r)
    end

    return unique_roots
end

function _choose_root(model, T, P, phase)
    roots = _density_roots(model, T, P)
    isempty(roots) && return nothing

    phase == :vapor && return first(roots)
    phase == :liquid && return last(roots)

    best = roots[1]
    bestg = Inf
    for eta in roots
        th = _thermo(model, eta, T)
        g = th.fres + th.Z - 1.0 - log(th.Z)
        if isfinite(g) && g < bestg
            best = eta
            bestg = g
        end
    end

    return best
end

function _fres_at_rho(T, rhoA, x, m, sigma, epsilon, kij)
    model = _model(T, x, m, sigma, epsilon, kij)
    eta = rhoA * model.z3t
    eta > 0.0 && eta < ETA_MAX ||
        return (fres=NaN, Z=NaN)

    th = _thermo(model, eta, T)
    return (fres=th.fres, Z=th.Z)
end

function _lnphi(T, rhoA, x, m, sigma, epsilon, kij, fres, Z)
    n = length(x)
    grad = zeros(Float64, n)

    for k in 1:n
        h = 1.0e-6 * max(1.0, abs(x[k]))
        xp = copy(x)
        xm = copy(x)
        xp[k] += h

        if xm[k] - h >= 0.0
            xm[k] -= h
            fp = _fres_at_rho(T, rhoA, xp, m, sigma, epsilon, kij).fres
            fm = _fres_at_rho(T, rhoA, xm, m, sigma, epsilon, kij).fres
            grad[k] = (fp - fm) / (2.0 * h)
        else
            fp = _fres_at_rho(T, rhoA, xp, m, sigma, epsilon, kij).fres
            f0 = _fres_at_rho(T, rhoA, x, m, sigma, epsilon, kij).fres
            grad[k] = (fp - f0) / h
        end
    end

    mu = fres .+ Z .- 1.0 .+ grad .- sum(x .* grad)
    return mu .- log(Z)
end

function _state_core(T, P, x, m, sigma, epsilon, mw, kij, phase)
    model = _model(T, x, m, sigma, epsilon, kij)
    eta = _choose_root(model, T, P, phase)

    if eta === nothing
        n = length(x)
        return (; converged=false, rho_mol_m3=NaN, mass_density_kg_m3=NaN,
                Z=NaN, Ares_J_mol=NaN, Hres_J_mol=NaN,
                Sres_J_mol_K=NaN, lnphi=fill(NaN, n),
                phi=fill(NaN, n), eta=NaN)
    end

    th = _thermo(model, eta, T)
    rhoA = th.rho
    hT = max(1.0e-3, 1.0e-5 * T)

    fp = _fres_at_rho(T + hT, rhoA, x, m, sigma, epsilon, kij).fres
    fm = _fres_at_rho(T - hT, rhoA, x, m, sigma, epsilon, kij).fres
    dfdt = (fp - fm) / (2.0 * hT)

    lnphi = _lnphi(T, rhoA, x, m, sigma, epsilon, kij,
                   th.fres, th.Z)
    phi = exp.(lnphi)

    rho_m3 = rhoA * 1.0e30 / NA
    mass_density = rho_m3 * sum(x .* mw) / 1000.0
    Ares = R * T * th.fres
    Hres = R * T * (-T * dfdt + th.Z - 1.0)
    Sres = R * (-th.fres - T * dfdt + log(th.Z))

    ok = isfinite(rho_m3) && isfinite(mass_density) &&
         isfinite(th.Z) && isfinite(Ares) && isfinite(Hres) &&
         isfinite(Sres) && all(isfinite, lnphi)

    return (; converged=ok, rho_mol_m3=rho_m3,
            mass_density_kg_m3=mass_density, Z=th.Z,
            Ares_J_mol=Ares, Hres_J_mol=Hres,
            Sres_J_mol_K=Sres, lnphi, phi, eta)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    ph = _as_phase(phase)
    T, P, xx, mm, ss, ee, mw, kk =
        _validate(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                  molar_mass_g_mol, kij)

    return _state_core(T, P, xx, mm, ss, ee, mw, kk, ph)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real && isfinite(rho_mol_m3) && rho_mol_m3 > 0.0 ||
        throw(ArgumentError("molar density must be positive"))

    T, _, xx, mm, ss, ee, _, kk =
        _validate(T_K, 1.0, x, m, sigma_A, epsilon_K,
                  ones(length(m)), kij; require_pressure=false)

    model = _model(T, xx, mm, ss, ee, kk)
    rhoA = Float64(rho_mol_m3) * NA * 1.0e-30
    eta = rhoA * model.z3t

    if !(eta > 0.0 && eta < ETA_MAX)
        return (; P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
                converged=false)
    end

    th = _thermo(model, eta, T)
    P = th.Z * R * T * Float64(rho_mol_m3)

    return (; P_Pa=P, Z=th.Z, Ares_J_mol=R * T * th.fres,
            converged=isfinite(P) && isfinite(th.Z))
end

function _pure_saturation(T, idx, m, sigma, epsilon, mw, kij)
    n = length(m)
    xp = zeros(Float64, n)
    xp[idx] = 1.0
    pressures = 10.0 .^ collect(range(0.0, 10.0, length=180))
    previous = nothing

    for P in pressures
        vl = _state_core(T, P, xp, m, sigma, epsilon, mw, kij, :liquid)
        vv = _state_core(T, P, xp, m, sigma, epsilon, mw, kij, :vapor)

        if vl.converged && vv.converged &&
           vl.rho_mol_m3 > 1.05 * vv.rho_mol_m3
            r = vl.lnphi[idx] - vv.lnphi[idx]

            if previous !== nothing
                P0, r0 = previous
                if r == 0.0 || r0 * r < 0.0
                    lo = log(P0)
                    hi = log(P)

                    for _ in 1:70
                        mid = 0.5 * (lo + hi)
                        pm = exp(mid)
                        sl = _state_core(T, pm, xp, m, sigma, epsilon,
                                         mw, kij, :liquid)
                        sv = _state_core(T, pm, xp, m, sigma, epsilon,
                                         mw, kij, :vapor)

                        if !(sl.converged && sv.converged)
                            break
                        end

                        rm = sl.lnphi[idx] - sv.lnphi[idx]
                        if abs(rm) < 1.0e-9
                            return pm
                        end

                        if r0 * rm <= 0.0
                            hi = mid
                            r = rm
                        else
                            lo = mid
                            r0 = rm
                        end
                    end

                    return exp(0.5 * (lo + hi))
                end
            end

            previous = (P, r)
        end
    end

    return nothing
end

function _logistic(v)
    if v >= 0.0
        q = exp(-v)
        return 1.0 / (1.0 + q)
    else
        q = exp(v)
        return q / (1.0 + q)
    end
end

function _bubble_residual(T, P, x, y, m, sigma, epsilon, mw, kij)
    sl = _state_core(T, P, x, m, sigma, epsilon, mw, kij, :liquid)
    sv = _state_core(T, P, y, m, sigma, epsilon, mw, kij, :vapor)

    if !(sl.converged && sv.converged)
        return nothing
    end

    r = log.(x) .+ sl.lnphi .- log.(y) .- sv.lnphi
    return r, sl, sv
end

function _bubble_attempt(T, x, m, sigma, epsilon, mw, kij, P0, y0)
    u = log(P0)
    v = log(y0[1] / y0[2])

    for _ in 1:70
        P = exp(u)
        y1 = _logistic(v)
        y = [y1, 1.0 - y1]

        base = _bubble_residual(T, P, x, y, m, sigma, epsilon, mw, kij)
        base === nothing && return nothing
        r, sl, sv = base

        if maximum(abs.(r)) < 2.0e-8
            return (; P_Pa=P, y_vapor=y,
                    rho_liquid_mol_m3=sl.rho_mol_m3,
                    rho_vapor_mol_m3=sv.rho_mol_m3,
                    converged=true)
        end

        hu = 2.0e-4
        hv = 2.0e-4
        rp = _bubble_residual(T, exp(u + hu), x, y,
                              m, sigma, epsilon, mw, kij)
        rm = _bubble_residual(T, exp(u - hu), x, y,
                              m, sigma, epsilon, mw, kij)
        vp = _bubble_residual(T, P, x,
                              [_logistic(v + hv), 1.0 - _logistic(v + hv)],
                              m, sigma, epsilon, mw, kij)
        vm = _bubble_residual(T, P, x,
                              [_logistic(v - hv), 1.0 - _logistic(v - hv)],
                              m, sigma, epsilon, mw, kij)

        (rp === nothing || rm === nothing || vp === nothing || vm === nothing) &&
            return nothing

        j11 = (rp[1][1] - rm[1][1]) / (2.0 * hu)
        j21 = (rp[1][2] - rm[1][2]) / (2.0 * hu)
        j12 = (vp[1][1] - vm[1][1]) / (2.0 * hv)
        j22 = (vp[1][2] - vm[1][2]) / (2.0 * hv)
        det = j11 * j22 - j12 * j21

        isfinite(det) && abs(det) > 1.0e-14 || return nothing

        du = (-r[1] * j22 + j12 * r[2]) / det
        dv = (-j11 * r[2] + r[1] * j21) / det
        scale = max(1.0, abs(du) / 2.0, abs(dv) / 3.0)

        u += du / scale
        v += dv / scale
        u = clamp(u, log(1.0e-2), log(1.0e10))
        v = clamp(v, -35.0, 35.0)
    end

    return nothing
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, _, x, mm, ss, ee, mw, kk =
        _validate(T_K, 1.0, x_liquid, m, sigma_A, epsilon_K,
                  molar_mass_g_mol, kij; require_pressure=false)

    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    all(x .> 0.0) ||
        throw(ArgumentError("bubble_point requires an interior liquid composition"))

    psat = Vector{Union{Nothing,Float64}}(undef, 2)
    for i in 1:2
        psat[i] = _pure_saturation(T, i, mm, ss, ee, mw, kk)
    end

    P0 = if psat[1] !== nothing && psat[2] !== nothing
        x[1] * psat[1] + x[2] * psat[2]
    elseif psat[1] !== nothing
        psat[1]
    elseif psat[2] !== nothing
        psat[2]
    else
        1.0e5
    end
    P0 = max(P0, 1.0)

    y0 = if psat[1] !== nothing && psat[2] !== nothing
        q = [x[1] * psat[1], x[2] * psat[2]]
        q ./ sum(q)
    else
        copy(x)
    end

    attempts = Float64[P0, 0.1 * P0, 10.0 * P0,
                       0.01 * P0, 100.0 * P0]

    for ptry in attempts
        ptry > 0.0 || continue
        ans = _bubble_attempt(T, x, mm, ss, ee, mw, kk, ptry, y0)
        ans !== nothing && return ans
    end

    return (; P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false)
end

end