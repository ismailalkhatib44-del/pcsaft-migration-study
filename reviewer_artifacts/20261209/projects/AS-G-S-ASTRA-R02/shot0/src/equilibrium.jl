# Isothermal VLE routines. All phase properties come from the same
# parameterized Helmholtz model used by the public state functions.

function _pure_gdifference(T, P, data, iso)
    roots = _density_roots(T, P, data, iso)
    length(roots) >= 2 || return nothing
    low = _point(T, first(roots), data)
    high = _point(T, last(roots), data)
    gv = low.a + low.Z - 1 - log(low.Z)
    gl = high.a + high.Z - 1 - log(high.Z)
    return gl - gv
end

function _pure_saturation(T, m, sigma, epsilon, kij)
    data = _prepare(T, [1.0], m, sigma, epsilon, kij)
    iso = _isotherm(T, data)
    iso === nothing && return nothing
    intervals = Int[]
    for j in 1:(length(iso.cuts) - 1)
        mid = (iso.cuts[j] + iso.cuts[j + 1]) / 2
        _point(T, mid, data).dp > 0 && push!(intervals, j)
    end
    length(intervals) >= 2 || return nothing
    iv, il = first(intervals), last(intervals)
    lower = max(0.0, iso.pressures[iv], iso.pressures[il])
    upper = min(iso.pressures[iv + 1], iso.pressures[il + 1])
    isfinite(upper) && upper > lower || return nothing
    width = upper - lower
    pl = lower > 0 ? lower + 1.0e-8 * width : max(upper * 1.0e-14, 1.0e-200)
    ph = upper - 1.0e-8 * width
    0 < pl < ph || return nothing
    fl = _pure_gdifference(T, pl, data, iso)
    fh = _pure_gdifference(T, ph, data, iso)
    (fl === nothing || fh === nothing) && return nothing
    if lower == 0
        for iteration in 1:12
            signbit(fl) != signbit(fh) && break
            pl /= 100
            next = _pure_gdifference(T, pl, data, iso)
            next === nothing && break
            fl = next
        end
    end
    abs(fl) < 1.0e-11 && return pl
    abs(fh) < 1.0e-11 && return ph
    signbit(fl) != signbit(fh) || return nothing
    ll, lh = log(pl), log(ph)
    for iteration in 1:100
        lm = (ll + lh) / 2
        P = exp(lm)
        fm = _pure_gdifference(T, P, data, iso)
        fm === nothing && return nothing
        abs(fm) < 1.0e-11 && return P
        if signbit(fm) == signbit(fl)
            ll, fl = lm, fm
        else
            lh, fh = lm, fm
        end
        if lh - ll < 1.0e-11
            return abs(fm) < 1.0e-8 ? P : nothing
        end
    end
    return nothing
end

# Stable logistic evaluation preserves very small positive trace fractions
# without subtracting a number close to one.
function _binary_composition(q)
    if q >= 0
        w = exp(-q)
        return [1 / (1 + w), w / (1 + w)]
    else
        w = exp(q)
        return [w / (1 + w), 1 / (1 + w)]
    end
end

function _bubble_trial(T, lp, q, liquid, isoL, m, sigma, epsilon, kij)
    isfinite(lp) && isfinite(q) && abs(lp) < 700 && abs(q) < 700 ||
        return nothing
    P = exp(lp)
    y = _binary_composition(q)
    rootsL = _density_roots(T, P, liquid, isoL)
    isempty(rootsL) && return nothing
    vapor = _prepare(T, y, m, sigma, epsilon, kij)
    rootsV = _density_roots(T, P, vapor)
    isempty(rootsV) && return nothing
    l = _basic(T, last(rootsL), liquid, m, sigma, epsilon, kij)
    v = _basic(T, first(rootsV), vapor, m, sigma, epsilon, kij)
    (l === nothing || v === nothing) && return nothing
    residual = (
        log(liquid.x[1]) + l.lnphi[1] - log(y[1]) - v.lnphi[1],
        log(liquid.x[2]) + l.lnphi[2] - log(y[2]) - v.lnphi[2]
    )
    all(isfinite, residual) || return nothing
    return (P=P, y=y, l=l, v=v, residual=residual)
end

_resnorm(trial) = max(abs(trial.residual[1]), abs(trial.residual[2]))
_nontrivial(trial) = trial.l.rho > trial.v.rho * (1 + 1.0e-5)

function _fd_column(base, plus, minus, h)
    if plus !== nothing && minus !== nothing
        return ((plus.residual[1] - minus.residual[1]) / (2 * h),
                (plus.residual[2] - minus.residual[2]) / (2 * h))
    elseif plus !== nothing
        return ((plus.residual[1] - base.residual[1]) / h,
                (plus.residual[2] - base.residual[2]) / h)
    elseif minus !== nothing
        return ((base.residual[1] - minus.residual[1]) / h,
                (base.residual[2] - minus.residual[2]) / h)
    end
    return nothing
end

function _successive_step(trial, q)
    r1, r2 = trial.residual
    a = log(trial.y[1]) + r1
    b = log(trial.y[2]) + r2
    mx = max(a, b)
    logsum = mx + log(exp(a - mx) + exp(b - mx))
    return (logsum, r1 - r2)
end

function _bubble_newton(T, lp, q, liquid, isoL, m, sigma, epsilon, kij)
    trial = _bubble_trial(T, lp, q, liquid, isoL, m, sigma, epsilon, kij)
    trial === nothing && return nothing
    for iteration in 1:45
        err = _resnorm(trial)
        if err < 2.0e-9
            return _nontrivial(trial) ? trial : nothing
        end
        h = 2.0e-4
        pp = _bubble_trial(T, lp + h, q, liquid, isoL, m, sigma, epsilon, kij)
        pm = _bubble_trial(T, lp - h, q, liquid, isoL, m, sigma, epsilon, kij)
        qp = _bubble_trial(T, lp, q + h, liquid, isoL, m, sigma, epsilon, kij)
        qm = _bubble_trial(T, lp, q - h, liquid, isoL, m, sigma, epsilon, kij)
        colp = _fd_column(trial, pp, pm, h)
        colq = _fd_column(trial, qp, qm, h)
        fallback = _successive_step(trial, q)
        step = fallback
        if colp !== nothing && colq !== nothing
            a, c = colp
            b, d = colq
            determinant = a * d - b * c
            scale = max(1.0, abs(a * d), abs(b * c))
            if isfinite(determinant) && abs(determinant) > 1.0e-12 * scale
                r1, r2 = trial.residual
                step = ((-d * r1 + b * r2) / determinant,
                        (c * r1 - a * r2) / determinant)
            end
        end
        accepted = false
        for rawstep in (step, fallback)
            all(isfinite, rawstep) || continue
            limiter = max(1.0, abs(rawstep[1]) / 2, abs(rawstep[2]) / 4)
            sp, sq = rawstep[1] / limiter, rawstep[2] / limiter
            alpha = 1.0
            for backtrack in 1:12
                np, nq = lp + alpha * sp, q + alpha * sq
                next = _bubble_trial(T, np, nq, liquid, isoL, m, sigma, epsilon, kij)
                if next !== nothing
                    phase_ok = !_nontrivial(trial) || _nontrivial(next)
                    if phase_ok && _resnorm(next) < err * (1 - 1.0e-4 * alpha)
                        lp, q, trial = np, nq, next
                        accepted = true
                        break
                    end
                end
                alpha /= 2
            end
            accepted && break
        end
        accepted || return nothing
    end
    return _resnorm(trial) < 1.0e-8 && _nontrivial(trial) ? trial : nothing
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message)
end

function _bubble_result(trial, x)
    return (P_Pa=trial.P, y_vapor=trial.y,
        rho_liquid_mol_m3=trial.l.rho,
        rho_vapor_mol_m3=trial.v.rho,
        x_liquid=copy(x),
        lnphi_liquid=trial.l.lnphi,
        lnphi_vapor=trial.v.lnphi,
        fugacity_log_residual=collect(trial.residual),
        pressure_residual_liquid_Pa=trial.l.P - trial.P,
        pressure_residual_vapor_Pa=trial.v.P - trial.P,
        converged=true, message="distinct mechanically stable phases; equal fugacities")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Binary isothermal bubble point using equality of both component fugacities.
The supplied liquid composition is fixed. Pure endpoints are supported.
A homogeneous solution or unresolved calculation returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, xx, mm, ss, ee, kk = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(xx) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    liquid = _prepare(T, xx, mm, ss, ee, kk)
    isoL = _isotherm(T, liquid)
    isoL === nothing && return _bubble_failure("nonfinite liquid isotherm")

    if xx[1] == 0 || xx[2] == 0
        i = xx[1] == 0 ? 2 : 1
        P = _pure_saturation(T, [mm[i]], [ss[i]], [ee[i]], zeros(1, 1))
        P === nothing && return _bubble_failure("no resolved pure-component coexistence")
        roots = _density_roots(T, P, liquid, isoL)
        length(roots) >= 2 ||
            return _bubble_failure("pure endpoint has no distinct phase roots")
        l = _basic(T, last(roots), liquid, mm, ss, ee, kk)
        v = _basic(T, first(roots), liquid, mm, ss, ee, kk)
        (l === nothing || v === nothing) &&
            return _bubble_failure("nonfinite endpoint fugacity")
        l.rho > v.rho * (1 + 1.0e-5) ||
            return _bubble_failure("endpoint phases are indistinguishable")
        residual = l.lnphi[i] - v.lnphi[i]
        abs(residual) < 1.0e-8 ||
            return _bubble_failure("endpoint fugacity equality was not resolved")
        return (P_Pa=P, y_vapor=copy(xx),
            rho_liquid_mol_m3=l.rho, rho_vapor_mol_m3=v.rho,
            x_liquid=copy(xx), lnphi_liquid=l.lnphi, lnphi_vapor=v.lnphi,
            fugacity_log_residual=[residual],
            pressure_residual_liquid_Pa=l.P - P,
            pressure_residual_vapor_Pa=v.P - P,
            converged=true, message="pure-component endpoint coexistence")
    end

    pscale = R * T / (NUMBER_DENSITY_FACTOR * liquid.c[4])
    isfinite(pscale) && pscale > 0 ||
        return _bubble_failure("invalid numerical pressure scale")
    qx = log(xx[1]) - log(xx[2])
    seeds = Tuple{Float64,Float64}[]
    ps1 = _pure_saturation(T, [mm[1]], [ss[1]], [ee[1]], zeros(1, 1))
    ps2 = _pure_saturation(T, [mm[2]], [ss[2]], [ee[2]], zeros(1, 1))
    if ps1 !== nothing && ps2 !== nothing
        p0 = xx[1] * ps1 + xx[2] * ps2
        q0 = qx + log(ps1) - log(ps2)
        push!(seeds, (log(p0), q0))
        push!(seeds, ((log(ps1) + log(ps2)) / 2, q0))
    elseif ps1 !== nothing
        p0 = ps1 + 0.1 * pscale * xx[2]
        push!(seeds, (log(p0), qx - 6))
    elseif ps2 !== nothing
        p0 = ps2 + 0.1 * pscale * xx[1]
        push!(seeds, (log(p0), qx + 6))
    end

    # The heuristic supplies starting points only. Every accepted result
    # is solved using the EOS and checked by pressure and fugacity closure.
    qvol = qx + clamp(3 * (mm[2] * ee[2] - mm[1] * ee[1]) / T, -20.0, 20.0)
    for factor in (0.01, 0.03, 0.1, 0.001, 0.3, 0.0001, 1.0, 1.0e-6, 3.0, 1.0e-8)
        lp = log(pscale) + log(factor)
        for q in (qvol, qx + 4, qx - 4)
            push!(seeds, (lp, q))
        end
    end
    for (lp, q) in seeds
        trial = _bubble_newton(T, lp, q, liquid, isoL, mm, ss, ee, kk)
        trial === nothing && continue
        if _nontrivial(trial) && _resnorm(trial) < 1.0e-8
            return _bubble_result(trial, xx)
        end
    end
    return _bubble_failure(
        "no distinct bubble point resolved; coexistence may be absent or the numerical search unsuccessful")
end