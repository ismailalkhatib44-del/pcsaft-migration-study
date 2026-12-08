function eta_pressure(T, eta, p; Rp=R)
    _, M = moments(T, p.x, p.m, p.sigma, p.epsilon)
    rho = eta / ((pi / 6) * M[4] * NUMBER_PER_MOLAR)
    z = pz(T, rho, p; Rp=Rp)
    (P=z.P, rho=rho, Z=z.Z, a=z.a)
end

function eta_slope(T, eta, p; Rp=R)
    h = min(max(eta * 1.0e-5, 1.0e-10), eta * 0.4, (ETA_MAX - eta) * 0.4)
    (eta_pressure(T, eta + h, p; Rp=Rp).P -
     eta_pressure(T, eta - h, p; Rp=Rp).P) / (2 * h)
end

# Enumerate pressure roots, then discard mechanically unstable roots.
# Both subcritical branches are retained; phase selection is explicit.
function densityroots(T, P, p; Rp=R)
    _, M = moments(T, p.x, p.m, p.sigma, p.epsilon)
    idealeta = (pi / 6) * M[4] * NUMBER_PER_MOLAR * P / (Rp * T)
    lo = max(min(1.0e-12, idealeta * 1.0e-4), 1.0e-280)
    hi = ETA_MAX * (1 - 1.0e-8)
    grid = vcat(exp.(range(log(lo), log(0.01), length=121)),
                collect(range(0.01, hi, length=481))[2:end])
    roots = Float64[]
    left = grid[1]
    fl = eta_pressure(T, left, p; Rp=Rp).P - P
    for right in grid[2:end]
        fr = eta_pressure(T, right, p; Rp=Rp).P - P
        if isfinite(fl) && isfinite(fr) &&
           (fl == 0 || fr == 0 || signbit(fl) != signbit(fr))
            a, b, fa, fb = left, right, fl, fr
            root = (a + b) / 2
            if fa == 0
                root = a
            elseif fb == 0
                root = b
            else
                for iteration in 1:100
                    root = (a + b) / 2
                    fm = eta_pressure(T, root, p; Rp=Rp).P - P
                    if abs(fm) <= P * 1.0e-11
                        break
                    end
                    if signbit(fm) == signbit(fa)
                        a, fa = root, fm
                    else
                        b, fb = root, fm
                    end
                end
            end
            actual = eta_pressure(T, root, p; Rp=Rp).P
            if abs(actual / P - 1) <= 1.0e-7 &&
               eta_slope(T, root, p; Rp=Rp) > 0 &&
               (isempty(roots) || abs(root - roots[end]) > 1.0e-8 * max(root, 1.0e-8))
                push!(roots, root)
            end
        end
        left, fl = right, fr
    end
    roots
end

function homogeneous(T, P, p, phase; Rp=R, Re=R)
    rr = densityroots(T, P, p; Rp=Rp)
    isempty(rr) && return statefailure(length(p.x), "no mechanically stable pressure root resolved")
    eta = if phase == "vapor"
        first(rr)
    elseif phase == "liquid"
        last(rr)
    else
        scores = [begin
            z = eta_pressure(T, e, p; Rp=Rp)
            z.a + z.Z - 1 - log(z.Z)
        end for e in rr]
        rr[argmin(scores)]
    end
    rho = eta_pressure(T, eta, p; Rp=Rp).rho
    s = rawstate(T, rho, p; Rp=Rp, Re=Re)
    ok = s.Z > 0 && all(isfinite, s.lnphi) &&
         isfinite(s.Hres_J_mol) && abs(s.P_Pa / P - 1) <= 1.0e-7
    merge(s, (converged=ok, reason=ok ? "" : "state residual or finite-value check failed",
              roots_count=length(rr)))
end

function withx(p, x)
    merge(p, (x=collect(x),))
end

function bubblefailure(reason)
    (converged=false, reason=String(reason), P_Pa=NaN, y_vapor=fill(NaN, 2),
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN, iterations=0,
     fugacity_log_residual=fill(NaN, 2))
end

logistic(z) = z >= 0 ? 1 / (1 + exp(-z)) : exp(z) / (1 + exp(z))
logit(y) = log(y / (1 - y))

function bubbletrial(T, p, logP, logity; Rp=R, Re=R)
    isfinite(logP) && -20 < logP < 30 || return nothing
    isfinite(logity) && abs(logity) < 32 || return nothing
    y1 = logistic(logity)
    y = [y1, 1 - y1]
    P = exp(logP)
    l = homogeneous(T, P, p, "liquid"; Rp=Rp, Re=Re)
    v = homogeneous(T, P, withx(p, y), "vapor"; Rp=Rp, Re=Re)
    l.converged && v.converged || return nothing
    l.rho_mol_m3 > v.rho_mol_m3 * (1 + 1.0e-5) || return nothing
    f = log.(p.x) + l.lnphi - log.(y) - v.lnphi
    all(isfinite, f) || return nothing
    (f=f, P=P, y=y, liquid=l, vapor=v)
end

function bubblenewton(T, p, P0, y0; Rp=R, Re=R)
    a = log(P0)
    b = logit(clamp(y0[1], 1.0e-12, 1 - 1.0e-12))
    h = 1.0e-4
    for iteration in 1:80
        r = bubbletrial(T, p, a, b; Rp=Rp, Re=Re)
        r === nothing && return nothing
        norm0 = maximum(abs.(r.f))
        if norm0 < 1.0e-8
            return (P_Pa=r.P, y_vapor=r.y,
                    rho_liquid_mol_m3=r.liquid.rho_mol_m3,
                    rho_vapor_mol_m3=r.vapor.rho_mol_m3,
                    converged=true, reason="", iterations=iteration,
                    fugacity_log_residual=r.f)
        end
        ap = bubbletrial(T, p, a + h, b; Rp=Rp, Re=Re)
        am = bubbletrial(T, p, a - h, b; Rp=Rp, Re=Re)
        bp = bubbletrial(T, p, a, b + h; Rp=Rp, Re=Re)
        bm = bubbletrial(T, p, a, b - h; Rp=Rp, Re=Re)
        any(z -> z === nothing, (ap, am, bp, bm)) && return nothing
        j1 = (ap.f - am.f) / (2 * h)
        j2 = (bp.f - bm.f) / (2 * h)
        det = j1[1] * j2[2] - j1[2] * j2[1]
        isfinite(det) && abs(det) > 1.0e-14 || return nothing
        da = (-r.f[1] * j2[2] + r.f[2] * j2[1]) / det
        db = (-j1[1] * r.f[2] + j1[2] * r.f[1]) / det
        scale = max(1.0, abs(da) / 2, abs(db) / 3)
        da /= scale
        db /= scale
        accepted = false
        damping = 1.0
        for ls in 1:16
            next = bubbletrial(T, p, a + damping * da, b + damping * db; Rp=Rp, Re=Re)
            if next !== nothing && maximum(abs.(next.f)) < norm0
                a += damping * da
                b += damping * db
                accepted = true
                break
            end
            damping /= 2
        end
        accepted || return nothing
    end
    nothing
end

function saturationtrial(T, P, p; Rp=R)
    roots = densityroots(T, P, p; Rp=Rp)
    length(roots) >= 2 || return nothing
    v = eta_pressure(T, first(roots), p; Rp=Rp)
    l = eta_pressure(T, last(roots), p; Rp=Rp)
    gap = l.rho / v.rho
    gap > 1 + 1.0e-5 || return nothing
    f = (l.a + l.Z - 1 - log(l.Z)) - (v.a + v.Z - 1 - log(v.Z))
    (f=f, P=P, liquid=l, vapor=v)
end

function saturation(T, p; Rp=R)
    previous = nothing
    for lp in range(log(0.01), log(1.0e10), length=161)
        current = saturationtrial(T, exp(lp), p; Rp=Rp)
        current === nothing && continue
        if previous !== nothing && signbit(previous.f) != signbit(current.f)
            a, b = log(previous.P), lp
            fa = previous.f
            for iteration in 1:100
                mid = (a + b) / 2
                trial = saturationtrial(T, exp(mid), p; Rp=Rp)
                trial === nothing && return nothing
                if abs(trial.f) < 1.0e-9
                    return trial
                end
                if signbit(trial.f) == signbit(fa)
                    a, fa = mid, trial.f
                else
                    b = mid
                end
            end
            return nothing
        end
        previous = current
    end
    nothing
end

function bubbleinternal(T, p; Rp=R, Re=R, P0=nothing, y0=nothing)
    length(p.x) == 2 || throw(ArgumentError("bubble_point requires exactly two components"))
    if any(==(0.0), p.x)
        i = p.x[1] == 0 ? 2 : 1
        pure = parameters([1.0], [p.m[i]], [p.sigma[i]], [p.epsilon[i]],
                          zeros(1, 1))
        sat = saturation(T, pure; Rp=Rp)
        sat === nothing && return bubblefailure("no pure-component coexistence bracket resolved")
        return (converged=true, reason="", P_Pa=sat.P, y_vapor=copy(p.x),
                rho_liquid_mol_m3=sat.liquid.rho,
                rho_vapor_mol_m3=sat.vapor.rho, iterations=0,
                fugacity_log_residual=[sat.f, sat.f])
    end
    if P0 !== nothing && y0 !== nothing
        result = bubblenewton(T, p, positive(P0, "P0"), composition(y0, 2); Rp=Rp, Re=Re)
        result !== nothing && return result
    end
    # Low-pressure liquid fugacities provide an EOS-based seed, without
    # introducing critical-property estimates or an external correlation.
    liquid = homogeneous(T, 100.0, p, "liquid"; Rp=Rp, Re=Re)
    guesses = Tuple{Float64,Vector{Float64}}[]
    if liquid.converged && maximum(abs.(liquid.lnphi)) < 650
        f = p.x .* exp.(liquid.lnphi) .* 100.0
        S = sum(f)
        if isfinite(S) && S > 0
            yy = f / S
            for factor in (1.0, 0.6, 1.5, 0.2, 3.0)
                push!(guesses, (clamp(S * factor, 0.01, 1.0e10), yy))
            end
        end
    end
    for (Pguess, yguess) in guesses
        result = bubblenewton(T, p, Pguess, yguess; Rp=Rp, Re=Re)
        result !== nothing && return result
    end
    # A bounded fallback explores seeds. Failure remains explicit.
    for Pguess in (1.0e3, 1.0e4, 1.0e5, 5.0e5, 1.0e6, 3.0e6, 1.0e7)
        for yfirst in (0.95, 0.5, 0.05)
            result = bubblenewton(T, p, Pguess, [yfirst, 1 - yfirst]; Rp=Rp, Re=Re)
            result !== nothing && return result
        end
    end
    bubblefailure("bounded bubble search did not resolve distinct coexisting phases")
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    T = positive(T_K, "T_K")
    p = parameters(x_liquid, m, sigma_A, epsilon_K, kij; mass=molar_mass_g_mol)
    bubbleinternal(T, p)
end