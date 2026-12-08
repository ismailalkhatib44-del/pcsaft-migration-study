function bisect_scalar(f, lo, hi; maxiter=100)
    flo = f(lo)
    fhi = f(hi)
    flo == 0 && return lo
    fhi == 0 && return hi
    isfinite(flo) && isfinite(fhi) && signbit(flo) != signbit(fhi) ||
        throw(ArgumentError("root is not bracketed"))
    for _ in 1:maxiter
        mid = lo + (hi - lo) / 2
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("nonfinite root residual"))
        if fm == 0 || mid == lo || mid == hi
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
        if hi - lo <= 8 * eps(Float64) * max(abs(lo), abs(hi), 1e-100)
            return lo + (hi - lo) / 2
        end
    end
    lo + (hi - lo) / 2
end

function golden_minimum(f, lo, hi)
    g = (sqrt(5.0) - 1) / 2
    a = hi - g * (hi - lo)
    b = lo + g * (hi - lo)
    fa = f(a)
    fb = f(b)
    for _ in 1:65
        if fa < fb
            hi = b
            b = a
            fb = fa
            a = hi - g * (hi - lo)
            fa = f(a)
        else
            lo = a
            a = b
            fa = fb
            b = lo + g * (hi - lo)
            fb = f(b)
        end
    end
    fa < fb ? (a, fa) : (b, fb)
end

function unique_sorted(values; atol=1e-12)
    sort!(values)
    out = Float64[]
    for v in values
        if isempty(out) || abs(v - out[end]) > atol
            push!(out, v)
        end
    end
    out
end

# Locate mechanical spinodals rather than assuming a cubic EOS or using
# an unconstrained Newton iteration from a phase-dependent initial value.
function spinodals(c, T)
    grid = vcat(0.0,
        exp.(range(log(1e-12), log(0.01); length=100)),
        collect(range(0.01, ETA_MAX; length=450))[2:end])
    sort!(grid)
    f(e) = eta_info(c, T, e).D
    vals = [f(e) for e in grid]
    all(isfinite, vals) ||
        throw(ErrorException("nonfinite EOS during density-domain scan"))
    roots = Float64[]
    for k in 1:(length(grid) - 1)
        vals[k] == 0 && push!(roots, grid[k])
        if signbit(vals[k]) != signbit(vals[k + 1])
            push!(roots, bisect_scalar(f, grid[k], grid[k + 1]))
        end
    end
    # Refine positive sampled minima too: a narrow negative region near
    # criticality can otherwise lie completely between scan points.
    for k in 2:(length(grid) - 1)
        if vals[k] > 0 && vals[k - 1] > vals[k] && vals[k + 1] > vals[k]
            em, vm = golden_minimum(f, grid[k - 1], grid[k + 1])
            if vm < 0
                push!(roots, bisect_scalar(f, grid[k - 1], em))
                push!(roots, bisect_scalar(f, em, grid[k + 1]))
            end
        end
    end
    unique_sorted(roots)
end

function pressure_root(c, T, P, lo, hi)
    sl = eta_info(c, T, lo)
    sh = eta_info(c, T, hi)
    sl.P == P && return sl
    sh.P == P && return sh
    e = lo + (hi - lo) * clamp((P - sl.P) / (sh.P - sl.P), 0.05, 0.95)
    best = eta_info(c, T, e)
    besterr = abs(best.P - P)
    scale = R * T / (NUMBER_DENSITY_FACTOR * c.q[4])
    for _ in 1:100
        s = eta_info(c, T, e)
        f = s.P - P
        if abs(f) < besterr
            best = s
            besterr = abs(f)
        end
        if abs(f) <= max(1e-8, 2e-11 * abs(P))
            return s
        end
        if f < 0
            lo = e
        else
            hi = e
        end
        mid = lo + (hi - lo) / 2
        (mid == lo || mid == hi) && return best
        enew = e - f / (scale * s.D)
        if !isfinite(enew) || !(lo < enew < hi)
            enew = mid
        end
        # Bisection occasionally prevents stagnation beside a spinodal.
        e = enew == e ? mid : enew
    end
    best
end

function density_roots(c, T, P, sp=spinodals(c, T))
    bounds = vcat(0.0, sp, ETA_MAX)
    roots = NamedTuple[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        hi > lo || continue
        eta_info(c, T, (lo + hi) / 2).D > 0 || continue
        pl = eta_info(c, T, lo).P
        ph = eta_info(c, T, hi).P
        if pl <= P <= ph
            s = pressure_root(c, T, P, lo, hi)
            if isfinite(s.rho) && s.D >= -1e-10 &&
               abs(s.P - P) <= max(2e-5, 2e-8 * abs(P))
                if isempty(roots) ||
                   abs(s.rho - roots[end].rho) > 1e-9 * max(s.rho, 1.0)
                    push!(roots, s)
                end
            end
        end
    end
    roots
end

# Evaluating Z from the requested pressure here avoids loss of relative
# precision in very low-pressure liquid roots (1 + Zres nearly cancels).
function gibbs_at_pressure(s, T, P)
    z = P / (s.rho * R * T)
    s.a + z - 1 - log(z)
end

function state_failure(n, message)
    (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
     Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
     Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
     lnphi=fill(NaN, n), mu_res_over_RT=fill(NaN, n),
     converged=false, message=message)
end

function finish_state(T, P, xx, model, mass, s, root_count, phase)
    Z = P / (s.rho * R * T)
    at = helmholtz(s.r, prepare(seed(T), xx, model)).d
    grad = composition_gradient(T, s.r, xx, model)
    mu = grad .+ (s.a + Z - 1 - sum(xx .* grad))
    lnphi = mu .- log(Z)
    ar = R * T * s.a
    hr = R * T * (Z - 1 - T * at)
    # The frozen public table uses the same-T,density entropy departure.
    # Also expose the same-T,P departure from Gross A.48 explicitly.
    sr = -R * (s.a + T * at)
    sr_tp = sr + R * log(Z)
    gr = R * T * (s.a + Z - 1 - log(Z))
    if !all(isfinite, (s.rho, Z, ar, hr, sr, sr_tp, gr)) ||
       !all(isfinite, lnphi)
        return state_failure(length(xx), "nonfinite thermodynamic result")
    end
    (rho_mol_m3=s.rho,
     rho_mass_kg_m3=s.rho * sum(xx .* mass) / 1000,
     Z=Z, Ares_J_mol=ar, Hres_J_mol=hr, Sres_J_mol_K=sr,
     Sres_TP_J_mol_K=sr_tp, Gres_J_mol=gr,
     lnphi=lnphi, mu_res_over_RT=mu, converged=true,
     eta=s.eta, P_calculated_Pa=s.P, pressure_residual_Pa=s.P - P,
     dP_drho_mol=R * T * s.D, root_count=root_count,
     requested_phase=phase, message="density root converged")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable homogeneous density root. "vapor" selects
the lowest density, "liquid" the highest, and "stable" the lowest molar
Gibbs energy among roots at the supplied composition.

Sres_J_mol_K is the entropy departure at equal T and density, matching
the frozen public table. Sres_TP_J_mol_K is the equal-T,P departure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = positive_scalar(T_K, "T_K")
    P = positive_scalar(P_Pa, "P_Pa")
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    xx, model = inputs(x, m, sigma_A, epsilon_K, kij)
    mass = masses(molar_mass_g_mol, length(xx))
    c = prepare(T, xx, model)
    roots = density_roots(c, T, P)
    isempty(roots) &&
        return state_failure(length(xx), "no admissible density root found")
    index = if ph == "vapor"
        1
    elseif ph == "liquid"
        length(roots)
    else
        argmin([gibbs_at_pressure(s, T, P) for s in roots])
    end
    finish_state(T, P, xx, model, mass, roots[index], length(roots), ph)
end