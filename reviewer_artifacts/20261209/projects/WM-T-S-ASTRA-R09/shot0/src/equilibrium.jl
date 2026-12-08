# Binary coexistence in log packing fractions and logit vapor composition.
# Solves pressure equality and chemical-potential equality. No vapor-pressure
# correlation or external EOS is used to initialize the calculation.

logistic(z) = z >= 0 ? 1 / (1 + exp(-z)) : exp(z) / (1 + exp(z))

function coexist_residual(u, T, a::Model, active)
    el, ev = exp(u[1]), exp(u[2])
    0 < ev < el < MAXETA || return nothing
    if length(active) == 2
        abs(u[3]) < 35 || return nothing
        yy = logistic(u[3])
        y = [yy, 1 - yy]
    else
        y = copy(a.x)
    end
    b = with_x(a, y)
    rl, rv = el / volume_factor(T, a), ev / volume_factor(T, b)
    l, v = thermo_at(T, rl, a), thermo_at(T, rv, b)
    f = [(l.P_Pa - v.P_Pa) / (R * T * sqrt(rl * rv))]
    for i in active
        push!(f, log(a.x[i] * rl / (y[i] * rv)) + l.muskT_k[i] - v.muskT_k[i])
    end
    all(isfinite, f) || return nothing
    (f=f, l=l, v=v, y=y, b=b)
end

function coexist_newton(u0, T, a::Model, active; maxiter=100)
    u = copy(u0)
    for it in 1:maxiter
        s = coexist_residual(u, T, a, active)
        s === nothing && return nothing
        nf = maximum(abs.(s.f))
        if nf < 2.0e-9
            ratio = s.l.rho_mol_m3 / s.v.rho_mol_m3
            good = ratio > 1.001 && s.l.P_Pa > 0 && s.v.P_Pa > 0 &&
                   slope_at(T, s.l.rho_mol_m3, a) > 0 &&
                   slope_at(T, s.v.rho_mol_m3, s.b) > 0
            good || return nothing
            return (P_Pa=(s.l.P_Pa+s.v.P_Pa)/2, y_vapor=s.y,
                    rho_liquid_mol_m3=s.l.rho_mol_m3,
                    rho_vapor_mol_m3=s.v.rho_mol_m3,
                    lnphi_liquid=s.l.lnphi, lnphi_vapor=s.v.lnphi,
                    converged=true, iterations=it, residual=nf, message="ok")
        end
        n = length(u)
        jac = zeros(n, n)
        for j in 1:n
            h = 2.0e-5
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            sp, sm = coexist_residual(up, T, a, active), coexist_residual(um, T, a, active)
            if sp !== nothing && sm !== nothing
                jac[:, j] = (sp.f - sm.f) / (2h)
            elseif sp !== nothing
                jac[:, j] = (sp.f - s.f) / h
            elseif sm !== nothing
                jac[:, j] = (s.f - sm.f) / h
            else
                return nothing
            end
        end
        du = try
            -(jac \ s.f)
        catch e
            e isa SingularException || rethrow()
            return nothing
        end
        all(isfinite, du) || return nothing
        scale = max(1.0, maximum(abs.(du)) / 1.5)
        du /= scale
        accepted = false
        step = 1.0
        for _ in 1:24
            trial = u + step * du
            ss = coexist_residual(trial, T, a, active)
            if ss !== nothing && maximum(abs.(ss.f)) < nf
                u = trial
                accepted = true
                break
            end
            step /= 2
        end
        accepted || return nothing
    end
    nothing
end

function bubble_model(T, a::Model; initial=nothing)
    length(a.x) == 2 || throw(ArgumentError("bubble_point requires exactly two components"))
    active = findall(t -> t > 0, a.x)
    if initial !== nothing
        ans = coexist_newton(initial, T, a, active)
        ans !== nothing && return ans
    end
    # Low-pressure dense root supplies a liquid-density seed when available.
    rr = density_roots(T, 100.0, a)
    c = volume_factor(T, a)
    el0 = isempty(rr) ? 0.45 : max(0.2, min(0.65, last(rr) * c))
    ys = length(active) == 1 ? [a.x[1]] :
         unique([0.99, 0.9, 0.5, 0.1, 0.01, clamp(a.x[1], 0.001, 0.999)])
    for pp in (1.0e5, 1.0e6, 1.0e4, 3.0e6, 1.0e3, 1.0e7)
        for y1 in ys
            y = [y1, 1-y1]
            b = with_x(a, y)
            ev0 = clamp(pp / (R*T) * volume_factor(T, b), 1.0e-10, 0.12)
            u = [log(el0), log(min(ev0, el0/3))]
            length(active) == 2 && push!(u, log(y1/(1-y1)))
            ans = coexist_newton(u, T, a, active)
            ans !== nothing && return ans
        end
    end
    (P_Pa=NaN, y_vapor=fill(NaN, 2), rho_liquid_mol_m3=NaN,
     rho_vapor_mol_m3=NaN, lnphi_liquid=fill(NaN, 2), lnphi_vapor=fill(NaN, 2),
     converged=false, iterations=0, residual=NaN,
     message="No distinct mechanically stable liquid-vapor coexistence found")
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    T = positive(T_K, "T_K")
    a = make_model(x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    bubble_model(T, a)
end