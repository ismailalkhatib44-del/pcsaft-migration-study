function named_PT(q::NamedTuple)
    x, mod, phase = named_inputs(q)
    T = positive_scalar(q.T_K, "T_K")
    P = positive_scalar(q.P_Pa, "P_Pa")
    return solve_state(T, P, x, mod, phase), x, mod, phase
end

# Preserve the active source optional hressRT algorithm separately from the
# thermodynamic Hres in the common contract. Its derivative follows constant P
# and acts on dimensional Ares; the source freezes kij during these calls.
function legacy_hressRT(T, P, x, mod, phase, Z)
    frozen = frozen_interactions(mod, T)
    delta = 1e-4*T
    a1 = solve_state(T-delta, P, x, frozen, phase).Ares_J_mol
    a2 = solve_state(T+delta, P, x, frozen, phase).Ares_J_mol
    return -(a2-a1)/(2*delta*R) + Z-1
end

function pcsaft_PT(q::NamedTuple)
    r, x, mod, phase = named_PT(q)
    hressRT = legacy_hressRT(r.T_K, positive_scalar(q.P_Pa, "P_Pa"),
                            x, mod, phase, r.Z)
    return merge(r, (; rho=r.rho_kg_m3, ln_phi_k=r.lnphi,
                     hressRT, hressRT_thermodynamic=r.Hres_J_mol/(R*r.T_K)))
end

function Zandmu_pcsaft_PT(q::NamedTuple)
    r, _, _, _ = named_PT(q)
    return merge(r, (; rho=r.rho_kg_m3, ares=r.Ares_J_mol))
end

function pcsaft_rhoT(q::NamedTuple)
    x, mod, _ = named_inputs(q)
    T = positive_scalar(q.T_K, "T_K")
    rho = positive_scalar(q.rho_kg_m3, "rho_kg_m3")
    mass = sum(x .* mod.mass_g)/1000
    r = density_thermodynamics(T, rho/mass, x, mod)
    return merge(r, (; P=r.P_Pa, ln_phi_k=r.lnphi, a_res=r.Ares_J_mol))
end

function P_pcsaft_rho(q::NamedTuple)
    r = pcsaft_rhoT(q)
    return merge(r, (; Psaft=r.P_Pa, ares=r.Ares_J_mol))
end

function P_pcsaft_eta(q::NamedTuple)
    x, mod, _ = named_inputs(q; needphase=false)
    T = positive_scalar(q.T_K, "T_K")
    eta = positive_scalar(q.eta, "eta")
    eta < PACKING_LIMIT || throw(DomainError(eta, "eta exceeds closest packing"))
    c = eta/density_factor(T, x, mod)
    r = density_thermodynamics(T, c, x, mod)
    return merge(r, (; Psaft=r.P_Pa, rho=r.rho_kg_m3, ares=r.Ares_J_mol))
end

function pcsaft_Prho(q::NamedTuple)
    x, mod, _ = named_inputs(q)
    P = positive_scalar(q.P_Pa, "P_Pa")
    rho = positive_scalar(q.rho_kg_m3, "rho_kg_m3")
    r = solve_temperature(P, rho, x, mod)
    return merge(r, (; T=r.T_K, ln_phi_k=r.lnphi, ares=r.Ares_J_mol))
end

function Zandmu_pcsaft_Prho(q::NamedTuple)
    return pcsaft_Prho(q)
end

function alphaV(q::NamedTuple)
    r, x, mod, phase = named_PT(q)
    T = r.T_K
    P = positive_scalar(q.P_Pa, "P_Pa")
    delta = 1e-4*T
    rho1 = solve_state(T-delta, P, x, mod, phase).rho_kg_m3
    rho2 = solve_state(T+delta, P, x, mod, phase).rho_kg_m3
    alpha_V = -(rho2-rho1)/(2*delta*r.rho_kg_m3)
    return (; converged=isfinite(alpha_V), alpha_V, rho=r.rho_kg_m3)
end

function thermal_source(q::NamedTuple, corrected_mass::Bool)
    r, x, mod, _ = named_PT(q)
    names = species_names(q)
    T, c, rho = r.T_K, r.rho_mol_m3, r.rho_kg_m3
    pd = 1e-3
    dt, dc = pd*T, pd*c
    A0 = r.Ares_J_mol
    a1 = R*(T-dt)*value(helmholtz_kernel(T-dt, c, x, mod).a)
    a2 = R*(T+dt)*value(helmholtz_kernel(T+dt, c, x, mod).a)
    aP_TT = (a2-2*A0+a1)/dt^2
    pc1 = pressure_value(T, c-dc, x, mod)
    pc2 = pressure_value(T, c+dc, x, mod)
    dpdc = (pc2-pc1)/(2*dc)
    k_T = 1/(c*dpdc)
    pt1 = pressure_value(T-dt, c, x, mod)
    pt2 = pressure_value(T+dt, c, x, mod)
    alpha = k_T*(pt2-pt1)/(2*dt)
    cp0 = sum(x[i]*cp0_value(names[i], T) for i in eachindex(x))
    Cv = cp0-R-T*aP_TT
    molmass_average = corrected_mass ?
        sum(x .* mod.mass_g)/1000 : sum(mod.mass_g)/(1000*length(x))
    Cp = Cv+T*alpha^2/k_T/rho*molmass_average
    radicand = Cp/Cv/k_T/rho
    valid = all(isfinite, (Cp, Cv, k_T, alpha, radicand)) &&
        Cp > 0 && Cv > 0 && k_T > 0 && radicand > 0
    ssound = valid ? sqrt(radicand) : NaN
    return (; converged=valid, rho, Cp, Cv, ssound, k_T, alpha,
             Cp0_idealgas=cp0, molmass_average,
             message=valid ? "converged" : "nonphysical or nonfinite caloric/acoustic result")
end

cpcv_ssound(q::NamedTuple) = thermal_source(q, false)
cpcv_ssound_corrected(q::NamedTuple) = thermal_source(q, true)

function binary_N2CH4_demo(q::NamedTuple)
    x, mod, _ = named_inputs(q; needphase=false)
    length(x) == 2 || throw(ArgumentError("binary equilibrium requires two species"))
    T = positive_scalar(q.T_K, "T_K")
    r = bubble_solve(T, x, mod)
    return merge(r, (; P=r.P_Pa, P_bar=r.P_Pa/1e5, x=copy(x), y=r.y_vapor))
end

function binary_diagram(q::NamedTuple)
    names = get(q, :species, ["N2", "CH4"])
    T = positive_scalar(get(q, :T_K, 110.0), "T_K")
    N = Int(get(q, :N_N2, 3000))
    N >= 2 || throw(ArgumentError("N_N2 must be at least two"))
    x1 = Float64(get(q, :x_N2_1, 0.0001))
    x2 = Float64(get(q, :x_N2_2, 0.999))
    0 < x1 < x2 < 1 || throw(ArgumentError("diagram composition endpoints must satisfy 0 < start < end < 1"))
    query = merge(q, (; species=names, x=[x1,1-x1], T_K=T))
    _, mod, _ = named_inputs(query; needphase=false)
    length(mod.m) == 2 || throw(ArgumentError("diagram requires two components"))
    rows = NamedTuple[]
    previous = nothing
    failure = 0
    delta = (x2-x1)/(N-1)
    # Source writes N_N2-1 points, excluding the final endpoint.
    for i in 1:N-1
        x = [x1+(i-1)*delta, 1-x1-(i-1)*delta]
        r = bubble_solve(T, x, mod; guess=previous)
        if !r.converged
            failure = i
            break
        end
        push!(rows, (; x=x[1], y=r.y_vapor[1], P=r.P_Pa,
                     P_bar=r.P_Pa/1e5,
                     rho_L=r.rho_liquid_mol_m3,
                     rho_V=r.rho_vapor_mol_m3))
        previous = (r.P_Pa, r.y_vapor[1])
    end
    return (; converged=failure == 0, rows, failed_index=failure,
             x=[r.x for r in rows], y=[r.y for r in rows],
             P=[r.P for r in rows], P_bar=[r.P_bar for r in rows])
end

pcsaft_demo(q::NamedTuple) = pcsaft_PT(q)