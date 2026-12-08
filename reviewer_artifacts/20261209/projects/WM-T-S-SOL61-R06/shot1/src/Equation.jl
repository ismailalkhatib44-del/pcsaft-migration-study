# Gross & Sadowski A.4-A.19, using the source's active non-associating model.
# T, c, and x may be Float64 or local Jets. c is mol/m^3.
function helmholtz_kernel(T, c, x, mod::Model)
    n = length(x)
    d = [mod.sigma[i] * (1 - 0.12 * exp(-3 * mod.epsilon[i] / T)) for i in 1:n]
    moments = [sum(x[i] * mod.m[i] * d[i]^j for i in 1:n) for j in 0:3]
    mb = moments[1]
    number_density = c * NUMBER_PER_A3_PER_MOL_M3
    eta = (pi/6) * number_density * moments[4]
    0 < value(eta) < PACKING_LIMIT ||
        throw(DomainError(value(eta), "packing fraction must lie between zero and closest packing"))
    z2 = (pi/6) * number_density * moments[3]
    w = 1 - eta

    # Algebraically identical to A.6. Ratios of composition moments avoid
    # divisions by tiny density powers and improve the ideal-gas limit.
    r0 = moments[1] / moments[4]
    r1 = moments[2] / moments[4]
    r2 = moments[3] / moments[4]
    hs = (3*eta*r1*r2/w + eta*r2^3/w^2 +
          (r2^3-r0)*log1p(-eta)) / r0
    hc = mb * hs
    for i in 1:n
        h = d[i]/2
        g = 1/w + h*3*z2/w^2 + h^2*2*z2^2/w^3
        hc = hc - x[i]*(mod.m[i]-1)*log(g)
    end

    C1 = 1 / (1 + mb*(8*eta-2*eta^2)/w^4 +
              (1-mb)*(20*eta-27*eta^2+12*eta^3-2*eta^4)/(w^2*(2-eta)^2))
    u = (mb-1)/mb
    v = (mb-2)/mb
    aa = [A_COEFF[i, 1] + u*A_COEFF[i, 2] + u*v*A_COEFF[i, 3] for i in 1:7]
    bb = [B_COEFF[i, 1] + u*B_COEFF[i, 2] + u*v*B_COEFF[i, 3] for i in 1:7]
    I1, I2 = aa[7], bb[7]
    for i in 6:-1:1
        I1 = I1*eta + aa[i]
        I2 = I2*eta + bb[i]
    end
    M1, M2 = 0.0, 0.0
    for i in 1:n, j in 1:n
        sig = (mod.sigma[i]+mod.sigma[j])/2
        kij = mod.k0[i, j] + mod.kslope[i, j]*T
        e = sqrt(mod.epsilon[i]*mod.epsilon[j]) * (1-kij) / T
        factor = x[i]*x[j]*mod.m[i]*mod.m[j]*sig^3
        M1 = M1 + factor*e
        M2 = M2 + factor*e^2
    end
    disp = -2*pi*number_density*I1*M1 - pi*number_density*mb*C1*I2*M2
    return (; a=hc+disp, eta, a_hs=hs, a_hc=hc, a_disp=disp,
             C_1=C1, I_1=I1, I_2=I2)
end

function density_factor(T::Float64, x, mod::Model)
    d = [mod.sigma[i]*(1-0.12*exp(-3*mod.epsilon[i]/T)) for i in eachindex(x)]
    return (pi/6)*NUMBER_PER_A3_PER_MOL_M3*
        sum(x[i]*mod.m[i]*d[i]^3 for i in eachindex(x))
end

function pressure_value(T::Float64, c::Float64, x, mod::Model)
    a = helmholtz_kernel(T, seed(c, 1, 1), x, mod).a
    Z = 1 + c*a.g[1]
    return c*R*T*Z
end

function density_thermodynamics(T::Float64, c::Float64, x, mod::Model)
    n = length(x)
    ncoord = n + 2
    tj, cj = seed(T, ncoord, 2), seed(c, ncoord, 1)
    xx = [seed(x[i], ncoord, i+2) for i in 1:n]
    h = helmholtz_kernel(tj, cj, xx, mod)
    a = h.a.v
    ac, aT = h.a.g[1], h.a.g[2]
    ax = h.a.g[3:end]
    Z = 1 + c*ac
    isfinite(Z) && Z > 0 ||
        throw(DomainError(Z, "fugacity and entropy require positive compressibility and pressure"))
    projection = sum(x .* ax)
    mu = [a + Z - 1 + ax[i] - projection for i in 1:n]
    lnphi = mu .- log(Z)
    A = R*T*a
    H = R*T*(-T*aT + Z-1)
    # The supplied public entropy uses the ideal-gas reference at the same
    # temperature and molar density: Sres(V,T) = -(d Ares/dT)_V.
    # Gross A.47 converts this to the reference at the same pressure:
    # Sres(P,T) = Sres(V,T) + R*ln(Z).
    S = R*(-T*aT-a)
    S_PT = S + R*log(Z)
    mass = sum(x .* mod.mass_g)/1000
    return (; converged=true, T_K=T, P_Pa=c*R*T*Z,
             rho_mol_m3=c, rho_kg_m3=c*mass, Z,
             Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
             Sres_VT_J_mol_K=S, Sres_PT_J_mol_K=S_PT,
             Gres_J_mol=A+R*T*(Z-1-log(Z)),
             lnphi, phi=exp.(lnphi), muskT_k=mu,
             eta=h.eta.v, a_res_reduced=a, dares_reduced_dT=aT,
             a_hs=h.a_hs.v, a_hc=h.a_hc.v, a_disp=h.a_disp.v,
             C_1=h.C_1.v, I_1=h.I_1.v, I_2=h.I_2.v)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive_scalar(T_K, "T_K")
    c = positive_scalar(rho_mol_m3, "rho_mol_m3")
    mod = make_model(m, sigma_A, epsilon_K, ones(length(m)), kij)
    xx = composition(x, length(mod.m))
    h = helmholtz_kernel(T, seed(c, 1, 1), xx, mod)
    Z = 1+c*h.a.g[1]
    P = c*R*T*Z
    all(isfinite, (P, Z, h.a.v)) ||
        throw(ConvergenceError("nonfinite fixed-density evaluation"))
    return (; P_Pa=P, Z, Ares_J_mol=R*T*h.a.v, converged=true,
             eta=h.eta.v)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = positive_scalar(T_K, "T_K")
    P = positive_scalar(P_Pa, "P_Pa")
    mod = make_model(m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    xx = composition(x, length(mod.m))
    ph = phase_name(phase)
    return solve_state(T, P, xx, mod, ph)
end