# Rows correspond to i=0:6; columns to orders 0,1,2 in chain length.
const A = [
    0.9105631445 -0.3084016918 -0.0906148351
    0.6361281449 0.1860531159 0.4527842806
    2.6861347891 -2.5030047259 0.5962700728
   -26.547362491 21.419793629 -1.7241829131
    97.759208784 -65.255885330 -4.1302112531
   -159.59154087 83.318680481 13.776631870
    91.297774084 -33.746922930 -8.6728470368
]
const B = [
    0.7240946941 -0.5755498075 0.0976883116
    2.2382791861 0.6995095521 -0.2557574982
   -4.0025849485 3.8925673390 -9.1558561530
   -21.003576815 -17.215471648 20.642075974
    26.855641363 192.67226447 -38.804430052
    206.55133841 -161.82646165 93.626774077
   -355.60235612 -165.20769346 -29.666905585
]

diameters(T, p) = p.sigma .* (1 .- 0.12 .* exp.(-3 .* p.epsilon ./ T))
number_density(rho_mol) = rho_mol * NA * ANGSTROM3

function density_scale(T, x, p)
    d = diameters(T, p)
    c3 = sum(x .* p.m .* d.^3)
    return 6 / (pi * c3 * NA * ANGSTROM3)
end

# This kernel is analytic in its arguments. Complex-step differentiation uses
# unconstrained x at fixed molecular number density, as required by A.33.
# Input validation is deliberately outside the analytic kernel.
function kernel(T, rho_mol, x, p, kij)
    rho = number_density(rho_mol)
    d = diameters(T, p)
    c = [sum(x .* p.m .* d.^j) for j in 0:3]
    mb = c[1]
    z0, z1, z2, eta = (pi / 6 * rho) .* c
    u = 1 - eta
    g = [1 / u + (di / 2) * 3z2 / u^2 +
         (di / 2)^2 * 2z2^2 / u^3 for di in d]
    rg = [eta / u^2 + (di / 2) * (3z2 / u^2 + 6z2 * eta / u^3) +
          (di / 2)^2 * (4z2^2 / u^3 + 6z2^2 * eta / u^4) for di in d]

    Zhs = eta / u + 3z1 * z2 / (z0 * u^2) +
          (3 - eta) * z2^3 / (z0 * u^3)
    Zhc = mb * Zhs - sum(x .* (p.m .- 1) .* rg ./ g)

    f1 = (mb - 1) / mb
    f2 = (mb - 1) * (mb - 2) / mb^2
    ai = A[:, 1] .+ f1 .* A[:, 2] .+ f2 .* A[:, 3]
    bi = B[:, 1] .+ f1 .* B[:, 2] .+ f2 .* B[:, 3]
    powers = [eta^i for i in 0:6]
    I1 = sum(ai .* powers)
    I2 = sum(bi .* powers)
    DI1 = sum(ai .* (1:7) .* powers)
    DI2 = sum(bi .* (1:7) .* powers)

    C1 = inv(1 + mb * (8eta - 2eta^2) / u^4 +
             (1 - mb) * (20eta - 27eta^2 + 12eta^3 - 2eta^4) /
             (u^2 * (2 - eta)^2))
    C2 = -C1^2 * (mb * (-4eta^2 + 20eta + 8) / u^5 +
                  (1 - mb) * (2eta^3 + 12eta^2 - 48eta + 40) /
                  (u^3 * (2 - eta)^3))
    S1 = zero(T + rho_mol + first(x))
    S2 = zero(S1)
    for i in eachindex(x), j in eachindex(x)
        sigma = (p.sigma[i] + p.sigma[j]) / 2
        e = sqrt(p.epsilon[i] * p.epsilon[j]) * (1 - kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigma^3
        S1 += weight * e
        S2 += weight * e^2
    end

    Zdisp = -2pi * rho * DI1 * S1 -
            pi * rho * mb * (C1 * DI2 + C2 * eta * I2) * S2

    # Algebraic rewriting of A.6 avoids division of two tiny density moments.
    r12 = c[2] * c[3] / (c[1] * c[4])
    r23 = c[3]^3 / (c[1] * c[4]^2)
    ahs = 3r12 * eta / u + r23 * eta / u^2 +
          (r23 - 1) * log1p(-eta)
    ahc = mb * ahs - sum(x .* (p.m .- 1) .* log.(g))
    adisp = -2pi * rho * I1 * S1 - pi * rho * mb * C1 * I2 * S2
    return (a=ahc + adisp, Z=1 + Zhc + Zdisp, eta=eta,
            a_hc=ahc, a_disp=adisp, Z_hc=Zhc, Z_disp=Zdisp)
end

function check_density(T, rho, x, p)
    eta = rho / density_scale(T, x, p)
    isfinite(eta) && 0 < eta <= ETA_MAX ||
        throw(ArgumentError("density must give 0 < eta <= pi/(3sqrt(2))"))
    return eta
end

function pressure_result(T, rho, x, p, kij)
    check_density(T, rho, x, p)
    z = kernel(T, rho, x, p, kij)
    P = R * T * rho * z.Z
    ok = all(isfinite, (P, z.Z, z.a))
    return (P_Pa=P, Z=z.Z, Ares_J_mol=R * T * z.a,
            eta=z.eta, converged=ok,
            reason=ok ? "" : "nonfinite EOS result")
end

function chemical(T, rho, x, p, kij, z=kernel(T, rho, x, p, kij))
    h = 1e-20
    grad = zeros(length(x))
    for i in eachindex(x)
        xc = ComplexF64.(x)
        xc[i] += h * im
        grad[i] = imag(kernel(T, rho, xc, p, kij).a) / h
    end
    mu = z.a + z.Z - 1 .+ grad .- sum(x .* grad)
    return mu
end

function thermo(T, rho, x, p, kfun)
    k = kfun(T)
    check_density(T, rho, x, p)
    z = kernel(T, rho, x, p, k)
    h = 1e-20
    Tc = complex(T, h)
    aT = imag(kernel(Tc, rho, x, p, kfun(Tc)).a) / h
    mu = chemical(T, rho, x, p, k, z)
    valid_log = isfinite(z.Z) && z.Z > 0
    lnphi = valid_log ? mu .- log(z.Z) : fill(NaN, length(x))
    H = R * T * (-T * aT + z.Z - 1)

    # The public entropy references use the ideal gas at the same T and density:
    # Sres(T,rho) = -d(R*T*a)/dT at fixed rho and composition.
    # Preserve the same-T,P departure separately through A.47:
    # Sres(T,P) = Sres(T,rho) + R*log(Z).
    S = R * (-T * aT - z.a)
    S_PT = valid_log ? S + R * log(z.Z) : NaN

    P = R * T * rho * z.Z
    ok = valid_log && all(isfinite, mu) &&
         all(isfinite, (P, z.a, H, S, S_PT))
    return (rho_mol_m3=rho, rho_kg_m3=rho * sum(x .* p.mass) / 1000,
            P_Pa=P, T_K=T, Z=z.Z, eta=z.eta,
            Ares_J_mol=R * T * z.a, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_rhoT_J_mol_K=S, Sres_PT_J_mol_K=S_PT,
            a_reduced=z.a, da_reduced_dT=aT, muskT_k=mu,
            lnphi=lnphi, phi=exp.(lnphi), converged=ok,
            reason=ok ? "" : "nonpositive Z or nonfinite thermodynamic result")
end

function failed_state(n; reason="no mechanically stable density root")
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, P_Pa=NaN, T_K=NaN,
            Z=NaN, eta=NaN, Ares_J_mol=NaN, Hres_J_mol=NaN,
            Sres_J_mol_K=NaN, Sres_rhoT_J_mol_K=NaN, Sres_PT_J_mol_K=NaN,
            a_reduced=NaN, da_reduced_dT=NaN,
            muskT_k=fill(NaN, n), lnphi=fill(NaN, n),
            phi=fill(NaN, n), converged=false, reason=reason)
end