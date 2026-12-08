using Test
using TitanPCSAFT

const PM = [1.2414, 1.0, 2.0020, 3.0576]
const PS = [3.2992, 3.7039, 3.6184, 3.7983]
const PE = [89.223, 150.030, 208.110, 236.770]
const MW = [28.0134, 16.0425, 44.0956, 86.1754]

# component 1, component 2 (zero means pure), T, P, x1, kij,
# molar density, full Z, Ares, Hres, Sres.
# Public reference data are used only for validation.
const PUBLIC_ROWS = [
    (1, 0, 298.15, 1e6, 1.00, 0.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 1e7, 1.00, 0.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 1e6, 1.00, 0.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 1e7, 1.00, 0.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 1e6, 1.00, 0.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 1e7, 1.00, 0.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 1e6, 1.00, 0.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 1e7, 1.00, 0.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 2e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 8e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 8e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 8e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 2e6, 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 8e6, 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 8e6, 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 8e6, 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 2e6, 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 8e6, 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 8e6, 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 8e6, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public reference states" begin
    for row in PUBLIC_ROWS
        i, j, T, P, x1, interaction, rho, Z, A, H, S = row
        ids = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1 - x1]
        k = zeros(length(ids), length(ids))
        if j != 0
            k[1, 2] = interaction
            k[2, 1] = interaction
        end
        result = evaluate_state(T, P, x, PM[ids], PS[ids], PE[ids],
                                MW[ids], k, "stable")
        @test result.converged
        @test isapprox(result.rho_mol_m3, rho; rtol=2e-4, atol=0.02)
        @test isapprox(result.Z, Z; atol=8e-5)
        @test isapprox(result.Ares_J_mol, A; rtol=3e-4, atol=0.01)
        @test isapprox(result.Hres_J_mol, H; rtol=4e-4, atol=0.08)
        @test isapprox(result.Sres_J_mol_K, S; rtol=4e-4, atol=0.004)
        check = evaluate_pressure(T, result.rho_mol_m3, x,
                                  PM[ids], PS[ids], PE[ids], k)
        @test isapprox(check.P_Pa, P; rtol=2e-8)
        @test isapprox(check.Z, result.Z; rtol=2e-8)
    end
end

@testset "Limits and thermodynamic derivatives" begin
    x = [0.4, 0.6]
    m, sigma, epsilon, mass = PM[1:2], PS[1:2], PE[1:2], MW[1:2]
    k = [0.0 0.03; 0.03 0.0]
    T = 250.0
    rho = 2500.0

    zero_state = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, k)
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    dilute = evaluate_pressure(T, 1e-7, x, m, sigma, epsilon, k)
    @test isapprox(dilute.Z, 1.0; atol=1e-9)

    fixed = evaluate_pressure(T, rho, x, m, sigma, epsilon, k)
    s = evaluate_state(T, fixed.P_Pa, x, m, sigma, epsilon,
                       mass, k, "stable")
    @test isapprox(s.rho_mol_m3, rho; rtol=1e-9)

    dr = rho * 1e-5
    am = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, k).Ares_J_mol
    ap = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, k).Ares_J_mol
    pressure_from_A = rho * R * T + rho^2 * (ap - am) / (2 * dr)
    @test isapprox(pressure_from_A, fixed.P_Pa; rtol=2e-7)

    dt = T * 1e-5
    am = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, k).Ares_J_mol
    ap = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, k).Ares_J_mol
    @test isapprox(-(ap - am) / (2 * dt), s.Sres_J_mol_K; rtol=2e-7)
    @test isapprox(s.Ares_J_mol + T * s.Sres_J_mol_K +
                   R * T * (s.Z - 1), s.Hres_J_mol; rtol=1e-12)

    # Independent mole-number derivative of total residual Helmholtz energy,
    # at fixed volume and temperature.
    dn = 1e-6
    for i in 1:2
        np = copy(x)
        nm = copy(x)
        np[i] += dn
        nm[i] -= dn
        Np, Nm = sum(np), sum(nm)
        total_ap = Np * evaluate_pressure(T, rho * Np, np ./ Np,
                                         m, sigma, epsilon, k).Ares_J_mol
        total_am = Nm * evaluate_pressure(T, rho * Nm, nm ./ Nm,
                                         m, sigma, epsilon, k).Ares_J_mol
        mu = (total_ap - total_am) / (2 * dn * R * T)
        @test isapprox(mu, s.lnphi[i] + log(s.Z); rtol=2e-6, atol=2e-8)
    end

    swapped = evaluate_state(T, fixed.P_Pa, reverse(x), reverse(m),
                             reverse(sigma), reverse(epsilon), reverse(mass),
                             k[[2, 1], [2, 1]], "stable")
    @test isapprox(swapped.rho_mol_m3, s.rho_mol_m3; rtol=1e-10)
    @test isapprox(swapped.lnphi, reverse(s.lnphi); rtol=1e-9, atol=1e-10)

    trace = evaluate_state(298.15, 1e6, [1.0, 0.0], m, sigma, epsilon,
                           mass, k, "stable")
    pure = evaluate_state(298.15, 1e6, [1.0], m[1:1], sigma[1:1],
                          epsilon[1:1], mass[1:1], zeros(1, 1), "stable")
    @test isapprox(trace.rho_mol_m3, pure.rho_mol_m3; rtol=1e-10)
    @test all(isfinite, trace.lnphi)
end

@testset "Liquid, vapor, and bubble equilibrium" begin
    x = [0.2, 0.8]
    m, sigma, epsilon, mass = PM[1:2], PS[1:2], PE[1:2], MW[1:2]
    k = [0.0 0.03; 0.03 0.0]
    T, P = 90.0, 1.5e5
    liquid = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "liquid")
    vapor = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "vapor")
    stable = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    gL = sum(x .* liquid.lnphi)
    gV = sum(x .* vapor.lnphi)
    @test sum(x .* stable.lnphi) <= min(gL, gV) + 1e-9
    for s in (liquid, vapor)
        fixed = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, k)
        @test isapprox(fixed.P_Pa, P; rtol=2e-7)
    end

    b = bubble_point(110.0, x, m, sigma, epsilon, mass, k)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test all(y -> 0 < y < 1, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        sl = evaluate_state(110.0, b.P_Pa, x, m, sigma, epsilon,
                            mass, k, "liquid")
        sv = evaluate_state(110.0, b.P_Pa, b.y_vapor, m, sigma, epsilon,
                            mass, k, "vapor")
        residual = log.(x) .+ sl.lnphi .- log.(b.y_vapor) .- sv.lnphi
        @test maximum(abs.(residual)) < 1e-7
        @test isapprox(sl.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-8)
        @test isapprox(sv.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-8)
    end

    endpoint = bubble_point(110.0, [0.0, 1.0], m, sigma, epsilon, mass, k)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        sl = evaluate_state(110.0, endpoint.P_Pa, [0.0, 1.0],
                            m, sigma, epsilon, mass, k, "liquid")
        sv = evaluate_state(110.0, endpoint.P_Pa, [0.0, 1.0],
                            m, sigma, epsilon, mass, k, "vapor")
        @test abs(sl.lnphi[2] - sv.lnphi[2]) < 1e-7
    end
end

@testset "Validation" begin
    k = zeros(1, 1)
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0],
                                                  [1.0], [3.7], [150.0], k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0],
                                                  [1.0], [3.7], [150.0], k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.8],
                                                  [1.0], [3.7], [150.0], k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0],
                                                  [1.0, 2.0], [3.7], [150.0], k)
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [1.0],
                                               [1.0], [3.7], [150.0], [16.0],
                                               k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0],
                                               [1.0], [3.7], [150.0], [16.0],
                                               k, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.5],
                                                  [1.0, 2.0], [3.7, 3.8],
                                                  [150.0, 200.0],
                                                  [0.0 0.03; 0.01 0.0])
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0],
                                                  [1.0], [3.7], [150.0],
                                                  reshape([0.1], 1, 1))
end