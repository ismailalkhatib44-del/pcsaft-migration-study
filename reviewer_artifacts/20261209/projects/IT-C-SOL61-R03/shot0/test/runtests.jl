using Test
using TitanPCSAFT

const PARAMETERS = (
    (28.0134, 1.2414, 3.2992, 89.223),
    (16.0425, 1.0000, 3.7039, 150.030),
    (44.0956, 2.0020, 3.6184, 208.110),
    (86.1754, 3.0576, 3.7983, 236.770),
)

# T[K], P[Pa], component indices, x1, density, Z, Ares, Hres, Sres.
# These reference values are used only by tests.
const PUBLIC_ROWS = (
    (298.15, 1.0e6, (1,), 1.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1.0e7, (1,), 1.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1.0e6, (2,), 1.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1.0e7, (2,), 1.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1.0e6, (3,), 1.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1.0e7, (3,), 1.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1.0e6, (4,), 1.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1.0e7, (4,), 1.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2.0e6, (1,2), 0.50, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8.0e6, (1,2), 0.25, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8.0e6, (1,2), 0.50, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8.0e6, (1,2), 0.75, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2.0e6, (2,3), 0.50, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8.0e6, (2,3), 0.25, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8.0e6, (2,3), 0.50, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8.0e6, (2,3), 0.75, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2.0e6, (3,4), 0.50, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8.0e6, (3,4), 0.25, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8.0e6, (3,4), 0.50, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8.0e6, (3,4), 0.75, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
)

function fixture(indices, x1)
    n = length(indices)
    masses = [PARAMETERS[i][1] for i in indices]
    m = [PARAMETERS[i][2] for i in indices]
    sigma = [PARAMETERS[i][3] for i in indices]
    epsilon = [PARAMETERS[i][4] for i in indices]
    x = n == 1 ? [1.0] : [x1, 1.0-x1]
    kij = zeros(n,n)
    if indices == (1,2)
        kij[1,2] = kij[2,1] = 0.03
    end
    x, m, sigma, epsilon, masses, kij
end

@testset "Frozen public references" begin
    for (T, P, ids, x1, rho, Z, A, H, S) in PUBLIC_ROWS
        x, m, sigma, epsilon, masses, kij = fixture(ids, x1)
        result = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
        @test result.converged
        @test isapprox(result.rho_mol_m3, rho; rtol=5.0e-4, atol=0.01)
        @test isapprox(result.Z, Z; atol=1.0e-4)
        @test isapprox(result.Ares_J_mol, A; rtol=5.0e-4, atol=0.1)
        @test isapprox(result.Hres_J_mol, H; rtol=2.0e-3, atol=0.2)
        @test isapprox(result.Sres_J_mol_K, S; rtol=2.0e-3, atol=0.003)

        fixed = evaluate_pressure(T, result.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=2.0e-9)
        @test isapprox(fixed.Ares_J_mol, result.Ares_J_mol; rtol=1.0e-10, atol=1.0e-9)
        @test isapprox(result.rho_mol_m3*R*T*result.Z, P; rtol=2.0e-9)
        @test isapprox(result.Hres_J_mol-result.Ures_J_mol,
                       R*T*(result.Z-1.0); atol=1.0e-9)
        @test isapprox(result.Ures_J_mol,
                       result.Ares_J_mol+T*result.Sres_J_mol_K; atol=1.0e-9)
        @test isapprox(result.Gres_J_mol,
                       result.Hres_J_mol-T*result.Sres_TP_J_mol_K; atol=1.0e-8)
    end
end

@testset "Dilution, derivatives, and parameter invariance" begin
    x, m, sigma, epsilon, masses, kij = fixture((2,), 1.0)
    dilute = evaluate_state(300.0, 0.001, x, m, sigma, epsilon, masses, kij, "stable")
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-9)
    @test abs(dilute.Ares_J_mol) < 1.0e-5
    @test abs(dilute.Hres_J_mol) < 1.0e-5
    @test maximum(abs.(dilute.lnphi)) < 1.0e-9

    x, m, sigma, epsilon, masses, kij = fixture((1,2), 0.37)
    T, P = 298.15, 8.0e6
    state = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
    @test state.converged
    dt = 0.01
    below = evaluate_pressure(T-dt, state.rho_mol_m3, x, m, sigma, epsilon, kij)
    above = evaluate_pressure(T+dt, state.rho_mol_m3, x, m, sigma, epsilon, kij)
    numerical_entropy = -(above.Ares_J_mol-below.Ares_J_mol)/(2.0*dt)
    @test isapprox(numerical_entropy, state.Sres_J_mol_K; rtol=1.0e-6, atol=1.0e-6)

    dr = state.rho_mol_m3*1.0e-5
    lowrho = evaluate_pressure(T, state.rho_mol_m3-dr, x, m, sigma, epsilon, kij)
    highrho = evaluate_pressure(T, state.rho_mol_m3+dr, x, m, sigma, epsilon, kij)
    numerical_slope = (highrho.P_Pa-lowrho.P_Pa)/(2.0*dr)
    @test isapprox(numerical_slope, state.dP_drho_Pa_m3_mol; rtol=1.0e-7)

    permuted = evaluate_state(T, P, reverse(x), reverse(m), reverse(sigma),
                              reverse(epsilon), reverse(masses), kij[[2,1],[2,1]], "stable")
    @test permuted.converged
    @test isapprox(permuted.rho_mol_m3, state.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(permuted.lnphi, reverse(state.lnphi); atol=1.0e-10)
    @test isapprox(permuted.Hres_J_mol, state.Hres_J_mol; atol=1.0e-8)

    pure = evaluate_state(423.15, 5.0e6, [1.0], [2.002], [3.6184], [208.11],
                          [44.0956], zeros(1,1), "stable")
    split = evaluate_state(423.15, 5.0e6, [0.23,0.77], [2.002,2.002],
                           [3.6184,3.6184], [208.11,208.11],
                           [44.0956,44.0956], zeros(2,2), "stable")
    @test pure.converged && split.converged
    @test isapprox(pure.rho_mol_m3, split.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(split.lnphi, fill(pure.lnphi[1],2); atol=1.0e-10)
end

@testset "Titan branches and bubble fugacity closure" begin
    x, m, sigma, epsilon, masses, kij = fixture((1,2), 0.2)
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, masses, kij, "vapor")
    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, masses, kij, "liquid")
    @test vapor.converged && liquid.converged
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3

    bubble = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = evaluate_state(110.0, bubble.P_Pa, x, m, sigma, epsilon, masses, kij, "liquid")
        v = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor, m, sigma, epsilon,
                           masses, kij, "vapor")
        @test l.converged && v.converged
        @test isapprox(l.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1.0e-6)
        @test isapprox(v.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1.0e-6)
        closure = log.(x)+l.lnphi-log.(bubble.y_vapor)-v.lnphi
        @test maximum(abs.(closure)) < 1.0e-6

        permuted = bubble_point(110.0, reverse(x), reverse(m), reverse(sigma),
                                reverse(epsilon), reverse(masses), kij[[2,1],[2,1]])
        @test permuted.converged
        if permuted.converged
            @test isapprox(permuted.P_Pa, bubble.P_Pa; rtol=1.0e-6)
            @test isapprox(permuted.y_vapor, reverse(bubble.y_vapor); atol=1.0e-6)
        end
    end

    endpoint = bubble_point(110.0, [0.0,1.0], m, sigma, epsilon, masses, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0,1.0]
        l = evaluate_state(110.0, endpoint.P_Pa, [1.0], [m[2]], [sigma[2]],
                           [epsilon[2]], [masses[2]], zeros(1,1), "liquid")
        v = evaluate_state(110.0, endpoint.P_Pa, [1.0], [m[2]], [sigma[2]],
                           [epsilon[2]], [masses[2]], zeros(1,1), "vapor")
        @test l.converged && v.converged
        @test abs(l.lnphi[1]-v.lnphi[1]) < 1.0e-6
    end

    no_endpoint = bubble_point(1000.0, [0.0,1.0], m, sigma, epsilon, masses, kij)
    @test !no_endpoint.converged
end

@testset "Clear input rejection" begin
    x, m, sigma, epsilon, masses, kij = fixture((1,2), 0.2)
    @test_throws ArgumentError evaluate_state(0.0, 1.0e5, x, m, sigma, epsilon, masses, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, -1.0, x, m, sigma, epsilon, masses, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [0.2,0.7], m, sigma, epsilon, masses, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [-0.2,1.2], m, sigma, epsilon, masses, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, x, [1.0], sigma, epsilon, masses, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, x, m, sigma, epsilon, masses, [0.0 0.03; 0.01 0.0], "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, x, m, sigma, epsilon, masses, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, 0.0, x, m, sigma, epsilon, kij)
    @test_throws DomainError evaluate_pressure(300.0, 1.0e9, x, m, sigma, epsilon, kij)
end