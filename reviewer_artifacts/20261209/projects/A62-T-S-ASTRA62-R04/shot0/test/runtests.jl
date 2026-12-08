using Test
using TitanPCSAFT

const GAS_R = 8.31446261815324

# Numeric data below are used only for validation.
const components = (
    (1.2414, 3.2992, 89.223, 28.0134),
    (1.0000, 3.7039, 150.030, 16.0425),
    (2.0020, 3.6184, 208.110, 44.0956),
    (3.0576, 3.7983, 236.770, 86.1754)
)

function parameters(ids, k=0.0)
    m = [components[i][1] for i in ids]
    sigma = [components[i][2] for i in ids]
    epsilon = [components[i][3] for i in ids]
    mass = [components[i][4] for i in ids]
    K = length(ids) == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
    return m, sigma, epsilon, mass, K
end

# Component indices, T/K, P/bar, x1, kij, rho, Z, Ares, Hres, Sres(T,rho).
const reference = (
    ((1,), 298.15, 10, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ((1,), 298.15, 100, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ((2,), 298.15, 10, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ((2,), 298.15, 100, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ((3,), 423.15, 10, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ((3,), 423.15, 100, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ((4,), 548.15, 10, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ((4,), 548.15, 100, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ((1,2), 298.15, 20, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ((1,2), 298.15, 80, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ((1,2), 298.15, 80, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ((1,2), 298.15, 80, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ((2,3), 423.15, 20, 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ((2,3), 423.15, 80, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ((2,3), 423.15, 80, 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ((2,3), 423.15, 80, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ((3,4), 548.15, 20, 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ((3,4), 548.15, 80, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ((3,4), 548.15, 80, 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ((3,4), 548.15, 80, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
)

@testset "Supplied rounded public states" begin
    for row in reference
        ids, T, bar, x1, k, rho, Z, A, H, S = row
        m, sigma, epsilon, mass, K = parameters(ids, k)
        x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
        P = bar * 1.0e5
        st = evaluate_state(T, P, x, m, sigma, epsilon, mass, K, "stable")
        @test st.converged
        @test isapprox(st.rho_mol_m3, rho; atol=0.02, rtol=5.0e-5)
        @test isapprox(st.Z, Z; atol=1.0e-4, rtol=5.0e-5)
        @test isapprox(st.Ares_J_mol, A; atol=0.02, rtol=1.0e-4)
        @test isapprox(st.Hres_J_mol, H; atol=0.05, rtol=1.0e-4)
        @test isapprox(st.Sres_J_mol_K, S; atol=0.0003, rtol=1.0e-4)

        fixed = evaluate_pressure(T, st.rho_mol_m3, x, m, sigma, epsilon, K)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=1.0e-10)
        @test isapprox(fixed.Z, st.Z; rtol=1.0e-10)
        @test isapprox(fixed.Ares_J_mol, st.Ares_J_mol; rtol=1.0e-11)
        @test isapprox(st.Hres_J_mol - T * st.Sres_J_mol_K,
                       st.Ares_J_mol + GAS_R * T * (st.Z - 1.0);
                       atol=1.0e-7)
        @test isapprox(sum(x .* st.lnphi) * GAS_R * T,
                       st.Gres_J_mol; atol=1.0e-7)
    end
end

@testset "Independent derivative checks" begin
    m, sigma, epsilon, mass, K = parameters((2, 3), 0.024)
    x = [0.37, 0.63]
    T = 360.0
    P = 4.0e6
    st = evaluate_state(T, P, x, m, sigma, epsilon, mass, K, "stable")
    rho = st.rho_mol_m3
    h = 1.0e-5
    A(t, c, z) = evaluate_pressure(t, c, z, m, sigma, epsilon, K).Ares_J_mol

    dA_dlogrho = (A(T, rho * (1 + h), x) -
                  A(T, rho * (1 - h), x)) / (2 * h)
    @test isapprox(dA_dlogrho / (GAS_R * T), st.Z - 1.0;
                   rtol=2.0e-7, atol=1.0e-8)

    dA_dT = (A(T * (1 + h), rho, x) -
             A(T * (1 - h), rho, x)) / (2 * h * T)
    @test isapprox(-dA_dT, st.Sres_J_mol_K; rtol=2.0e-7, atol=1.0e-7)

    dx = [h, -h]
    dA_dx = (A(T, rho, x .+ dx) - A(T, rho, x .- dx)) / (2 * h)
    @test isapprox(dA_dx / (GAS_R * T), st.lnphi[1] - st.lnphi[2];
                   rtol=2.0e-7, atol=1.0e-8)
end

@testset "Titan phase branches and component ordering" begin
    m, sigma, epsilon, mass, K = parameters((1, 2), 0.03)
    x = [0.2, 0.8]
    T = 90.0
    P = 1.5e5
    vap = evaluate_state(T, P, x, m, sigma, epsilon, mass, K, "vapor")
    liq = evaluate_state(T, P, x, m, sigma, epsilon, mass, K, "liquid")
    stable = evaluate_state(T, P, x, m, sigma, epsilon, mass, K, "stable")
    @test liq.rho_mol_m3 > vap.rho_mol_m3
    @test stable.Gres_J_mol <= min(vap.Gres_J_mol, liq.Gres_J_mol) + 1.0e-7
    for st in (vap, liq)
        check = evaluate_pressure(T, st.rho_mol_m3, x, m, sigma, epsilon, K)
        @test isapprox(check.P_Pa, P; rtol=1.0e-8)
    end
    swapped = evaluate_state(T, P, reverse(x), reverse(m), reverse(sigma),
                             reverse(epsilon), reverse(mass), K, "liquid")
    @test isapprox(swapped.rho_mol_m3, liq.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(swapped.lnphi, reverse(liq.lnphi); atol=1.0e-8)
end

@testset "Binary equilibrium" begin
    m, sigma, epsilon, mass, K = parameters((1, 2), 0.03)
    for x1 in (0.1, 0.3, 0.7)
        x = [x1, 1.0 - x1]
        T = 110.0
        b = bubble_point(T, x, m, sigma, epsilon, mass, K)
        @test b.converged
        @test b.P_Pa > 0.0
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test b.y_vapor[1] > x1
        l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, K, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, K, "vapor")
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1.0e-8)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1.0e-8)
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                           log.(b.y_vapor) .- v.lnphi)) < 1.0e-7
    end
end

@testset "Dilute limit and input checks" begin
    m, sigma, epsilon, mass, K = parameters((1, 2), 0.03)
    x = [0.4, 0.6]
    dilute = evaluate_pressure(300.0, 1.0e-7, x, m, sigma, epsilon, K)
    @test abs(dilute.Z - 1.0) < 1.0e-9
    @test abs(dilute.Ares_J_mol) < 1.0e-6

    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, x, m, sigma, epsilon, K)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, x, m, sigma, epsilon, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.1, 0.2],
                                                  m, sigma, epsilon, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [-0.1, 1.1],
                                                  m, sigma, epsilon, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, m, sigma,
                                                  epsilon, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, [1.0],
                                                  sigma, epsilon, K)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, x, m, sigma,
                                               epsilon, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, x, m, sigma,
                                               epsilon, mass, K, "unknown")
    @test_throws DomainError evaluate_pressure(300.0, 1.0e8, x, m,
                                                sigma, epsilon, K)
end