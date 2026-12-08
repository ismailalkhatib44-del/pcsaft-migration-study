using Test
using TitanPCSAFT

const GAS_R = 8.31446261815324

# Explicit parameters from the supplied public fixtures.
const PARAMETERS = (
    (1.2414, 3.2992, 89.223, 28.0134),
    (1.0000, 3.7039, 150.030, 16.0425),
    (2.0020, 3.6184, 208.110, 44.0956),
    (3.0576, 3.7983, 236.770, 86.1754)
)

function parameters(ids)
    return ([PARAMETERS[i][1] for i in ids],
            [PARAMETERS[i][2] for i in ids],
            [PARAMETERS[i][3] for i in ids],
            [PARAMETERS[i][4] for i in ids])
end

# Each reference row contains component indices, temperature in K,
# pressure in bar, first mole fraction, interaction, density, Z, A, H, S.
# The reference values are displayed with limited decimal precision.
const PUBLIC_ROWS = (
    (1, 0, 298.15, 10.0, 1.00, 0.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 100.0, 1.00, 0.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 10.0, 1.00, 0.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 100.0, 1.00, 0.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 10.0, 1.00, 0.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 100.0, 1.00, 0.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 10.0, 1.00, 0.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 100.0, 1.00, 0.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 20.0, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 80.0, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 80.0, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 80.0, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 20.0, 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 80.0, 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 80.0, 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 80.0, 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 20.0, 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 80.0, 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 80.0, 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 80.0, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
)

@testset "Public homogeneous reference states" begin
    for row in PUBLIC_ROWS
        i, j, T, bar, x1, k, rho, Z, A, H, S = row
        ids = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        K = j == 0 ? zeros(1, 1) : [0.0 k; k 0.0]
        m, sigma, e, M = parameters(ids)
        P = bar * 1.0e5
        st = evaluate_state(T, P, x, m, sigma, e, M, K, "stable")
        @test st.converged
        @test isapprox(st.rho_mol_m3, rho, atol=0.02, rtol=3.0e-4)
        @test isapprox(st.Z, Z, atol=1.0e-4, rtol=3.0e-4)
        @test isapprox(st.Ares_J_mol, A, atol=0.02, rtol=5.0e-4)
        @test isapprox(st.Hres_J_mol, H, atol=0.05, rtol=5.0e-4)
        @test isapprox(st.Sres_J_mol_K, S, atol=0.0003, rtol=5.0e-4)
        @test length(st.lnphi) == length(x)

        atc = evaluate_pressure(T, st.rho_mol_m3, x, m, sigma, e, K)
        @test isapprox(atc.P_Pa, P, rtol=1.0e-10)
        @test isapprox(atc.Ares_J_mol, st.Ares_J_mol, rtol=1.0e-10)
        @test isapprox(st.Hres_J_mol,
            st.Ares_J_mol + T * st.Sres_J_mol_K + GAS_R * T * (st.Z - 1.0),
            atol=1.0e-7)
        @test isapprox(sum(x .* st.lnphi),
            st.Ares_J_mol / (GAS_R * T) + st.Z - 1.0 - log(st.Z),
            atol=1.0e-10)
    end
end

@testset "Independent finite differences and component order" begin
    m = [1.37, 2.41]
    sigma = [3.24, 3.81]
    e = [125.0, 216.0]
    M = [23.0, 57.0]
    K = [0.0 -0.015; -0.015 0.0]
    x = [0.31, 0.69]
    T = 390.0
    P = 2.1e6
    st = evaluate_state(T, P, x, m, sigma, e, M, K, "stable")
    c = st.rho_mol_m3
    f(temp, density, xx) =
        evaluate_pressure(temp, density, xx, m, sigma, e, K).Ares_J_mol

    h = 1.0e-5
    da = (f(T, c * (1.0 + h), x) - f(T, c * (1.0 - h), x)) /
         (2.0 * h * GAS_R * T)
    @test isapprox(da, st.Z - 1.0, atol=1.0e-8)

    entropy = -(f(T * (1.0 + h), c, x) - f(T * (1.0 - h), c, x)) /
               (2.0 * h * T)
    @test isapprox(entropy, st.Sres_J_mol_K, atol=1.0e-7)

    dx = [h, -h]
    dax = (f(T, c, x + dx) - f(T, c, x - dx)) / (2.0 * h * GAS_R * T)
    @test isapprox(dax, st.lnphi[1] - st.lnphi[2], atol=1.0e-8)

    rev = evaluate_state(T, P, reverse(x), reverse(m), reverse(sigma),
                         reverse(e), reverse(M), K, "stable")
    @test isapprox(rev.rho_mol_m3, c, rtol=1.0e-10)
    @test isapprox(reverse(rev.lnphi), st.lnphi, atol=1.0e-10)

    dilute = evaluate_pressure(T, 1.0e-7, x, m, sigma, e, K)
    @test abs(dilute.Z - 1.0) < 1.0e-8
    @test abs(dilute.Ares_J_mol) < 1.0e-5
end

@testset "Titan roots and binary equilibrium" begin
    m, sigma, e, M = parameters([1, 2])
    K = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, e, M, K, "vapor")
    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, e, M, K, "liquid")
    stable = evaluate_state(90.0, 1.5e5, x, m, sigma, e, M, K, "stable")
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    @test isapprox(sum(x .* stable.lnphi),
        min(sum(x .* liquid.lnphi), sum(x .* vapor.lnphi)), atol=1.0e-9)

    for x1 in (0.05, 0.3, 0.75)
        xl = [x1, 1.0 - x1]
        b = bubble_point(110.0, xl, m, sigma, e, M, K)
        @test b.converged
        @test b.P_Pa > 0.0
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        @test isapprox(sum(b.y_vapor), 1.0, atol=1.0e-14)
        @test b.y_vapor[1] > xl[1]
        l = evaluate_state(110.0, b.P_Pa, xl, m, sigma, e, M, K, "liquid")
        v = evaluate_state(110.0, b.P_Pa, b.y_vapor, m, sigma, e, M, K, "vapor")
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3, rtol=1.0e-8)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3, rtol=1.0e-8)
        @test maximum(abs.(log.(xl) .+ l.lnphi .-
                           log.(b.y_vapor) .- v.lnphi)) < 1.0e-7
    end
end

@testset "Input validation" begin
    m, sigma, e, M = parameters([1, 2])
    K = zeros(2, 2)
    x = [0.5, 0.5]
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, x, m, sigma, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, x, m, sigma, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5, 0.3], m, sigma, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [-0.1, 1.1], m, sigma, e, K)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 100.0, x, [1.0], sigma, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, x, m, sigma, e, [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(300.0, 0.0, x, m, sigma, e, M, K, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, x, m, sigma, e, M, K, "unknown")
    @test_throws DomainError evaluate_pressure(300.0, 1.0e8, x, m, sigma, e, K)
end