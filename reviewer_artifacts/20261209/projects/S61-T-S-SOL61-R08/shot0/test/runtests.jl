using Test
using TitanPCSAFT

const PARAMETERS = (
    (28.0134, 1.2414, 3.2992, 89.223),
    (16.0425, 1.0000, 3.7039, 150.030),
    (44.0956, 2.0020, 3.6184, 208.110),
    (86.1754, 3.0576, 3.7983, 236.770),
)

# T (K), P (bar), indices, x1, kij, density, Ares, Hres, Sres(T,rho).
# Public identifiers are unnecessary; these rows are only test fixtures.
const REFERENCES = (
    (298.15, 10.0, (1,), 1.0, 0.0, 404.64, -7.9182, -68.22, -0.1768),
    (298.15, 100.0, (1,), 1.0, 0.0, 4062.73, -50.5755, -608.18, -1.8113),
    (298.15, 10.0, (2,), 1.0, 0.0, 411.07, -46.8815, -163.74, -0.2367),
    (298.15, 100.0, (2,), 1.0, 0.0, 4815.90, -478.8895, -1693.05, -2.7223),
    (423.15, 10.0, (3,), 1.0, 0.0, 301.06, -199.8159, -615.21, -0.5170),
    (423.15, 100.0, (3,), 1.0, 0.0, 5864.61, -2836.5004, -8681.56, -9.5284),
    (548.15, 10.0, (4,), 1.0, 0.0, 243.31, -462.6493, -1444.48, -0.9745),
    (548.15, 100.0, (4,), 1.0, 0.0, 4475.52, -5208.2323, -17111.90, -17.4778),
    (298.15, 20.0, (1,2), 0.50, 0.03, 822.09, -47.8709, -216.35, -0.4103),
    (298.15, 80.0, (1,2), 0.25, 0.03, 3561.67, -269.2326, -1067.81, -1.8976),
    (298.15, 80.0, (1,2), 0.50, 0.03, 3431.49, -177.2957, -837.18, -1.7182),
    (298.15, 80.0, (1,2), 0.75, 0.03, 3333.73, -103.8937, -651.16, -1.5698),
    (423.15, 20.0, (2,3), 0.50, 0.0, 596.37, -169.1060, -580.44, -0.5830),
    (423.15, 80.0, (2,3), 0.25, 0.0, 3259.66, -1287.0971, -4100.81, -4.1349),
    (423.15, 80.0, (2,3), 0.50, 0.0, 2751.76, -706.2933, -2441.60, -2.6569),
    (423.15, 80.0, (2,3), 0.75, 0.0, 2483.84, -339.8320, -1374.14, -1.7414),
    (548.15, 20.0, (3,4), 0.50, 0.0, 491.64, -512.7661, -1676.75, -1.2304),
    (548.15, 80.0, (3,4), 0.25, 0.0, 3525.82, -3623.4371, -11748.81, -10.6481),
    (548.15, 80.0, (3,4), 0.50, 0.0, 2820.63, -2363.0848, -7785.79, -6.7525),
    (548.15, 80.0, (3,4), 0.75, 0.0, 2363.49, -1472.5881, -5068.77, -4.4211),
)

@testset "Public reference states and thermodynamic identities" begin
    for row in REFERENCES
        T, bar, indices, x1, k, rho_ref, a_ref, h_ref, s_ref = row
        n = length(indices)
        mass = [PARAMETERS[i][1] for i in indices]
        m = [PARAMETERS[i][2] for i in indices]
        sigma = [PARAMETERS[i][3] for i in indices]
        epsilon = [PARAMETERS[i][4] for i in indices]
        x = n == 1 ? [1.0] : [x1, 1.0 - x1]
        K = zeros(n, n)
        if n == 2
            K[1, 2] = K[2, 1] = k
        end
        P = bar * 1.0e5
        st = evaluate_state(T, P, x, m, sigma, epsilon, mass, K, "stable")
        @test st.converged
        @test isapprox(st.rho_mol_m3, rho_ref; rtol=1.0e-3)
        @test isapprox(st.Ares_J_mol, a_ref; rtol=2.0e-3, atol=0.03)
        @test isapprox(st.Hres_J_mol, h_ref; rtol=2.0e-3, atol=0.05)
        @test isapprox(st.Sres_J_mol_K, s_ref; rtol=2.0e-3, atol=0.005)

        fixed = evaluate_pressure(T, st.rho_mol_m3, x, m, sigma, epsilon, K)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=1.0e-7)
        @test isapprox(st.Z, P / (st.rho_mol_m3 * R * T); rtol=1.0e-7)
        @test isapprox(st.Gres_J_mol,
                       st.Hres_J_mol - T * st.Sres_PT_J_mol_K;
                       rtol=1.0e-10, atol=1.0e-8)
        @test isapprox(sum(x .* st.lnphi) * R * T,
                       st.Gres_J_mol; rtol=1.0e-10, atol=1.0e-8)

        dr = st.rho_mol_m3 * 1.0e-5
        ap = evaluate_pressure(T, st.rho_mol_m3 + dr, x, m, sigma, epsilon, K)
        am = evaluate_pressure(T, st.rho_mol_m3 - dr, x, m, sigma, epsilon, K)
        derivativeZ = 1.0 + st.rho_mol_m3 *
            (ap.Ares_J_mol - am.Ares_J_mol) / (2.0 * dr * R * T)
        @test isapprox(st.Z, derivativeZ; rtol=2.0e-7, atol=2.0e-8)
    end
end

@testset "Limits, dimensions, and endpoint composition" begin
    m, sigma, epsilon = [1.0], [3.7039], [150.03]
    p = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, zeros(1,1))
    @test p.converged && p.Z == 1.0 && p.P_Pa == 0.0 && p.Ares_J_mol == 0.0
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], m, sigma, epsilon, zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.8], m, sigma, epsilon, zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0], [1.0,2.0], sigma, epsilon, zeros(1,1))
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, sigma, epsilon, [16.0425], zeros(1,1), "stable")

    pure = evaluate_state(298.15, 1.0e6, [1.0], m, sigma, epsilon,
                          [16.0425], zeros(1,1), "stable")
    mix = evaluate_state(298.15, 1.0e6, [0.0,1.0],
                         [1.2414,1.0], [3.2992,3.7039], [89.223,150.03],
                         [28.0134,16.0425], [0.0 0.03; 0.03 0.0], "stable")
    @test mix.converged
    @test isapprox(mix.rho_mol_m3, pure.rho_mol_m3; rtol=1.0e-9)
    @test all(isfinite, mix.lnphi)
end

@testset "Titan binary bubble point" begin
    T = 110.0
    x = [0.3, 0.7]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    K = [0.0 0.03; 0.03 0.0]
    b = bubble_point(T, x, m, sigma, epsilon, mass, K)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, K, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, K, "vapor")
        @test l.converged && v.converged
        balance = log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi
        @test maximum(abs, balance) < 1.0e-6
    end
end