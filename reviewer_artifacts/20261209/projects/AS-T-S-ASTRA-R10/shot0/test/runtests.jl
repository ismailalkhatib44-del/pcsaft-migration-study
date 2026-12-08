using Test
using TitanPCSAFT

const masses = [28.0134, 16.0425, 44.0956, 86.1754]
const segments = [1.2414, 1.0, 2.0020, 3.0576]
const diameters = [3.2992, 3.7039, 3.6184, 3.7983]
const energies = [89.223, 150.030, 208.110, 236.770]

# Frozen public reference: component indices, T/K, P/Pa, x1, kij,
# molar density, full Z, Ares, Hres, density-referenced Sres.
const public_rows = [
    ([1], 298.15, 1e6, 1.00, 0.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ([1], 298.15, 1e7, 1.00, 0.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ([2], 298.15, 1e6, 1.00, 0.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ([2], 298.15, 1e7, 1.00, 0.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ([3], 423.15, 1e6, 1.00, 0.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ([3], 423.15, 1e7, 1.00, 0.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ([4], 548.15, 1e6, 1.00, 0.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ([4], 548.15, 1e7, 1.00, 0.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ([1,2], 298.15, 2e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ([1,2], 298.15, 8e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ([1,2], 298.15, 8e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ([1,2], 298.15, 8e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ([2,3], 423.15, 2e6, 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ([2,3], 423.15, 8e6, 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ([2,3], 423.15, 8e6, 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ([2,3], 423.15, 8e6, 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ([3,4], 548.15, 2e6, 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ([3,4], 548.15, 8e6, 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ([3,4], 548.15, 8e6, 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ([3,4], 548.15, 8e6, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Frozen public states" begin
    for (ids, T, P, x1, k, nref, zref, aref, href, sref) in public_rows
        x = length(ids) == 1 ? [1.0] : [x1, 1 - x1]
        K = length(ids) == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
        st = evaluate_state(T, P, x, segments[ids], diameters[ids],
                            energies[ids], masses[ids], K, "stable")
        @test st.converged
        if st.converged
            @test isapprox(st.rho_mol_m3, nref; rtol=2e-3, atol=0.02)
            @test isapprox(st.Z, zref; rtol=2e-3, atol=6e-5)
            @test isapprox(st.Ares_J_mol, aref; rtol=3e-3, atol=0.02)
            @test isapprox(st.Hres_J_mol, href; rtol=3e-3, atol=0.03)
            @test isapprox(st.Sres_J_mol_K, sref; rtol=3e-3, atol=0.002)
            back = evaluate_pressure(T, st.rho_mol_m3, x, segments[ids],
                                     diameters[ids], energies[ids], K)
            @test back.converged
            @test isapprox(back.P_Pa, P; rtol=2e-8)
            @test isapprox(st.rho_mol_m3 * R * T * st.Z, P; rtol=2e-14)
        end
    end
end

@testset "Thermodynamic derivatives and conventions" begin
    T = 320.0
    n = 1200.0
    x = [0.3, 0.7]
    ids = [1, 2]
    m, sigma, epsilon, M = segments[ids], diameters[ids], energies[ids], masses[ids]
    K = [0.0 0.03; 0.03 0.0]
    central = evaluate_pressure(T, n, x, m, sigma, epsilon, K)
    h = 1e-5
    plus = evaluate_pressure(T, n * (1 + h), x, m, sigma, epsilon, K)
    minus = evaluate_pressure(T, n * (1 - h), x, m, sigma, epsilon, K)
    zderivative = 1 + (plus.Ares_J_mol - minus.Ares_J_mol) / (2 * h * R * T)
    @test isapprox(central.Z, zderivative; rtol=1e-8)

    st = evaluate_state(T, central.P_Pa, x, m, sigma, epsilon, M, K, "stable")
    @test st.converged
    @test isapprox(st.rho_mol_m3, n; rtol=1e-8)
    Ap = evaluate_pressure(T * (1 + h), n, x, m, sigma, epsilon, K).Ares_J_mol
    Am = evaluate_pressure(T * (1 - h), n, x, m, sigma, epsilon, K).Ares_J_mol
    dAdT = (Ap - Am) / (2 * h * T)
    @test isapprox(st.Sres_J_mol_K, -dAdT; rtol=1e-7, atol=1e-8)
    @test isapprox(st.Hres_J_mol,
                   central.Ares_J_mol - T * dAdT + R * T * (st.Z - 1);
                   rtol=1e-7)
    @test isapprox(st.Sres_PT_J_mol_K, st.Sres_J_mol_K + R * log(st.Z);
                   atol=1e-12)
    @test isapprox(st.Gres_J_mol,
                   st.Hres_J_mol - T * st.Sres_PT_J_mol_K; atol=1e-9)
    @test isapprox(sum(x .* st.lnphi) * R * T, st.Gres_J_mol; atol=1e-9)

    # Differentiate extensive Ares at fixed volume and other mole amounts.
    for i in 1:2
        np, nm = copy(x), copy(x)
        np[i] += h
        nm[i] -= h
        xp, xm = np / sum(np), nm / sum(nm)
        ap = evaluate_pressure(T, n * sum(np), xp, m, sigma, epsilon, K).Ares_J_mol
        am = evaluate_pressure(T, n * sum(nm), xm, m, sigma, epsilon, K).Ares_J_mol
        mu = (sum(np) * ap - sum(nm) * am) / (2 * h * R * T)
        @test isapprox(mu, st.lnphi[i] + log(st.Z); rtol=1e-7, atol=1e-9)
    end
end

@testset "Limits, component order, validation" begin
    m, sigma, epsilon, M = segments[1:2], diameters[1:2], energies[1:2], masses[1:2]
    K = [0.0 0.03; 0.03 0.0]
    zero_state = evaluate_pressure(300.0, 0.0, [0.2, 0.8], m, sigma, epsilon, K)
    @test zero_state.converged
    @test zero_state.P_Pa == 0
    @test zero_state.Z == 1
    @test zero_state.Ares_J_mol == 0

    dilute = evaluate_state(300.0, 0.01, [0.2, 0.8], m, sigma, epsilon, M, K, "vapor")
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1e-8)
    @test maximum(abs.(dilute.lnphi)) < 1e-8

    original = evaluate_state(300.0, 5e6, [0.2, 0.8], m, sigma, epsilon, M, K, "stable")
    reverse_order = evaluate_state(300.0, 5e6, [0.8, 0.2], reverse(m),
        reverse(sigma), reverse(epsilon), reverse(M), K, "stable")
    @test isapprox(original.rho_mol_m3, reverse_order.rho_mol_m3; rtol=1e-10)
    @test isapprox(original.lnphi, reverse(reverse_order.lnphi); atol=1e-10)

    binary_endpoint = evaluate_state(300.0, 2e6, [0.0, 1.0],
                                     m, sigma, epsilon, M, K, "stable")
    pure = evaluate_state(300.0, 2e6, [1.0], m[2:2], sigma[2:2],
                          epsilon[2:2], M[2:2], zeros(1, 1), "stable")
    @test isapprox(binary_endpoint.rho_mol_m3, pure.rho_mol_m3; rtol=1e-10)
    @test isapprox(binary_endpoint.lnphi[2], pure.lnphi[1]; atol=1e-10)

    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], [1.0], [3.7], [150.0], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], [1.0], [3.7], [150.0], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.3,0.3], m, sigma, epsilon, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [-0.2,1.2], m, sigma, epsilon, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.2,0.8], m, sigma, epsilon, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [0.2,0.8], m, sigma, epsilon, M, K, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [0.2,0.8], m, sigma, epsilon, M, K, "unknown")
end

@testset "Titan liquid and vapor roots" begin
    m, sigma, epsilon, M = segments[1:2], diameters[1:2], energies[1:2], masses[1:2]
    K = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, M, K, "liquid")
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, M, K, "vapor")
    @test liquid.converged
    @test vapor.converged
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    for st in (liquid, vapor)
        back = evaluate_pressure(90.0, st.rho_mol_m3, x, m, sigma, epsilon, K)
        @test isapprox(back.P_Pa, 1.5e5; rtol=2e-8)
    end
end

@testset "Binary bubble and pure endpoint" begin
    m, sigma, epsilon, M = segments[1:2], diameters[1:2], energies[1:2], masses[1:2]
    K = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    bubble = bubble_point(110.0, x, m, sigma, epsilon, M, K)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=2e-15)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        liquid = evaluate_state(110.0, bubble.P_Pa, x, m, sigma, epsilon, M, K, "liquid")
        vapor = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor,
                               m, sigma, epsilon, M, K, "vapor")
        @test liquid.converged && vapor.converged
        @test maximum(abs.(log.(x) .+ liquid.lnphi .-
                           log.(bubble.y_vapor) .- vapor.lnphi)) < 1e-6
    end
    endpoint = bubble_point(110.0, [0.0, 1.0], m, sigma, epsilon, M, K)
    @test endpoint.converged
    @test endpoint.y_vapor == [0.0, 1.0]
end