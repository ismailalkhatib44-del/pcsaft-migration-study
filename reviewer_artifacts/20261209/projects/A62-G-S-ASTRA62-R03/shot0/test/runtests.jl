using Test
using GrossPCSAFT

const GAS_R = 8.31446261815324
const nitrogen = (1.2414, 3.2992, 89.223, 28.0134)
const methane = (1.0000, 3.7039, 150.030, 16.0425)
const propane = (2.0020, 3.6184, 208.110, 44.0956)
const hexane = (3.0576, 3.7983, 236.770, 86.1754)

function parameters(components, k=0.0)
    m = [c[1] for c in components]
    sigma = [c[2] for c in components]
    epsilon = [c[3] for c in components]
    mass = [c[4] for c in components]
    K = zeros(length(components), length(components))
    if length(components) == 2
        K[1, 2] = K[2, 1] = k
    end
    return m, sigma, epsilon, mass, K
end

@testset "Public reference states" begin
    # T, P, composition, components, interaction, rho, Z, Ares, Hres, Sres
    rows = (
        (298.15, 1.0e6, [1.0], (nitrogen,), 0.0,
         404.64, 0.9969, -7.9182, -68.22, -0.1768),
        (298.15, 1.0e7, [1.0], (nitrogen,), 0.0,
         4062.73, 0.9929, -50.5755, -608.18, -1.8113),
        (298.15, 1.0e6, [1.0], (methane,), 0.0,
         411.07, 0.9813, -46.8815, -163.74, -0.2367),
        (298.15, 1.0e7, [1.0], (methane,), 0.0,
         4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
        (423.15, 1.0e6, [1.0], (propane,), 0.0,
         301.06, 0.9441, -199.8159, -615.21, -0.5170),
        (423.15, 1.0e7, [1.0], (propane,), 0.0,
         5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
        (548.15, 1.0e6, [1.0], (hexane,), 0.0,
         243.31, 0.9018, -462.6493, -1444.48, -0.9745),
        (548.15, 1.0e7, [1.0], (hexane,), 0.0,
         4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
        (298.15, 2.0e6, [0.5, 0.5], (nitrogen, methane), 0.030,
         822.09, 0.9814, -47.8709, -216.35, -0.4103),
        (298.15, 8.0e6, [0.25, 0.75], (nitrogen, methane), 0.030,
         3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
        (298.15, 8.0e6, [0.5, 0.5], (nitrogen, methane), 0.030,
         3431.49, 0.9405, -177.2957, -837.18, -1.7182),
        (298.15, 8.0e6, [0.75, 0.25], (nitrogen, methane), 0.030,
         3333.73, 0.9680, -103.8937, -651.16, -1.5698),
        (423.15, 2.0e6, [0.5, 0.5], (methane, propane), 0.0,
         596.37, 0.9532, -169.1060, -580.44, -0.5830),
        (423.15, 8.0e6, [0.25, 0.75], (methane, propane), 0.0,
         3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
        (423.15, 8.0e6, [0.5, 0.5], (methane, propane), 0.0,
         2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
        (423.15, 8.0e6, [0.75, 0.25], (methane, propane), 0.0,
         2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
        (548.15, 2.0e6, [0.5, 0.5], (propane, hexane), 0.0,
         491.64, 0.8926, -512.7661, -1676.75, -1.2304),
        (548.15, 8.0e6, [0.25, 0.75], (propane, hexane), 0.0,
         3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
        (548.15, 8.0e6, [0.5, 0.5], (propane, hexane), 0.0,
         2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
        (548.15, 8.0e6, [0.75, 0.25], (propane, hexane), 0.0,
         2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
    )
    for (T, P, x, cs, k, rho, Z, A, H, S) in rows
        m, s, e, mass, K = parameters(cs, k)
        state = evaluate_state(T, P, x, m, s, e, mass, K, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=5e-4, atol=0.02)
        @test isapprox(state.Z, Z; atol=5e-4)
        @test isapprox(state.Ares_J_mol, A; rtol=1e-3, atol=0.05)
        @test isapprox(state.Hres_J_mol, H; rtol=1e-3, atol=0.1)
        @test isapprox(state.Sres_J_mol_K, S; rtol=1e-3, atol=0.002)
        p = evaluate_pressure(T, state.rho_mol_m3, x, m, s, e, K)
        @test isapprox(p.P_Pa, P; rtol=1e-10)
        @test isapprox(p.Z, state.Z; rtol=1e-10)
        @test isapprox(state.Gres_J_mol, GAS_R * T * sum(x .* state.lnphi);
                       rtol=1e-10, atol=1e-8)
        @test isapprox(state.Hres_J_mol - T * state.Sres_TP_J_mol_K,
                       state.Gres_J_mol; rtol=1e-10, atol=1e-8)
    end
end

@testset "Helmholtz derivatives and component ordering" begin
    m, s, e, mass, K = parameters((nitrogen, methane), 0.03)
    T, P = 220.0, 4.0e6
    x = [0.36, 0.64]
    st = evaluate_state(T, P, x, m, s, e, mass, K, "stable")
    rho = st.rho_mol_m3
    energy(t, r, z) = evaluate_pressure(t, r, z, m, s, e, K).Ares_J_mol
    h = 1.0e-5
    dadr = (energy(T, rho * (1.0 + h), x) -
            energy(T, rho * (1.0 - h), x)) / (2.0 * h)
    @test isapprox(1.0 + dadr / (GAS_R * T), st.Z; rtol=2e-8)
    dadt = (energy(T * (1.0 + h), rho, x) -
            energy(T * (1.0 - h), rho, x)) / (2.0 * h * T)
    @test isapprox(-dadt, st.Sres_J_mol_K; rtol=2e-7, atol=1e-7)
    dadx = (energy(T, rho, x .+ [h, -h]) -
            energy(T, rho, x .- [h, -h])) / (2.0 * h * GAS_R * T)
    @test isapprox(dadx, st.lnphi[1] - st.lnphi[2]; rtol=2e-7, atol=1e-8)

    rev = evaluate_state(T, P, reverse(x), reverse(m), reverse(s), reverse(e),
                         reverse(mass), K, "stable")
    @test isapprox(rev.rho_mol_m3, rho; rtol=1e-11)
    @test isapprox(reverse(rev.lnphi), st.lnphi; rtol=1e-10, atol=1e-11)

    zero_state = evaluate_pressure(T, 0.0, x, m, s, e, K)
    @test zero_state.Z == 1.0
    @test zero_state.P_Pa == 0.0
    @test zero_state.Ares_J_mol == 0.0
end

@testset "Density branches and binary equilibrium" begin
    m, s, e, mass, K = parameters((methane,))
    v = evaluate_state(150.0, 1.0e6, [1.0], m, s, e, mass, K, "vapor")
    l = evaluate_state(150.0, 1.0e6, [1.0], m, s, e, mass, K, "liquid")
    @test l.rho_mol_m3 > v.rho_mol_m3
    stable = evaluate_state(150.0, 1.0e6, [1.0], m, s, e, mass, K, "stable")
    @test stable.Gres_J_mol <= min(l.Gres_J_mol, v.Gres_J_mol) + 1e-7

    m, s, e, mass, K = parameters((propane, hexane))
    x = [0.4, 0.6]
    b = bubble_point(300.0, x, m, s, e, mass, K)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test b.y_vapor[1] > x[1]
        liquid = evaluate_state(300.0, b.P_Pa, x, m, s, e, mass, K, "liquid")
        vapor = evaluate_state(300.0, b.P_Pa, b.y_vapor, m, s, e, mass, K, "vapor")
        @test isapprox(log.(x) .+ liquid.lnphi,
                       log.(b.y_vapor) .+ vapor.lnphi; atol=1e-7)
        @test isapprox(liquid.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-8)
        @test isapprox(vapor.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-8)
    end
end

@testset "Invalid inputs" begin
    m, s, e, mass, K = parameters((nitrogen, methane))
    x = [0.5, 0.5]
    @test_throws ArgumentError evaluate_pressure(-1.0, 1.0, x, m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, x, m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.3, 0.3], m, s, e, K)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, m, s, e, [0.0 0.1; 0.0 0.0])
    @test_throws DimensionMismatch evaluate_pressure(300.0, 1.0, x, [1.0], s, e, K)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, x, m, s, e, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, x, m, s, e, mass, K, "unknown")
end