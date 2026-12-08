using Test
using PCSAFTTitan

const RGAS = 8.31446261815324

# Parameter order: nitrogen, methane, propane, n-hexane.
const M = [1.2414, 1.0, 2.0020, 3.0576]
const SIGMA = [3.2992, 3.7039, 3.6184, 3.7983]
const ENERGY = [89.223, 150.03, 208.11, 236.77]
const MASS = [28.0134, 16.0425, 44.0956, 86.1754]

# Frozen public rows: indices, temperature, pressure, composition, kij,
# molar density, Ares, Hres, same-density Sres.
const PUBLIC = [
    ([1], 298.15, 1.0e6, [1.0], 0.0, 404.64, -7.9182, -68.22, -0.1768),
    ([1], 298.15, 1.0e7, [1.0], 0.0, 4062.73, -50.5755, -608.18, -1.8113),
    ([2], 298.15, 1.0e6, [1.0], 0.0, 411.07, -46.8815, -163.74, -0.2367),
    ([2], 298.15, 1.0e7, [1.0], 0.0, 4815.90, -478.8895, -1693.05, -2.7223),
    ([3], 423.15, 1.0e6, [1.0], 0.0, 301.06, -199.8159, -615.21, -0.5170),
    ([3], 423.15, 1.0e7, [1.0], 0.0, 5864.61, -2836.5004, -8681.56, -9.5284),
    ([4], 548.15, 1.0e6, [1.0], 0.0, 243.31, -462.6493, -1444.48, -0.9745),
    ([4], 548.15, 1.0e7, [1.0], 0.0, 4475.52, -5208.2323, -17111.90, -17.4778),
    ([1,2], 298.15, 2.0e6, [0.5,0.5], 0.03, 822.09, -47.8709, -216.35, -0.4103),
    ([1,2], 298.15, 8.0e6, [0.25,0.75], 0.03, 3561.67, -269.2326, -1067.81, -1.8976),
    ([1,2], 298.15, 8.0e6, [0.5,0.5], 0.03, 3431.49, -177.2957, -837.18, -1.7182),
    ([1,2], 298.15, 8.0e6, [0.75,0.25], 0.03, 3333.73, -103.8937, -651.16, -1.5698),
    ([2,3], 423.15, 2.0e6, [0.5,0.5], 0.0, 596.37, -169.1060, -580.44, -0.5830),
    ([2,3], 423.15, 8.0e6, [0.25,0.75], 0.0, 3259.66, -1287.0971, -4100.81, -4.1349),
    ([2,3], 423.15, 8.0e6, [0.5,0.5], 0.0, 2751.76, -706.2933, -2441.60, -2.6569),
    ([2,3], 423.15, 8.0e6, [0.75,0.25], 0.0, 2483.84, -339.8320, -1374.14, -1.7414),
    ([3,4], 548.15, 2.0e6, [0.5,0.5], 0.0, 491.64, -512.7661, -1676.75, -1.2304),
    ([3,4], 548.15, 8.0e6, [0.25,0.75], 0.0, 3525.82, -3623.4371, -11748.81, -10.6481),
    ([3,4], 548.15, 8.0e6, [0.5,0.5], 0.0, 2820.63, -2363.0848, -7785.79, -6.7525),
    ([3,4], 548.15, 8.0e6, [0.75,0.25], 0.0, 2363.49, -1472.5881, -5068.77, -4.4211)
]

@testset "Frozen public references and thermodynamic identities" begin
    for (ids, T, P, x, k, density, A, H, S) in PUBLIC
        n = length(ids)
        kij = zeros(n, n)
        if n == 2
            kij[1,2] = kij[2,1] = k
        end
        state = evaluate_state(T, P, x, M[ids], SIGMA[ids], ENERGY[ids],
                               MASS[ids], kij, "stable")
        @test state.converged
        state.converged || continue
        # References are rounded public calculator values.
        @test isapprox(state.rho_mol_m3, density; rtol=5.0e-3)
        @test isapprox(state.Ares_J_mol, A; rtol=8.0e-3, atol=0.15)
        @test isapprox(state.Hres_J_mol, H; rtol=8.0e-3, atol=0.5)
        @test isapprox(state.Sres_J_mol_K, S; rtol=8.0e-3, atol=0.003)
        pressure = evaluate_pressure(T, state.rho_mol_m3, x, M[ids],
                                     SIGMA[ids], ENERGY[ids], kij)
        @test pressure.converged
        @test isapprox(pressure.P_Pa, P; rtol=3.0e-8)
        @test isapprox(state.Z, P / (state.rho_mol_m3 * RGAS * T);
                       rtol=3.0e-8)
        @test isapprox(sum(x .* state.lnphi),
                       state.Gres_PT_J_mol / (RGAS * T);
                       atol=2.0e-10, rtol=2.0e-10)
        @test isapprox(state.Ures_J_mol - state.Ares_J_mol,
                       T * state.Sres_J_mol_K; atol=2.0e-9)
        @test isapprox(state.Hres_J_mol - T * state.Sres_PT_J_mol_K,
                       state.Gres_PT_J_mol; atol=2.0e-8)
    end
end

@testset "Density derivative and composition order" begin
    T, rho = 320.0, 1800.0
    x = [0.37, 0.63]
    ids = [2,3]
    kij = [0.0 0.017; 0.017 0.0]
    p0 = evaluate_pressure(T, rho, x, M[ids], SIGMA[ids], ENERGY[ids], kij)
    h = rho * 1.0e-5
    pm = evaluate_pressure(T, rho-h, x, M[ids], SIGMA[ids], ENERGY[ids], kij)
    pp = evaluate_pressure(T, rho+h, x, M[ids], SIGMA[ids], ENERGY[ids], kij)
    z_from_A = 1.0 + rho * (pp.Ares_J_mol - pm.Ares_J_mol) /
                        (2.0 * h * RGAS * T)
    @test isapprox(p0.Z, z_from_A; rtol=2.0e-8, atol=2.0e-8)
    state = evaluate_state(T, p0.P_Pa, x, M[ids], SIGMA[ids], ENERGY[ids],
                           MASS[ids], kij, "vapor")
    perm = [2,1]
    reversed = evaluate_state(T, p0.P_Pa, x[perm], M[ids][perm],
                              SIGMA[ids][perm], ENERGY[ids][perm],
                              MASS[ids][perm], kij[perm,perm], "vapor")
    @test state.converged && reversed.converged
    @test isapprox(state.rho_mol_m3, reversed.rho_mol_m3; rtol=2.0e-10)
    @test isapprox(state.lnphi[perm], reversed.lnphi; atol=2.0e-10)
end

@testset "Zero-density limit and input rejection" begin
    p = evaluate_pressure(300.0, 0.0, [1.0], [1.0], [3.7], [150.0], zeros(1,1))
    @test p.converged
    @test p.P_Pa == 0.0
    @test p.Z == 1.0
    @test p.Ares_J_mol == 0.0
    @test_throws ArgumentError evaluate_pressure(
        0.0, 1.0, [1.0], [1.0], [3.7], [150.0], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.8], [1.0], [3.7], [150.0], zeros(1,1))
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 1.0, [0.5,0.5], [1.0], [3.7,3.7], [150.0,150.0], zeros(2,2))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5,0.5], [1.0,1.0], [3.7,3.7], [150.0,150.0],
        [0.0 0.01; 0.02 0.0])
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, [1.0], [1.0], [3.7], [150.0], [16.0], zeros(1,1), "stable")
end

@testset "Titan binary bubble equilibrium" begin
    ids = [1,2]
    x = [0.2,0.8]
    kij = [0.0 0.03; 0.03 0.0]
    b = bubble_point(110.0, x, M[ids], SIGMA[ids], ENERGY[ids], MASS[ids], kij)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=2.0e-15)
        @test all(z -> 0.0 < z < 1.0, b.y_vapor)
        L = evaluate_state(110.0, b.P_Pa, x, M[ids], SIGMA[ids],
                           ENERGY[ids], MASS[ids], kij, "liquid")
        V = evaluate_state(110.0, b.P_Pa, b.y_vapor, M[ids], SIGMA[ids],
                           ENERGY[ids], MASS[ids], kij, "vapor")
        @test L.converged && V.converged
        @test maximum(abs.(log.(x) .+ L.lnphi .-
                           log.(b.y_vapor) .- V.lnphi)) < 5.0e-7
        @test L.eta > V.eta
    end
end