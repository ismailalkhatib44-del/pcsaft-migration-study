using Test
include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

const MS = [1.2414, 1.0000, 2.0020, 3.0576]
const SS = [3.2992, 3.7039, 3.6184, 3.7983]
const ES = [89.223, 150.030, 208.110, 236.770]
const MW = [28.0134, 16.0425, 44.0956, 86.1754]

# Public reference rows are test data only; the EOS contains no case lookup.
# Columns: T, P, component indices, x, rho, Ares, Hres, Sres(T,rho).
const PUBLIC_ROWS = [
    (298.15, 1e6, [1], [1.0], 404.64, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, [1], [1.0], 4062.73, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, [2], [1.0], 411.07, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, [2], [1.0], 4815.90, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, [3], [1.0], 301.06, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, [3], [1.0], 5864.61, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, [4], [1.0], 243.31, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, [4], [1.0], 4475.52, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, [1,2], [0.5,0.5], 822.09, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, [1,2], [0.25,0.75], 3561.67, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, [1,2], [0.5,0.5], 3431.49, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, [1,2], [0.75,0.25], 3333.73, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, [2,3], [0.5,0.5], 596.37, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, [2,3], [0.25,0.75], 3259.66, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, [2,3], [0.5,0.5], 2751.76, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, [2,3], [0.75,0.25], 2483.84, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, [3,4], [0.5,0.5], 491.64, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, [3,4], [0.25,0.75], 3525.82, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, [3,4], [0.5,0.5], 2820.63, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, [3,4], [0.75,0.25], 2363.49, -1472.5881, -5068.77, -4.4211)
]

@testset "Public rounded reference" begin
    for (T, P, ids, x, rho, A, H, S) in PUBLIC_ROWS
        n = length(ids)
        kij = zeros(n, n)
        if ids == [1, 2]
            kij[1, 2] = kij[2, 1] = 0.03
        end
        st = evaluate_state(T, P, x, MS[ids], SS[ids], ES[ids],
                            MW[ids], kij, "stable")
        @test st.converged
        @test isapprox(st.rho_mol_m3, rho; rtol=0.003)
        @test isapprox(st.Ares_J_mol, A; rtol=0.005, atol=0.02)
        @test isapprox(st.Hres_J_mol, H; rtol=0.005, atol=0.1)
        @test isapprox(st.Sres_J_mol_K, S; rtol=0.01, atol=0.003)
        pr = evaluate_pressure(T, st.rho_mol_m3, x, MS[ids], SS[ids], ES[ids], kij)
        @test pr.converged
        @test isapprox(pr.P_Pa, P; rtol=3e-8)
        @test isapprox(st.Z, P / (st.rho_mol_m3 * R * T); rtol=3e-8)
        @test isapprox(sum(x .* st.lnphi), st.Gres_J_mol / (R * T); atol=2e-10)
        @test isapprox(st.Hres_J_mol - T * st.Sres_TP_J_mol_K,
                       st.Gres_J_mol; rtol=1e-10, atol=1e-7)
    end
end

@testset "Limits and validation" begin
    k = zeros(1, 1)
    z = evaluate_pressure(300.0, 0.0, [1.0], [1.0], [3.7039], [150.03], k)
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0
    z = evaluate_pressure(300.0, 1e-8, [1.0], [1.0], [3.7039], [150.03], k)
    @test abs(z.Z - 1) < 1e-10
    @test abs(z.Ares_J_mol) < 1e-7
    @test_throws ArgumentError evaluate_pressure(
        -1.0, 1.0, [1.0], [1.0], [3.7], [150.0], k)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5], [1.0], [3.7], [150.0], k)
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 1.0, [1.0], [1.0], [3.7, 3.8], [150.0], k)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5,0.5], [1.0,2.0], [3.7,3.8],
        [150.0,210.0], [0.0 0.1; 0.2 0.0])
end

@testset "Independent derivative and permutation checks" begin
    T, P = 310.0, 4e6
    x = [0.3, 0.7]
    ids = [1, 2]
    k = [0.0 0.03; 0.03 0.0]
    st = evaluate_state(T, P, x, MS[ids], SS[ids], ES[ids], MW[ids], k, "stable")
    @test st.converged
    rho = st.rho_mol_m3
    dr = 1e-4 * rho
    ap = evaluate_pressure(T, rho + dr, x, MS[ids], SS[ids], ES[ids], k).Ares_J_mol
    am = evaluate_pressure(T, rho - dr, x, MS[ids], SS[ids], ES[ids], k).Ares_J_mol
    @test isapprox(1 + rho * (ap - am) / (2 * dr * R * T), st.Z; atol=2e-7)
    dt = 0.01
    ap = evaluate_pressure(T + dt, rho, x, MS[ids], SS[ids], ES[ids], k).Ares_J_mol
    am = evaluate_pressure(T - dt, rho, x, MS[ids], SS[ids], ES[ids], k).Ares_J_mol
    @test isapprox(-(ap - am) / (2 * dt), st.Sres_J_mol_K; atol=2e-6)
    rev = [2, 1]
    sr = evaluate_state(T, P, x[rev], MS[ids][rev], SS[ids][rev],
                        ES[ids][rev], MW[ids][rev], k[rev, rev], "stable")
    @test sr.converged
    @test isapprox(sr.rho_mol_m3, rho; rtol=1e-9)
    @test isapprox(sr.lnphi[rev], st.lnphi; rtol=1e-8, atol=1e-10)
end

@testset "Binary bubble equilibrium and pure endpoint" begin
    T = 300.0
    ids = [3, 4]
    x = [0.4, 0.6]
    k = zeros(2, 2)
    b = bubble_point(T, x, MS[ids], SS[ids], ES[ids], MW[ids], k)
    @test b.converged
    if b.converged
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        sl = evaluate_state(T, b.P_Pa, x, MS[ids], SS[ids], ES[ids], MW[ids], k, "liquid")
        sv = evaluate_state(T, b.P_Pa, b.y_vapor, MS[ids], SS[ids], ES[ids], MW[ids], k, "vapor")
        @test sl.converged && sv.converged
        @test maximum(abs, log.(x) + sl.lnphi - log.(b.y_vapor) - sv.lnphi) < 2e-6
        @test isapprox(sl.rho_mol_m3, b.rho_liquid_mol_m3; rtol=2e-5)
        @test isapprox(sv.rho_mol_m3, b.rho_vapor_mol_m3; rtol=2e-5)
    end
    endpoint = bubble_point(T, [1.0,0.0], MS[ids], SS[ids], ES[ids], MW[ids], k)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0,0.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end