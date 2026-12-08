using Test
using FrozenPCSAFT

const RTEST = 8.31446261815324

# These data are validation fixtures only. The implementation contains
# no compound-name or reference-case dispatch.
const MM = [28.0134, 16.0425, 44.0956, 86.1754]
const MS = [1.2414, 1.0000, 2.0020, 3.0576]
const SG = [3.2992, 3.7039, 3.6184, 3.7983]
const EP = [89.223, 150.030, 208.110, 236.770]

# T, P/bar, component indices, x1, kij, rho, Z, Ares, Hres, Sres(T,rho)
const PUBLIC_ROWS = [
    (298.15, 10.0, [1], 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 100.0, [1], 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 10.0, [2], 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 100.0, [2], 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 10.0, [3], 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 100.0, [3], 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 10.0, [4], 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 100.0, [4], 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 20.0, [1,2], 0.5, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 80.0, [1,2], 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 80.0, [1,2], 0.5, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 80.0, [1,2], 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 20.0, [2,3], 0.5, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 80.0, [2,3], 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 80.0, [2,3], 0.5, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 80.0, [2,3], 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 20.0, [3,4], 0.5, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 80.0, [3,4], 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 80.0, [3,4], 0.5, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 80.0, [3,4], 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Frozen public reference" begin
    for row in PUBLIC_ROWS
        T, pbar, ids, x1, interaction, rho, z, a, h, s = row
        n = length(ids)
        x = n == 1 ? [1.0] : [x1, 1.0 - x1]
        k = n == 1 ? zeros(1, 1) : [0.0 interaction; interaction 0.0]
        result = evaluate_state(
            T, pbar * 1.0e5, x, MS[ids], SG[ids], EP[ids], MM[ids], k, "stable")
        @test result.converged
        @test isapprox(result.rho_mol_m3, rho; rtol=2.0e-3, atol=0.02)
        @test isapprox(result.Z, z; rtol=8.0e-4, atol=8.0e-5)
        @test isapprox(result.Ares_J_mol, a; rtol=3.0e-3, atol=0.15)
        @test isapprox(result.Hres_J_mol, h; rtol=5.0e-3, atol=0.5)
        @test isapprox(result.Sres_J_mol_K, s; rtol=5.0e-3, atol=0.015)
        fixed = evaluate_pressure(
            T, result.rho_mol_m3, x, MS[ids], SG[ids], EP[ids], k)
        @test isapprox(fixed.P_Pa, pbar * 1.0e5; rtol=1.0e-8, atol=1.0e-4)
        @test isapprox(
            result.Gres_J_mol,
            RTEST * T * sum(x .* result.lnphi); rtol=1.0e-10, atol=1.0e-8)
        @test isapprox(
            result.Hres_J_mol - T * result.Sres_TP_J_mol_K,
            result.Gres_J_mol; rtol=1.0e-10, atol=1.0e-8)
    end
end

@testset "Derivative and limit checks" begin
    ids = [2, 3]
    x = [0.4, 0.6]
    k = [0.0 0.025; 0.025 0.0]
    T = 340.0
    rho = 1800.0
    f(r, temp=T) = evaluate_pressure(temp, r, x, MS[ids], SG[ids], EP[ids], k)
    center = f(rho)
    dr = rho * 1.0e-5
    da_dr = (f(rho + dr).Ares_J_mol - f(rho - dr).Ares_J_mol) / (2.0 * dr)
    @test isapprox(center.Z, 1.0 + rho * da_dr / (RTEST * T); rtol=1.0e-7)
    dp_dr = (f(rho + dr).P_Pa - f(rho - dr).P_Pa) / (2.0 * dr)
    @test isapprox(center.dP_drho_Pa_m3_mol, dp_dr; rtol=1.0e-7)

    state = evaluate_state(
        T, center.P_Pa, x, MS[ids], SG[ids], EP[ids], MM[ids], k, "vapor")
    actualrho = state.rho_mol_m3
    dt = 0.002
    ap = f(actualrho, T + dt).Ares_J_mol / (RTEST * (T + dt))
    am = f(actualrho, T - dt).Ares_J_mol / (RTEST * (T - dt))
    expected_h = RTEST * T * (-T * (ap - am) / (2.0 * dt) + state.Z - 1.0)
    @test isapprox(state.Hres_J_mol, expected_h; rtol=2.0e-7, atol=1.0e-5)

    zero = f(0.0)
    @test zero.P_Pa == 0.0
    @test zero.Z == 1.0
    @test zero.Ares_J_mol == 0.0
    dilute = f(1.0e-6)
    @test isapprox(dilute.Z, 1.0; atol=1.0e-8)

    reverse_ids = reverse(ids)
    reversed = evaluate_pressure(
        T, rho, reverse(x), MS[reverse_ids], SG[reverse_ids], EP[reverse_ids], k)
    @test isapprox(reversed.P_Pa, center.P_Pa; rtol=1.0e-12)
end

@testset "Phase equilibria" begin
    pure = bubble_point(
        150.0, [1.0], MS[[2]], SG[[2]], EP[[2]], MM[[2]], zeros(1, 1))
    @test pure.converged
    if pure.converged
        vapor = evaluate_state(
            150.0, pure.P_Pa, [1.0], MS[[2]], SG[[2]], EP[[2]], MM[[2]],
            zeros(1, 1), "vapor")
        liquid = evaluate_state(
            150.0, pure.P_Pa, [1.0], MS[[2]], SG[[2]], EP[[2]], MM[[2]],
            zeros(1, 1), "liquid")
        @test liquid.rho_mol_m3 > vapor.rho_mol_m3
        @test abs(liquid.lnphi[1] - vapor.lnphi[1]) < 1.0e-7
    end

    ids = [3, 4]
    x = [0.5, 0.5]
    k = zeros(2, 2)
    bubble = bubble_point(300.0, x, MS[ids], SG[ids], EP[ids], MM[ids], k)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        liquid = evaluate_state(
            300.0, bubble.P_Pa, x, MS[ids], SG[ids], EP[ids], MM[ids], k, "liquid")
        vapor = evaluate_state(
            300.0, bubble.P_Pa, bubble.y_vapor, MS[ids], SG[ids], EP[ids],
            MM[ids], k, "vapor")
        residual = log.(x) .+ liquid.lnphi .-
                   log.(bubble.y_vapor) .- vapor.lnphi
        @test maximum(abs.(residual)) < 2.0e-7
    end
end

@testset "Invalid inputs" begin
    args = ([1.0], [1.0], [3.7039], [150.03], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(-1.0, 100.0, args...)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, args...)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.8], [1.0], [3.7039], [150.03], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], [1.0, 2.0], [3.7, 3.6], [150.0, 208.0],
        [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], [1.0], [3.7039], [150.03], [16.0425],
        zeros(1, 1), "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [1.0], [1.0], [3.7039], [150.03], [16.0425],
        zeros(1, 1), "unknown")
end