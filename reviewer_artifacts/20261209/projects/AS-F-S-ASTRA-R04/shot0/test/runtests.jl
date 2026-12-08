using Test
include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

const MS = [1.2414, 1.0000, 2.0020, 3.0576]
const SIG = [3.2992, 3.7039, 3.6184, 3.7983]
const EPSK = [89.223, 150.030, 208.110, 236.770]
const MW = [28.0134, 16.0425, 44.0956, 86.1754]

# Public references are validation data only; the implementation does not read
# this file or use any fixture identifiers or substance-name dispatch.
const CASES = [
    (1, 0, 298.15, 1.0e6, 1.00),
    (1, 0, 298.15, 1.0e7, 1.00),
    (2, 0, 298.15, 1.0e6, 1.00),
    (2, 0, 298.15, 1.0e7, 1.00),
    (3, 0, 423.15, 1.0e6, 1.00),
    (3, 0, 423.15, 1.0e7, 1.00),
    (4, 0, 548.15, 1.0e6, 1.00),
    (4, 0, 548.15, 1.0e7, 1.00),
    (1, 2, 298.15, 2.0e6, 0.50),
    (1, 2, 298.15, 8.0e6, 0.25),
    (1, 2, 298.15, 8.0e6, 0.50),
    (1, 2, 298.15, 8.0e6, 0.75),
    (2, 3, 423.15, 2.0e6, 0.50),
    (2, 3, 423.15, 8.0e6, 0.25),
    (2, 3, 423.15, 8.0e6, 0.50),
    (2, 3, 423.15, 8.0e6, 0.75),
    (3, 4, 548.15, 2.0e6, 0.50),
    (3, 4, 548.15, 8.0e6, 0.25),
    (3, 4, 548.15, 8.0e6, 0.50),
    (3, 4, 548.15, 8.0e6, 0.75)
]

# rho, Z, Ares, Hres, Sres(T,rho)
const EXPECTED = [
    (404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Supplied public states" begin
    for (k, row) in enumerate(CASES)
        i, j, T, P, x1 = row
        indices = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        kij = zeros(length(indices), length(indices))
        if i == 1 && j == 2
            kij[1, 2] = kij[2, 1] = 0.03
        end
        s = evaluate_state(T, P, x, MS[indices], SIG[indices],
                           EPSK[indices], MW[indices], kij, "stable")
        @test s.converged
        reference = EXPECTED[k]
        @test isapprox(s.rho_mol_m3, reference[1]; rtol=1.0e-3, atol=0.02)
        @test isapprox(s.Z, reference[2]; rtol=1.0e-3, atol=6.0e-5)
        @test isapprox(s.Ares_J_mol, reference[3]; rtol=3.0e-3, atol=0.05)
        @test isapprox(s.Hres_J_mol, reference[4]; rtol=5.0e-3, atol=0.08)
        @test isapprox(s.Sres_J_mol_K, reference[5]; rtol=5.0e-3, atol=6.0e-4)
        fixed = evaluate_pressure(T, s.rho_mol_m3, x, MS[indices],
                                  SIG[indices], EPSK[indices], kij)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=1.0e-8, atol=3.0e-4)
        @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol / (R * T);
                       rtol=1.0e-8, atol=1.0e-9)
        @test isapprox(s.Hres_J_mol,
                       s.Ares_J_mol + T * s.Sres_J_mol_K + R * T * (s.Z - 1);
                       rtol=1.0e-11, atol=1.0e-9)
    end
end

@testset "Independent derivative and symmetry checks" begin
    T, rho = 320.0, 3500.0
    x = [0.35, 0.65]
    ids = [2, 3]
    kij = [0.0 0.025; 0.025 0.0]
    p = evaluate_pressure(T, rho, x, MS[ids], SIG[ids], EPSK[ids], kij)
    h = rho * 1.0e-5
    ap = evaluate_pressure(T, rho + h, x, MS[ids], SIG[ids], EPSK[ids], kij)
    am = evaluate_pressure(T, rho - h, x, MS[ids], SIG[ids], EPSK[ids], kij)
    zfd = 1.0 + rho * (ap.Ares_J_mol - am.Ares_J_mol) / (2h * R * T)
    @test isapprox(p.Z, zfd; rtol=1.0e-7, atol=1.0e-8)

    reverse_ids = reverse(ids)
    pr = evaluate_pressure(T, rho, reverse(x), MS[reverse_ids], SIG[reverse_ids],
                           EPSK[reverse_ids], kij)
    @test isapprox(p.P_Pa, pr.P_Pa; rtol=1.0e-13)
    @test isapprox(p.Ares_J_mol, pr.Ares_J_mol; rtol=1.0e-13)

    ideal = evaluate_pressure(T, 0.0, x, MS[ids], SIG[ids], EPSK[ids], kij)
    @test ideal.converged
    @test ideal.Z == 1.0
    @test ideal.P_Pa == 0.0
    @test ideal.Ares_J_mol == 0.0

    dilute = evaluate_state(300.0, 0.01, [1.0], [1.0], [3.7039], [150.03],
                            [16.0425], zeros(1, 1), "vapor")
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-8)
    @test abs(dilute.lnphi[1]) < 1.0e-8
end

@testset "Phase branches and bubble equalities" begin
    args = (150.0, 1.0e6, [1.0], [1.0], [3.7039], [150.03],
            [16.0425], zeros(1, 1))
    vapor = evaluate_state(args..., "vapor")
    liquid = evaluate_state(args..., "liquid")
    @test vapor.converged && liquid.converged
    @test liquid.rho_mol_m3 > 2.0 * vapor.rho_mol_m3

    ids = [3, 4]
    x = [0.4, 0.6]
    kij = zeros(2, 2)
    b = bubble_point(300.0, x, MS[ids], SIG[ids], EPSK[ids], MW[ids], kij)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(300.0, b.P_Pa, x, MS[ids], SIG[ids], EPSK[ids],
                           MW[ids], kij, "liquid")
        v = evaluate_state(300.0, b.P_Pa, b.y_vapor, MS[ids], SIG[ids], EPSK[ids],
                           MW[ids], kij, "vapor")
        @test l.converged && v.converged
        @test maximum(abs, log.(x) + l.lnphi - log.(b.y_vapor) - v.lnphi) < 2.0e-6
    end
end

@testset "Invalid inputs" begin
    @test_throws ArgumentError evaluate_pressure(
        0.0, 1.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.2], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5, 0.5], [1.0, 2.0], [3.7, 3.8],
        [150.0, 220.0], [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, [1.0], [1.0], [3.7], [150.0],
        [16.0], zeros(1, 1), "stable")
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 1.0, [1.0], [1.0, 2.0], [3.7], [150.0], zeros(1, 1))
end