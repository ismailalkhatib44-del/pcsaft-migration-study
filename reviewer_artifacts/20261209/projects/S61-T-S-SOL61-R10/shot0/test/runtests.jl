using Test
using TitanPCSAFT

const COMPONENTS = [
    (m=1.2414, sigma=3.2992, epsilon=89.2230, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.0300, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.1100, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.7700, mass=86.1754)
]

# Validation fixtures only: no reference values are used by the EOS.
# (components, T/K, P/Pa, x1, kij, density, Z, Ares, Hres, Sres_VT)
const REFERENCES = [
    ([1], 298.15, 1.0e6, 1.00, 0.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ([1], 298.15, 1.0e7, 1.00, 0.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ([2], 298.15, 1.0e6, 1.00, 0.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ([2], 298.15, 1.0e7, 1.00, 0.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ([3], 423.15, 1.0e6, 1.00, 0.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ([3], 423.15, 1.0e7, 1.00, 0.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ([4], 548.15, 1.0e6, 1.00, 0.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ([4], 548.15, 1.0e7, 1.00, 0.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ([1,2], 298.15, 2.0e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ([1,2], 298.15, 8.0e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ([1,2], 298.15, 8.0e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ([1,2], 298.15, 8.0e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ([2,3], 423.15, 2.0e6, 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ([2,3], 423.15, 8.0e6, 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ([2,3], 423.15, 8.0e6, 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ([2,3], 423.15, 8.0e6, 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ([3,4], 548.15, 2.0e6, 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ([3,4], 548.15, 8.0e6, 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ([3,4], 548.15, 8.0e6, 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ([3,4], 548.15, 8.0e6, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

function parameters(ids, x1, k)
    c = COMPONENTS[ids]
    m = [v.m for v in c]
    s = [v.sigma for v in c]
    e = [v.epsilon for v in c]
    mass = [v.mass for v in c]
    x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
    kij = length(ids) == 1 ? zeros(1,1) : [0.0 k; k 0.0]
    return x, m, s, e, mass, kij
end

@testset "Frozen public states" begin
    for row in REFERENCES
        ids, T, P, x1, k, rho, z, a, h, entropy = row
        x, m, s, e, mass, kij = parameters(ids, x1, k)
        result = evaluate_state(T, P, x, m, s, e, mass, kij, "stable")
        @test result.converged
        @test isapprox(result.rho_mol_m3, rho; rtol=5.0e-4, atol=0.02)
        @test isapprox(result.Z, z; atol=1.0e-4)
        @test isapprox(result.Ares_J_mol, a; rtol=1.0e-3, atol=0.1)
        @test isapprox(result.Hres_J_mol, h; rtol=1.0e-3, atol=0.2)
        @test isapprox(result.Sres_J_mol_K, entropy; rtol=2.0e-3, atol=0.003)
        pressure = evaluate_pressure(T, result.rho_mol_m3, x, m, s, e, kij)
        @test pressure.converged
        @test isapprox(pressure.P_Pa, P; rtol=1.0e-7)
        @test isapprox(pressure.Ares_J_mol, result.Ares_J_mol; atol=1.0e-8)

        g = result.Ares_J_mol + R*T*(result.Z - 1.0 - log(result.Z))
        @test isapprox(result.Hres_J_mol - T*result.Sres_PT_J_mol_K,
                       g; rtol=1.0e-11, atol=1.0e-8)
        @test isapprox(sum(x .* result.lnphi), g/(R*T);
                       rtol=1.0e-11, atol=1.0e-11)
    end
end

@testset "Thermodynamic density derivative and dilute limit" begin
    x, m, s, e, mass, kij = parameters([1,2], 0.3, 0.03)
    rho = 2500.0
    T = 300.0
    result = evaluate_pressure(T, rho, x, m, s, e, kij)
    dr = rho * 1.0e-5
    plus = evaluate_pressure(T, rho + dr, x, m, s, e, kij)
    minus = evaluate_pressure(T, rho - dr, x, m, s, e, kij)
    zderivative = 1.0 + rho*(plus.Ares_J_mol - minus.Ares_J_mol)/(2.0*dr*R*T)
    @test isapprox(result.Z, zderivative; rtol=1.0e-7)

    gas = evaluate_state(T, 1.0, x, m, s, e, mass, kij, "stable")
    @test abs(gas.Z - 1.0) < 1.0e-6
    @test maximum(abs.(gas.lnphi)) < 1.0e-6
    vacuum = evaluate_pressure(T, 0.0, x, m, s, e, kij)
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0
end

@testset "Validation and independent calls" begin
    x, m, s, e, mass, kij = parameters([1,2], 0.2, 0.03)
    @test_throws ArgumentError evaluate_state(0.0, 1.0e5, x, m, s, e, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(100.0, 0.0, x, m, s, e, mass, kij, "stable")
    @test_throws ArgumentError evaluate_pressure(100.0, 100.0, [0.2,0.7], m, s, e, kij)
    @test_throws ArgumentError evaluate_pressure(100.0, -1.0, x, m, s, e, kij)
    @test_throws DimensionMismatch evaluate_pressure(100.0, 100.0, x, [1.0], s, e, kij)
    @test_throws ArgumentError evaluate_pressure(100.0, 100.0, x, m, s, e,
                                                [0.0 0.03; 0.02 0.0])
    @test_throws ArgumentError evaluate_state(100.0, 1.0e5, x, m, s, e, mass, kij, "unknown")
    before = copy(x)
    liquid = evaluate_state(90.0, 1.5e5, x, m, s, e, mass, kij, "liquid")
    px, pm, ps, pe, pM, pk = parameters([2], 1.0, 0.0)
    evaluate_state(298.15, 1.0e6, px, pm, ps, pe, pM, pk, "stable")
    repeated = evaluate_state(90.0, 1.5e5, x, m, s, e, mass, kij, "liquid")
    @test x == before
    @test repeated.rho_mol_m3 == liquid.rho_mol_m3
end

@testset "Titan binary bubble point" begin
    x, m, s, e, mass, kij = parameters([1,2], 0.2, 0.03)
    T = 110.0
    bubble = bubble_point(T, x, m, s, e, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-12)
        @test all(v -> 0.0 < v < 1.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = evaluate_state(T, bubble.P_Pa, x, m, s, e, mass, kij, "liquid")
        v = evaluate_state(T, bubble.P_Pa, bubble.y_vapor, m, s, e, mass, kij, "vapor")
        residual = log.(x) .+ l.lnphi .- log.(bubble.y_vapor) .- v.lnphi
        @test maximum(abs.(residual)) < 1.0e-7
        @test isapprox(l.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1.0e-7)
        @test isapprox(v.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1.0e-7)
    end
    absent = bubble_point(1000.0, x, m, s, e, mass, kij)
    @test !absent.converged
    @test isnan(absent.P_Pa)
end