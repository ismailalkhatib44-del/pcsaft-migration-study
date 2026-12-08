using Test
using TitanPCSAFT

const RG = 8.31446261815324
const SEGMENTS = [1.2414, 1.0, 2.0020, 3.0576]
const DIAMETERS = [3.2992, 3.7039, 3.6184, 3.7983]
const ENERGIES = [89.223, 150.030, 208.110, 236.770]
const MASSES = [28.0134, 16.0425, 44.0956, 86.1754]

# Validation data only. Each row gives component indices, temperature,
# pressure in bar, first mole fraction, kij, rho, Z, Ares, Hres, Sres.
const REFERENCE = (
    (1,0,298.15,10,1.0,0.0,404.64,0.9969,-7.9182,-68.22,-0.1768),
    (1,0,298.15,100,1.0,0.0,4062.73,0.9929,-50.5755,-608.18,-1.8113),
    (2,0,298.15,10,1.0,0.0,411.07,0.9813,-46.8815,-163.74,-0.2367),
    (2,0,298.15,100,1.0,0.0,4815.90,0.8376,-478.8895,-1693.05,-2.7223),
    (3,0,423.15,10,1.0,0.0,301.06,0.9441,-199.8159,-615.21,-0.5170),
    (3,0,423.15,100,1.0,0.0,5864.61,0.4847,-2836.5004,-8681.56,-9.5284),
    (4,0,548.15,10,1.0,0.0,243.31,0.9018,-462.6493,-1444.48,-0.9745),
    (4,0,548.15,100,1.0,0.0,4475.52,0.4903,-5208.2323,-17111.90,-17.4778),
    (1,2,298.15,20,0.50,0.03,822.09,0.9814,-47.8709,-216.35,-0.4103),
    (1,2,298.15,80,0.25,0.03,3561.67,0.9061,-269.2326,-1067.81,-1.8976),
    (1,2,298.15,80,0.50,0.03,3431.49,0.9405,-177.2957,-837.18,-1.7182),
    (1,2,298.15,80,0.75,0.03,3333.73,0.9680,-103.8937,-651.16,-1.5698),
    (2,3,423.15,20,0.50,0.0,596.37,0.9532,-169.1060,-580.44,-0.5830),
    (2,3,423.15,80,0.25,0.0,3259.66,0.6976,-1287.0971,-4100.81,-4.1349),
    (2,3,423.15,80,0.50,0.0,2751.76,0.8263,-706.2933,-2441.60,-2.6569),
    (2,3,423.15,80,0.75,0.0,2483.84,0.9155,-339.8320,-1374.14,-1.7414),
    (3,4,548.15,20,0.50,0.0,491.64,0.8926,-512.7661,-1676.75,-1.2304),
    (3,4,548.15,80,0.25,0.0,3525.82,0.4978,-3623.4371,-11748.81,-10.6481),
    (3,4,548.15,80,0.50,0.0,2820.63,0.6223,-2363.0848,-7785.79,-6.7525),
    (3,4,548.15,80,0.75,0.0,2363.49,0.7427,-1472.5881,-5068.77,-4.4211)
)

@testset "Public homogeneous-state references" begin
    for row in REFERENCE
        i, j, T, bar, x1, k, rho, z, A, H, S = row
        idx = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        K = j == 0 ? zeros(1, 1) : [0.0 k; k 0.0]
        m, d, e, M = SEGMENTS[idx], DIAMETERS[idx], ENERGIES[idx], MASSES[idx]
        P = bar * 1.0e5
        s = evaluate_state(T, P, x, m, d, e, M, K, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=5e-4, atol=0.02)
        @test isapprox(s.Z, z; rtol=5e-4, atol=0.0001)
        @test isapprox(s.Ares_J_mol, A; rtol=1e-3, atol=0.03)
        @test isapprox(s.Hres_J_mol, H; rtol=1e-3, atol=0.1)
        @test isapprox(s.Sres_J_mol_K, S; rtol=1e-3, atol=0.001)
        p = evaluate_pressure(T, s.rho_mol_m3, x, m, d, e, K)
        @test isapprox(p.P_Pa, P; rtol=1e-9)
        @test isapprox(p.Ares_J_mol, s.Ares_J_mol; rtol=1e-10)
        @test isapprox(s.Hres_J_mol,
                       s.Ares_J_mol + T * s.Sres_J_mol_K +
                       RG * T * (s.Z - 1.0); atol=1e-8)
        @test isapprox(sum(x .* s.lnphi),
                       s.Ares_J_mol / (RG * T) + s.Z - 1.0 - log(s.Z);
                       atol=1e-10)
    end
end

@testset "Independent derivative checks" begin
    T = 310.0
    rho = 2300.0
    x = [0.32, 0.68]
    m = [1.15, 2.21]
    d = [3.4, 3.72]
    e = [130.0, 218.0]
    K = [0.0 0.045; 0.045 0.0]
    p(t, r, z) = evaluate_pressure(t, r, z, m, d, e, K)
    a(t, r, z) = p(t, r, z).Ares_J_mol / (RG * t)
    h = 1.0e-5
    zfd = 1.0 + (a(T, rho * (1.0 + h), x) -
                 a(T, rho * (1.0 - h), x)) / (2.0 * h)
    @test isapprox(zfd, p(T, rho, x).Z; rtol=1e-7)
    model, xx = TitanPCSAFT._inputs(x, m, d, e, K)
    ax, zx = TitanPCSAFT._composition_derivatives(model, T, xx, rho)
    xp = x + [h, -h]
    xm = x - [h, -h]
    @test isapprox(ax, (a(T, rho, xp) - a(T, rho, xm)) / (2.0 * h);
                   rtol=1e-7, atol=1e-9)
    @test isapprox(zx, (p(T, rho, xp).Z - p(T, rho, xm).Z) / (2.0 * h);
                   rtol=1e-7, atol=1e-9)
end

@testset "Titan branches and coexistence" begin
    m = SEGMENTS[1:2]
    d = DIAMETERS[1:2]
    e = ENERGIES[1:2]
    M = MASSES[1:2]
    K = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    l = evaluate_state(90.0, 1.5e5, x, m, d, e, M, K, "liquid")
    v = evaluate_state(90.0, 1.5e5, x, m, d, e, M, K, "vapor")
    @test l.rho_mol_m3 > v.rho_mol_m3
    @test l.Z < v.Z
    @test isapprox(l.rho_kg_m3, l.rho_mol_m3 * sum(x .* M) / 1000;
                   rtol=1e-12)

    for xliq in ([0.2, 0.8], [0.5, 0.5], [0.0, 1.0])
        b = bubble_point(110.0, xliq, m, d, e, M, K)
        @test b.converged
        @test sum(b.y_vapor) ≈ 1.0
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
        pl = evaluate_pressure(110.0, b.rho_liquid_mol_m3, xliq, m, d, e, K)
        pv = evaluate_pressure(110.0, b.rho_vapor_mol_m3, b.y_vapor, m, d, e, K)
        @test isapprox(pl.P_Pa, b.P_Pa; rtol=1e-7, atol=1e-4)
        @test isapprox(pv.P_Pa, b.P_Pa; rtol=1e-8)
        sl = evaluate_state(110.0, b.P_Pa, xliq, m, d, e, M, K, "liquid")
        sv = evaluate_state(110.0, b.P_Pa, b.y_vapor, m, d, e, M, K, "vapor")
        @test isapprox(xliq .* exp.(sl.lnphi),
                       b.y_vapor .* exp.(sv.lnphi); rtol=1e-7, atol=1e-9)
    end
end

@testset "Input validation" begin
    m = [1.0]
    d = [3.7039]
    e = [150.03]
    K = zeros(1, 1)
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], m, d, e, K)
    @test_throws ArgumentError evaluate_pressure(100.0, -1.0, [1.0], m, d, e, K)
    @test_throws ArgumentError evaluate_pressure(100.0, 1.0, [0.8], m, d, e, K)
    @test_throws DimensionMismatch evaluate_pressure(100.0, 1.0, [1.0], m, d, e, zeros(2, 2))
    @test_throws ArgumentError evaluate_state(100.0, 0.0, [1.0], m, d, e, [16.0], K, "stable")
    @test_throws ArgumentError evaluate_state(100.0, 1e5, [1.0], m, d, e, [16.0], K, "unknown")
    @test_throws ArgumentError evaluate_pressure(100.0, 1.0, [0.5, 0.5],
        [1.0, 1.1], [3.0, 3.2], [100.0, 110.0], [0.0 0.1; 0.2 0.0])
end