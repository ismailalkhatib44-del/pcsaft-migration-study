using Test
using TitanPCSAFT

const PARAMETERS = (
    (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    (mass=16.0425, m=1.0, sigma=3.7039, epsilon=150.030),
    (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770)
)

function inputs(ids, x, k)
    pars = PARAMETERS[collect(ids)]
    n = length(ids)
    K = zeros(n, n)
    if n == 2
        K[1, 2] = K[2, 1] = k
    end
    return (x=collect(x), m=[p.m for p in pars],
            sigma=[p.sigma for p in pars], epsilon=[p.epsilon for p in pars],
            mass=[p.mass for p in pars], K=K)
end

state(T, P, p, phase="stable") =
    evaluate_state(T, P, p.x, p.m, p.sigma, p.epsilon, p.mass, p.K, phase)
pressure(T, rho, p) =
    evaluate_pressure(T, rho, p.x, p.m, p.sigma, p.epsilon, p.K)

# id1, id2 (zero for pure), T/K, P/Pa, x1, kij,
# rho/mol m^-3, total Z, Ares/J mol^-1, Hres/J mol^-1, Sres/J mol^-1 K^-1.
const PUBLIC = [
    (1,0,298.15,1e6,1.00,0.00,404.64,0.9969,-7.9182,-68.22,-0.1768),
    (1,0,298.15,1e7,1.00,0.00,4062.73,0.9929,-50.5755,-608.18,-1.8113),
    (2,0,298.15,1e6,1.00,0.00,411.07,0.9813,-46.8815,-163.74,-0.2367),
    (2,0,298.15,1e7,1.00,0.00,4815.90,0.8376,-478.8895,-1693.05,-2.7223),
    (3,0,423.15,1e6,1.00,0.00,301.06,0.9441,-199.8159,-615.21,-0.5170),
    (3,0,423.15,1e7,1.00,0.00,5864.61,0.4847,-2836.5004,-8681.56,-9.5284),
    (4,0,548.15,1e6,1.00,0.00,243.31,0.9018,-462.6493,-1444.48,-0.9745),
    (4,0,548.15,1e7,1.00,0.00,4475.52,0.4903,-5208.2323,-17111.90,-17.4778),
    (1,2,298.15,2e6,0.50,0.03,822.09,0.9814,-47.8709,-216.35,-0.4103),
    (1,2,298.15,8e6,0.25,0.03,3561.67,0.9061,-269.2326,-1067.81,-1.8976),
    (1,2,298.15,8e6,0.50,0.03,3431.49,0.9405,-177.2957,-837.18,-1.7182),
    (1,2,298.15,8e6,0.75,0.03,3333.73,0.9680,-103.8937,-651.16,-1.5698),
    (2,3,423.15,2e6,0.50,0.00,596.37,0.9532,-169.1060,-580.44,-0.5830),
    (2,3,423.15,8e6,0.25,0.00,3259.66,0.6976,-1287.0971,-4100.81,-4.1349),
    (2,3,423.15,8e6,0.50,0.00,2751.76,0.8263,-706.2933,-2441.60,-2.6569),
    (2,3,423.15,8e6,0.75,0.00,2483.84,0.9155,-339.8320,-1374.14,-1.7414),
    (3,4,548.15,2e6,0.50,0.00,491.64,0.8926,-512.7661,-1676.75,-1.2304),
    (3,4,548.15,8e6,0.25,0.00,3525.82,0.4978,-3623.4371,-11748.81,-10.6481),
    (3,4,548.15,8e6,0.50,0.00,2820.63,0.6223,-2363.0848,-7785.79,-6.7525),
    (3,4,548.15,8e6,0.75,0.00,2363.49,0.7427,-1472.5881,-5068.77,-4.4211)
]

@testset "Frozen public reference" begin
    for (index, row) in enumerate(PUBLIC)
        i, j, T, P, x1, k, rho, z, A, H, S = row
        ids = j == 0 ? (i,) : (i, j)
        xx = j == 0 ? [1.0] : [x1, 1-x1]
        p = inputs(ids, xx, k)
        s = state(T, P, p)
        @testset "Public state $index" begin
            @test s.converged
            @test isapprox(s.rho_mol_m3, rho; rtol=4e-4, atol=0.02)
            @test isapprox(s.Z, z; atol=2e-4)
            @test isapprox(s.Ares_J_mol, A; rtol=1e-3, atol=0.08)
            @test isapprox(s.Hres_J_mol, H; rtol=1e-3, atol=0.15)
            @test isapprox(s.Sres_J_mol_K, S; rtol=2e-3, atol=0.003)
            back = pressure(T, s.rho_mol_m3, p)
            @test isapprox(back.P_Pa, P; rtol=2e-8)
            @test isapprox(back.Ares_J_mol, s.Ares_J_mol; atol=1e-9)
        end
    end
end

@testset "Thermodynamic identities and limits" begin
    p = inputs((1,2), [0.37,0.63], 0.03)
    T, P = 298.15, 5e6
    s = state(T, P, p)
    rho = s.rho_mol_m3
    h = T*1e-4
    ap = pressure(T+h, rho, p).Ares_J_mol
    am = pressure(T-h, rho, p).Ares_J_mol
    @test isapprox(-(ap-am)/(2*h), s.Sres_J_mol_K; rtol=1e-6, atol=1e-7)
    @test isapprox(s.Hres_J_mol,
                   s.Ares_J_mol + T*s.Sres_J_mol_K + R*T*(s.Z-1);
                   atol=1e-9)

    dr = rho*1e-4
    arplus = pressure(T, rho+dr, p).Ares_J_mol
    arminus = pressure(T, rho-dr, p).Ares_J_mol
    zfroma = 1 + rho*(arplus-arminus)/(2*dr*R*T)
    @test isapprox(zfroma, s.Z; rtol=1e-6, atol=1e-8)

    empty_density = pressure(T, 0.0, p)
    @test empty_density.Z == 1.0
    @test empty_density.P_Pa == 0.0
    @test empty_density.Ares_J_mol == 0.0

    dilute = pressure(T, 1e-8, p)
    @test isapprox(dilute.Z, 1.0; atol=1e-10)

    pr = inputs((2,1), [0.63,0.37], 0.03)
    sr = state(T, P, pr)
    @test isapprox(sr.rho_mol_m3, rho; rtol=1e-10)
    @test isapprox(sr.lnphi, reverse(s.lnphi); rtol=1e-9, atol=1e-10)

    pure = inputs((2,), [1.0], 0.0)
    sp = state(298.15, 1e6, pure)
    @test isapprox(sp.lnphi[1],
                   sp.Ares_J_mol/(R*298.15) + sp.Z - 1 - log(sp.Z);
                   atol=1e-12)
end

@testset "Titan roots and binary equilibrium" begin
    p = inputs((1,2), [0.2,0.8], 0.03)
    vapor = state(90.0, 1.5e5, p, "vapor")
    liquid = state(90.0, 1.5e5, p, "liquid")
    @test liquid.rho_mol_m3 > 10*vapor.rho_mol_m3
    @test isapprox(pressure(90.0, liquid.rho_mol_m3, p).P_Pa, 1.5e5; rtol=2e-8)

    b = bubble_point(110.0, p.x, p.m, p.sigma, p.epsilon, p.mass, p.K)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0
        @test isapprox(sum(b.y_vapor), 1; atol=1e-14)
        @test all(y -> 0 <= y <= 1, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = state(110.0, b.P_Pa, p, "liquid")
        pv = inputs((1,2), b.y_vapor, 0.03)
        v = state(110.0, b.P_Pa, pv, "vapor")
        @test maximum(abs.(log.(p.x) .+ l.lnphi .-
                           log.(b.y_vapor) .- v.lnphi)) < 2e-6
    end
end

@testset "Input errors and input ownership" begin
    p = inputs((1,2), [0.2,0.8], 0.03)
    before = copy(p.x)
    state(298.15, 1e6, p)
    @test p.x == before
    @test_throws ArgumentError state(0.0, 1e6, p)
    @test_throws ArgumentError state(300.0, -1.0, p)
    @test_throws ArgumentError state(300.0, 1e6, p, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.2,0.7], p.m, p.sigma, p.epsilon, p.K)
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 1.0, p.x, [1.0], p.sigma, p.epsilon, p.K)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, p.x, p.m, p.sigma, p.epsilon, [0.0 0.03; 0.02 0.0])
end