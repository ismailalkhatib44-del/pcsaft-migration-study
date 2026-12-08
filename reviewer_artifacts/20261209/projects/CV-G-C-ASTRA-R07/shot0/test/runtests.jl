using Test
using GrossPCSAFT

const COMPONENTS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function parameters(indices, interaction=0.0)
    c = [COMPONENTS[i] for i in indices]
    n = length(c)
    k = zeros(n,n)
    if n == 2
        k[1,2] = k[2,1] = interaction
    end
    ([z.m for z in c], [z.sigma for z in c],
     [z.epsilon for z in c], [z.mass for z in c], k)
end

# Frozen public rows are test data only. No production routine reads them.
const PUBLIC = [
    (1,0,298.15,1.0e6,1.00,0.000,404.64,0.9969,-7.9182,-68.22,-0.1768),
    (1,0,298.15,1.0e7,1.00,0.000,4062.73,0.9929,-50.5755,-608.18,-1.8113),
    (2,0,298.15,1.0e6,1.00,0.000,411.07,0.9813,-46.8815,-163.74,-0.2367),
    (2,0,298.15,1.0e7,1.00,0.000,4815.90,0.8376,-478.8895,-1693.05,-2.7223),
    (3,0,423.15,1.0e6,1.00,0.000,301.06,0.9441,-199.8159,-615.21,-0.5170),
    (3,0,423.15,1.0e7,1.00,0.000,5864.61,0.4847,-2836.5004,-8681.56,-9.5284),
    (4,0,548.15,1.0e6,1.00,0.000,243.31,0.9018,-462.6493,-1444.48,-0.9745),
    (4,0,548.15,1.0e7,1.00,0.000,4475.52,0.4903,-5208.2323,-17111.90,-17.4778),
    (1,2,298.15,2.0e6,0.50,0.030,822.09,0.9814,-47.8709,-216.35,-0.4103),
    (1,2,298.15,8.0e6,0.25,0.030,3561.67,0.9061,-269.2326,-1067.81,-1.8976),
    (1,2,298.15,8.0e6,0.50,0.030,3431.49,0.9405,-177.2957,-837.18,-1.7182),
    (1,2,298.15,8.0e6,0.75,0.030,3333.73,0.9680,-103.8937,-651.16,-1.5698),
    (2,3,423.15,2.0e6,0.50,0.000,596.37,0.9532,-169.1060,-580.44,-0.5830),
    (2,3,423.15,8.0e6,0.25,0.000,3259.66,0.6976,-1287.0971,-4100.81,-4.1349),
    (2,3,423.15,8.0e6,0.50,0.000,2751.76,0.8263,-706.2933,-2441.60,-2.6569),
    (2,3,423.15,8.0e6,0.75,0.000,2483.84,0.9155,-339.8320,-1374.14,-1.7414),
    (3,4,548.15,2.0e6,0.50,0.000,491.64,0.8926,-512.7661,-1676.75,-1.2304),
    (3,4,548.15,8.0e6,0.25,0.000,3525.82,0.4978,-3623.4371,-11748.81,-10.6481),
    (3,4,548.15,8.0e6,0.50,0.000,2820.63,0.6223,-2363.0848,-7785.79,-6.7525),
    (3,4,548.15,8.0e6,0.75,0.000,2363.49,0.7427,-1472.5881,-5068.77,-4.4211)
]

@testset "Public reference states" begin
    for row in PUBLIC
        i, j, T, P, x1, interaction, rho, Z, A, H, S = row
        indices = j == 0 ? [i] : [i,j]
        x = j == 0 ? [1.0] : [x1,1.0-x1]
        m, sigma, epsilon, mass, k = parameters(indices, interaction)
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=0.002, atol=0.03)
        @test isapprox(s.Z, Z; rtol=0.002, atol=6.0e-5)
        @test isapprox(s.Ares_J_mol, A; rtol=0.003, atol=0.05)
        @test isapprox(s.Hres_J_mol, H; rtol=0.003, atol=0.1)
        @test isapprox(s.Sres_J_mol_K, S; rtol=0.005, atol=0.003)
        f = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, k)
        @test isapprox(f.P_Pa, P; rtol=3.0e-8, atol=1.0e-5)
    end
end

@testset "Independent thermodynamic identities" begin
    m, sigma, epsilon, mass, k = parameters([2,3], 0.015)
    T, rho, x = 420.0, 800.0, [0.4,0.6]
    f = evaluate_pressure(T, rho, x, m, sigma, epsilon, k)
    s = evaluate_state(T, f.P_Pa, x, m, sigma, epsilon, mass, k, "vapor")
    @test isapprox(s.rho_mol_m3, rho; rtol=1.0e-8)
    dr = rho*1.0e-4
    ap = evaluate_pressure(T, rho+dr, x, m, sigma, epsilon, k).Ares_J_mol/(R*T)
    am = evaluate_pressure(T, rho-dr, x, m, sigma, epsilon, k).Ares_J_mol/(R*T)
    @test isapprox(f.Z, 1.0+rho*(ap-am)/(2.0*dr); rtol=2.0e-7)

    dt = 0.01
    atp = evaluate_pressure(T+dt, rho, x, m, sigma, epsilon, k).Ares_J_mol/(R*(T+dt))
    atm = evaluate_pressure(T-dt, rho, x, m, sigma, epsilon, k).Ares_J_mol/(R*(T-dt))
    hfd = R*T*(-T*(atp-atm)/(2.0*dt)+f.Z-1.0)
    @test isapprox(s.Hres_J_mol, hfd; rtol=2.0e-7)
    @test isapprox(s.Gres_J_mol,
                   s.Hres_J_mol-T*s.Sres_TP_J_mol_K; atol=1.0e-8)
    @test isapprox(s.Hres_J_mol-T*s.Sres_J_mol_K,
                   s.Ares_J_mol+R*T*(s.Z-1.0); atol=1.0e-8)
    @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol/(R*T); atol=1.0e-12)

    perm = [2,1]
    q = evaluate_state(T, f.P_Pa, x[perm], m[perm], sigma[perm],
                       epsilon[perm], mass[perm], k[perm,perm], "stable")
    @test isapprox(q.rho_mol_m3, s.rho_mol_m3; rtol=1.0e-9)
    @test isapprox(q.lnphi, s.lnphi[perm]; rtol=1.0e-9, atol=1.0e-11)

    z = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, k)
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0
end

@testset "Validation" begin
    m, sigma, epsilon, mass, k = parameters([2,3])
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, [0.5,0.5], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [0.5,0.5], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5,0.6], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [-0.1,1.1], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5,0.5], m, sigma, epsilon, [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [0.5,0.5], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [0.5,0.5], m, sigma, epsilon, mass, k, "unknown")
end

@testset "Vapor-liquid equilibrium" begin
    m, sigma, epsilon, mass, k = parameters([2])
    pure = bubble_point(150.0, [1.0], m, sigma, epsilon, mass, k)
    @test pure.converged
    if pure.converged
        l = evaluate_state(150.0, pure.P_Pa, [1.0], m, sigma, epsilon, mass, k, "liquid")
        v = evaluate_state(150.0, pure.P_Pa, [1.0], m, sigma, epsilon, mass, k, "vapor")
        @test l.rho_mol_m3 > v.rho_mol_m3
        @test abs(l.lnphi[1]-v.lnphi[1]) < 1.0e-7
    end

    m, sigma, epsilon, mass, k = parameters([2,3])
    x = [0.35,0.65]
    b = bubble_point(200.0, x, m, sigma, epsilon, mass, k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(200.0, b.P_Pa, x, m, sigma, epsilon, mass, k, "liquid")
        v = evaluate_state(200.0, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, k, "vapor")
        residual = log.(x)+l.lnphi-log.(b.y_vapor)-v.lnphi
        @test maximum(abs.(residual)) < 1.0e-6
    end
end