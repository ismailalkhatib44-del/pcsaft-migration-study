using Test
using PCSAFT

const RGAS = 8.31446261815324
const PARAMETERS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
]

function parameters(indices, interaction=0.0)
    p = PARAMETERS[indices]
    n = length(indices)
    k = zeros(n, n)
    if n == 2
        k[1,2] = interaction
        k[2,1] = interaction
    end
    return [v.m for v in p], [v.sigma for v in p],
           [v.epsilon for v in p], [v.mass for v in p], k
end

# Validation-only public reference values; the implementation has no fixtures.
const PUBLIC_ROWS = [
    ([1],298.15,1e6,1.00,0.03,404.64,0.9969,-7.9182,-68.22,-0.1768),
    ([1],298.15,1e7,1.00,0.03,4062.73,0.9929,-50.5755,-608.18,-1.8113),
    ([2],298.15,1e6,1.00,0.00,411.07,0.9813,-46.8815,-163.74,-0.2367),
    ([2],298.15,1e7,1.00,0.00,4815.90,0.8376,-478.8895,-1693.05,-2.7223),
    ([3],423.15,1e6,1.00,0.00,301.06,0.9441,-199.8159,-615.21,-0.5170),
    ([3],423.15,1e7,1.00,0.00,5864.61,0.4847,-2836.5004,-8681.56,-9.5284),
    ([4],548.15,1e6,1.00,0.00,243.31,0.9018,-462.6493,-1444.48,-0.9745),
    ([4],548.15,1e7,1.00,0.00,4475.52,0.4903,-5208.2323,-17111.90,-17.4778),
    ([1,2],298.15,2e6,0.50,0.03,822.09,0.9814,-47.8709,-216.35,-0.4103),
    ([1,2],298.15,8e6,0.25,0.03,3561.67,0.9061,-269.2326,-1067.81,-1.8976),
    ([1,2],298.15,8e6,0.50,0.03,3431.49,0.9405,-177.2957,-837.18,-1.7182),
    ([1,2],298.15,8e6,0.75,0.03,3333.73,0.9680,-103.8937,-651.16,-1.5698),
    ([2,3],423.15,2e6,0.50,0.00,596.37,0.9532,-169.1060,-580.44,-0.5830),
    ([2,3],423.15,8e6,0.25,0.00,3259.66,0.6976,-1287.0971,-4100.81,-4.1349),
    ([2,3],423.15,8e6,0.50,0.00,2751.76,0.8263,-706.2933,-2441.60,-2.6569),
    ([2,3],423.15,8e6,0.75,0.00,2483.84,0.9155,-339.8320,-1374.14,-1.7414),
    ([3,4],548.15,2e6,0.50,0.00,491.64,0.8926,-512.7661,-1676.75,-1.2304),
    ([3,4],548.15,8e6,0.25,0.00,3525.82,0.4978,-3623.4371,-11748.81,-10.6481),
    ([3,4],548.15,8e6,0.50,0.00,2820.63,0.6223,-2363.0848,-7785.79,-6.7525),
    ([3,4],548.15,8e6,0.75,0.00,2363.49,0.7427,-1472.5881,-5068.77,-4.4211)
]

@testset "Supplied public states" begin
    for row in PUBLIC_ROWS
        ids, T, P, x1, interaction, rho, Z, A, H, S = row
        m, sigma, epsilon, mass, k = parameters(ids, interaction)
        x = length(ids) == 1 ? [1.0] : [x1, 1-x1]
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=0.001)
        @test isapprox(s.Z, Z; atol=1e-4, rtol=0.001)
        @test isapprox(s.Ares_J_mol, A; rtol=0.003, atol=0.02)
        @test isapprox(s.Hres_J_mol, H; rtol=0.003, atol=0.05)
        @test isapprox(s.Sres_J_mol_K, S; rtol=0.005, atol=0.002)
        p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, k)
        @test p.converged
        @test isapprox(p.P_Pa, P; rtol=3e-8)
    end
end

@testset "Limits and Helmholtz identities" begin
    m, sigma, epsilon, mass, k = parameters([2,3])
    x = [0.35,0.65]
    T, rho = 400.0, 1200.0
    p = evaluate_pressure(T, rho, x, m, sigma, epsilon, k)
    h = rho * 1e-5
    plus = evaluate_pressure(T, rho+h, x, m, sigma, epsilon, k)
    minus = evaluate_pressure(T, rho-h, x, m, sigma, epsilon, k)
    da = (plus.Ares_J_mol-minus.Ares_J_mol)/(2*h*RGAS*T)
    @test isapprox(p.Z, 1+rho*da; rtol=2e-7)

    zero_state = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, k)
    @test zero_state.P_Pa == 0
    @test zero_state.Z == 1
    @test zero_state.Ares_J_mol == 0

    s = evaluate_state(T, p.P_Pa, x, m, sigma, epsilon, mass, k, "vapor")
    @test s.converged
    dT = 0.002
    ap = evaluate_pressure(T+dT, s.rho_mol_m3, x, m, sigma, epsilon, k)
    am = evaluate_pressure(T-dT, s.rho_mol_m3, x, m, sigma, epsilon, k)
    aT = (ap.Ares_J_mol/(RGAS*(T+dT)) -
          am.Ares_J_mol/(RGAS*(T-dT))) / (2*dT)
    @test isapprox(s.Hres_J_mol, RGAS*T*(s.Z-1-T*aT); rtol=2e-7)
    @test isapprox(s.Hres_J_mol-s.Ares_J_mol-T*s.Sres_J_mol_K,
                   RGAS*T*(s.Z-1); atol=1e-8)
    @test isapprox(s.Sres_TP_J_mol_K-s.Sres_J_mol_K,
                   RGAS*log(s.Z); atol=1e-10)
    @test isapprox(sum(x .* s.lnphi),
                   s.Ares_J_mol/(RGAS*T)+s.Z-1-log(s.Z); atol=1e-10)

    # Independent extensive Helmholtz finite differences at fixed volume.
    volume = 1/s.rho_mol_m3
    function extensive(n)
        total = sum(n)
        e = evaluate_pressure(T, total/volume, n/total, m, sigma, epsilon, k)
        return total*e.Ares_J_mol/(RGAS*T)
    end
    dn = 1e-5
    for i in 1:2
        np, nm = copy(x), copy(x)
        np[i] += dn
        nm[i] -= dn
        mu = (extensive(np)-extensive(nm))/(2*dn)
        @test isapprox(s.lnphi[i], mu-log(s.Z); atol=2e-7)
    end

    perm = [2,1]
    sr = evaluate_state(T, p.P_Pa, x[perm], m[perm], sigma[perm],
                        epsilon[perm], mass[perm], k[perm,perm], "vapor")
    @test isapprox(sr.rho_mol_m3, s.rho_mol_m3; rtol=1e-10)
    @test isapprox(sr.lnphi, s.lnphi[perm]; atol=1e-10)
end

@testset "Identical species reduction" begin
    pure = evaluate_pressure(300.0, 1000.0, [1.0], [1.6], [3.5],
                             [190.0], zeros(1,1))
    mix = evaluate_pressure(300.0, 1000.0, [0.2,0.8], [1.6,1.6],
                            [3.5,3.5], [190.0,190.0], zeros(2,2))
    @test isapprox(pure.Z, mix.Z; atol=1e-12)
    @test isapprox(pure.Ares_J_mol, mix.Ares_J_mol; atol=1e-9)
end

@testset "Coexistence" begin
    sat = saturation_pressure(150.0, 1.0, 3.7039, 150.03)
    @test sat.converged
    if sat.converged
        m, sigma, epsilon, mass, k = parameters([2])
        l = evaluate_state(150.0, sat.P_Pa, [1.0], m, sigma, epsilon, mass, k, "liquid")
        v = evaluate_state(150.0, sat.P_Pa, [1.0], m, sigma, epsilon, mass, k, "vapor")
        @test l.rho_mol_m3 > v.rho_mol_m3
        @test isapprox(l.lnphi, v.lnphi; atol=2e-7)
    end

    for (T, x, m, sigma, epsilon, mass) in (
        (150.0, [0.3,0.7], [1.0,1.0], [3.7039,3.7039],
         [150.03,150.03], [16.0425,16.0425]),
        (330.0, [0.5,0.5], [2.0020,3.0576], [3.6184,3.7983],
         [208.11,236.77], [44.0956,86.1754]))
        k = zeros(2,2)
        b = bubble_point(T, x, m, sigma, epsilon, mass, k)
        @test b.converged
        if b.converged
            @test isapprox(sum(b.y_vapor), 1; atol=1e-13)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
            l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, k, "liquid")
            v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, k, "vapor")
            @test l.converged && v.converged
            @test isapprox(log.(x)+l.lnphi,
                           log.(b.y_vapor)+v.lnphi; atol=2e-5)
        end
    end
end

@testset "Input validation" begin
    m, sigma, epsilon, mass, k = parameters([2])
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5], m, sigma, epsilon, k)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 1.0, [1.0], [1.0,2.0], sigma, epsilon, k)
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [1.0], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], m, sigma, epsilon, mass, k, "unknown")
end