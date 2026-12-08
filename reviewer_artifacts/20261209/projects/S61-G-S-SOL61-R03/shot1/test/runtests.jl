using Test
using GrossPCSAFT

# Parameters and rounded public observations supplied in the frozen packet.
# These fixtures are used only by tests.
const COMPONENTS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
]

# component indices, T_C, P_bar, x1, kij, rho, Z, Ares, Hres, Sres
const PUBLIC_ROWS = [
    (1,0,25,10,1.00,0.000,404.64,0.9969,-7.9182,-68.22,-0.1768),
    (1,0,25,100,1.00,0.000,4062.73,0.9929,-50.5755,-608.18,-1.8113),
    (2,0,25,10,1.00,0.000,411.07,0.9813,-46.8815,-163.74,-0.2367),
    (2,0,25,100,1.00,0.000,4815.90,0.8376,-478.8895,-1693.05,-2.7223),
    (3,0,150,10,1.00,0.000,301.06,0.9441,-199.8159,-615.21,-0.5170),
    (3,0,150,100,1.00,0.000,5864.61,0.4847,-2836.5004,-8681.56,-9.5284),
    (4,0,275,10,1.00,0.000,243.31,0.9018,-462.6493,-1444.48,-0.9745),
    (4,0,275,100,1.00,0.000,4475.52,0.4903,-5208.2323,-17111.90,-17.4778),
    (1,2,25,20,0.50,0.030,822.09,0.9814,-47.8709,-216.35,-0.4103),
    (1,2,25,80,0.25,0.030,3561.67,0.9061,-269.2326,-1067.81,-1.8976),
    (1,2,25,80,0.50,0.030,3431.49,0.9405,-177.2957,-837.18,-1.7182),
    (1,2,25,80,0.75,0.030,3333.73,0.9680,-103.8937,-651.16,-1.5698),
    (2,3,150,20,0.50,0.000,596.37,0.9532,-169.1060,-580.44,-0.5830),
    (2,3,150,80,0.25,0.000,3259.66,0.6976,-1287.0971,-4100.81,-4.1349),
    (2,3,150,80,0.50,0.000,2751.76,0.8263,-706.2933,-2441.60,-2.6569),
    (2,3,150,80,0.75,0.000,2483.84,0.9155,-339.8320,-1374.14,-1.7414),
    (3,4,275,20,0.50,0.000,491.64,0.8926,-512.7661,-1676.75,-1.2304),
    (3,4,275,80,0.25,0.000,3525.82,0.4978,-3623.4371,-11748.81,-10.6481),
    (3,4,275,80,0.50,0.000,2820.63,0.6223,-2363.0848,-7785.79,-6.7525),
    (3,4,275,80,0.75,0.000,2363.49,0.7427,-1472.5881,-5068.77,-4.4211)
]

function parameters(indices)
    cc = COMPONENTS[collect(indices)]
    ([c.m for c in cc], [c.sigma for c in cc],
        [c.epsilon for c in cc], [c.mass for c in cc])
end

@testset "Supplied public states" begin
    for (number, row) in enumerate(PUBLIC_ROWS)
        @testset "public row $number" begin
            i, j, tc, pb, x1, interaction = row[1:6]
            indices = j == 0 ? (i,) : (i, j)
            m, sigma, epsilon, mass = parameters(indices)
            x = j == 0 ? [1.0] : [x1, 1 - x1]
            k = zeros(length(x), length(x))
            if j != 0
                k[1,2] = k[2,1] = interaction
            end
            T, P = tc + 273.15, pb * 1e5
            s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
            @test s.converged
            @test isapprox(s.rho_mol_m3, row[7]; rtol=5e-4, atol=0.02)
            @test isapprox(s.Z, row[8]; rtol=5e-4, atol=5e-5)
            @test isapprox(s.Ares_J_mol, row[9]; rtol=1e-3, atol=0.03)
            @test isapprox(s.Hres_J_mol, row[10]; rtol=1e-3, atol=0.2)
            @test isapprox(s.Sres_J_mol_K, row[11]; rtol=1e-3, atol=0.003)
            q = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, k)
            @test q.converged
            @test isapprox(q.P_Pa, P; rtol=2e-9)
            @test isapprox(P, R * T * s.rho_mol_m3 * s.Z; rtol=2e-9)
        end
    end
end

@testset "Thermodynamic identities and limits" begin
    m, sigma, epsilon, mass = parameters((1,2))
    x = [0.4,0.6]
    k = [0.0 0.03; 0.03 0.0]
    T, P = 300.0, 5e6
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
    rho = s.rho_mol_m3
    dr = rho * 1e-5
    ap = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, k)
    am = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, k)
    derivative = (ap.Ares_J_mol - am.Ares_J_mol) / (2 * dr * R * T)
    @test isapprox(s.Z, 1 + rho * derivative; rtol=2e-7, atol=2e-8)
    @test isapprox(s.dP_drho, (ap.P_Pa - am.P_Pa) / (2 * dr); rtol=2e-7)
    dt = 0.002
    atp = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, k).Ares_J_mol
    atm = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, k).Ares_J_mol
    dAdT = (atp - atm) / (2 * dt)
    @test isapprox(s.Hres_J_mol,
        s.Ares_J_mol - T * dAdT + R * T * (s.Z - 1);
        rtol=2e-7, atol=1e-5)
    @test isapprox(s.Sres_J_mol_K, -dAdT; rtol=2e-7, atol=1e-7)
    @test isapprox(s.Sres_TP_J_mol_K,
        s.Sres_J_mol_K + R * log(s.Z); rtol=2e-12, atol=1e-10)
    @test isapprox(s.Gres_J_mol, s.Hres_J_mol - T * s.Sres_TP_J_mol_K;
        rtol=2e-12, atol=1e-8)
    @test isapprox(s.Gres_J_mol, R * T * sum(x .* s.lnphi);
        rtol=2e-12, atol=1e-8)
    q = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, k)
    @test q.P_Pa == 0
    @test q.Z == 1
    @test q.Ares_J_mol == 0
    dilute = evaluate_state(T, 1.0, x, m, sigma, epsilon, mass, k, "vapor")
    @test abs(dilute.Z - 1) < 1e-6
    @test maximum(abs.(dilute.lnphi)) < 1e-6
    @test k == [0.0 0.03; 0.03 0.0]
end

@testset "Phase selection and pure saturation" begin
    m, sigma, epsilon, mass = parameters((2,))
    k = zeros(1,1)
    T, P = 140.0, 3e5
    v = evaluate_state(T, P, [1.0], m, sigma, epsilon, mass, k, "vapor")
    l = evaluate_state(T, P, [1.0], m, sigma, epsilon, mass, k, "liquid")
    s = evaluate_state(T, P, [1.0], m, sigma, epsilon, mass, k, "stable")
    @test v.rho_mol_m3 < l.rho_mol_m3
    @test isapprox(s.Gres_J_mol, min(v.Gres_J_mol, l.Gres_J_mol); atol=1e-6)
    b = bubble_point(T, [1.0], m, sigma, epsilon, mass, k)
    @test b.converged
    if b.converged
        @test b.y_vapor == [1.0]
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        @test maximum(abs.(b.log_fugacity_residual)) < 2e-8
    end
    above = bubble_point(300.0, [1.0], m, sigma, epsilon, mass, k)
    @test !above.converged
end

@testset "Binary bubble fugacity equality" begin
    m, sigma, epsilon, mass = parameters((3,4))
    x = [0.4,0.6]
    k = zeros(2,2)
    b = bubble_point(300.0, x, m, sigma, epsilon, mass, k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=2e-15)
        @test all(b.y_vapor .> 0)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        residual = log.(x) .+ b.liquid_lnphi .-
            log.(b.y_vapor) .- b.vapor_lnphi
        @test maximum(abs.(residual)) < 2e-8
        pl = evaluate_pressure(300.0, b.rho_liquid_mol_m3,
            x, m, sigma, epsilon, k)
        pv = evaluate_pressure(300.0, b.rho_vapor_mol_m3,
            b.y_vapor, m, sigma, epsilon, k)
        @test isapprox(pl.P_Pa, b.P_Pa; rtol=2e-9)
        @test isapprox(pv.P_Pa, b.P_Pa; rtol=2e-9)
    end
end

@testset "Input validation" begin
    m, sigma, epsilon, mass = parameters((2,))
    k = zeros(1,1)
    @test_throws ArgumentError evaluate_state(0.0, 1e5,
        [1.0], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 0.0,
        [1.0], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5,
        [0.8], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5,
        [1.0], m, sigma, epsilon, mass, k, "unknown")
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0,
        [1.0], [1.0,2.0], sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0,
        [1.0], m, sigma, epsilon, k)
    @test_throws DomainError evaluate_pressure(300.0, 1e6,
        [1.0], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0,
        [1.0], m, sigma, epsilon, ones(1,1))
    mm, ss, ee, ww = parameters((1,2))
    @test_throws ArgumentError evaluate_state(300.0, 1e5,
        [-0.1,1.1], mm, ss, ee, ww, zeros(2,2), "stable")
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0,
        [0.5,0.5], mm, ss, ee, [0.0 0.03; 0.01 0.0])
end