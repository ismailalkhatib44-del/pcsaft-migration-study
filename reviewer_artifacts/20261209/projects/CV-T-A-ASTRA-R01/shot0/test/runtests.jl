using Test
using TitanPCSAFT

const COMPONENTS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
]

function parameters(indices, interaction=0.0)
    components = COMPONENTS[indices]
    n = length(indices)
    kij = zeros(n, n)
    if n == 2
        kij[1,2] = kij[2,1] = interaction
    end
    return ([c.m for c in components], [c.sigma for c in components],
            [c.epsilon for c in components], [c.mass for c in components], kij)
end

# Public rows are validation data only; production code contains no case lookup.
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

@testset "Public density, Z, and caloric references" begin
    for index in 1:20
        if index <= 8
            component = (index+1) ÷ 2
            T = (298.15, 298.15, 423.15, 548.15)[component]
            P = isodd(index) ? 1e6 : 1e7
            x = [1.0]
            m, sigma, energy, mass, kij = parameters([component])
        else
            group = (index-9) ÷ 4 + 1
            position = (index-9) % 4 + 1
            T = (298.15, 423.15, 548.15)[group]
            P = position == 1 ? 2e6 : 8e6
            x1 = (0.50, 0.25, 0.50, 0.75)[position]
            x = [x1, 1-x1]
            m, sigma, energy, mass, kij =
                parameters([group, group+1], group == 1 ? 0.03 : 0.0)
        end
        state = evaluate_state(T, P, x, m, sigma, energy, mass, kij, "stable")
        expected = EXPECTED[index]
        @test state.converged
        @test isapprox(state.rho_mol_m3, expected[1]; rtol=1e-4, atol=0.02)
        @test isapprox(state.Z, expected[2]; atol=6e-5)
        @test isapprox(state.Ares_J_mol, expected[3]; rtol=2e-4, atol=0.03)
        @test isapprox(state.Hres_J_mol, expected[4]; rtol=2e-3, atol=0.1)
        @test isapprox(state.Sres_J_mol_K, expected[5]; rtol=3e-3, atol=0.004)
        pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, energy, kij)
        @test isapprox(pressure.P_Pa, P; rtol=1e-8, atol=1e-4)
        @test isapprox(state.Hres_J_mol,
            state.Ares_J_mol + T*state.Sres_J_mol_K + R*T*(state.Z-1);
            atol=1e-8)
        @test isapprox(state.Gres_J_mol,
            state.Hres_J_mol-T*state.Sres_PT_J_mol_K; atol=1e-8)
        @test isapprox(sum(x .* state.lnphi), state.Gres_J_mol/(R*T); atol=1e-10)
    end
end

@testset "Public fugacity references" begin
    rows = [
        (1, 298.15, 2e6, 0.50, 0.99638409300051378, 0.96594491322778897),
        (1, 298.15, 8e6, 0.25, 1.0085434844332986, 0.86816902826881492),
        (1, 298.15, 8e6, 0.50, 0.99261692620723663, 0.87639600879985691),
        (1, 298.15, 8e6, 0.75, 0.98428009751892209, 0.8886797414182882),
        (2, 423.15, 2e6, 0.50, 1.0040696264200901, 0.90671171562744468),
        (2, 423.15, 8e6, 0.25, 1.137034581456116, 0.63532219578890803)
    ]
    for (group, T, P, x1, phi1, phi2) in rows
        m, sigma, energy, mass, kij =
            parameters([group, group+1], group == 1 ? 0.03 : 0.0)
        x = [x1, 1-x1]
        state = evaluate_state(T, P, x, m, sigma, energy, mass, kij, "stable")
        @test all(abs.(state.phi .- [phi1,phi2]) .<=
                  0.001 .* [phi1,phi2] .+ 1e-5)
        reversed = evaluate_state(T, P, reverse(x), reverse(m), reverse(sigma),
            reverse(energy), reverse(mass), kij[end:-1:1,end:-1:1], "stable")
        @test isapprox(state.rho_mol_m3, reversed.rho_mol_m3; rtol=1e-10)
        @test isapprox(state.lnphi, reverse(reversed.lnphi); atol=1e-10)
    end
end

@testset "Public bubble references" begin
    rows = [
        (1,110.0,0.20,472579.46698263625,0.8243041722003566,26193.127074656597,566.9511016425299),
        (1,110.0,0.50,852398.2826599112,0.9179732310657825,25429.619792173275,1104.2535359385286),
        (1,110.0,0.80,1181814.649573612,0.9631577839247548,23920.71290166181,1657.1571345689167),
        (2,230.0,0.20,1896717.7223157017,0.9344545956945454,14056.40663214564,1111.4098042329963),
        (2,230.0,0.50,4772200.340716228,0.9575369907804114,15309.891320543467,3442.9827935899625),
        (2,230.0,0.65,6287002.442730186,0.9527438055981285,15545.320036513773,5413.734386659328),
        (3,320.0,0.20,303604.0263022044,0.8587860522549415,7852.118129114919,120.03412025846812),
        (3,320.0,0.50,730617.8159013254,0.956006051786532,8788.39269658902,307.0783460380258),
        (3,320.0,0.80,1219911.885996888,0.9865035641696666,9816.185787641556,557.6382807353906)
    ]
    for (group,T,x1,P,y1,rhoL,rhoV) in rows
        m,sigma,energy,mass,kij =
            parameters([group,group+1], group == 1 ? 0.03 : 0.0)
        result = bubble_point(T,[x1,1-x1],m,sigma,energy,mass,kij)
        @test result.converged
        @test abs(result.P_Pa-P) <= 0.005*P+1000
        @test abs(result.y_vapor[1]-y1) <= 0.001
        @test abs(result.rho_liquid_mol_m3-rhoL) <= 0.005*rhoL+0.1
        @test abs(result.rho_vapor_mol_m3-rhoV) <= 0.005*rhoV+0.1
        @test isapprox(sum(result.y_vapor),1.0; atol=1e-12)
        @test result.rho_liquid_mol_m3 > result.rho_vapor_mol_m3 > 0
    end
end

@testset "Independent identities and input handling" begin
    m,sigma,energy,mass,kij = parameters([1,2],0.03)
    T, rho, x = 270.0, 1500.0, [0.37,0.63]
    p = evaluate_pressure(T,rho,x,m,sigma,energy,kij)
    h = rho*1e-5
    ap = evaluate_pressure(T,rho+h,x,m,sigma,energy,kij).Ares_J_mol
    am = evaluate_pressure(T,rho-h,x,m,sigma,energy,kij).Ares_J_mol
    @test isapprox(p.Z-1, rho*(ap-am)/(2*h*R*T); rtol=1e-7, atol=1e-9)
    zero_state = evaluate_pressure(T,0.0,x,m,sigma,energy,kij)
    @test zero_state.P_Pa == 0
    @test zero_state.Z == 1
    @test zero_state.Ares_J_mol == 0
    dilute = evaluate_pressure(T,1e-8,x,m,sigma,energy,kij)
    @test abs(dilute.Z-1) < 1e-9
    @test_throws ArgumentError evaluate_pressure(0,rho,x,m,sigma,energy,kij)
    @test_throws ArgumentError evaluate_pressure(T,-1,x,m,sigma,energy,kij)
    @test_throws ArgumentError evaluate_pressure(T,rho,[0.2,0.2],m,sigma,energy,kij)
    @test_throws ArgumentError evaluate_pressure(T,rho,[-0.2,1.2],m,sigma,energy,kij)
    @test_throws ArgumentError evaluate_state(T,0,x,m,sigma,energy,mass,kij,"stable")
    @test_throws ArgumentError evaluate_state(T,1e5,x,m,sigma,energy,mass,kij,"unknown")
end