using Test
using PCSAFT

const M = [1.2414, 1.0000, 2.0020, 3.0576]
const SIGMA = [3.2992, 3.7039, 3.6184, 3.7983]
const EPSILON = [89.223, 150.030, 208.110, 236.770]
const MW = [28.0134, 16.0425, 44.0956, 86.1754]

function arguments(i, j, fraction, interaction)
    ids = j == 0 ? [i] : [i,j]
    x = j == 0 ? [1.0] : [fraction,1.0-fraction]
    k = zeros(length(ids), length(ids))
    if j != 0
        k[1,2] = k[2,1] = interaction
    end
    return x, M[ids], SIGMA[ids], EPSILON[ids], MW[ids], k
end

# Columns: T, P, first component, second component (0 for pure),
# x1, kij, density, Z, Ares, Hres, Sres(T,rho).
const STATES = [
    (298.15,1e6,1,0,1.0,0.0,404.64,0.9969,-7.9182,-68.22,-0.1768),
    (298.15,1e7,1,0,1.0,0.0,4062.73,0.9929,-50.5755,-608.18,-1.8113),
    (298.15,1e6,2,0,1.0,0.0,411.07,0.9813,-46.8815,-163.74,-0.2367),
    (298.15,1e7,2,0,1.0,0.0,4815.90,0.8376,-478.8895,-1693.05,-2.7223),
    (423.15,1e6,3,0,1.0,0.0,301.06,0.9441,-199.8159,-615.21,-0.5170),
    (423.15,1e7,3,0,1.0,0.0,5864.61,0.4847,-2836.5004,-8681.56,-9.5284),
    (548.15,1e6,4,0,1.0,0.0,243.31,0.9018,-462.6493,-1444.48,-0.9745),
    (548.15,1e7,4,0,1.0,0.0,4475.52,0.4903,-5208.2323,-17111.90,-17.4778),
    (298.15,2e6,1,2,0.5,0.03,822.09,0.9814,-47.8709,-216.35,-0.4103),
    (298.15,8e6,1,2,0.25,0.03,3561.67,0.9061,-269.2326,-1067.81,-1.8976),
    (298.15,8e6,1,2,0.5,0.03,3431.49,0.9405,-177.2957,-837.18,-1.7182),
    (298.15,8e6,1,2,0.75,0.03,3333.73,0.9680,-103.8937,-651.16,-1.5698),
    (423.15,2e6,2,3,0.5,0.0,596.37,0.9532,-169.1060,-580.44,-0.5830),
    (423.15,8e6,2,3,0.25,0.0,3259.66,0.6976,-1287.0971,-4100.81,-4.1349),
    (423.15,8e6,2,3,0.5,0.0,2751.76,0.8263,-706.2933,-2441.60,-2.6569),
    (423.15,8e6,2,3,0.75,0.0,2483.84,0.9155,-339.8320,-1374.14,-1.7414),
    (548.15,2e6,3,4,0.5,0.0,491.64,0.8926,-512.7661,-1676.75,-1.2304),
    (548.15,8e6,3,4,0.25,0.0,3525.82,0.4978,-3623.4371,-11748.81,-10.6481),
    (548.15,8e6,3,4,0.5,0.0,2820.63,0.6223,-2363.0848,-7785.79,-6.7525),
    (548.15,8e6,3,4,0.75,0.0,2363.49,0.7427,-1472.5881,-5068.77,-4.4211)
]

@testset "Twenty public homogeneous states" begin
    for row in STATES
        T,P,i,j,x1,kij,rho,Z,A,H,S = row
        x,m,s,e,w,k = arguments(i,j,x1,kij)
        v = evaluate_state(T,P,x,m,s,e,w,k,"stable")
        @test v.converged
        @test isapprox(v.rho_mol_m3,rho; rtol=1e-4,atol=0.02)
        @test isapprox(v.Z,Z; rtol=1e-4,atol=6e-5)
        @test isapprox(v.Ares_J_mol,A; rtol=1e-3,atol=0.03)
        @test isapprox(v.Hres_J_mol,H; rtol=1e-3,atol=0.1)
        @test isapprox(v.Sres_J_mol_K,S; rtol=1e-3,atol=0.002)
        fixed = evaluate_pressure(T,v.rho_mol_m3,x,m,s,e,k)
        @test isapprox(fixed.P_Pa,P; rtol=3e-8)
        @test isapprox(v.Z,P/(v.rho_mol_m3*R*T); rtol=3e-8)
        @test isapprox(v.Hres_J_mol,
            v.Ares_J_mol+T*v.Sres_J_mol_K+R*T*(v.Z-1.0);
            rtol=1e-11,atol=1e-8)
        @test isapprox(sum(x .* v.lnphi),v.Gres_J_mol/(R*T);
                       rtol=1e-10,atol=1e-11)
    end
end

const FUGACITY = [
    (9,0.99638409300051378,0.96594491322778897),
    (10,1.0085434844332986,0.86816902826881492),
    (11,0.99261692620723663,0.87639600879985691),
    (12,0.98428009751892209,0.8886797414182882),
    (13,1.0040696264200901,0.90671171562744468),
    (14,1.137034581456116,0.63532219578890803)
]

@testset "Public component fugacity coefficients" begin
    for (index,phi1,phi2) in FUGACITY
        T,P,i,j,x1,kij = STATES[index][1:6]
        x,m,s,e,w,k = arguments(i,j,x1,kij)
        v = evaluate_state(T,P,x,m,s,e,w,k,"stable")
        @test isapprox(v.phi[1],phi1; rtol=0.001,atol=1e-5)
        @test isapprox(v.phi[2],phi2; rtol=0.001,atol=1e-5)
    end
end

const BUBBLES = [
    (110.0,1,2,0.2,0.03,472579.46698263625,0.8243041722003566,26193.127074656597,566.9511016425299),
    (110.0,1,2,0.5,0.03,852398.2826599112,0.9179732310657825,25429.619792173275,1104.2535359385286),
    (110.0,1,2,0.8,0.03,1181814.649573612,0.9631577839247548,23920.71290166181,1657.1571345689167),
    (230.0,2,3,0.2,0.0,1896717.7223157017,0.9344545956945454,14056.40663214564,1111.4098042329963),
    (230.0,2,3,0.5,0.0,4772200.340716228,0.9575369907804114,15309.891320543467,3442.9827935899625),
    (230.0,2,3,0.65,0.0,6287002.442730186,0.9527438055981285,15545.320036513773,5413.734386659328),
    (320.0,3,4,0.2,0.0,303604.0263022044,0.8587860522549415,7852.118129114919,120.03412025846812),
    (320.0,3,4,0.5,0.0,730617.8159013254,0.956006051786532,8788.39269658902,307.0783460380258),
    (320.0,3,4,0.8,0.0,1219911.885996888,0.9865035641696666,9816.185787641556,557.6382807353906)
]

@testset "Nine public binary bubble points" begin
    for (T,i,j,x1,kij,P,y1,rl,rv) in BUBBLES
        x,m,s,e,w,k = arguments(i,j,x1,kij)
        b = bubble_point(T,x,m,s,e,w,k)
        @test b.converged
        if b.converged
            @test abs(b.P_Pa-P) <= 0.005*P+1000.0
            @test abs(b.y_vapor[1]-y1) <= 0.001
            @test abs(b.rho_liquid_mol_m3-rl) <= 0.005*rl+0.1
            @test abs(b.rho_vapor_mol_m3-rv) <= 0.005*rv+0.1
            @test isapprox(sum(b.y_vapor),1.0; atol=2e-15)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
            l = evaluate_pressure(T,b.rho_liquid_mol_m3,x,m,s,e,k)
            v = evaluate_pressure(T,b.rho_vapor_mol_m3,b.y_vapor,m,s,e,k)
            @test isapprox(l.P_Pa,b.P_Pa; rtol=2e-8)
            @test isapprox(v.P_Pa,b.P_Pa; rtol=2e-8)
            @test maximum(abs.(b.log_fugacity_residual)) < 1e-7
        end
    end
end

@testset "Limits, parameterization, and input validation" begin
    x,m,s,e,w,k = arguments(1,2,0.3,0.03)
    zero_state = evaluate_pressure(300.0,0.0,x,m,s,e,k)
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
    dilute = evaluate_pressure(300.0,1e-7,x,m,s,e,k)
    @test abs(dilute.Z-1.0) < 1e-8

    a = evaluate_state(300.0,4e6,x,m,s,e,w,k,"stable")
    reverse_order = [2,1]
    b = evaluate_state(300.0,4e6,x[reverse_order],m[reverse_order],
        s[reverse_order],e[reverse_order],w[reverse_order],
        k[reverse_order,reverse_order],"stable")
    @test isapprox(a.rho_mol_m3,b.rho_mol_m3; rtol=1e-10)
    @test isapprox(a.lnphi,b.lnphi[reverse_order]; rtol=1e-9,atol=1e-10)

    # Identical components reduce to the pure equation of state.
    pure = evaluate_pressure(350.0,2500.0,[1.0],[1.8],[3.5],[190.0],zeros(1,1))
    mix = evaluate_pressure(350.0,2500.0,[0.23,0.77],
        [1.8,1.8],[3.5,3.5],[190.0,190.0],zeros(2,2))
    @test isapprox(pure.Z,mix.Z; rtol=1e-12)
    @test isapprox(pure.Ares_J_mol,mix.Ares_J_mol; rtol=1e-12)

    # Check pressure against an independent finite difference of Helmholtz.
    rho = 1200.0
    h = 0.01
    am = evaluate_pressure(300.0,rho-h,x,m,s,e,k).Ares_J_mol
    ap = evaluate_pressure(300.0,rho+h,x,m,s,e,k).Ares_J_mol
    center = evaluate_pressure(300.0,rho,x,m,s,e,k)
    @test isapprox(center.Z,1.0+rho*(ap-am)/(2.0*h*R*300.0);
                   rtol=1e-8,atol=1e-9)

    @test_throws ArgumentError evaluate_pressure(0.0,10.0,x,m,s,e,k)
    @test_throws ArgumentError evaluate_pressure(300.0,-1.0,x,m,s,e,k)
    @test_throws ArgumentError evaluate_pressure(300.0,10.0,[0.2,0.2],m,s,e,k)
    @test_throws ArgumentError evaluate_pressure(300.0,10.0,[-0.2,1.2],m,s,e,k)
    @test_throws ArgumentError evaluate_pressure(300.0,10.0,x,m,s,e,[0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(300.0,0.0,x,m,s,e,w,k,"stable")
    @test_throws ArgumentError evaluate_state(300.0,1e5,x,m,s,e,w,k,"unknown")
end