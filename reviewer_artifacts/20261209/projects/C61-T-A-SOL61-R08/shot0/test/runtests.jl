using Test
include(joinpath(@__DIR__, "..", "src", "TitanPCSAFT.jl"))
using .TitanPCSAFT

const MM = [1.2414, 1.0, 2.0020, 3.0576]
const SS = [3.2992, 3.7039, 3.6184, 3.7983]
const EE = [89.223, 150.03, 208.11, 236.77]
const MW = [28.0134, 16.0425, 44.0956, 86.1754]

function inputs(ids, x1, k)
    x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
    kij = zeros(length(ids), length(ids))
    if length(ids) == 2
        kij[1, 2] = k
        kij[2, 1] = k
    end
    return x, MM[ids], SS[ids], EE[ids], MW[ids], kij
end

@testset "Disclosed homogeneous states" begin
    # T, P, component indices, x1, kij, rho, Z, Ares, Hres, Sres(T,rho)
    rows = [
        (298.15, 1e6, [1], 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
        (298.15, 1e7, [1], 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
        (298.15, 1e6, [2], 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
        (298.15, 1e7, [2], 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
        (423.15, 1e6, [3], 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
        (423.15, 1e7, [3], 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
        (548.15, 1e6, [4], 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
        (548.15, 1e7, [4], 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
        (298.15, 2e6, [1,2], 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
        (298.15, 8e6, [1,2], 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
        (298.15, 8e6, [1,2], 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
        (298.15, 8e6, [1,2], 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
        (423.15, 2e6, [2,3], 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
        (423.15, 8e6, [2,3], 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
        (423.15, 8e6, [2,3], 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
        (423.15, 8e6, [2,3], 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
        (548.15, 2e6, [3,4], 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
        (548.15, 8e6, [3,4], 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
        (548.15, 8e6, [3,4], 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
        (548.15, 8e6, [3,4], 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
    ]
    for (T,P,ids,x1,k,rho,z,a,h,s) in rows
        x,m,sigma,epsilon,mass,kij = inputs(ids,x1,k)
        q = evaluate_state(T,P,x,m,sigma,epsilon,mass,kij,"stable")
        @test q.converged
        @test isapprox(q.rho_mol_m3,rho; rtol=0.001,atol=0.02)
        @test isapprox(q.Z,z; rtol=0.001,atol=6e-5)
        @test isapprox(q.Ares_J_mol,a; rtol=0.001,atol=0.05)
        @test isapprox(q.Hres_J_mol,h; rtol=0.001,atol=0.05)
        @test isapprox(q.Sres_J_mol_K,s; rtol=0.001,atol=0.002)
        back = evaluate_pressure(T,q.rho_mol_m3,x,m,sigma,epsilon,kij)
        @test isapprox(back.P_Pa,P; rtol=2e-8)
    end
end

@testset "Disclosed fugacity coefficients" begin
    rows = [
        (298.15,2e6,[1,2],0.50,0.03,0.99638409300051378,0.96594491322778897),
        (298.15,8e6,[1,2],0.25,0.03,1.0085434844332986,0.86816902826881492),
        (298.15,8e6,[1,2],0.50,0.03,0.99261692620723663,0.87639600879985691),
        (298.15,8e6,[1,2],0.75,0.03,0.98428009751892209,0.8886797414182882),
        (423.15,2e6,[2,3],0.50,0.0,1.0040696264200901,0.90671171562744468),
        (423.15,8e6,[2,3],0.25,0.0,1.137034581456116,0.63532219578890803)
    ]
    for (T,P,ids,x1,k,f1,f2) in rows
        x,m,sigma,epsilon,mass,kij = inputs(ids,x1,k)
        q = evaluate_state(T,P,x,m,sigma,epsilon,mass,kij,"stable")
        @test q.converged
        @test isapprox(q.phi[1],f1;rtol=0.001,atol=1e-5)
        @test isapprox(q.phi[2],f2;rtol=0.001,atol=1e-5)
    end
end

@testset "Disclosed binary bubble points" begin
    rows = [
        (110.0,[1,2],0.20,0.03,472579.46698263625,0.8243041722003566,26193.127074656597,566.9511016425299),
        (110.0,[1,2],0.50,0.03,852398.2826599112,0.9179732310657825,25429.619792173275,1104.2535359385286),
        (110.0,[1,2],0.80,0.03,1181814.649573612,0.9631577839247548,23920.71290166181,1657.1571345689167),
        (230.0,[2,3],0.20,0.0,1896717.7223157017,0.9344545956945454,14056.40663214564,1111.4098042329963),
        (230.0,[2,3],0.50,0.0,4772200.340716228,0.9575369907804114,15309.891320543467,3442.9827935899625),
        (230.0,[2,3],0.65,0.0,6287002.442730186,0.9527438055981285,15545.320036513773,5413.734386659328),
        (320.0,[3,4],0.20,0.0,303604.0263022044,0.8587860522549415,7852.118129114919,120.03412025846812),
        (320.0,[3,4],0.50,0.0,730617.8159013254,0.956006051786532,8788.39269658902,307.0783460380258),
        (320.0,[3,4],0.80,0.0,1219911.885996888,0.9865035641696666,9816.185787641556,557.6382807353906)
    ]
    for (T,ids,x1,k,P,y1,rl,rv) in rows
        x,m,sigma,epsilon,mass,kij = inputs(ids,x1,k)
        b = bubble_point(T,x,m,sigma,epsilon,mass,kij)
        @test b.converged
        if b.converged
            @test isapprox(b.P_Pa,P;rtol=0.005,atol=1000.0)
            @test isapprox(b.y_vapor[1],y1;atol=0.001)
            @test isapprox(sum(b.y_vapor),1.0;atol=1e-14)
            @test isapprox(b.rho_liquid_mol_m3,rl;rtol=0.005,atol=0.1)
            @test isapprox(b.rho_vapor_mol_m3,rv;rtol=0.005,atol=0.1)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0
            @test b.pressure_residual < 1e-8
            eq = log.(x) .+ b.lnphi_liquid .-
                 log.(b.y_vapor) .- b.lnphi_vapor
            @test maximum(abs.(eq)) < 1e-7
        end
    end
end

@testset "Independent thermodynamic identities" begin
    x,m,sigma,epsilon,mass,kij = inputs([1,2],0.37,0.03)
    T = 300.0
    rho = 2200.0
    q = evaluate_density(T,rho,x,m,sigma,epsilon,mass,kij)
    h = rho * 1e-4
    am = evaluate_pressure(T,rho-h,x,m,sigma,epsilon,kij).Ares_J_mol/(R*T)
    ap = evaluate_pressure(T,rho+h,x,m,sigma,epsilon,kij).Ares_J_mol/(R*T)
    @test isapprox(q.Z-1,rho*(ap-am)/(2h);rtol=1e-6,atol=1e-8)

    dt = T * 1e-4
    atminus = evaluate_pressure(T-dt,rho,x,m,sigma,epsilon,kij).Ares_J_mol/(R*(T-dt))
    atplus = evaluate_pressure(T+dt,rho,x,m,sigma,epsilon,kij).Ares_J_mol/(R*(T+dt))
    at = (atplus-atminus)/(2dt)
    @test isapprox(q.Hres_J_mol,R*T*(q.Z-1-T*at);rtol=1e-6,atol=1e-5)
    @test isapprox(q.Sres_PT_J_mol_K,
                   q.Sres_J_mol_K+R*log(q.Z);atol=1e-12)

    # Differentiate total residual Helmholtz energy by adding component
    # moles at fixed volume, with density and composition both changing.
    dn = 1e-5
    for k in 1:2
        np = copy(x)
        nm = copy(x)
        np[k] += dn
        nm[k] -= dn
        xp = np ./ sum(np)
        xm = nm ./ sum(nm)
        fp = sum(np)*evaluate_pressure(T,rho*sum(np),xp,m,sigma,epsilon,kij).Ares_J_mol/(R*T)
        fm = sum(nm)*evaluate_pressure(T,rho*sum(nm),xm,m,sigma,epsilon,kij).Ares_J_mol/(R*T)
        @test isapprox((fp-fm)/(2dn),q.mu_res_RT[k];rtol=1e-6,atol=1e-7)
    end

    dilute = evaluate_density(T,1e-7,x,m,sigma,epsilon,mass,kij)
    @test isapprox(dilute.Z,1.0;atol=1e-9)
    @test maximum(abs.(dilute.lnphi)) < 1e-8
end

@testset "Input validation" begin
    x,m,sigma,epsilon,mass,kij = inputs([1,2],0.5,0.03)
    @test_throws ArgumentError evaluate_state(0.0,1e5,x,m,sigma,epsilon,mass,kij,"stable")
    @test_throws ArgumentError evaluate_state(300.0,-1.0,x,m,sigma,epsilon,mass,kij,"stable")
    @test_throws ArgumentError evaluate_state(300.0,1e5,[0.3,0.3],m,sigma,epsilon,mass,kij,"stable")
    @test_throws ArgumentError evaluate_state(300.0,1e5,[-0.1,1.1],m,sigma,epsilon,mass,kij,"stable")
    @test_throws DimensionMismatch evaluate_pressure(300.0,1000.0,x,[1.0],sigma,epsilon,kij)
    @test_throws ArgumentError evaluate_state(300.0,1e5,x,m,sigma,epsilon,mass,[0.0 0.03;0.02 0.0],"stable")
    @test_throws ArgumentError evaluate_state(300.0,1e5,x,m,sigma,epsilon,mass,kij,"unknown")
    @test_throws ArgumentError evaluate_pressure(300.0,0.0,x,m,sigma,epsilon,kij)
end