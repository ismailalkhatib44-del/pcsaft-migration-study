using Test
using TitanPCSAFT

const PARAMS = [
    (m=1.2414, s=3.2992, e=89.223, M=28.0134),
    (m=1.0, s=3.7039, e=150.03, M=16.0425),
    (m=2.0020, s=3.6184, e=208.11, M=44.0956),
    (m=3.0576, s=3.7983, e=236.77, M=86.1754)
]

function parameters(ids, interaction=0.0)
    a = PARAMS[ids]
    n = length(ids)
    K = zeros(n,n)
    if n == 2
        K[1,2] = K[2,1] = interaction
    end
    return [v.m for v in a], [v.s for v in a], [v.e for v in a],
           [v.M for v in a], K
end

@testset "Validation and ideal limit" begin
    m,s,e,M,K = parameters([2])
    z = evaluate_pressure(300.0, 0.0, [1.0], m,s,e,K)
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0
    q = evaluate_state(300.0, 1.0, [1.0], m,s,e,M,K,"stable")
    @test q.converged
    @test isapprox(q.Z, 1.0; atol=1e-6)
    @test isapprox(q.phi[1], 1.0; atol=1e-6)
    @test_throws ArgumentError evaluate_state(0.0, 1e5, [1.0],m,s,e,M,K,"stable")
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0],m,s,e,M,K,"stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [0.8],m,s,e,M,K,"stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0],m,s,e,M,K,"other")
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0],m,s,e,K)
    m,s,e,M,K = parameters([1,2],0.03)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [-0.1,1.1],m,s,e,K)
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5,0.5],m,s,e,[0.0 0.03; 0.02 0.0])
end

# Frozen public values are used only in tests, never by the implementation.
const PURE_REFS = [
    (1,298.15,1e6,404.64,0.9969,-7.9182,-68.22,-0.1768),
    (1,298.15,1e7,4062.73,0.9929,-50.5755,-608.18,-1.8113),
    (2,298.15,1e6,411.07,0.9813,-46.8815,-163.74,-0.2367),
    (2,298.15,1e7,4815.90,0.8376,-478.8895,-1693.05,-2.7223),
    (3,423.15,1e6,301.06,0.9441,-199.8159,-615.21,-0.5170),
    (3,423.15,1e7,5864.61,0.4847,-2836.5004,-8681.56,-9.5284),
    (4,548.15,1e6,243.31,0.9018,-462.6493,-1444.48,-0.9745),
    (4,548.15,1e7,4475.52,0.4903,-5208.2323,-17111.90,-17.4778)
]
const MIX_REFS = [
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

function check_reference(T,P,x,ids,k,rho,Z,A,H,S)
    m,s,e,M,K = parameters(ids,k)
    q = evaluate_state(T,P,x,m,s,e,M,K,"stable")
    @test q.converged
    @test isapprox(q.rho_mol_m3,rho; rtol=3e-5,atol=0.02)
    @test isapprox(q.Z,Z; atol=5.2e-5)
    @test isapprox(q.Ares_J_mol,A; rtol=3e-4,atol=0.02)
    @test isapprox(q.Hres_J_mol,H; rtol=1e-3,atol=0.1)
    @test isapprox(q.Sres_J_mol_K,S; rtol=3e-3,atol=0.003)
    fixed = evaluate_pressure(T,q.rho_mol_m3,x,m,s,e,K)
    @test fixed.converged
    @test isapprox(fixed.P_Pa,P; rtol=1e-8)
    @test isapprox(q.Hres_J_mol,
                   q.Ares_J_mol+T*q.Sres_J_mol_K+R*T*(q.Z-1); atol=1e-8)
    @test isapprox(q.Gres_J_mol,
                   q.Hres_J_mol-T*q.Sres_PT_J_mol_K; atol=1e-8)
end

@testset "20 public homogeneous states" begin
    for (i,T,P,rho,Z,A,H,S) in PURE_REFS
        check_reference(T,P,[1.0],[i],0.0,rho,Z,A,H,S)
    end
    for (i,j,T,P,x,k,rho,Z,A,H,S) in MIX_REFS
        check_reference(T,P,[x,1-x],[i,j],k,rho,Z,A,H,S)
    end
end

const FUGACITY_REFS = [
    (1,2,298.15,2e6,0.50,0.03,0.9963840930005138,0.9659449132277890),
    (1,2,298.15,8e6,0.25,0.03,1.0085434844332986,0.8681690282688149),
    (1,2,298.15,8e6,0.50,0.03,0.9926169262072366,0.8763960087998569),
    (1,2,298.15,8e6,0.75,0.03,0.9842800975189221,0.8886797414182882),
    (2,3,423.15,2e6,0.50,0.00,1.0040696264200901,0.9067117156274447),
    (2,3,423.15,8e6,0.25,0.00,1.1370345814561160,0.6353221957889080)
]

@testset "Public fugacities and component order" begin
    for (i,j,T,P,x1,k,f1,f2) in FUGACITY_REFS
        m,s,e,M,K = parameters([i,j],k)
        x = [x1,1-x1]
        q = evaluate_state(T,P,x,m,s,e,M,K,"stable")
        @test isapprox(q.phi[1],f1; rtol=0.001,atol=1e-5)
        @test isapprox(q.phi[2],f2; rtol=0.001,atol=1e-5)
        perm = [2,1]
        z = evaluate_state(T,P,x[perm],m[perm],s[perm],e[perm],
                           M[perm],K[perm,perm],"stable")
        @test isapprox(z.rho_mol_m3,q.rho_mol_m3; rtol=1e-10)
        @test all(isapprox.(z.lnphi,q.lnphi[perm]; atol=1e-10))
    end
end

@testset "Helmholtz derivative consistency" begin
    m,s,e,M,K = parameters([1,2],0.03)
    T, rho, x = 298.15, 3000.0, [0.35,0.65]
    h = 1e-4
    a(r,t) = evaluate_pressure(t,r,x,m,s,e,K).Ares_J_mol
    center = evaluate_pressure(T,rho,x,m,s,e,K)
    dadrho = (a(rho*(1+h),T)-a(rho*(1-h),T))/(2rho*h)
    @test isapprox(center.Z,1+rho*dadrho/(R*T); rtol=2e-7)
    st = evaluate_state(T,center.P_Pa,x,m,s,e,M,K,"stable")
    dadT = (a(rho,T*(1+h))-a(rho,T*(1-h)))/(2T*h)
    @test isapprox(st.Sres_J_mol_K,-dadT; rtol=2e-7,atol=1e-7)
end

const BUBBLE_REFS = [
    (1,2,110.0,0.20,0.03,472579.4669826363,0.8243041722003566,26193.1270746566,566.9511016425),
    (1,2,110.0,0.50,0.03,852398.2826599112,0.9179732310657825,25429.6197921733,1104.2535359385),
    (1,2,110.0,0.80,0.03,1181814.649573612,0.9631577839247548,23920.7129016618,1657.1571345689),
    (2,3,230.0,0.20,0.00,1896717.722315702,0.9344545956945454,14056.4066321456,1111.4098042330),
    (2,3,230.0,0.50,0.00,4772200.340716228,0.9575369907804114,15309.8913205435,3442.9827935900),
    (2,3,230.0,0.65,0.00,6287002.442730186,0.9527438055981285,15545.3200365138,5413.7343866593),
    (3,4,320.0,0.20,0.00,303604.0263022044,0.8587860522549415,7852.1181291149,120.0341202585),
    (3,4,320.0,0.50,0.00,730617.8159013254,0.9560060517865320,8788.3926965890,307.0783460380),
    (3,4,320.0,0.80,0.00,1219911.885996888,0.9865035641696666,9816.1857876416,557.6382807354)
]

@testset "Nine public binary bubble points" begin
    for (i,j,T,x1,k,P,y1,rhol,rhov) in BUBBLE_REFS
        m,s,e,M,K = parameters([i,j],k)
        x = [x1,1-x1]
        b = bubble_point(T,x,m,s,e,M,K)
        @test b.converged
        if b.converged
            @test abs(b.P_Pa-P) <= 0.005*P+1000.0
            @test abs(b.y_vapor[1]-y1) <= 0.001
            @test abs(sum(b.y_vapor)-1.0) <= 1e-14
            @test abs(b.rho_liquid_mol_m3-rhol) <= 0.005*rhol+0.1
            @test abs(b.rho_vapor_mol_m3-rhov) <= 0.005*rhov+0.1
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0
            l = evaluate_state(T,b.P_Pa,x,m,s,e,M,K,"liquid")
            v = evaluate_state(T,b.P_Pa,b.y_vapor,m,s,e,M,K,"vapor")
            residual = log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi
            @test maximum(abs.(residual)) < 1e-7
        end
    end
end