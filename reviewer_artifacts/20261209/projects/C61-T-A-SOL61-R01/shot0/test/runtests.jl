using Test
include(joinpath(@__DIR__, "..", "src", "TitanPCSAFT.jl"))
using .TitanPCSAFT

const PARAM = (
    N2 = (1.2414, 3.2992, 89.223, 28.0134),
    CH4 = (1.0, 3.7039, 150.03, 16.0425),
    propane = (2.0020, 3.6184, 208.110, 44.0956),
    hexane = (3.0576, 3.7983, 236.770, 86.1754),
)

function inputs(names, x1, k)
    p = [getproperty(PARAM, name) for name in names]
    m = [v[1] for v in p]
    s = [v[2] for v in p]
    e = [v[3] for v in p]
    mw = [v[4] for v in p]
    x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
    kij = length(names) == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
    return x, m, s, e, mw, kij
end

# Rounded public caloric/density references are validation data only.
const STATES = [
    ((:N2,), 298.15, 1e6, 1.0, 0.0, 404.64, -7.9182, -68.22, -0.1768),
    ((:N2,), 298.15, 1e7, 1.0, 0.0, 4062.73, -50.5755, -608.18, -1.8113),
    ((:CH4,), 298.15, 1e6, 1.0, 0.0, 411.07, -46.8815, -163.74, -0.2367),
    ((:CH4,), 298.15, 1e7, 1.0, 0.0, 4815.90, -478.8895, -1693.05, -2.7223),
    ((:propane,), 423.15, 1e6, 1.0, 0.0, 301.06, -199.8159, -615.21, -0.5170),
    ((:propane,), 423.15, 1e7, 1.0, 0.0, 5864.61, -2836.5004, -8681.56, -9.5284),
    ((:hexane,), 548.15, 1e6, 1.0, 0.0, 243.31, -462.6493, -1444.48, -0.9745),
    ((:hexane,), 548.15, 1e7, 1.0, 0.0, 4475.52, -5208.2323, -17111.90, -17.4778),
    ((:N2,:CH4), 298.15, 2e6, 0.5, 0.03, 822.09, -47.8709, -216.35, -0.4103),
    ((:N2,:CH4), 298.15, 8e6, 0.25, 0.03, 3561.67, -269.2326, -1067.81, -1.8976),
    ((:N2,:CH4), 298.15, 8e6, 0.5, 0.03, 3431.49, -177.2957, -837.18, -1.7182),
    ((:N2,:CH4), 298.15, 8e6, 0.75, 0.03, 3333.73, -103.8937, -651.16, -1.5698),
    ((:CH4,:propane), 423.15, 2e6, 0.5, 0.0, 596.37, -169.1060, -580.44, -0.5830),
    ((:CH4,:propane), 423.15, 8e6, 0.25, 0.0, 3259.66, -1287.0971, -4100.81, -4.1349),
    ((:CH4,:propane), 423.15, 8e6, 0.5, 0.0, 2751.76, -706.2933, -2441.60, -2.6569),
    ((:CH4,:propane), 423.15, 8e6, 0.75, 0.0, 2483.84, -339.8320, -1374.14, -1.7414),
    ((:propane,:hexane), 548.15, 2e6, 0.5, 0.0, 491.64, -512.7661, -1676.75, -1.2304),
    ((:propane,:hexane), 548.15, 8e6, 0.25, 0.0, 3525.82, -3623.4371, -11748.81, -10.6481),
    ((:propane,:hexane), 548.15, 8e6, 0.5, 0.0, 2820.63, -2363.0848, -7785.79, -6.7525),
    ((:propane,:hexane), 548.15, 8e6, 0.75, 0.0, 2363.49, -1472.5881, -5068.77, -4.4211),
]

@testset "public homogeneous states" begin
    for (names,T,P,x1,k,rhoref,aref,href,sref) in STATES
        x,m,s,e,mw,kij = inputs(names,x1,k)
        st = evaluate_state(T,P,x,m,s,e,mw,kij,"stable")
        @test st.converged
        @test isapprox(st.rho_mol_m3,rhoref; rtol=1e-4,atol=0.02)
        @test isapprox(st.Ares_J_mol,aref; rtol=2e-3,atol=0.1)
        @test isapprox(st.Hres_J_mol,href; rtol=2e-3,atol=0.2)
        @test isapprox(st.Sres_J_mol_K,sref; rtol=3e-3,atol=0.003)
        pr = evaluate_pressure(T,st.rho_mol_m3,x,m,s,e,kij)
        @test pr.converged
        @test isapprox(pr.P_Pa,P; rtol=1e-8,atol=1e-4)
        @test isapprox(st.Z,P/(st.rho_mol_m3*R*T); rtol=1e-8)
        @test isapprox(st.Sres_PT_J_mol_K,
                       st.Sres_J_mol_K + R*log(st.Z); atol=1e-10)
        @test isapprox(st.Hres_J_mol - T*st.Sres_PT_J_mol_K,
                       st.Gres_PT_J_mol; atol=1e-8)
        @test isapprox(sum(x .* st.lnphi)*R*T,
                       st.Gres_PT_J_mol; atol=1e-8)
    end
end

@testset "public fugacity" begin
    cases = [
        ((:N2,:CH4),298.15,2e6,0.5,0.03,[0.9963840930005138,0.965944913227789]),
        ((:N2,:CH4),298.15,8e6,0.25,0.03,[1.0085434844332986,0.868169028268815]),
        ((:N2,:CH4),298.15,8e6,0.5,0.03,[0.9926169262072366,0.876396008799857]),
        ((:N2,:CH4),298.15,8e6,0.75,0.03,[0.9842800975189221,0.888679741418288]),
        ((:CH4,:propane),423.15,2e6,0.5,0.0,[1.0040696264200901,0.906711715627445]),
        ((:CH4,:propane),423.15,8e6,0.25,0.0,[1.137034581456116,0.635322195788908]),
    ]
    for (names,T,P,x1,k,ref) in cases
        x,m,s,e,mw,kij = inputs(names,x1,k)
        st = evaluate_state(T,P,x,m,s,e,mw,kij,"stable")
        @test st.converged
        @test all(abs.(st.phi-ref) .<= 1e-3 .* abs.(ref) .+ 1e-5)
        perm = [2,1]
        other = evaluate_state(T,P,x[perm],m[perm],s[perm],e[perm],
                               mw[perm],kij[perm,perm],"stable")
        @test other.converged
        @test isapprox(st.rho_mol_m3,other.rho_mol_m3;rtol=1e-9)
        @test isapprox(st.phi,other.phi[perm];rtol=1e-9)
    end
end

@testset "Helmholtz derivatives and input validation" begin
    x,m,s,e,mw,kij = inputs((:N2,:CH4),0.37,0.03)
    T = 250.0
    rho = 3000.0
    h = 1e-4
    p0 = evaluate_pressure(T,rho,x,m,s,e,kij)
    pm = evaluate_pressure(T,rho*(1-h),x,m,s,e,kij)
    pp = evaluate_pressure(T,rho*(1+h),x,m,s,e,kij)
    zder = 1 + (pp.Ares_J_mol-pm.Ares_J_mol)/(2*h*R*T)
    @test isapprox(p0.Z,zder;rtol=1e-7,atol=1e-8)
    st = evaluate_state(T,p0.P_Pa,x,m,s,e,mw,kij,"stable")
    tm = evaluate_pressure(T*(1-h),rho,x,m,s,e,kij)
    tp = evaluate_pressure(T*(1+h),rho,x,m,s,e,kij)
    am = tm.Ares_J_mol/(R*T*(1-h))
    ap = tp.Ares_J_mol/(R*T*(1+h))
    href = R*T*(-(ap-am)/(2*h) + p0.Z-1)
    @test isapprox(st.Hres_J_mol,href;rtol=2e-7,atol=1e-5)
    zero = evaluate_pressure(T,0.0,x,m,s,e,kij)
    @test zero == (P_Pa=0.0,Z=1.0,Ares_J_mol=0.0,converged=true)
    dilute = evaluate_state(T,0.01,x,m,s,e,mw,kij,"stable")
    @test dilute.converged
    @test isapprox(dilute.Z,1.0;atol=1e-7)
    @test maximum(abs.(dilute.lnphi)) < 1e-7
    @test_throws ArgumentError evaluate_state(-1.0,1e5,x,m,s,e,mw,kij,"stable")
    @test_throws ArgumentError evaluate_state(T,0.0,x,m,s,e,mw,kij,"stable")
    @test_throws ArgumentError evaluate_state(T,1e5,[0.4,0.4],m,s,e,mw,kij,"stable")
    @test_throws ArgumentError evaluate_state(T,1e5,x,m,s,e,mw,kij,"unknown")
    @test_throws ArgumentError evaluate_pressure(T,-1.0,x,m,s,e,kij)
    @test_throws ArgumentError evaluate_pressure(T,rho,x,m,s,e,[0.0 0.1;0.2 0.0])
end

const BUBBLES = [
    ((:N2,:CH4),110.0,0.2,0.03,472579.4669826363,0.8243041722003566,26193.1270746566,566.95110164253),
    ((:N2,:CH4),110.0,0.5,0.03,852398.2826599112,0.9179732310657825,25429.6197921733,1104.25353593853),
    ((:N2,:CH4),110.0,0.8,0.03,1181814.649573612,0.9631577839247548,23920.7129016618,1657.15713456892),
    ((:CH4,:propane),230.0,0.2,0.0,1896717.722315702,0.9344545956945454,14056.4066321456,1111.4098042330),
    ((:CH4,:propane),230.0,0.5,0.0,4772200.340716228,0.9575369907804114,15309.8913205435,3442.98279358996),
    ((:CH4,:propane),230.0,0.65,0.0,6287002.442730186,0.9527438055981285,15545.3200365138,5413.73438665933),
    ((:propane,:hexane),320.0,0.2,0.0,303604.0263022044,0.8587860522549415,7852.11812911492,120.034120258468),
    ((:propane,:hexane),320.0,0.5,0.0,730617.8159013254,0.9560060517865320,8788.39269658902,307.078346038026),
    ((:propane,:hexane),320.0,0.8,0.0,1219911.885996888,0.9865035641696666,9816.18578764156,557.638280735391),
]

@testset "public bubbles" begin
    for (names,T,x1,k,pref,yref,rlref,rvref) in BUBBLES
        x,m,s,e,mw,kij = inputs(names,x1,k)
        b = bubble_point(T,x,m,s,e,mw,kij)
        @test b.converged
        @test isapprox(b.P_Pa,pref;rtol=0.005,atol=1000.0)
        @test abs(b.y_vapor[1]-yref) <= 0.001
        @test isapprox(sum(b.y_vapor),1.0;atol=1e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
        @test isapprox(b.rho_liquid_mol_m3,rlref;rtol=0.005,atol=0.1)
        @test isapprox(b.rho_vapor_mol_m3,rvref;rtol=0.005,atol=0.1)
        if b.converged
            l = evaluate_state(T,b.P_Pa,x,m,s,e,mw,kij,"liquid")
            v = evaluate_state(T,b.P_Pa,b.y_vapor,m,s,e,mw,kij,"vapor")
            @test l.converged && v.converged
            f = log.(x) + l.lnphi - log.(b.y_vapor) - v.lnphi
            @test maximum(abs.(f)) < 1e-7
        end
    end
end