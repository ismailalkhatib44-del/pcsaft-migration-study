using Test
using ChainSAFT

const Rgas = 8.31446261815324

# Explicit parameter fixtures from the supplied validation packet.
const mass_all = [28.0134, 16.0425, 44.0956, 86.1754]
const m_all = [1.2414, 1.0, 2.0020, 3.0576]
const sigma_all = [3.2992, 3.7039, 3.6184, 3.7983]
const energy_all = [89.223, 150.030, 208.110, 236.770]

# Component index, second index (zero for pure), temperature, pressure
# in bar, first mole fraction, kij, density, Z, Ares, Hres, Sres.
const reference = [
    (1,0,298.15,10,1.0,0.0,404.64,0.9969,-7.9182,-68.22,-0.1768),
    (1,0,298.15,100,1.0,0.0,4062.73,0.9929,-50.5755,-608.18,-1.8113),
    (2,0,298.15,10,1.0,0.0,411.07,0.9813,-46.8815,-163.74,-0.2367),
    (2,0,298.15,100,1.0,0.0,4815.90,0.8376,-478.8895,-1693.05,-2.7223),
    (3,0,423.15,10,1.0,0.0,301.06,0.9441,-199.8159,-615.21,-0.5170),
    (3,0,423.15,100,1.0,0.0,5864.61,0.4847,-2836.5004,-8681.56,-9.5284),
    (4,0,548.15,10,1.0,0.0,243.31,0.9018,-462.6493,-1444.48,-0.9745),
    (4,0,548.15,100,1.0,0.0,4475.52,0.4903,-5208.2323,-17111.90,-17.4778),
    (1,2,298.15,20,0.50,0.030,822.09,0.9814,-47.8709,-216.35,-0.4103),
    (1,2,298.15,80,0.25,0.030,3561.67,0.9061,-269.2326,-1067.81,-1.8976),
    (1,2,298.15,80,0.50,0.030,3431.49,0.9405,-177.2957,-837.18,-1.7182),
    (1,2,298.15,80,0.75,0.030,3333.73,0.9680,-103.8937,-651.16,-1.5698),
    (2,3,423.15,20,0.50,0.0,596.37,0.9532,-169.1060,-580.44,-0.5830),
    (2,3,423.15,80,0.25,0.0,3259.66,0.6976,-1287.0971,-4100.81,-4.1349),
    (2,3,423.15,80,0.50,0.0,2751.76,0.8263,-706.2933,-2441.60,-2.6569),
    (2,3,423.15,80,0.75,0.0,2483.84,0.9155,-339.8320,-1374.14,-1.7414),
    (3,4,548.15,20,0.50,0.0,491.64,0.8926,-512.7661,-1676.75,-1.2304),
    (3,4,548.15,80,0.25,0.0,3525.82,0.4978,-3623.4371,-11748.81,-10.6481),
    (3,4,548.15,80,0.50,0.0,2820.63,0.6223,-2363.0848,-7785.79,-6.7525),
    (3,4,548.15,80,0.75,0.0,2363.49,0.7427,-1472.5881,-5068.77,-4.4211)
]

@testset "Supplied reference states" begin
    for row in reference
        i,j,T,bar,x1,k,rho,z,a,h,s = row
        ids = j == 0 ? [i] : [i,j]
        x = j == 0 ? [1.0] : [x1,1.0-x1]
        K = j == 0 ? zeros(1,1) : [0.0 k; k 0.0]
        m = m_all[ids]
        sig = sigma_all[ids]
        en = energy_all[ids]
        mass = mass_all[ids]
        P = bar * 1.0e5
        o = evaluate_state(T,P,x,m,sig,en,mass,K,"stable")
        @test o.converged
        @test isapprox(o.rho_mol_m3,rho; rtol=5.0e-4,atol=0.01)
        @test isapprox(o.Z,z; rtol=5.0e-4,atol=0.0001)
        @test isapprox(o.Ares_J_mol,a; rtol=1.0e-3,atol=0.02)
        @test isapprox(o.Hres_J_mol,h; rtol=1.0e-3,atol=0.03)
        @test isapprox(o.Sres_J_mol_K,s; rtol=1.0e-3,atol=0.0005)
        q = evaluate_pressure(T,o.rho_mol_m3,x,m,sig,en,K)
        @test q.converged
        @test isapprox(q.P_Pa,P; rtol=1.0e-10)
        @test isapprox(q.Ares_J_mol,o.Ares_J_mol; rtol=1.0e-11)
        g = o.Ares_J_mol/(Rgas*T) + o.Z - 1.0 - log(o.Z)
        @test isapprox(sum(x .* o.lnphi),g; atol=1.0e-10)
        @test isapprox(o.Hres_J_mol-T*o.Sres_J_mol_K,
                       o.Ares_J_mol+Rgas*T*(o.Z-1.0); atol=1.0e-7)
    end
end

@testset "Limits and derivatives" begin
    m = [1.31,2.47]
    sig = [3.25,3.92]
    en = [128.0,235.0]
    mass = [24.0,61.0]
    x = [0.34,0.66]
    K = [0.0 0.043; 0.043 0.0]
    T = 360.0
    vacuum = evaluate_pressure(T,0.0,x,m,sig,en,K)
    @test vacuum.converged
    @test vacuum.Z == 1.0
    @test vacuum.P_Pa == 0.0
    @test vacuum.Ares_J_mol == 0.0

    rho = 2700.0
    dr = rho * 1.0e-5
    center = evaluate_pressure(T,rho,x,m,sig,en,K)
    plus = evaluate_pressure(T,rho+dr,x,m,sig,en,K)
    minus = evaluate_pressure(T,rho-dr,x,m,sig,en,K)
    zd = 1.0 + rho*(plus.Ares_J_mol-minus.Ares_J_mol)/(2.0*dr*Rgas*T)
    @test isapprox(center.Z,zd; atol=2.0e-8)

    o = evaluate_state(T,3.0e6,x,m,sig,en,mass,K,"stable")
    @test o.converged
    rho = o.rho_mol_m3
    dt = 0.001
    ap = evaluate_pressure(T+dt,rho,x,m,sig,en,K).Ares_J_mol
    am = evaluate_pressure(T-dt,rho,x,m,sig,en,K).Ares_J_mol
    @test isapprox(o.Sres_J_mol_K,-(ap-am)/(2.0*dt); atol=1.0e-6)
    dx = 1.0e-5
    xp = [x[1]+dx,x[2]-dx]
    xm = [x[1]-dx,x[2]+dx]
    ap = evaluate_pressure(T,rho,xp,m,sig,en,K).Ares_J_mol
    am = evaluate_pressure(T,rho,xm,m,sig,en,K).Ares_J_mol
    @test isapprox(o.lnphi[1]-o.lnphi[2],
                   (ap-am)/(2.0*dx*Rgas*T); atol=1.0e-7)

    rev = evaluate_state(T,3.0e6,reverse(x),reverse(m),reverse(sig),
                         reverse(en),reverse(mass),K,"stable")
    @test isapprox(o.rho_mol_m3,rev.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(o.lnphi,reverse(rev.lnphi); atol=1.0e-10)
end

@testset "Binary coexistence" begin
    m = m_all[3:4]
    sig = sigma_all[3:4]
    en = energy_all[3:4]
    mass = mass_all[3:4]
    K = zeros(2,2)
    x = [0.5,0.5]
    T = 300.0
    b = bubble_point(T,x,m,sig,en,mass,K)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
        @test isapprox(sum(b.y_vapor),1.0; atol=1.0e-12)
        @test b.y_vapor[1] > x[1]
        l = evaluate_state(T,b.P_Pa,x,m,sig,en,mass,K,"liquid")
        v = evaluate_state(T,b.P_Pa,b.y_vapor,m,sig,en,mass,K,"vapor")
        @test l.converged && v.converged
        @test isapprox(l.rho_mol_m3,b.rho_liquid_mol_m3; rtol=1.0e-8)
        @test isapprox(v.rho_mol_m3,b.rho_vapor_mol_m3; rtol=1.0e-8)
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                          log.(b.y_vapor) .- v.lnphi)) < 1.0e-7
    end
    endpoint = bubble_point(T,[1.0,0.0],m,sig,en,mass,K)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0,0.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end

@testset "Input validation" begin
    m = [1.0]
    sig = [3.7039]
    en = [150.03]
    mass = [16.0425]
    K = zeros(1,1)
    @test_throws ArgumentError evaluate_pressure(0.0,1.0,[1.0],m,sig,en,K)
    @test_throws ArgumentError evaluate_pressure(300.0,-1.0,[1.0],m,sig,en,K)
    @test_throws ArgumentError evaluate_pressure(300.0,1.0,[0.8],m,sig,en,K)
    @test_throws DimensionMismatch evaluate_pressure(300.0,1.0,[1.0],m,sig,en,zeros(2,2))
    @test_throws ArgumentError evaluate_state(300.0,0.0,[1.0],m,sig,en,mass,K,"vapor")
    @test_throws ArgumentError evaluate_state(300.0,1.0e5,[1.0],m,sig,en,mass,K,"unknown")
    @test_throws DimensionMismatch bubble_point(150.0,[1.0],m,sig,en,mass,K)
    @test_throws ArgumentError evaluate_pressure(
        300.0,100.0,[0.5,0.5],[1.0,2.0],[3.5,3.7],[150.0,200.0],
        [0.0 0.1; 0.2 0.0])
end