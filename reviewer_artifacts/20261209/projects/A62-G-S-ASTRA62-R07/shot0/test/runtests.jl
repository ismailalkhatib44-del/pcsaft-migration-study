using Test
using GrossPCSAFT

const GAS_R = 8.31446261815324

# Parameters and rounded observations from the supplied public fixtures.
const PARAMS = (
    (1.2414, 3.2992, 89.223, 28.0134),
    (1.0000, 3.7039, 150.030, 16.0425),
    (2.0020, 3.6184, 208.110, 44.0956),
    (3.0576, 3.7983, 236.770, 86.1754)
)

# Component indices, T/K, P/bar, x1, kij, rho, Z, Ares, Hres, Sres.
const OBSERVATIONS = (
    (1,0,298.15,10,1.0,0.0,404.64,0.9969,-7.9182,-68.22,-0.1768),
    (1,0,298.15,100,1.0,0.0,4062.73,0.9929,-50.5755,-608.18,-1.8113),
    (2,0,298.15,10,1.0,0.0,411.07,0.9813,-46.8815,-163.74,-0.2367),
    (2,0,298.15,100,1.0,0.0,4815.90,0.8376,-478.8895,-1693.05,-2.7223),
    (3,0,423.15,10,1.0,0.0,301.06,0.9441,-199.8159,-615.21,-0.5170),
    (3,0,423.15,100,1.0,0.0,5864.61,0.4847,-2836.5004,-8681.56,-9.5284),
    (4,0,548.15,10,1.0,0.0,243.31,0.9018,-462.6493,-1444.48,-0.9745),
    (4,0,548.15,100,1.0,0.0,4475.52,0.4903,-5208.2323,-17111.90,-17.4778),
    (1,2,298.15,20,0.50,0.03,822.09,0.9814,-47.8709,-216.35,-0.4103),
    (1,2,298.15,80,0.25,0.03,3561.67,0.9061,-269.2326,-1067.81,-1.8976),
    (1,2,298.15,80,0.50,0.03,3431.49,0.9405,-177.2957,-837.18,-1.7182),
    (1,2,298.15,80,0.75,0.03,3333.73,0.9680,-103.8937,-651.16,-1.5698),
    (2,3,423.15,20,0.50,0.0,596.37,0.9532,-169.1060,-580.44,-0.5830),
    (2,3,423.15,80,0.25,0.0,3259.66,0.6976,-1287.0971,-4100.81,-4.1349),
    (2,3,423.15,80,0.50,0.0,2751.76,0.8263,-706.2933,-2441.60,-2.6569),
    (2,3,423.15,80,0.75,0.0,2483.84,0.9155,-339.8320,-1374.14,-1.7414),
    (3,4,548.15,20,0.50,0.0,491.64,0.8926,-512.7661,-1676.75,-1.2304),
    (3,4,548.15,80,0.25,0.0,3525.82,0.4978,-3623.4371,-11748.81,-10.6481),
    (3,4,548.15,80,0.50,0.0,2820.63,0.6223,-2363.0848,-7785.79,-6.7525),
    (3,4,548.15,80,0.75,0.0,2363.49,0.7427,-1472.5881,-5068.77,-4.4211)
)

function parameters(ids)
    return ntuple(j -> [PARAMS[i][j] for i in ids], 4)
end

@testset "Public homogeneous observations" begin
    for row in OBSERVATIONS
        i,j,T,pbar,x1,k,rho,Z,A,H,S = row
        ids = j == 0 ? [i] : [i,j]
        x = j == 0 ? [1.0] : [x1,1.0-x1]
        m,sigma,energy,mass = parameters(ids)
        kij = j == 0 ? zeros(1,1) : [0.0 k; k 0.0]
        P = pbar * 1.0e5
        s = evaluate_state(T,P,x,m,sigma,energy,mass,kij,"stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3,rho; rtol=4e-4,atol=0.02)
        @test isapprox(s.Z,Z; rtol=4e-4,atol=0.0001)
        @test isapprox(s.Ares_J_mol,A; rtol=6e-4,atol=0.02)
        @test isapprox(s.Hres_J_mol,H; rtol=6e-4,atol=0.05)
        @test isapprox(s.Sres_J_mol_K,S; rtol=8e-4,atol=0.0005)

        f = evaluate_pressure(T,s.rho_mol_m3,x,m,sigma,energy,kij)
        @test isapprox(f.P_Pa,P; rtol=1e-9)
        @test isapprox(f.Ares_J_mol,s.Ares_J_mol; rtol=1e-10)
        @test isapprox(s.Gres_J_mol,
                       GAS_R*T*sum(x .* s.lnphi); atol=1e-8)
        @test isapprox(s.Gres_J_mol,
                       s.Hres_J_mol-T*s.Sres_TP_J_mol_K; atol=1e-8)
    end
end

@testset "Thermodynamic derivatives and component order" begin
    m,sigma,energy,mass = parameters([1,2])
    k = [0.0 0.03; 0.03 0.0]
    x = [0.37,0.63]
    T = 238.0
    rho = 4200.0
    f(t,r,z) = evaluate_pressure(t,r,z,m,sigma,energy,k)
    q = f(T,rho,x)
    dr = rho * 1e-5
    dt = T * 1e-5
    da = (f(T,rho+dr,x).Ares_J_mol -
          f(T,rho-dr,x).Ares_J_mol) / (2*dr)
    dp = (f(T,rho+dr,x).P_Pa-f(T,rho-dr,x).P_Pa)/(2*dr)
    @test isapprox(q.Z,1+rho*da/(GAS_R*T); rtol=1e-8)
    @test isapprox(q.dP_drho,dp; rtol=1e-8)
    s = evaluate_state(T,q.P_Pa,x,m,sigma,energy,mass,k,"vapor")
    dadt = (f(T+dt,rho,x).Ares_J_mol -
            f(T-dt,rho,x).Ares_J_mol)/(2*dt)
    @test isapprox(s.Sres_J_mol_K,-dadt; rtol=1e-7)
    dx = 1e-5
    ax = (f(T,rho,x+[dx,-dx]).Ares_J_mol -
          f(T,rho,x+[-dx,dx]).Ares_J_mol)/(2*dx*GAS_R*T)
    @test isapprox(s.lnphi[1]-s.lnphi[2],ax; rtol=1e-7,atol=1e-9)

    rev = evaluate_state(T,q.P_Pa,reverse(x),reverse(m),reverse(sigma),
                         reverse(energy),reverse(mass),k,"vapor")
    @test isapprox(s.rho_mol_m3,rev.rho_mol_m3; rtol=1e-11)
    @test isapprox(s.lnphi,reverse(rev.lnphi); rtol=1e-10,atol=1e-10)
end

@testset "Phase roots and bubble equilibrium" begin
    m,sigma,energy,mass = parameters([2])
    k = zeros(1,1)
    vl = [evaluate_state(150.0,1.0e6,[1.0],m,sigma,energy,mass,k,phase)
          for phase in ("vapor","liquid","stable")]
    @test vl[1].rho_mol_m3 < vl[2].rho_mol_m3
    @test isapprox(vl[3].Gres_J_mol,
                   min(vl[1].Gres_J_mol,vl[2].Gres_J_mol); atol=1e-7)

    m,sigma,energy,mass = parameters([3,4])
    k = zeros(2,2)
    x = [0.4,0.6]
    T = 300.0
    b = bubble_point(T,x,m,sigma,energy,mass,k)
    @test b.converged
    if b.converged
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
        @test isapprox(sum(b.y_vapor),1.0; atol=1e-14)
        @test b.y_vapor[1] > x[1]
        l = evaluate_state(T,b.P_Pa,x,m,sigma,energy,mass,k,"liquid")
        v = evaluate_state(T,b.P_Pa,b.y_vapor,m,sigma,energy,mass,k,"vapor")
        @test isapprox(l.rho_mol_m3,b.rho_liquid_mol_m3; rtol=1e-8)
        @test isapprox(v.rho_mol_m3,b.rho_vapor_mol_m3; rtol=1e-8)
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                            log.(b.y_vapor) .- v.lnphi)) < 1e-7
    end
end

@testset "Input validation and dilute limit" begin
    m,sigma,energy,mass = parameters([1,2])
    x = [0.2,0.8]
    k = zeros(2,2)
    @test_throws ArgumentError evaluate_pressure(0.0,1.0,x,m,sigma,energy,k)
    @test_throws ArgumentError evaluate_pressure(300.0,-1.0,x,m,sigma,energy,k)
    @test_throws ArgumentError evaluate_pressure(300.0,1.0,[0.5,0.6],m,sigma,energy,k)
    @test_throws ArgumentError evaluate_pressure(300.0,1.0,[-0.1,1.1],m,sigma,energy,k)
    @test_throws DimensionMismatch evaluate_pressure(300.0,1.0,x,m,[3.0],energy,k)
    @test_throws ArgumentError evaluate_pressure(300.0,1.0,x,m,sigma,energy,[0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(300.0,0.0,x,m,sigma,energy,mass,k,"stable")
    @test_throws ArgumentError evaluate_state(300.0,1e5,x,m,sigma,energy,mass,k,"unknown")
    q = evaluate_pressure(300.0,1e-7,x,m,sigma,energy,k)
    @test abs(q.Z-1.0) < 1e-9
    @test abs(q.Ares_J_mol) < 1e-6
end