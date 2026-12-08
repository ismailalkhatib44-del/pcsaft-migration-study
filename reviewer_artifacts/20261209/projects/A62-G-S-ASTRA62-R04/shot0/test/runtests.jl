using Test
using GrossPCSAFT

const GAS_R = 8.31446261815324

@testset "Pure methane and pressure round trip" begin
    T = 298.15
    P = 1.0e6
    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.030]
    mass = [16.0425]
    k = zeros(1,1)

    s = evaluate_state(T,P,x,m,sigma,epsilon,mass,k,"stable")
    @test s.converged
    @test isapprox(s.rho_mol_m3,411.07; atol=0.1)
    @test isapprox(s.Z,0.9813; atol=0.0002)
    @test isapprox(s.Ares_J_mol,-46.8815; atol=0.1)
    @test isapprox(s.Hres_J_mol,-163.74; atol=0.2)
    @test isapprox(s.Sres_J_mol_K,-0.2367; atol=0.001)
    @test isapprox(s.Gres_J_mol,GAS_R*T*s.lnphi[1]; rtol=1e-11)
    @test isapprox(s.Hres_J_mol-T*s.Sres_TP_J_mol_K,
                   s.Gres_J_mol; atol=1e-9)

    p = evaluate_pressure(T,s.rho_mol_m3,x,m,sigma,epsilon,k)
    @test p.converged
    @test isapprox(p.P_Pa,P; rtol=1e-10)
    @test isapprox(p.Ares_J_mol,s.Ares_J_mol; rtol=1e-11)
end

@testset "Binary mixture and derivative identities" begin
    T = 298.15
    P = 8.0e6
    x = [0.5,0.5]
    m = [1.2414,1.0]
    sigma = [3.2992,3.7039]
    epsilon = [89.223,150.030]
    mass = [28.0134,16.0425]
    k = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(T,P,x,m,sigma,epsilon,mass,k,"stable")
    @test s.converged
    @test isapprox(s.rho_mol_m3,3431.49; rtol=0.0005)
    @test isapprox(s.Z,0.9405; atol=0.0003)
    @test isapprox(s.Ares_J_mol,-177.2957; atol=0.2)
    @test isapprox(s.Hres_J_mol,-837.18; atol=0.5)
    @test isapprox(s.Sres_J_mol_K,-1.7182; atol=0.003)
    @test isapprox(sum(x .* s.lnphi),s.Gres_J_mol/(GAS_R*T); atol=1e-12)

    rho = s.rho_mol_m3
    function A(t,r,z)
        evaluate_pressure(t,r,z,m,sigma,epsilon,k).Ares_J_mol
    end

    dt = 0.002
    dr = rho*1.0e-5
    dx = 1.0e-5
    entropy = -(A(T+dt,rho,x)-A(T-dt,rho,x))/(2.0*dt)
    da = (A(T,rho+dr,x)-A(T,rho-dr,x))/(2.0*dr)
    ax = (A(T,rho,[0.5+dx,0.5-dx])-
          A(T,rho,[0.5-dx,0.5+dx]))/(2.0*dx*GAS_R*T)
    @test isapprox(entropy,s.Sres_J_mol_K; rtol=1e-7)
    @test isapprox(1.0+rho*da/(GAS_R*T),s.Z; rtol=1e-8)
    @test isapprox(ax,s.lnphi[1]-s.lnphi[2]; rtol=1e-7)

    rev = evaluate_state(T,P,reverse(x),reverse(m),reverse(sigma),
                         reverse(epsilon),reverse(mass),k,"stable")
    @test rev.converged
    @test isapprox(rev.rho_mol_m3,rho; rtol=1e-10)
    @test isapprox(reverse(rev.lnphi),s.lnphi; atol=1e-10)
end

@testset "Dilute limit and validation" begin
    x = [1.0]
    m = [2.002]
    sigma = [3.6184]
    epsilon = [208.11]
    k = zeros(1,1)
    p = evaluate_pressure(350.0,1e-8,x,m,sigma,epsilon,k)
    @test p.converged
    @test abs(p.Z-1.0) < 1e-9
    @test abs(p.Ares_J_mol) < 1e-6
    @test_throws ArgumentError evaluate_pressure(0.0,10.0,x,m,sigma,epsilon,k)
    @test_throws ArgumentError evaluate_pressure(300.0,10.0,[0.5],m,sigma,epsilon,k)
    @test_throws DimensionMismatch evaluate_pressure(300.0,10.0,x,m,sigma,epsilon,zeros(2,2))
    @test_throws ArgumentError evaluate_state(300.0,-1.0,x,m,sigma,epsilon,
                                               [44.0956],k,"liquid")
    @test_throws ArgumentError evaluate_state(300.0,1e5,x,m,sigma,epsilon,
                                               [44.0956],k,"unknown")
end

@testset "Coexisting phases" begin
    T = 320.0
    x = [0.4,0.6]
    m = [2.0020,3.0576]
    sigma = [3.6184,3.7983]
    epsilon = [208.110,236.770]
    mass = [44.0956,86.1754]
    k = zeros(2,2)

    b = bubble_point(T,x,m,sigma,epsilon,mass,k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor),1.0; atol=1e-13)
        @test b.y_vapor[1] > x[1]
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
        l = evaluate_state(T,b.P_Pa,x,m,sigma,epsilon,mass,k,"liquid")
        v = evaluate_state(T,b.P_Pa,b.y_vapor,m,sigma,epsilon,mass,k,"vapor")
        @test l.converged && v.converged
        @test isapprox(l.rho_mol_m3,b.rho_liquid_mol_m3; rtol=1e-8)
        @test isapprox(v.rho_mol_m3,b.rho_vapor_mol_m3; rtol=1e-8)
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                           log.(b.y_vapor) .- v.lnphi)) < 1e-7
    end

    bp = bubble_point(150.0,[1.0,0.0],[1.0,2.002],
                      [3.7039,3.6184],[150.03,208.11],
                      [16.0425,44.0956],k)
    @test bp.converged
    if bp.converged
        @test bp.y_vapor == [1.0,0.0]
        @test 5.0e5 < bp.P_Pa < 2.0e6
        @test bp.rho_liquid_mol_m3 > bp.rho_vapor_mol_m3
    end
end