using Test
using TitanPCSAFT

@testset "Distinct binary bubble equilibrium" begin
    T = 110.0
    x = [0.2,0.8]
    m = [1.2414,1.0]
    sig = [3.2992,3.7039]
    eps = [89.223,150.03]
    mass = [28.0134,16.0425]
    k = [0.0 0.03;0.03 0.0]
    b = bubble_point(T,x,m,sig,eps,mass,k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor),1.0;atol=1e-14)
        @test b.rho_liquid_mol_m3 > 1.01b.rho_vapor_mol_m3
        l = evaluate_state(T,b.P_Pa,x,m,sig,eps,mass,k,"liquid")
        v = evaluate_state(T,b.P_Pa,b.y_vapor,m,sig,eps,mass,k,"vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x)+l.lnphi-log.(b.y_vapor)-v.lnphi)) < 5e-8
    end
    impossible = bubble_point(10000.0,x,m,sig,eps,mass,k)
    @test !impossible.converged
end