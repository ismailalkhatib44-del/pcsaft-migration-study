using Test
using GrossPCSAFT

const RG = 8.31446261815324

@testset "Public homogeneous states" begin
    m = [1.0]
    s = [3.7039]
    e = [150.03]
    M = [16.0425]
    k = zeros(1,1)
    a = evaluate_state(298.15,1.0e6,[1.0],m,s,e,M,k,"stable")
    @test a.converged
    @test isapprox(a.rho_mol_m3,411.07; atol=0.08)
    @test isapprox(a.Z,0.9813; atol=0.00015)
    @test isapprox(a.Ares_J_mol,-46.8815; atol=0.10)
    @test isapprox(a.Hres_J_mol,-163.74; atol=0.25)
    @test isapprox(a.Sres_J_mol_K,-0.2367; atol=0.001)
    @test isapprox(a.lnphi[1],a.Gres_J_mol/(RG*298.15); atol=1.0e-12)

    x = [0.5,0.5]
    m = [1.2414,1.0]
    s = [3.2992,3.7039]
    e = [89.223,150.03]
    M = [28.0134,16.0425]
    k = [0.0 0.030; 0.030 0.0]
    a = evaluate_state(298.15,8.0e6,x,m,s,e,M,k,"stable")
    @test isapprox(a.rho_mol_m3,3431.49; rtol=0.0003)
    @test isapprox(a.Z,0.9405; atol=0.0002)
    @test isapprox(a.Ares_J_mol,-177.2957; atol=0.25)
    @test isapprox(a.Hres_J_mol,-837.18; atol=0.6)
    @test isapprox(a.Sres_J_mol_K,-1.7182; atol=0.003)
    @test isapprox(sum(x .* a.lnphi),a.Gres_J_mol/(RG*298.15); atol=1.0e-11)
    @test isapprox(a.Gres_J_mol,a.Hres_J_mol-298.15*a.Sres_PT_J_mol_K;
                   atol=1.0e-8)
end

@testset "Thermodynamic derivatives and pressure inversion" begin
    T = 420.0
    rho = 1700.0
    x = [0.37,0.63]
    m = [1.6069,2.0020]
    s = [3.5206,3.6184]
    e = [191.42,208.11]
    M = [30.07,44.0956]
    k = [0.0 0.012; 0.012 0.0]
    q = evaluate_pressure(T,rho,x,m,s,e,k)
    @test q.converged
    h = 1.0e-5
    qp = evaluate_pressure(T,rho*(1+h),x,m,s,e,k)
    qm = evaluate_pressure(T,rho*(1-h),x,m,s,e,k)
    @test isapprox((qp.Ares_J_mol-qm.Ares_J_mol)/(2*h*RG*T),
                   q.Z-1.0; rtol=1.0e-7)
    @test isapprox((qp.P_Pa-qm.P_Pa)/(2*h*rho),
                   q.dP_drho_J_mol; rtol=1.0e-7)

    a = evaluate_state(T,q.P_Pa,x,m,s,e,M,k,"stable")
    @test isapprox(a.rho_mol_m3,rho; rtol=1.0e-9)
    @test isapprox(a.Ares_J_mol,q.Ares_J_mol; rtol=1.0e-9)
    tp = evaluate_pressure(T*(1+h),rho,x,m,s,e,k)
    tm = evaluate_pressure(T*(1-h),rho,x,m,s,e,k)
    @test isapprox(-(tp.Ares_J_mol-tm.Ares_J_mol)/(2*h*T),
                   a.Sres_J_mol_K; rtol=1.0e-7)

    xp = [x[1]+h,x[2]-h]
    xm = [x[1]-h,x[2]+h]
    ap = evaluate_pressure(T,rho,xp,m,s,e,k)
    am = evaluate_pressure(T,rho,xm,m,s,e,k)
    @test isapprox((ap.Ares_J_mol-am.Ares_J_mol)/(2*h*RG*T),
                   a.lnphi[1]-a.lnphi[2]; atol=1.0e-8)
end

@testset "Binary coexistence" begin
    T = 300.0
    x = [0.5,0.5]
    m = [2.0020,3.0576]
    s = [3.6184,3.7983]
    e = [208.110,236.770]
    M = [44.0956,86.1754]
    k = zeros(2,2)
    b = bubble_point(T,x,m,s,e,M,k)
    @test b.converged
    if b.converged
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
        @test isapprox(sum(b.y_vapor),1.0; atol=1.0e-14)
        @test b.y_vapor[1] > x[1]
        l = evaluate_state(T,b.P_Pa,x,m,s,e,M,k,"liquid")
        v = evaluate_state(T,b.P_Pa,b.y_vapor,m,s,e,M,k,"vapor")
        @test isapprox(l.rho_mol_m3,b.rho_liquid_mol_m3; rtol=1.0e-8)
        @test isapprox(v.rho_mol_m3,b.rho_vapor_mol_m3; rtol=1.0e-8)
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                           log.(b.y_vapor) .- v.lnphi)) < 1.0e-7
    end
    endpoint = bubble_point(T,[1.0,0.0],m,s,e,M,k)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0,0.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end

@testset "Input validation" begin
    k = zeros(1,1)
    @test_throws ArgumentError evaluate_pressure(
        -1.0,100.0,[1.0],[1.0],[3.7],[150.0],k)
    @test_throws ArgumentError evaluate_pressure(
        300.0,100.0,[0.9],[1.0],[3.7],[150.0],k)
    @test_throws DimensionMismatch evaluate_pressure(
        300.0,100.0,[1.0],[1.0,2.0],[3.7],[150.0],k)
    @test_throws ArgumentError evaluate_state(
        300.0,0.0,[1.0],[1.0],[3.7],[150.0],[16.0],k,"stable")
    @test_throws ArgumentError evaluate_pressure(
        300.0,100.0,[0.4,0.6],[1.0,2.0],[3.7,3.5],
        [150.0,210.0],[0.0 0.1; 0.2 0.0])
end