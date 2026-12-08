using Test
using GrossPCSAFT

const RG = 8.31446261815324
const SEG = [1.2414, 1.0000, 2.0020, 3.0576]
const SIG = [3.2992, 3.7039, 3.6184, 3.7983]
const ENE = [89.223, 150.030, 208.110, 236.770]
const MASS = [28.0134, 16.0425, 44.0956, 86.1754]

@testset "Public homogeneous reference" begin
    # Component indices, temperature, pressure in bar, x1, kij,
    # molar density, Z, Ares, Hres and equal-density Sres.
    cases = [
        (1,1,298.15,10,1.0,0.0,404.64,0.9969,-7.9182,-68.22,-0.1768),
        (1,1,298.15,100,1.0,0.0,4062.73,0.9929,-50.5755,-608.18,-1.8113),
        (2,2,298.15,10,1.0,0.0,411.07,0.9813,-46.8815,-163.74,-0.2367),
        (2,2,298.15,100,1.0,0.0,4815.90,0.8376,-478.8895,-1693.05,-2.7223),
        (3,3,423.15,10,1.0,0.0,301.06,0.9441,-199.8159,-615.21,-0.5170),
        (3,3,423.15,100,1.0,0.0,5864.61,0.4847,-2836.5004,-8681.56,-9.5284),
        (4,4,548.15,10,1.0,0.0,243.31,0.9018,-462.6493,-1444.48,-0.9745),
        (4,4,548.15,100,1.0,0.0,4475.52,0.4903,-5208.2323,-17111.90,-17.4778),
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

    for row in cases
        i,j,T,bar,x1,k,rho,Z,A,H,S = row
        ids = i == j ? [i] : [i,j]
        x = i == j ? [1.0] : [x1,1.0-x1]
        kij = i == j ? zeros(1,1) : [0.0 k; k 0.0]
        state = evaluate_state(T, bar*1e5, x, SEG[ids], SIG[ids],
                               ENE[ids], MASS[ids], kij, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=6e-4, atol=0.02)
        @test isapprox(state.Z, Z; atol=5e-4)
        @test isapprox(state.Ares_J_mol, A; rtol=1e-3, atol=0.03)
        @test isapprox(state.Hres_J_mol, H; rtol=1e-3, atol=0.15)
        @test isapprox(state.Sres_J_mol_K, S; rtol=1e-3, atol=0.002)

        fixed = evaluate_pressure(T, state.rho_mol_m3, x, SEG[ids],
                                  SIG[ids], ENE[ids], kij)
        @test isapprox(fixed.P_Pa, bar*1e5; rtol=1e-9)
        @test isapprox(fixed.Ares_J_mol, state.Ares_J_mol; rtol=1e-10)
        @test isapprox(sum(x .* state.lnphi)*RG*T,
                       state.Gres_J_mol; atol=1e-8)
        @test isapprox(state.Hres_J_mol-T*state.Sres_TP_J_mol_K,
                       state.Gres_J_mol; atol=1e-8)
    end
end

@testset "Independent derivative and symmetry checks" begin
    T = 330.0
    rho = 1800.0
    x = [0.37,0.63]
    m = [1.18,2.17]
    s = [3.45,3.78]
    e = [146.0,208.0]
    k = [0.0 0.017; 0.017 0.0]

    p = evaluate_pressure(T,rho,x,m,s,e,k)
    h = 1e-4*rho
    plus = evaluate_pressure(T,rho+h,x,m,s,e,k)
    minus = evaluate_pressure(T,rho-h,x,m,s,e,k)
    zfd = 1.0+rho*(plus.Ares_J_mol-minus.Ares_J_mol)/(2*h*RG*T)
    @test isapprox(p.Z,zfd; rtol=1e-7)
    @test isapprox(p.dP_drho_J_mol,(plus.P_Pa-minus.P_Pa)/(2*h); rtol=1e-7)

    rev = evaluate_pressure(T,rho,reverse(x),reverse(m),
                            reverse(s),reverse(e),k)
    @test isapprox(p.P_Pa,rev.P_Pa; rtol=1e-12)

    dilute = evaluate_pressure(T,1e-7,x,m,s,e,k)
    @test abs(dilute.Z-1.0) < 1e-8
    @test abs(dilute.Ares_J_mol) < 1e-5

    state = evaluate_state(T,p.P_Pa,x,m,s,e,[20.0,45.0],k,"vapor")
    dt = 0.002
    ap = evaluate_pressure(T+dt,state.rho_mol_m3,x,m,s,e,k).Ares_J_mol
    am = evaluate_pressure(T-dt,state.rho_mol_m3,x,m,s,e,k).Ares_J_mol
    @test isapprox(state.Sres_J_mol_K,-(ap-am)/(2*dt); atol=2e-6)
end

@testset "Binary coexistence" begin
    ids = [3,4]
    x = [0.4,0.6]
    T = 320.0
    k = zeros(2,2)
    m,s,e,mw = SEG[ids],SIG[ids],ENE[ids],MASS[ids]
    bubble = bubble_point(T,x,m,s,e,mw,k)
    @test bubble.converged
    if bubble.converged
        y = bubble.y_vapor
        @test isapprox(sum(y),1.0; atol=1e-14)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        @test y[1] > x[1]
        l = evaluate_state(T,bubble.P_Pa,x,m,s,e,mw,k,"liquid")
        v = evaluate_state(T,bubble.P_Pa,y,m,s,e,mw,k,"vapor")
        @test maximum(abs.(log.(x) .+ l.lnphi .- log.(y) .- v.lnphi)) < 1e-7
        @test isapprox(l.rho_mol_m3,bubble.rho_liquid_mol_m3; rtol=1e-7)
        @test isapprox(v.rho_mol_m3,bubble.rho_vapor_mol_m3; rtol=1e-7)
    end
end

@testset "Input validation" begin
    @test_throws ArgumentError evaluate_pressure(
        -1.0,100.0,[1.0],[1.0],[3.7],[150.0],zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(
        300.0,100.0,[0.7,0.4],[1.0,2.0],[3.7,3.8],
        [150.0,210.0],zeros(2,2))
    @test_throws ArgumentError evaluate_pressure(
        300.0,100.0,[1.0],[1.0],[3.7],[150.0],zeros(2,2))
    @test_throws ArgumentError evaluate_pressure(
        300.0,100.0,[0.5,0.5],[1.0,2.0],[3.7,3.8],
        [150.0,210.0],[0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(
        300.0,0.0,[1.0],[1.0],[3.7],[150.0],[16.0],zeros(1,1),"stable")
    @test_throws ArgumentError evaluate_state(
        300.0,1e5,[1.0],[1.0],[3.7],[150.0],[16.0],zeros(1,1),"unknown")
end