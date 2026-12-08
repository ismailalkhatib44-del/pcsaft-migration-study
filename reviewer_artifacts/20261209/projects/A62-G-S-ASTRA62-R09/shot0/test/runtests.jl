using Test
using GrossPCSAFT

const RG = 8.31446261815324

# Explicit non-associating parameters from the supplied fixtures.
const nitrogen = (1.2414, 3.2992, 89.223, 28.0134)
const methane = (1.0000, 3.7039, 150.030, 16.0425)
const propane = (2.0020, 3.6184, 208.110, 44.0956)
const hexane = (3.0576, 3.7983, 236.770, 86.1754)

function parameters(components)
    return ntuple(j -> [c[j] for c in components], 4)
end

@testset "Public homogeneous states" begin
    # T, P, composition, parameter tuples, kij, rho, Z, A, H, S.
    rows = [
        (298.15, 1.0e6, [1.0], (nitrogen,), 0.0,
         404.64, 0.9969, -7.9182, -68.22, -0.1768),
        (298.15, 1.0e7, [1.0], (nitrogen,), 0.0,
         4062.73, 0.9929, -50.5755, -608.18, -1.8113),
        (298.15, 1.0e6, [1.0], (methane,), 0.0,
         411.07, 0.9813, -46.8815, -163.74, -0.2367),
        (298.15, 1.0e7, [1.0], (methane,), 0.0,
         4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
        (423.15, 1.0e6, [1.0], (propane,), 0.0,
         301.06, 0.9441, -199.8159, -615.21, -0.5170),
        (423.15, 1.0e7, [1.0], (propane,), 0.0,
         5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
        (548.15, 1.0e6, [1.0], (hexane,), 0.0,
         243.31, 0.9018, -462.6493, -1444.48, -0.9745),
        (548.15, 1.0e7, [1.0], (hexane,), 0.0,
         4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
        (298.15, 2.0e6, [0.50,0.50], (nitrogen,methane), 0.030,
         822.09, 0.9814, -47.8709, -216.35, -0.4103),
        (298.15, 8.0e6, [0.25,0.75], (nitrogen,methane), 0.030,
         3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
        (298.15, 8.0e6, [0.50,0.50], (nitrogen,methane), 0.030,
         3431.49, 0.9405, -177.2957, -837.18, -1.7182),
        (298.15, 8.0e6, [0.75,0.25], (nitrogen,methane), 0.030,
         3333.73, 0.9680, -103.8937, -651.16, -1.5698),
        (423.15, 2.0e6, [0.50,0.50], (methane,propane), 0.0,
         596.37, 0.9532, -169.1060, -580.44, -0.5830),
        (423.15, 8.0e6, [0.25,0.75], (methane,propane), 0.0,
         3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
        (423.15, 8.0e6, [0.50,0.50], (methane,propane), 0.0,
         2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
        (423.15, 8.0e6, [0.75,0.25], (methane,propane), 0.0,
         2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
        (548.15, 2.0e6, [0.50,0.50], (propane,hexane), 0.0,
         491.64, 0.8926, -512.7661, -1676.75, -1.2304),
        (548.15, 8.0e6, [0.25,0.75], (propane,hexane), 0.0,
         3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
        (548.15, 8.0e6, [0.50,0.50], (propane,hexane), 0.0,
         2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
        (548.15, 8.0e6, [0.75,0.25], (propane,hexane), 0.0,
         2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
    ]

    for (T,p,x,components,k,rho,z,a,h,s) in rows
        m, sig, e, mass = parameters(components)
        K = length(x) == 1 ? zeros(1,1) : [0.0 k; k 0.0]
        state = evaluate_state(T,p,x,m,sig,e,mass,K,"stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=3.0e-4, atol=0.02)
        @test isapprox(state.Z, z; atol=2.0e-4)
        @test isapprox(state.Ares_J_mol, a; rtol=5.0e-4, atol=0.03)
        @test isapprox(state.Hres_J_mol, h; rtol=5.0e-4, atol=0.08)
        @test isapprox(state.Sres_J_mol_K, s; rtol=5.0e-4, atol=0.001)
        fixed = evaluate_pressure(T,state.rho_mol_m3,x,m,sig,e,K)
        @test isapprox(fixed.P_Pa,p; rtol=1.0e-10)
        @test isapprox(fixed.Ares_J_mol,state.Ares_J_mol; rtol=1.0e-11)
        @test isapprox(sum(x .* state.lnphi)*RG*T,
                       state.Gres_J_mol; rtol=1.0e-11, atol=1.0e-9)
        @test isapprox(state.Hres_J_mol-T*state.Sres_TP_J_mol_K,
                       state.Gres_J_mol; rtol=1.0e-11, atol=1.0e-9)
    end
end

@testset "Helmholtz derivatives and permutation invariance" begin
    T, p = 330.0, 4.2e6
    x = [0.35,0.65]
    m, sig, e, mass = parameters((methane,propane))
    K = [0.0 0.017; 0.017 0.0]
    st = evaluate_state(T,p,x,m,sig,e,mass,K,"stable")
    rho = st.rho_mol_m3
    energy(temp,density,comp) =
        evaluate_pressure(temp,density,comp,m,sig,e,K).Ares_J_mol
    dr = 1.0e-5*rho
    dT = 1.0e-3
    dx = 1.0e-5
    ar = (energy(T,rho+dr,x)-energy(T,rho-dr,x))/(2.0*dr)
    at = (energy(T+dT,rho,x)-energy(T-dT,rho,x))/(2.0*dT)
    ax = (energy(T,rho,x+[dx,-dx])-energy(T,rho,x-[dx,-dx]))/(2.0*dx)
    @test isapprox(1.0+rho*ar/(RG*T),st.Z; rtol=1.0e-7)
    @test isapprox(-at,st.Sres_J_mol_K; rtol=1.0e-7)
    @test isapprox(ax/(RG*T),st.lnphi[1]-st.lnphi[2]; rtol=1.0e-7)
    rev = evaluate_state(T,p,reverse(x),reverse(m),reverse(sig),reverse(e),
                         reverse(mass),K,"stable")
    @test isapprox(rev.rho_mol_m3,rho; rtol=1.0e-11)
    @test isapprox(rev.lnphi,reverse(st.lnphi); rtol=1.0e-10)
end

@testset "Phase roots and limiting behavior" begin
    m, sig, e, mass = parameters((methane,))
    K = zeros(1,1)
    x = [1.0]
    v = evaluate_state(150.0,1.0e6,x,m,sig,e,mass,K,"vapor")
    l = evaluate_state(150.0,1.0e6,x,m,sig,e,mass,K,"liquid")
    s = evaluate_state(150.0,1.0e6,x,m,sig,e,mass,K,"stable")
    @test l.rho_mol_m3 > v.rho_mol_m3
    @test l.dP_drho_J_mol > 0.0
    @test v.dP_drho_J_mol > 0.0
    @test isapprox(s.Gres_J_mol,min(l.Gres_J_mol,v.Gres_J_mol); atol=1.0e-8)
    zero = evaluate_pressure(300.0,0.0,x,m,sig,e,K)
    @test zero.Z == 1.0
    @test zero.P_Pa == 0.0
    @test zero.Ares_J_mol == 0.0
end

@testset "Binary bubble fugacity closure" begin
    m, sig, e, mass = parameters((propane,hexane))
    K = zeros(2,2)
    x = [0.5,0.5]
    T = 300.0
    b = bubble_point(T,x,m,sig,e,mass,K)
    @test b.converged
    @test b.P_Pa > 0.0
    @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
    @test isapprox(sum(b.y_vapor),1.0; atol=1.0e-14)
    @test b.y_vapor[1] > x[1]
    l = evaluate_state(T,b.P_Pa,x,m,sig,e,mass,K,"liquid")
    v = evaluate_state(T,b.P_Pa,b.y_vapor,m,sig,e,mass,K,"vapor")
    @test isapprox(l.rho_mol_m3,b.rho_liquid_mol_m3; rtol=1.0e-7)
    @test isapprox(v.rho_mol_m3,b.rho_vapor_mol_m3; rtol=1.0e-7)
    @test maximum(abs.(log.(x) .+ l.lnphi .-
                       log.(b.y_vapor) .- v.lnphi)) < 1.0e-7
end

@testset "Input validation" begin
    m, sig, e, mass = parameters((methane,propane))
    K = zeros(2,2)
    x = [0.5,0.5]
    @test_throws ArgumentError evaluate_pressure(-1.0,100.0,x,m,sig,e,K)
    @test_throws ArgumentError evaluate_pressure(300.0,-1.0,x,m,sig,e,K)
    @test_throws ArgumentError evaluate_pressure(300.0,100.0,[0.4,0.4],m,sig,e,K)
    @test_throws ArgumentError evaluate_pressure(300.0,100.0,[-0.1,1.1],m,sig,e,K)
    @test_throws DimensionMismatch evaluate_pressure(300.0,100.0,x,m,sig,e,zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(300.0,100.0,x,m,sig,e,[0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(300.0,0.0,x,m,sig,e,mass,K,"stable")
    @test_throws ArgumentError evaluate_state(300.0,1.0e5,x,m,sig,e,mass,K,"unknown")
end