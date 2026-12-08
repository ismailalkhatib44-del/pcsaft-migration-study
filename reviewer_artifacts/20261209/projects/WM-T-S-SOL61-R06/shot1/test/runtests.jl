using Test
using TitanPCSAFT

@testset "Parameterized EOS and thermodynamic identities" begin
    m = [1.2414,1.0]
    sigma = [3.2992,3.7039]
    epsilon = [89.223,150.03]
    mass = [28.0134,16.0425]
    k = [0.0 0.03; 0.03 0.0]
    x = [0.2,0.8]
    s = evaluate_state(298.15,2e6,x,m,sigma,epsilon,mass,k,"stable")
    @test s.converged
    p = evaluate_pressure(298.15,s.rho_mol_m3,x,m,sigma,epsilon,k)
    @test isapprox(p.P_Pa,2e6; rtol=2e-8)
    @test isapprox(p.Ares_J_mol,s.Ares_J_mol; rtol=1e-11)
    @test s.Sres_J_mol_K == s.Sres_VT_J_mol_K
    @test isapprox(s.Sres_PT_J_mol_K-s.Sres_VT_J_mol_K,
                   TitanPCSAFT.R*log(s.Z); atol=1e-12)
    @test isapprox(s.Hres_J_mol-298.15*s.Sres_PT_J_mol_K,
                   s.Gres_J_mol; atol=1e-8)
    @test isapprox(s.Hres_J_mol-298.15*s.Sres_J_mol_K,
                   s.Ares_J_mol+TitanPCSAFT.R*298.15*(s.Z-1); atol=1e-8)
    @test isapprox(sum(x .* s.lnphi)*TitanPCSAFT.R*298.15,
                   s.Gres_J_mol; atol=1e-8)
    dilute = evaluate_pressure(300.0,1e-5,[1.0],[1.0],[3.7039],[150.03],zeros(1,1))
    @test abs(dilute.Z-1) < 1e-7

    # Independent numerical verification of the Helmholtz density derivative.
    c = s.rho_mol_m3
    dc = c*1e-5
    aplus = evaluate_pressure(298.15,c+dc,x,m,sigma,epsilon,k).Ares_J_mol
    aminus = evaluate_pressure(298.15,c-dc,x,m,sigma,epsilon,k).Ares_J_mol
    @test isapprox(1+c*(aplus-aminus)/(2*dc*TitanPCSAFT.R*298.15),
                   s.Z; rtol=1e-7, atol=1e-8)

    # Entropy is minus the temperature derivative of dimensional residual
    # Helmholtz energy at fixed molar density, independently of PT inversion.
    dt = 298.15*1e-5
    atplus = evaluate_pressure(298.15+dt,c,x,m,sigma,epsilon,k).Ares_J_mol
    atminus = evaluate_pressure(298.15-dt,c,x,m,sigma,epsilon,k).Ares_J_mol
    @test isapprox(-(atplus-atminus)/(2*dt),s.Sres_J_mol_K;
                   rtol=1e-7, atol=1e-8)

    @test_throws ArgumentError evaluate_state(0.0,1e5,x,m,sigma,epsilon,mass,k,"stable")
    @test_throws ArgumentError evaluate_state(300.0,1e5,[0.2,0.7],m,sigma,epsilon,mass,k,"stable")
    @test_throws ArgumentError evaluate_state(300.0,1e5,x,m,sigma,epsilon,mass,[0.0 0.1; 0.0 0.0],"stable")
end

@testset "Named source interfaces and corrected inverse solver" begin
    q = (species=["N2","CH4"],x=[0.2,0.8],phase="liquid",T_K=90.0,P_Pa=1.5e5)
    r = pcsaft_PT(q)
    fixed = pcsaft_rhoT(merge(q,(rho_kg_m3=r.rho,)))
    @test isapprox(fixed.P,q.P_Pa;rtol=2e-8)
    back = pcsaft_Prho((species=q.species,x=q.x,phase=q.phase,
                       P_Pa=q.P_Pa,rho_kg_m3=r.rho))
    @test isapprox(back.T,q.T_K;rtol=2e-7)
    @test isfinite(alphaV(q).alpha_V)
    @test_throws ArgumentError pcsaft_PT(merge(q,(species=["N2","C2H6"],)))
    db = read_database_pcsaft((;))
    @test length(db.compdatabase) == 2
    @test length(db.compdatabase_interac) == 1
    @test extract_species_prop((species=["N2"],)).species_prop[1].x == -99
end

@testset "Independent correlations and native helpers" begin
    @test cp0_idealgas_joback((species=["N2"],T_K=77.0)).Cp0_idealgas == 16.8
    @test isapprox(cp0_idealgas_joback((species=["CH4"],T_K=90.729)).Cp0_idealgas,43.5)
    @test isapprox(cp0_idealgas_joback((species=["C2H6"],T_K=100.0)).Cp0_idealgas,4.60)
    @test isapprox(cp_solid((species=["C4H10"],T_K=268.14)).Cpsolid,31.46*4.184)
    @test isapprox(cp_solid((species=["CH3CN"],T_K=220.0)).Cpsolid,17.73*4.184)
    @test isapprox(cp_solid((species=["C6H6"],T_K=280.0)).Cpsolid,31.59*4.184)
    @test_throws DomainError cp_solid((species=["HCN"],T_K=10.0))
    for (_, (ts, cps)) in TitanPCSAFT.SOLID_TABLES
        @test length(ts) == length(cps)
        @test all(diff(ts) .> 0)
    end
    @test sum(length(p[1]) for p in values(TitanPCSAFT.SOLID_TABLES)) == 181
    it = intext_linear((x=[1.0,2.0],y=[3.0,5.0],x0=2.0))
    @test it.y0 == 5.0
    @test it.dydx0 == 2.0
    @test resol_sys2x2((A=[2.0 1.0;1.0 3.0],B=[5.0,7.0])).X ≈ [1.6,1.8]
    @test size(univ_cst((;)).a) == (3,7)
    @test isapprox(alkane_correlation((M_g_mol=16.043,)).sigma_i,3.7039)
end

@testset "Binary coexistence" begin
    m, sig, eps, mass = [1.2414,1.0], [3.2992,3.7039], [89.223,150.03], [28.0134,16.0425]
    k = [0.0 0.03;0.03 0.0]
    x = [0.2,0.8]
    b = bubble_point(110.0,x,m,sig,eps,mass,k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor),1.0;atol=1e-12)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        L = evaluate_state(110.0,b.P_Pa,x,m,sig,eps,mass,k,"liquid")
        V = evaluate_state(110.0,b.P_Pa,b.y_vapor,m,sig,eps,mass,k,"vapor")
        @test maximum(abs.(log.(x)+L.lnphi-log.(b.y_vapor)-V.lnphi)) < 1e-7
    end
end