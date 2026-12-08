using Test
using TitanPCSAFT

const Rtest = TitanPCSAFT.R
x = [0.3,0.7]
m = [1.2414,1.0]
s = [3.2992,3.7039]
e = [89.223,150.030]
mw = [28.0134,16.0425]
k = [0.0 0.03;0.03 0.0]

@testset "packing-boundary pressure slope regression" begin
    M = TitanPCSAFT.model(x,m,s,e,mw./1000,k)
    scale = TitanPCSAFT.packing_scale(298.15,M)
    n = TitanPCSAFT.ETA_MAX*(1-1e-10)/scale
    @test n*(1+1e-5)*scale > TitanPCSAFT.ETA_MAX
    @test isfinite(TitanPCSAFT.pressure_slope(298.15,n,M))
    roots = TitanPCSAFT.density_roots(298.15,2e6,M)
    @test !isempty(roots)
    @test all(isfinite,roots)
end

@testset "thermodynamic identities" begin
    z = evaluate_state(298.15,2e6,x,m,s,e,mw,k,"stable")
    @test z.converged
    p = evaluate_pressure(298.15,z.rho_mol_m3,x,m,s,e,k)
    @test p.converged
    @test isapprox(p.P_Pa,2e6;rtol=2e-7)
    @test isapprox(p.Ares_J_mol,z.Ares_J_mol;rtol=1e-10)
    gres = z.Ares_J_mol+Rtest*298.15*(z.Z-1-log(z.Z))
    @test isapprox(z.Sres_PT_J_mol_K,(z.Hres_J_mol-gres)/298.15;atol=1e-10)
    @test isapprox(z.Sres_J_mol_K,
                   (z.Hres_J_mol-z.Ares_J_mol)/298.15-Rtest*(z.Z-1);atol=1e-10)
    @test z.Sres_J_mol_K == z.Sres_rhoT_J_mol_K
    @test isapprox(z.Sres_PT_J_mol_K-z.Sres_J_mol_K,
                   Rtest*log(z.Z);atol=1e-10)
    @test isapprox(sum(x.*z.lnphi),gres/(Rtest*298.15);atol=1e-10)
    h = z.rho_mol_m3*1e-5
    al = evaluate_pressure(298.15,z.rho_mol_m3-h,x,m,s,e,k).Ares_J_mol
    ah = evaluate_pressure(298.15,z.rho_mol_m3+h,x,m,s,e,k).Ares_J_mol
    @test isapprox(z.Z-1,z.rho_mol_m3*(ah-al)/(2h*Rtest*298.15);rtol=1e-6,atol=1e-9)
    ht = 298.15e-5
    am = evaluate_pressure(298.15-ht,z.rho_mol_m3,x,m,s,e,k).Ares_J_mol/(Rtest*(298.15-ht))
    ap = evaluate_pressure(298.15+ht,z.rho_mol_m3,x,m,s,e,k).Ares_J_mol/(Rtest*(298.15+ht))
    @test isapprox(z.Hres_J_mol/(Rtest*298.15),
                   -298.15*(ap-am)/(2ht)+z.Z-1;rtol=1e-6,atol=1e-8)
    @test isapprox(z.Sres_J_mol_K/Rtest,
                   -298.15*(ap-am)/(2ht)-z.Ares_J_mol/(Rtest*298.15);
                   rtol=1e-6,atol=1e-8)
    p0 = evaluate_pressure(300.0,1e-5,x,m,s,e,k)
    @test abs(p0.Z-1) < 1e-7
    rev = evaluate_state(298.15,2e6,reverse(x),reverse(m),reverse(s),
                         reverse(e),reverse(mw),k,"stable")
    @test rev.converged
    @test isapprox(rev.rho_mol_m3,z.rho_mol_m3;rtol=1e-9)
    @test isapprox(reverse(rev.lnphi),z.lnphi;rtol=1e-8,atol=1e-9)
end

@testset "source database and correlations" begin
    db = read_database_pcsaft((;))
    @test length(db.compdatabase)==2
    @test length(db.compdatabase_interac)==1
    @test db.compdatabase[1].assoflag==0
    @test extract_species_prop((species=["CH4"],)).species_prop[1].x==-99
    @test cp0_idealgas_joback((species=["N2"],T_K=77.0)).Cp0_idealgas==16.8
    @test isapprox(cp0_idealgas_joback((species=["CH4"],T_K=90.729)).Cp0_idealgas,43.5)
    @test isapprox(cp0_idealgas_joback((species=["C2H6"],T_K=100.0)).Cp0_idealgas,4.60)
    @test isapprox(cp_solid((species=["C4H10"],T_K=268.14)).Cpsolid,31.46*4.184)
    @test isapprox(cp_solid((species=["C6H6"],T_K=13.0)).Cpsolid,0.685*4.184)
    @test isapprox(cp_solid((species=["CH3CN"],T_K=220.0)).Cpsolid,17.73*4.184)
    @test isapprox(cp_solid((species=["HCN"],T_K=266.57)).Cpsolid,16.920*4.184)
    interp = intext_linear((x=[1.0,2.0],y=[3.0,5.0],x0=2.0))
    @test interp.y0==5.0
    @test interp.dydx0==2.0
    @test resol_sys2x2((A=[1.0 0.0;0.0 2.0],B=[3.0,4.0])).X==[3.0,2.0]
    @test !resol_sys2x2((A=ones(2,2),B=ones(2))).converged
    @test !association_terms((species=["N2"],)).converged
    ap = alkane_parameters((molar_mass_g_mol=1e10,))
    @test isapprox(ap.segdiam,4.072;atol=1e-7)
    @test isapprox(ap.m_over_M,0.02434;atol=1e-9)
end

@testset "source phase and inverse interfaces" begin
    q = (species=["N2","CH4"],x=[0.2,0.8],phase="liquid",
         T_K=90.0,P_Pa=1.5e5)
    l = pcsaft_PT(q)
    v = pcsaft_PT(merge(q,(phase="vapor",)))
    @test l.converged && v.converged
    @test l.rho > v.rho
    f = pcsaft_rhoT(merge(q,(rho_kg_m3=l.rho,)))
    @test f.converged
    @test isapprox(f.P,q.P_Pa;rtol=1e-7)
    inv = pcsaft_Prho((species=q.species,x=q.x,phase=q.phase,
                      P_Pa=q.P_Pa,rho_kg_m3=l.rho))
    @test inv.converged
    @test isapprox(inv.T,90.0;rtol=1e-6)
    @test alphaV(q).converged
end

@testset "invalid input" begin
    @test_throws ArgumentError evaluate_pressure(0.0,10.0,x,m,s,e,k)
    @test_throws ArgumentError evaluate_pressure(300.0,-1.0,x,m,s,e,k)
    @test_throws ArgumentError evaluate_pressure(300.0,10.0,[0.2,0.2],m,s,e,k)
    @test_throws ArgumentError evaluate_pressure(300.0,10.0,[-0.1,1.1],m,s,e,k)
    @test_throws ArgumentError evaluate_pressure(300.0,10.0,x,m,s,e,[0.0 0.1;0.0 0.0])
    @test_throws ArgumentError evaluate_state(300.0,0.0,x,m,s,e,mw,k,"stable")
    @test_throws ArgumentError pcsaft_PT((species=["N2","C2H6"],x=[0.2,0.8],
                                         phase="liquid",T_K=90.0,P_Pa=1.5e5))
    @test_throws DomainError cp_solid((species=["HCN"],T_K=10.0))
end