using Test
using TitanPCSAFT

const m = [1.2414,1.0]
const s = [3.2992,3.7039]
const e = [89.223,150.030]
const M = [28.0134,16.0425]
const K = [0.0 0.03;0.03 0.0]
const x = [0.25,0.75]
const Rg = TitanPCSAFT.R

@testset "thermodynamic identities and dimensions" begin
    T,P = 298.15,8e6
    r = evaluate_state(T,P,x,m,s,e,M,K,"stable")
    @test r.converged
    @test isapprox(P,r.rho_mol_m3*Rg*T*r.Z;rtol=1e-8)
    p = evaluate_pressure(T,r.rho_mol_m3,x,m,s,e,K)
    @test isapprox(p.P_Pa,P;rtol=1e-8)
    @test isapprox(r.Hres_J_mol-T*r.Sres_J_mol_K,
                   r.Ares_J_mol+Rg*T*(r.Z-1);rtol=1e-10)
    @test isapprox(r.Hres_J_mol-T*r.Sres_PT_J_mol_K,
                   r.Gres_PT_J_mol;rtol=1e-10)
    @test isapprox(sum(x .* r.lnphi)*Rg*T,r.Gres_PT_J_mol;rtol=1e-10)
    h = 1e-4*r.rho_mol_m3
    am = evaluate_pressure(T,r.rho_mol_m3-h,x,m,s,e,K).Ares_J_mol
    ap = evaluate_pressure(T,r.rho_mol_m3+h,x,m,s,e,K).Ares_J_mol
    @test isapprox(r.rho_mol_m3*(ap-am)/(2h*Rg*T),r.Z-1;rtol=2e-6)
    rev = [2,1]
    v = evaluate_state(T,P,x[rev],m[rev],s[rev],e[rev],M[rev],K[rev,rev],"stable")
    @test v.converged
    @test isapprox(v.rho_mol_m3,r.rho_mol_m3;rtol=1e-10)
    @test isapprox(v.lnphi[rev],r.lnphi;rtol=1e-9)
    @test_throws ArgumentError evaluate_state(0.,P,x,m,s,e,M,K,"stable")
    @test_throws ArgumentError evaluate_pressure(T,100.,[0.2,0.2],m,s,e,K)
    @test_throws ArgumentError evaluate_state(T,P,x,m,s,e,M,[0.0 0.1;0.0 0.0],"stable")
end

@testset "source correlations and database scope" begin
    db = read_database_pcsaft((;))
    @test length(db.compdatabase)==2
    @test length(db.compdatabase_interac)==1
    @test cp0_idealgas_joback((species=["N2"],T_K=77.)).Cp0_idealgas==16.8
    @test cp0_idealgas_joback((species=["CH4"],T_K=100.)).Cp0_idealgas==44.0
    @test cp0_idealgas_joback((species=["C2H6"],T_K=100.)).Cp0_idealgas==4.60
    @test isapprox(cp_solid((species=["C6H6"],T_K=100.)).Cpsolid,12.05*4.184)
    @test isapprox(cp_solid((species=["HCN"],T_K=266.57)).Cpsolid,16.92*4.184)
    @test_throws ArgumentError cp_solid((species=["CH3CN"],T_K=236.))
    @test_throws ArgumentError extract_species_prop((species=["C2H6"],))
    @test extract_species_prop((species=["C2H6"],database="cordier2021")).converged
    @test intext_linear((x=[0.,1.],y=[1.,3.],x0=1.)).y0==3.
    @test intext_linear((x=[0.,1.],y=[1.,3.],x0=2.)).extrapolated
    @test resol_sys2x2((A=[1. 2.;2. 4.],B=[1.,2.])).converged==false
end

@testset "source inverse state and phase roots" begin
    q = (species=["N2","CH4"],x=[0.2,0.8],T_K=90.,P_Pa=1.5e5,phase="liquid")
    l = Zandmu_pcsaft_PT(q)
    v = Zandmu_pcsaft_PT(merge(q,(phase="vapor",)))
    @test l.converged && v.converged
    @test l.rho > v.rho
    inv = pcsaft_Prho(merge(q,(rho_kg_m3=l.rho,)))
    @test inv.converged
    @test isapprox(inv.T,90.;rtol=1e-6)
end

@testset "binary fugacity equality" begin
    b = bubble_point(110.,[0.2,0.8],m,s,e,M,K)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor),1.;atol=1e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(110.,b.P_Pa,[0.2,0.8],m,s,e,M,K,"liquid")
        v = evaluate_state(110.,b.P_Pa,b.y_vapor,m,s,e,M,K,"vapor")
        @test maximum(abs.(log.([0.2,0.8])+l.lnphi-log.(b.y_vapor)-v.lnphi)) < 1e-7
    end
end