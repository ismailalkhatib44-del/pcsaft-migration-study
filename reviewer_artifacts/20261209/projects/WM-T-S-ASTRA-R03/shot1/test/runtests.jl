using Test
using TitanPCSAFT

const m = [1.2414,1.0]
const sig = [3.2992,3.7039]
const e = [89.223,150.030]
const M = [28.0134,16.0425]
const k = [0.0 0.03;0.03 0.0]

@testset "parameterized EOS and thermodynamic identities" begin
    x = [0.3,0.7]
    T,P = 298.15,2e6
    st = evaluate_state(T,P,x,m,sig,e,M,k,"stable")
    @test st.converged
    pp = evaluate_pressure(T,st.rho_mol_m3,x,m,sig,e,k)
    @test pp.converged
    @test isapprox(pp.P_Pa,P;rtol=1e-8)
    @test isapprox(st.rho_kg_m3,st.rho_mol_m3*sum(x.*M)/1000;rtol=1e-12)
    @test isapprox(sum(x.*st.lnphi),
                   st.Ares_J_mol/(TitanPCSAFT.R*T)+st.Z-1-log(st.Z);atol=2e-12)
    @test isapprox(st.Hres_J_mol-T*st.Sres_PT_J_mol_K,
                   TitanPCSAFT.R*T*sum(x.*st.lnphi);atol=2e-8)
    @test isapprox(st.Sres_PT_J_mol_K-st.Sres_J_mol_K,
                   TitanPCSAFT.R*log(st.Z);atol=2e-12)
    @test isapprox(st.Hres_J_mol-T*st.Sres_J_mol_K,
                   st.Ares_J_mol+TitanPCSAFT.R*T*(st.Z-1);atol=2e-8)
    # Independent fixed-density derivative of dimensional Helmholtz energy.
    dt = T*1e-4
    tminus = evaluate_pressure(T-dt,st.rho_mol_m3,x,m,sig,e,k)
    tplus = evaluate_pressure(T+dt,st.rho_mol_m3,x,m,sig,e,k)
    sfromA = -(tplus.Ares_J_mol-tminus.Ares_J_mol)/(2dt)
    @test isapprox(st.Sres_J_mol_K,sfromA;rtol=2e-7,atol=2e-8)
    h = 1e-4
    pminus = evaluate_pressure(T,st.rho_mol_m3*(1-h),x,m,sig,e,k)
    pplus = evaluate_pressure(T,st.rho_mol_m3*(1+h),x,m,sig,e,k)
    zfromA = 1+(pplus.Ares_J_mol-pminus.Ares_J_mol)/(2h*TitanPCSAFT.R*T)
    @test isapprox(st.Z,zfromA;rtol=2e-7,atol=2e-8)
    rev = evaluate_state(T,P,reverse(x),reverse(m),reverse(sig),reverse(e),
                         reverse(M),k[[2,1],[2,1]],"stable")
    @test rev.converged
    @test isapprox(rev.rho_mol_m3,st.rho_mol_m3;rtol=1e-10)
    @test isapprox(reverse(rev.lnphi),st.lnphi;atol=1e-10)
    dilute = evaluate_pressure(300.0,1e-6,x,m,sig,e,k)
    @test abs(dilute.Z-1) < 1e-8
end

@testset "source wrappers and data" begin
    q = (species=["N2","CH4"],x=[0.2,0.8],phase="liquid",T_K=90.0,P_Pa=150000.0)
    st = Zandmu_pcsaft_PT(q)
    @test st.converged
    rt = pcsaft_rhoT(merge(q,(rho_kg_m3=st.rho,)))
    @test isapprox(rt.P,q.P_Pa;rtol=1e-8)
    inv = pcsaft_Prho(merge(q,(rho_kg_m3=st.rho,)))
    @test inv.converged
    @test isapprox(inv.T,q.T_K;rtol=1e-7)
    @test alphaV(q).converged
    @test cpcv_ssound(q).converged
    corrected = pcsaft_PT(q)
    @test isapprox(corrected.Sres_PT_J_mol_K-corrected.Sres_J_mol_K,
                   TitanPCSAFT.R*log(corrected.Z);atol=2e-11)
    props = extract_species_prop((species=["CH4","N2"],)).species_prop
    @test props[1].segdiam == 3.7039
    @test props[2].x == -99
    @test length(read_database_pcsaft((;)).compdatabase) == 2
    @test_throws ArgumentError extract_species_prop((species=["C2H6"],))
end

@testset "source correlations and interpolation" begin
    @test cp0_idealgas_joback((species=["N2"],T_K=90.0)).Cp0_idealgas == 16.8
    @test isapprox(cp0_idealgas_joback((species=["CH4"],T_K=90.729)).Cp0_idealgas,43.5)
    @test isapprox(cp0_idealgas_joback((species=["C2H6"],T_K=100.0)).Cp0_idealgas,4.60)
    @test isapprox(cp_solid((species=["C4H10"],T_K=268.14)).Cpsolid,31.46*4.184)
    @test isapprox(cp_solid((species=["C6H6"],T_K=100.0)).Cpsolid,12.050*4.184)
    @test isapprox(cp_solid((species=["CH3CN"],T_K=220.0)).Cpsolid,17.73*4.184)
    @test isapprox(cp_solid((species=["HCN"],T_K=79.79)).Cpsolid,6.795*4.184)
    @test_throws ArgumentError cp_solid((species=["HCN"],T_K=70.0))
    @test_throws ArgumentError cp0_idealgas_joback((species=["unknown"],T_K=90.0))
    lin = intext_linear((x=[0.0,1.0],y=[1.0,3.0],x0=1.0))
    @test lin.y0 == 3
    @test lin.dydx0 == 2
    @test lin.d2ydx20 == 0
    @test resol_sys2x2((A=[2.0 0.0;0.0 4.0],B=[6.0,8.0])).X == [3.0,2.0]
end

@testset "invalid input" begin
    @test_throws ArgumentError evaluate_pressure(0.0,1.0,[1.0],[1.0],[3.0],[100.0],zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(100.0,1.0,[0.2],[1.0],[3.0],[100.0],zeros(1,1))
    @test_throws ArgumentError evaluate_state(100.0,-1.0,[1.0],[1.0],[3.0],[100.0],[20.0],zeros(1,1),"liquid")
    @test_throws ArgumentError evaluate_pressure(100.0,1.0,[0.5,0.5],m,sig,e,[0.0 0.1;0.2 0.0])
end

# More expensive coexistence check, opt in with TITAN_TEST_BUBBLE=1.
if get(ENV,"TITAN_TEST_BUBBLE","0") == "1"
    @testset "binary coexistence" begin
        st = bubble_point(110.0,[0.2,0.8],m,sig,e,M,k)
        @test st.converged
        if st.converged
            @test isapprox(sum(st.y_vapor),1.0;atol=1e-14)
            @test st.rho_liquid_mol_m3 > st.rho_vapor_mol_m3
            @test maximum(abs,st.fugacity_log_residual) < 2e-8
            pl = evaluate_pressure(110.0,st.rho_liquid_mol_m3,[0.2,0.8],m,sig,e,k)
            pv = evaluate_pressure(110.0,st.rho_vapor_mol_m3,st.y_vapor,m,sig,e,k)
            @test isapprox(pl.P_Pa,st.P_Pa;rtol=1e-8)
            @test isapprox(pv.P_Pa,st.P_Pa;rtol=1e-8)
        end
    end
end