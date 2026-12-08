using Test
using TitanPCSAFT

@testset "Source correlations and validation" begin
    @test cp0_idealgas_joback((species=["N2"],T_K=77.0)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species=["CH4"],T_K=100.0)).Cp0_idealgas ≈ 44.0
    @test cp0_idealgas_joback((species=["C2H6"],T_K=90.36)).Cp0_idealgas ≈ 2.6
    @test cp_solid((species=["C4H10"],T_K=268.14)).Cpsolid ≈ 31.46*4.184
    @test cp_solid((species=["CH3CN"],T_K=220.0)).Cpsolid ≈ 17.73*4.184
    @test_throws DomainError cp_solid((species=["HCN"],T_K=70.0))
    @test_throws ArgumentError extract_species_prop((species=["C2H6"],))
    @test extract_species_prop((species=["C2H6"],parameter_set="titan2021")).species_prop[1].numseg == 1.6114
    @test intext_linear((x=[1.,2.],y=[3.,5.],x0=2.)).y0 == 5
    @test intext_linear((x=[1.,2.],y=[3.,5.],x0=3.)).extrapolated
    @test resol_sys2x2((A=[2. 1.;1. 3.],B=[4.,7.])).X ≈ [1.,2.]
    @test !resol_sys2x2((A=[1. 1.;1. 1.],B=[1.,1.])).converged
end

@testset "Thermodynamic identities and round trip" begin
    m=[1.2414,1.0]; sig=[3.2992,3.7039]; e=[89.223,150.03]
    mw=[28.0134,16.0425]; x=[0.2,0.8]; k=[0.0 0.03;0.03 0.0]
    s=evaluate_state(90.,1.5e5,x,m,sig,e,mw,k,"liquid")
    @test s.converged
    p=evaluate_pressure(90.,s.rho_mol_m3,x,m,sig,e,k)
    @test p.P_Pa ≈ 1.5e5 rtol=3e-8
    @test s.Hres_J_mol ≈ s.Ares_J_mol+90*s.Sres_J_mol_K+
                            TitanPCSAFT.R*90*(s.Z-1) rtol=1e-10
    @test s.Gres_J_mol ≈ s.Hres_J_mol-90*s.Sres_PT_J_mol_K rtol=1e-10
    @test sum(x.*s.lnphi)*TitanPCSAFT.R*90 ≈ s.Gres_J_mol rtol=1e-10
    q=(species=["N2","CH4"],x=x,phase="liquid",P_Pa=1.5e5,rho_kg_m3=s.rho_kg_m3)
    rt=pcsaft_Prho(q)
    @test rt.converged
    @test rt.T ≈ 90 rtol=1e-7
    dilute=evaluate_state(300.,0.01,x,m,sig,e,mw,k,"vapor")
    @test dilute.converged
    @test abs(dilute.Z-1)<1e-7
    @test maximum(abs.(dilute.lnphi))<1e-7
    @test_throws ArgumentError evaluate_pressure(0.,1.,x,m,sig,e,k)
    @test_throws ArgumentError evaluate_pressure(90.,1.,[0.2,0.7],m,sig,e,k)
    @test_throws ArgumentError evaluate_pressure(90.,1.,x,m,sig,e,[0.0 0.1;0.0 0.0])
end

@testset "Supplied rounded public reference rows" begin
    rows=read_database_pcsaft((parameter_set="protocol",)).compdatabase
    db=Dict(p.name=>p for p in rows)
    for line in readlines(joinpath(@__DIR__,"..","data","public_reference.csv"))[2:end]
        t=split(line,',')
        T,P,x1=parse.(Float64,t[2:4])
        names=isempty(t[6]) ? [t[5]] : [t[5],t[6]]
        x=length(names)==1 ? [1.0] : [x1,1-x1]
        props=[db[n] for n in names]
        m=[p.numseg for p in props]; sig=[p.segdiam for p in props]
        e=[p.segenerg for p in props]; mw=[1000*p.molmass for p in props]
        k=zeros(length(x),length(x))
        if length(x)==2
            k[1,2]=k[2,1]=parse(Float64,t[7])
        end
        s=evaluate_state(T,P,x,m,sig,e,mw,k,"stable")
        @test s.converged
        @test s.rho_mol_m3 ≈ parse(Float64,t[8]) rtol=5e-4 atol=0.02
        @test s.Z ≈ parse(Float64,t[11]) atol=1.5e-4
        @test s.Ares_J_mol ≈ parse(Float64,t[12]) rtol=8e-4 atol=0.05
        @test s.Hres_J_mol ≈ parse(Float64,t[13]) rtol=8e-4 atol=0.1
        @test s.Sres_J_mol_K ≈ parse(Float64,t[14]) rtol=1e-3 atol=0.002
    end
end

# More expensive, optional phase-equilibrium check:
if get(ENV,"TITAN_TEST_BUBBLE","0")=="1"
    @testset "Binary fugacity equality" begin
        x=[0.2,0.8]; m=[1.2414,1.0]; sig=[3.2992,3.7039]
        e=[89.223,150.03]; mw=[28.0134,16.0425]; k=[0.0 0.03;0.03 0.0]
        b=bubble_point(110.,x,m,sig,e,mw,k)
        @test b.converged
        if b.converged
            l=evaluate_state(110.,b.P_Pa,x,m,sig,e,mw,k,"liquid")
            v=evaluate_state(110.,b.P_Pa,b.y_vapor,m,sig,e,mw,k,"vapor")
            @test sum(b.y_vapor) ≈ 1
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
            @test maximum(abs.(log.(x).+l.lnphi.-log.(b.y_vapor).-v.lnphi)) < 1e-7
        end
    end
end