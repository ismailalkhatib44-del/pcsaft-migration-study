using Test
using TitanPCSAFT

const components = Dict(
    "N2" => (28.0134,1.2414,3.2992,89.223),
    "CH4" => (16.0425,1.0,3.7039,150.030),
    "propane" => (44.0956,2.0020,3.6184,208.110),
    "n-hexane" => (86.1754,3.0576,3.7983,236.770)
)

@testset "Public rounded reference states" begin
    rows = readlines(joinpath(@__DIR__,"public_reference.csv"))
    @test length(rows)==21
    for line in rows[2:end]
        fields = split(line,',')
        names = split(fields[1],'/')
        T,P,x1,rho,Z,A,H,S = parse.(Float64,fields[2:end])
        data = [components[String(n)] for n in names]
        M,m,s,e = ([v[i] for v in data] for i in 1:4)
        x = length(names)==1 ? [1.0] : [x1,1-x1]
        k = zeros(length(x),length(x))
        if names==["N2","CH4"]
            k[1,2] = k[2,1] = 0.03
        end
        state = evaluate_state(T,P,x,m,s,e,M,k,"stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3,rho;rtol=2e-4,atol=0.012)
        @test isapprox(state.Z,Z;atol=1.5e-4)
        @test isapprox(state.Ares_J_mol,A;rtol=5e-4,atol=0.015)
        @test isapprox(state.Hres_J_mol,H;rtol=5e-4,atol=0.05)
        @test isapprox(state.Sres_J_mol_K,S;rtol=5e-4,atol=0.001)
        pr = evaluate_pressure(T,state.rho_mol_m3,x,m,s,e,k)
        @test isapprox(pr.P_Pa,P;rtol=1e-8)
        @test isapprox(pr.Z,state.Z;rtol=1e-8)
        @test isapprox(pr.Ares_J_mol,state.Ares_J_mol;rtol=1e-10)
        @test isapprox(sum(x .* state.lnphi),
            state.Ares_J_mol/(TitanPCSAFT.R*T)+state.Z-1-log(state.Z);
            atol=1e-10)
        @test isapprox(state.Hres_J_mol,
            state.Ares_J_mol+T*state.Sres_J_mol_K+
            TitanPCSAFT.R*T*(state.Z-1);rtol=1e-10)
    end
end

@testset "Source data and thermal correlations" begin
    db = read_database_pcsaft((;))
    @test length(db.compdatabase)==2
    @test length(db.compdatabase_interac)==1
    @test length(titan_database((;)).compdatabase)==3
    raw = extract_species_prop((species=["CH4","N2"],))
    @test raw.molmass ≈ [0.0160425,0.0280134]
    @test raw.species_prop[1].x == -99
    @test interaction_parameters((species=["CH4","N2"],T_K=90.0)).k_ij[1,2]==0.03
    @test cp0_idealgas_joback((species=["N2"],T_K=77.0)).Cp0_idealgas==16.8
    @test cp0_idealgas_joback((species=["CH4"],T_K=100.0)).Cp0_idealgas==44.0
    @test cp0_idealgas_joback((species=["C2H6"],T_K=90.36)).Cp0_idealgas ≈ 2.6
    @test cp0_idealgas_joback((species=["C3H8"],T_K=89.49)).Cp0_idealgas ≈ -8.467
    @test cp_solid((species=["C6H6"],T_K=100.0)).Cpsolid ≈ 12.050*4.184
    @test cp_solid((species=["C4H10"],T_K=268.14)).Cpsolid ≈ 31.46*4.184
    @test cp_solid((species=["CH3CN"],T_K=220.0)).Cpsolid ≈ 17.73*4.184
    @test cp_solid((species=["HCN"],T_K=170.20)).Cpsolid ≈ 12.19*4.184
    @test_throws DomainError cp_solid((species=["HCN"],T_K=10.0))
    @test_throws ArgumentError cp0_idealgas_joback((species=["unknown"],T_K=90.0))
    @test intext_linear((x=[1.,2.],y=[2.,4.],x0=2.)).y0==4
    @test resol_sys2x2((A=[2.0 0.0;0.0 4.0],B=[4.,12.])).X==[2.,3.]
end

@testset "Native inversions and phase selection" begin
    q = (species=["N2","CH4"],x=[0.2,0.8],phase="liquid",T_K=90.0,P_Pa=1.5e5)
    l = pcsaft_PT(q)
    v = pcsaft_PT(merge(q,(phase="vapor",)))
    @test l.converged && v.converged
    @test l.rho>v.rho
    @test isfinite(l.hressRT)
    f = pcsaft_rhoT(merge(q,(rho_kg_m3=l.rho,)))
    @test isapprox(f.P,q.P_Pa;rtol=1e-7)
    @test f.muskT_k ≈ l.muskT_k
    invT = pcsaft_Prho(merge(q,(rho_kg_m3=l.rho,)))
    @test isapprox(invT.T,90.0;atol=1e-5)
    @test isfinite(alphaV(q).alpha_V)
    heat = cpcv_ssound(q)
    @test heat.converged && heat.ssound>0
    @test isapprox(P_pcsaft_eta(merge(q,(eta=l.eta,))).rho,l.rho;rtol=1e-10)
    @test isapprox(pcsaft_demo((;)).T_Prho,90.0;atol=1e-5)
end

@testset "Bubble equilibrium and component order" begin
    x = [0.2,0.8]
    m = [1.2414,1.0]
    s = [3.2992,3.7039]
    e = [89.223,150.03]
    M = [28.0134,16.0425]
    k = [0.0 0.03;0.03 0.0]
    b = bubble_point(110.0,x,m,s,e,M,k)
    @test b.converged
    if b.converged
        @test sum(b.y_vapor) ≈ 1.0
        @test b.rho_liquid_mol_m3>b.rho_vapor_mol_m3
        l = evaluate_state(110.0,b.P_Pa,x,m,s,e,M,k,"liquid")
        v = evaluate_state(110.0,b.P_Pa,b.y_vapor,m,s,e,M,k,"vapor")
        @test maximum(abs.(log.(x).+l.lnphi.-log.(b.y_vapor).-v.lnphi))<1e-6
        rev = bubble_point(110.0,reverse(x),reverse(m),reverse(s),reverse(e),reverse(M),k)
        @test rev.converged
        @test isapprox(rev.P_Pa,b.P_Pa;rtol=1e-6)
        @test isapprox(reverse(rev.y_vapor),b.y_vapor;rtol=1e-6)
    end
end

@testset "Invalid inputs" begin
    @test_throws ArgumentError evaluate_pressure(-1.,10.,[1.],[1.],[3.],[100.],zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(100.,10.,[0.9],[1.],[3.],[100.],zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(100.,10.,[1.],[1.],[3.],[100.],ones(1,1))
    @test_throws DimensionMismatch evaluate_pressure(100.,10.,[1.],[1.,2.],[3.],[100.],zeros(1,1))
    @test_throws ArgumentError extract_species_prop((species=["missing"],))
    @test_throws ArgumentError resol_sys2x2((A=[1. 2.;2. 4.],B=[1.,2.]))
end