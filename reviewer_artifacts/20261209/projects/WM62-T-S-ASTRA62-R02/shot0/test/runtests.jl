using Test
using TitanPCSAFT

const COMPONENTS = Dict(
    "N2" => (1.2414,3.2992,89.223,28.0134),
    "CH4" => (1.0000,3.7039,150.030,16.0425),
    "propane" => (2.0020,3.6184,208.110,44.0956),
    "n-hexane" => (3.0576,3.7983,236.770,86.1754)
)

@testset "Supplied public reference measurements" begin
    rows = readlines(joinpath(@__DIR__,"reference.csv"))[2:end]
    @test length(rows) == 20
    for row in rows
        fields = split(row,',')
        names = split(fields[1],'/')
        T,P,x1,rho,massrho,Z,A,H,S = parse.(Float64,fields[2:end])
        x = length(names) == 1 ? [1.0] : [x1,1-x1]
        params = [COMPONENTS[name] for name in names]
        m,s,e,M = ([p[i] for p in params] for i in 1:4)
        k = zeros(length(x),length(x))
        if length(x) == 2 && names[1] == "N2"
            k[1,2] = k[2,1] = 0.03
        end
        w = evaluate_state(T,P,x,m,s,e,M,k,"stable")
        @test w.converged
        if w.converged
            @test isapprox(w.rho_mol_m3,rho;atol=0.12,rtol=5e-4)
            @test isapprox(w.rho_kg_m3,massrho;atol=0.03,rtol=5e-4)
            @test isapprox(w.Z,Z;atol=0.0003,rtol=5e-4)
            @test isapprox(w.Ares_J_mol,A;atol=0.1,rtol=1e-3)
            @test isapprox(w.Hres_J_mol,H;atol=0.3,rtol=1e-3)
            @test isapprox(w.Sres_J_mol_K,S;atol=0.003,rtol=1e-3)
            p = evaluate_pressure(T,w.rho_mol_m3,x,m,s,e,k)
            @test p.converged
            @test isapprox(p.P_Pa,P;rtol=1e-8)
            @test isapprox(w.Hres_J_mol-w.Ares_J_mol-R*T*(w.Z-1),
                           T*w.Sres_J_mol_K;atol=1e-8)
            @test isapprox(sum(x .* w.lnphi),w.Gres_J_mol/(R*T);atol=1e-9)
        end
    end
end

@testset "Native interfaces" begin
    q = (species=["N2","CH4"],x=[0.2,0.8],T_K=90.0,P_Pa=150000.0,phase="liquid")
    db = read_database_pcsaft((;))
    @test length(db.compdatabase) == 2
    @test length(db.compdatabase_interac) == 1
    @test interaction_parameters(q).k_ij == [0.0 0.03;0.03 0.0]
    @test extract_species_prop(q).molmass ≈ [0.0280134,0.0160425]
    liquid = pcsaft_PT(q)
    vapor = pcsaft_PT(merge(q,(phase="vapor",)))
    @test liquid.converged && vapor.converged
    if liquid.converged && vapor.converged
        @test liquid.rho > vapor.rho
        direct = pcsaft_rhoT(merge(q,(rho_kg_m3=liquid.rho,)))
        @test direct.converged
        @test isapprox(direct.P,q.P_Pa;rtol=1e-7)
        @test direct.ln_phi_k ≈ liquid.ln_phi_k
        invstate = pcsaft_Prho(merge(q,(rho_kg_m3=liquid.rho,)))
        @test invstate.converged
        @test isapprox(invstate.T,q.T_K;atol=1e-5)
        eta = P_pcsaft_eta(merge(q,(eta=liquid.eta,)))
        @test isapprox(eta.rho,liquid.rho;rtol=1e-10)
        @test alphaV(q).converged
        @test cpcv_ssound(q).converged
    end
    @test_throws ArgumentError extract_species_prop((species=["absent"],))
    @test_throws ArgumentError pcsaft_PT(merge(q,(x=[0.2,0.7],)))
    @test_throws ArgumentError pcsaft_PT(merge(q,(T_K=0.0,)))
end

@testset "Independent caloric tables" begin
    @test cp0_idealgas_joback((species=["N2"],T_K=77.0)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species=["CH4"],T_K=100.0)).Cp0_idealgas == 44.0
    @test cp0_idealgas_joback((species=["C2H6"],T_K=100.0)).Cp0_idealgas == 4.6
    @test cp_solid((species=["C6H6"],T_K=90.0)).Cpsolid ≈ 11.430*4.184
    @test cp_solid((species=["C4H10"],T_K=268.14)).Cpsolid ≈ 31.46*4.184
    @test cp_solid((species=["CH3CN"],T_K=220.0)).Cpsolid ≈ 17.73*4.184
    @test cp_solid((species=["HCN"],T_K=170.20)).Cpsolid ≈ 12.19*4.184
    @test_throws ArgumentError cp_solid((species=["HCN"],T_K=60.0))
    z = intext_linear((x=[1.0,2.0],y=[2.0,6.0],x0=2.0))
    @test z.y0 == 6 && z.dydx0 == 4 && z.d2ydx20 == 0
    @test resol_sys2x2((A=[2.0 1.0;1.0 2.0],B=[4.0,5.0])).X ≈ [1.0,2.0]
end

@testset "Binary fugacity equality and reversal" begin
    m = [1.2414,1.0]
    s = [3.2992,3.7039]
    e = [89.223,150.03]
    M = [28.0134,16.0425]
    k = [0.0 0.03;0.03 0.0]
    x = [0.3,0.7]
    b = bubble_point(110.0,x,m,s,e,M,k)
    @test b.converged
    if b.converged
        @test sum(b.y_vapor) ≈ 1
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(110.0,b.P_Pa,x,m,s,e,M,k,"liquid")
        v = evaluate_state(110.0,b.P_Pa,b.y_vapor,m,s,e,M,k,"vapor")
        @test l.converged && v.converged
        @test maximum(abs,log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi) < 1e-5
        rev = bubble_point(110.0,reverse(x),reverse(m),reverse(s),reverse(e),reverse(M),k)
        @test rev.converged
        @test isapprox(rev.P_Pa,b.P_Pa;rtol=1e-6)
        @test isapprox(reverse(rev.y_vapor),b.y_vapor;rtol=1e-6)
    end
end

@testset "Input validation" begin
    @test_throws ArgumentError evaluate_pressure(100.0,-1.0,[1.0],[1.0],[3.0],[100.0],zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(100.0,1.0,[0.6,0.4],[1.0],[3.0],[100.0],zeros(1,1))
    @test_throws ArgumentError evaluate_state(100.0,1e5,[1.0],[1.0],[3.0],[100.0],[16.0],zeros(1,1),"bad")
    @test_throws ArgumentError evaluate_pressure(100.0,1.0,[0.5,0.5],[1.,1.],[3.,3.],[100.,100.],[0. 0.1;0.2 0.])
end