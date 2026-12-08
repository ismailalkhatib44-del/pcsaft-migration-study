using Test
using TitanPCSAFT

const model = Dict(
    "N2" => (1.2414,3.2992,89.223,28.0134),
    "CH4" => (1.0,3.7039,150.030,16.0425),
    "propane" => (2.0020,3.6184,208.110,44.0956),
    "n-hexane" => (3.0576,3.7983,236.770,86.1754)
)

@testset "Public reference and thermodynamic identities" begin
    rows = readlines(joinpath(@__DIR__,"reference.csv"))[2:end]
    @test length(rows) == 20
    for line in rows
        w = split(line,',';keepempty=true)
        T = parse(Float64,w[2])+273.15
        P = parse(Float64,w[3])*1e5
        names = isempty(w[5]) ? [w[4]] : [w[4],w[5]]
        params = [model[name] for name in names]
        m,s,e,M = ([v[i] for v in params] for i in 1:4)
        x1 = parse(Float64,w[6])
        x = length(names) == 1 ? [1.0] : [x1,1-x1]
        k = parse(Float64,w[7])
        K = length(names) == 1 ? zeros(1,1) : [0.0 k; k 0.0]
        expected = parse.(Float64,w[8:13])
        state = evaluate_state(T,P,x,m,s,e,M,K,"stable")
        @test state.converged
        if state.converged
            @test isapprox(state.rho_mol_m3,expected[1];rtol=5e-4,atol=0.02)
            @test isapprox(state.rho_kg_m3,expected[2];rtol=5e-4,atol=0.02)
            @test isapprox(state.Z,expected[3];atol=2e-4)
            @test isapprox(state.Ares_J_mol,expected[4];rtol=1e-3,atol=0.05)
            @test isapprox(state.Hres_J_mol,expected[5];rtol=1e-3,atol=0.1)
            @test isapprox(state.Sres_J_mol_K,expected[6];rtol=2e-3,atol=0.002)
            r = evaluate_pressure(T,state.rho_mol_m3,x,m,s,e,K)
            @test isapprox(r.P_Pa,P;rtol=2e-9)
            @test isapprox(state.Hres_J_mol-T*state.Sres_TP_J_mol_K,
                           state.Gres_J_mol;rtol=1e-10,atol=1e-8)
            @test isapprox(sum(x .* state.lnphi)*TitanPCSAFT.R*T,
                           state.Gres_J_mol;rtol=1e-9,atol=1e-8)
        end
    end
end

@testset "Titan named interfaces" begin
    db = read_database_pcsaft((;))
    @test length(db.compdatabase) == 2
    @test length(db.compdatabase_interac) == 1
    q = (species=["N2","CH4"],x=[0.2,0.8],phase="liquid",T_K=90.0,P_Pa=1.5e5)
    l = pcsaft_PT(q)
    v = pcsaft_PT(merge(q,(phase="vapor",)))
    @test l.converged && v.converged
    if l.converged && v.converged
        @test l.rho > v.rho
        @test l.hressRT_converged
        rr = pcsaft_rhoT(merge(q,(rho_kg_m3=l.rho,)))
        @test rr.converged
        @test isapprox(rr.P,q.P_Pa;rtol=1e-7)
        invstate = pcsaft_Prho(merge(q,(rho_kg_m3=l.rho,)))
        @test invstate.converged
        if invstate.converged
            @test isapprox(invstate.T,90.0;atol=1e-6)
        end
        reduced = P_pcsaft_eta(merge(q,(eta=l.eta,)))
        @test isapprox(reduced.rho,l.rho;rtol=1e-10)
        @test alphaV(q).converged
        @test cpcv_ssound(q).converged
    end
    @test interaction_parameters(q).k_ij == [0.0 0.03;0.03 0.0]
    @test extract_species_prop(q).species_prop[1].x == -99
    @test length(read_database_pcsaft((include_ethane=true,)).compdatabase) == 3
    @test_throws ArgumentError pcsaft_PT(merge(q,(x=[0.2,0.7],)))
    @test_throws ArgumentError pcsaft_PT(merge(q,(T_K=0.0,)))
    @test_throws ArgumentError pcsaft_PT(merge(q,(phase="unknown",)))
    @test_throws ArgumentError extract_species_prop((species=["unknown"],))
end

@testset "Caloric correlations and interpolation" begin
    @test cp0_idealgas_joback((species=["N2"],T_K=77.0)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species=["CH4"],T_K=100.0)).Cp0_idealgas == 44.0
    @test isapprox(cp0_idealgas_joback((species=["C2H6"],T_K=90.36)).Cp0_idealgas,2.6)
    for (name,n) in (("C4H10",49),("C6H6",39),("CH3CN",44),("HCN",49))
        t,c = TitanPCSAFT.SOLIDS[name]
        @test length(t) == length(c) == n
        for i in eachindex(t)
            @test isapprox(cp_solid((species=[name],T_K=t[i])).Cpsolid,4.184*c[i])
        end
        @test_throws DomainError cp_solid((species=[name],T_K=t[end]+1))
    end
    @test intext_linear((x=[0,2],y=[1,5],x0=2)).y0 == 5
    @test intext_linear((x=[0,2],y=[1,5],x0=3)).extrapolated
    @test resol_sys2x2((A=[2 0;0 3],B=[4,9])).X == [2,3]
end

@testset "Binary fugacity equilibrium" begin
    m = [1.2414,1.0]
    s = [3.2992,3.7039]
    e = [89.223,150.03]
    M = [28.0134,16.0425]
    K = [0.0 0.03;0.03 0.0]
    for x1 in (0.1,0.5,0.9)
        x = [x1,1-x1]
        b = bubble_point(110.0,x,m,s,e,M,K)
        @test b.converged
        if b.converged
            @test isapprox(sum(b.y_vapor),1.0;atol=1e-12)
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
            @test maximum(abs.(x .* exp.(b.lnphi_liquid) .-
                                b.y_vapor .* exp.(b.lnphi_vapor))) < 1e-7
            pl = evaluate_pressure(110.0,b.rho_liquid_mol_m3,x,m,s,e,K)
            pv = evaluate_pressure(110.0,b.rho_vapor_mol_m3,b.y_vapor,m,s,e,K)
            @test isapprox(pl.P_Pa,b.P_Pa;rtol=1e-7)
            @test isapprox(pv.P_Pa,b.P_Pa;rtol=1e-7)
        end
    end
    @test_throws ArgumentError bubble_point(110.0,[0.5,0.5],m,s,e,M,[0.0 0.1;0.2 0.0])
end