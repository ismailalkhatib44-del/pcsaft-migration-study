using Test
using TitanPCSAFT

const gasR = 8.31446261815324
const fixture = Dict{String,Vector{Float64}}()
for line in readlines(joinpath(@__DIR__,"..","data","component_parameters.csv"))[2:end]
    f = split(line,',')
    fixture[String(f[1])] = parse.(Float64,f[2:5])
end

@testset "Supplied public states" begin
    for line in readlines(joinpath(@__DIR__,"public.csv"))[2:end]
        f = split(line,',';keepempty=true)
        T,P = parse.(Float64,f[2:3])
        names = isempty(f[5]) ? [f[4]] : [f[4],f[5]]
        x1,k = parse.(Float64,f[6:7])
        x = length(names)==1 ? [1.0] : [x1,1-x1]
        params = [fixture[String(name)] for name in names]
        M,m,s,e = ([row[i] for row in params] for i in 1:4)
        kij = length(x)==1 ? zeros(1,1) : [0.0 k; k 0.0]
        ref = parse.(Float64,f[8:13])
        state = evaluate_state(T,P,x,m,s,e,M,kij,"stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3,ref[1];atol=0.03,rtol=2e-4)
        @test isapprox(state.rho_kg_m3,ref[2];atol=0.02,rtol=2e-4)
        @test isapprox(state.Z,ref[3];atol=2e-4,rtol=2e-4)
        @test isapprox(state.Ares_J_mol,ref[4];atol=0.05,rtol=3e-4)
        @test isapprox(state.Hres_J_mol,ref[5];atol=0.1,rtol=4e-4)
        @test isapprox(state.Sres_J_mol_K,ref[6];atol=0.002,rtol=5e-4)
        forward = evaluate_pressure(T,state.rho_mol_m3,x,m,s,e,kij)
        @test isapprox(forward.P_Pa,P;rtol=1e-8)
        @test isapprox(state.Hres_J_mol-T*state.Sres_TP_J_mol_K,
                       state.Gres_J_mol;atol=1e-8)
        @test isapprox(sum(x .* state.lnphi),state.Gres_J_mol/(gasR*T);atol=1e-10)
    end
end

@testset "Source capabilities" begin
    db = read_database_pcsaft((;))
    @test length(db.compdatabase)==2
    @test length(db.compdatabase_interac)==1
    q = (species=["N2","CH4"],x=[0.2,0.8],phase="liquid",T_K=90.0,P_Pa=1.5e5)
    @test interaction_parameters(q).k_ij[1,2] == 0.03
    @test extract_species_prop(q).species_prop[1].x == -99
    L = pcsaft_PT(q)
    V = pcsaft_PT(merge(q,(phase="vapor",)))
    @test L.converged && V.converged
    @test L.rho > V.rho
    @test isapprox(pcsaft_rhoT(merge(q,(rho_kg_m3=L.rho,))).P,q.P_Pa;rtol=1e-7)
    @test isapprox(P_pcsaft_eta(merge(q,(eta=L.eta,))).rho,L.rho;rtol=1e-10)
    @test isapprox(pcsaft_Prho(merge(q,(rho_kg_m3=L.rho,))).T,90.0;atol=1e-5)
    @test isfinite(alphaV(q).alpha_V)
    @test cpcv_ssound(q).converged
    @test cp0_idealgas_joback((species=["N2"],T_K=90.0)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species=["CH4"],T_K=100.0)).Cp0_idealgas == 44.0
    @test isapprox(cp_solid((species=["C6H6"],T_K=280.0)).Cpsolid,31.59*4.184)
    @test isapprox(cp_solid((species=["CH3CN"],T_K=217.5)).Cpsolid,4.184*(19.15+17.73)/2)
    @test intext_linear((x=[1,2],y=[2,5],x0=3)).y0 == 8
    @test resol_sys2x2((A=[1.0 2.0; 3.0 4.0],B=[5.0,11.0])).X ≈ [1.0,2.0]
    @test isapprox(pcsaft_demo((;)).T_Prho,90.0;atol=1e-5)
    @test_throws ArgumentError extract_species_prop((species=["unknown"],))
    @test_throws DomainError cp_solid((species=["HCN"],T_K=10.0))
    @test_throws ArgumentError pcsaft_PT(merge(q,(x=[0.2,0.7],)))
    @test_throws ArgumentError evaluate_pressure(90.0,1.0,[1.0],[1.0],[3.7],[150.0],ones(1,1))
end

@testset "Equilibrium and derivative identities" begin
    m = [1.2414,1.0]
    s = [3.2992,3.7039]
    e = [89.223,150.03]
    M = [28.0134,16.0425]
    k = [0.0 0.03;0.03 0.0]
    x = [0.3,0.7]
    T = 110.0
    b = bubble_point(T,x,m,s,e,M,k)
    @test b.converged
    if b.converged
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        @test sum(b.y_vapor) ≈ 1.0
        L = evaluate_state(T,b.P_Pa,x,m,s,e,M,k,"liquid")
        V = evaluate_state(T,b.P_Pa,b.y_vapor,m,s,e,M,k,"vapor")
        @test maximum(abs,log.(x) .+ L.lnphi .- log.(b.y_vapor) .- V.lnphi) < 1e-6
    end
    n = 300.0
    dp = 1e-5
    f(t) = evaluate_pressure(T,t,x,m,s,e,k)
    fd = (f(n*(1+dp)).Ares_J_mol-f(n*(1-dp)).Ares_J_mol)/(2*dp*gasR*T)
    @test isapprox(fd,f(n).Z-1;atol=1e-7)
    @test_throws ArgumentError bubble_point(T,[0.1,0.8],m,s,e,M,k)
end