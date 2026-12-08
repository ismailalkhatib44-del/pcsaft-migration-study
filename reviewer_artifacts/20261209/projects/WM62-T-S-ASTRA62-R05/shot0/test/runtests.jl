using Test
using TitanPCSAFT

const EOS = TitanPCSAFT

@testset "Public state comparisons and thermodynamic identities" begin
    pars = Dict{String,Vector{Float64}}()
    for line in readlines(joinpath(@__DIR__,"component_parameters.csv"))[2:end]
        f = split(line,',',keepempty=true)
        pars[String(f[1])] = parse.(Float64,f[2:5])
    end
    for line in readlines(joinpath(@__DIR__,"public_states.csv"))[2:end]
        f = split(line,',',keepempty=true)
        T,P = parse.(Float64,f[2:3])
        x1,k = parse.(Float64,f[6:7])
        names = isempty(f[5]) ? [f[4]] : [f[4],f[5]]
        x = length(names)==1 ? [1.0] : [x1,1-x1]
        K = length(names)==1 ? zeros(1,1) : [0.0 k; k 0.0]
        M,m,s,e = ([pars[n][j] for n in names] for j in 1:4)
        rho,mass,z,A,H,S = parse.(Float64,f[8:13])
        r = evaluate_state(T,P,x,m,s,e,M,K,"stable")
        @test r.converged
        if r.converged
            @test isapprox(r.rho_mol_m3,rho,rtol=0.002,atol=0.02)
            @test isapprox(r.rho_kg_m3,mass,rtol=0.002,atol=0.02)
            @test isapprox(r.Z,z,rtol=0.002,atol=0.0001)
            @test isapprox(r.Ares_J_mol,A,rtol=0.004,atol=0.03)
            @test isapprox(r.Hres_J_mol,H,rtol=0.005,atol=0.1)
            @test isapprox(r.Sres_J_mol_K,S,rtol=0.005,atol=0.002)
            @test isapprox(r.Hres_J_mol-r.Ares_J_mol,
                           T*r.Sres_J_mol_K+EOS.R*T*(r.Z-1),rtol=1e-10)
            @test isapprox(sum(x .* r.lnphi),r.Gres_J_mol/(EOS.R*T),atol=1e-10)
            t = evaluate_pressure(T,r.rho_mol_m3,x,m,s,e,K)
            @test isapprox(t.P_Pa,P,rtol=1e-8)
            @test isapprox(t.Ares_J_mol,r.Ares_J_mol,rtol=1e-10)
        end
    end
end

@testset "Database, phase roots and inverse" begin
    db = read_database_pcsaft((;))
    @test length(db.compdatabase) == 2
    @test length(db.compdatabase_interac) == 1
    @test extract_species_prop((species=["CH4"],)).molmass == [0.0160425]
    @test interaction_parameters((species=["CH4","N2"],T_K=90.0)).k_ij[1,2] == 0.03
    q = (species=["N2","CH4"],x=[0.2,0.8],T_K=90.0,P_Pa=150000.0,phase="liquid")
    l = pcsaft_PT(q)
    v = pcsaft_PT(merge(q,(phase="vapor",)))
    @test l.converged && v.converged
    if l.converged && v.converged
        @test l.rho > v.rho
        f = pcsaft_rhoT(merge(q,(rho_kg_m3=l.rho,)))
        @test f.converged
        @test isapprox(f.P,q.P_Pa,rtol=1e-7)
        t = pcsaft_Prho(merge(q,(rho_kg_m3=l.rho,)))
        @test t.converged
        if t.converged
            @test isapprox(t.T,q.T_K,atol=1e-6)
        end
        @test isfinite(alphaV(q).alpha_V)
        cp = cpcv_ssound(q)
        @test cp.converged
        if cp.converged
            @test cp.Cp > cp.Cv
            @test cp.ssound > 0
        end
    end
    @test_throws ArgumentError extract_species_prop((species=["unknown"],))
    @test_throws ArgumentError pcsaft_PT(merge(q,(x=[0.1,0.3],)))
    @test_throws ArgumentError pcsaft_PT(merge(q,(phase="bad",)))
    @test_throws ArgumentError evaluate_pressure(90.0,0.0,[1.0],[1.0],[3.7],[150.0],zeros(1,1))
end

@testset "Correlations" begin
    @test cp0_idealgas_joback((species=["N2"],T_K=77.0)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species=["CH4"],T_K=100.0)).Cp0_idealgas ≈ 44.0
    @test cp0_idealgas_joback((species=["C2H6"],T_K=90.36)).Cp0_idealgas ≈ 2.6
    @test cp0_idealgas_joback((species=["C3H8"],T_K=89.49)).Cp0_idealgas ≈ -8.467
    @test cp_solid((species=["C6H6"],T_K=100.0)).Cpsolid ≈ 12.05*4.184
    @test cp_solid((species=["C4H10"],T_K=268.14)).Cpsolid ≈ 31.46*4.184
    @test cp_solid((species=["HCN"],T_K=170.2)).Cpsolid ≈ 12.19*4.184
    @test cp_solid((species=["CH3CN"],T_K=217.5)).Cpsolid ≈ (19.15+17.73)*2.092
    @test_throws ArgumentError cp_solid((species=["HCN"],T_K=50.0))
    @test intext_linear((x=[1.0,3.0],y=[2.0,6.0],x0=3.0)).y0 == 6.0
    @test intext_linear((x=[1.0,3.0],y=[2.0,6.0],x0=4.0)).extrapolated
    @test size(univ_cst((;)).a) == (3,7)
    @test resol_sys2x2((A=[2.0 0.0; 0.0 3.0],B=[4.0,9.0])).X ≈ [2.0,3.0]
end

@testset "Binary coexistence" begin
    m = [1.2414,1.0]
    s = [3.2992,3.7039]
    e = [89.223,150.030]
    M = [28.0134,16.0425]
    K = [0.0 0.03; 0.03 0.0]
    x = [0.2,0.8]
    r = bubble_point(110.0,x,m,s,e,M,K)
    @test r.converged
    if r.converged
        @test r.rho_liquid_mol_m3 > r.rho_vapor_mol_m3
        @test sum(r.y_vapor) ≈ 1
        @test r.y_vapor[1] > x[1]
        l = evaluate_state(110.0,r.P_Pa,x,m,s,e,M,K,"liquid")
        v = evaluate_state(110.0,r.P_Pa,r.y_vapor,m,s,e,M,K,"vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            @test maximum(abs.(log.(x) .+ l.lnphi .- log.(r.y_vapor) .- v.lnphi)) < 1e-6
        end
    end
end