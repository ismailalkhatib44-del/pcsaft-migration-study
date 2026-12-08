using Test
using TitanPCSAFT

const MM = [1.2414,1.0]
const SS = [3.2992,3.7039]
const EE = [89.223,150.03]
const WW = [28.0134,16.0425]
const KK = [0.0 0.03; 0.03 0.0]

@testset "Public homogeneous states" begin
    params = Dict{String,Vector{Float64}}()
    for line in readlines(joinpath(@__DIR__,"..","data","component_parameters.csv"))[2:end]
        f = split(line,',')
        params[String(f[1])] = parse.(Float64,f[2:5])
    end
    for line in readlines(joinpath(@__DIR__,"public_states.csv"))[2:end]
        f = split(line,',';keepempty=true)
        T = parse(Float64,f[2])+273.15
        P = parse(Float64,f[3])*1e5
        x1 = parse(Float64,f[4])
        names = isempty(f[6]) ? [f[5]] : [f[5],f[6]]
        x = length(names) == 1 ? [1.0] : [x1,1-x1]
        k = parse(Float64,f[7])
        kij = length(names) == 1 ? zeros(1,1) : [0.0 k; k 0.0]
        mw,m,s,e = ([params[String(n)][j] for n in names] for j in 1:4)
        target = parse.(Float64,f[8:13])
        result = evaluate_state(T,P,x,m,s,e,mw,kij,"stable")
        @test result.converged
        @test isapprox(result.rho_mol_m3,target[1];rtol=5e-4,atol=0.02)
        @test isapprox(result.rho_kg_m3,target[2];rtol=5e-4,atol=0.02)
        @test isapprox(result.Z,target[3];atol=3e-4)
        @test isapprox(result.Ares_J_mol,target[4];rtol=1e-3,atol=0.1)
        @test isapprox(result.Hres_J_mol,target[5];rtol=2e-3,atol=0.2)
        @test isapprox(result.Sres_J_mol_K,target[6];rtol=2e-3,atol=0.002)
        check = evaluate_pressure(T,result.rho_mol_m3,x,m,s,e,kij)
        @test isapprox(check.P_Pa,P;rtol=1e-8)
        @test isapprox(result.Hres_J_mol,
                       result.Ares_J_mol+T*result.Sres_J_mol_K+R*T*(result.Z-1);
                       atol=1e-7)
        @test isapprox(sum(x .* result.lnphi),
                       result.Gres_J_mol/(R*T);atol=1e-10)
    end
end

@testset "Branches and thermodynamic derivatives" begin
    x = [0.2,0.8]
    T,P = 90.0,150000.0
    l = evaluate_state(T,P,x,MM,SS,EE,WW,KK,"liquid")
    v = evaluate_state(T,P,x,MM,SS,EE,WW,KK,"vapor")
    @test l.rho_mol_m3 > v.rho_mol_m3
    st = evaluate_state(T,P,x,MM,SS,EE,WW,KK,"stable")
    @test isapprox(st.Gres_J_mol,min(l.Gres_J_mol,v.Gres_J_mol);atol=1e-5)
    for s in (l,v)
        rho = s.rho_mol_m3
        h = 1e-5
        plus = evaluate_pressure(T,rho*(1+h),x,MM,SS,EE,KK)
        minus = evaluate_pressure(T,rho*(1-h),x,MM,SS,EE,KK)
        zfd = 1+(plus.Ares_J_mol-minus.Ares_J_mol)/(2*h*R*T)
        @test isapprox(zfd,s.Z;atol=1e-6)
        tp = evaluate_pressure(T*(1+h),rho,x,MM,SS,EE,KK)
        tm = evaluate_pressure(T*(1-h),rho,x,MM,SS,EE,KK)
        sfd = -(tp.Ares_J_mol-tm.Ares_J_mol)/(2*h*T)
        @test isapprox(sfd,s.Sres_J_mol_K;atol=1e-5)
        xp = [x[1]+h,x[2]-h]
        xm = [x[1]-h,x[2]+h]
        ap = evaluate_pressure(T,rho,xp,MM,SS,EE,KK).Ares_J_mol
        am = evaluate_pressure(T,rho,xm,MM,SS,EE,KK).Ares_J_mol
        @test isapprox((ap-am)/(2*h*R*T),s.muskT_k[1]-s.muskT_k[2];atol=1e-6)
    end
end

@testset "Binary equilibrium and component permutation" begin
    x = [0.2,0.8]
    b = bubble_point(110.0,x,MM,SS,EE,WW,KK)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor),1.0;atol=1e-12)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(110.0,b.P_Pa,x,MM,SS,EE,WW,KK,"liquid")
        v = evaluate_state(110.0,b.P_Pa,b.y_vapor,MM,SS,EE,WW,KK,"vapor")
        @test maximum(abs.(log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi)) < 1e-6
        br = bubble_point(110.0,reverse(x),reverse(MM),reverse(SS),
                          reverse(EE),reverse(WW),KK)
        @test br.converged
        @test isapprox(br.P_Pa,b.P_Pa;rtol=1e-6)
        @test isapprox(reverse(br.y_vapor),b.y_vapor;rtol=1e-6)
    end
end

@testset "Database and native interfaces" begin
    db = read_database_pcsaft((;))
    @test length(db.compdatabase) == 2
    @test length(db.compdatabase_interac) == 1
    @test extract_species_prop((species=["CH4","N2"],)).molmass ≈ [0.0160425,0.0280134]
    @test interaction_parameters((species=["N2","CH4"],T_K=100.0)).k_ij == KK
    @test_throws ArgumentError extract_species_prop((species=["C2H6"],))
    @test length(read_database_pcsaft((include_ethane=true,)).compdatabase) == 3
    q = (species=["N2","CH4"],x=[0.2,0.8],phase="liquid",P_Pa=1.5e5,T_K=90.0)
    s = pcsaft_PT(q)
    @test s.converged && isfinite(s.hressRT)
    q2 = merge(q,(rho_kg_m3=s.rho,))
    @test isapprox(pcsaft_rhoT(q2).P,q.P_Pa;rtol=1e-7)
    @test isapprox(pcsaft_Prho(q2).T,q.T_K;atol=1e-6)
    @test isapprox(P_pcsaft_eta(merge(q,(eta=s.eta,))).rho,s.rho;rtol=1e-10)
    @test isfinite(alphaV(q).alpha_V)
    c = cpcv_ssound(q)
    @test c.converged && c.Cp > c.Cv && c.ssound > 0
    @test isapprox(pcsaft_demo((;)).T_Prho,90.0;atol=1e-5)
end

@testset "Caloric data and helpers" begin
    @test cp0_idealgas_joback((species=["N2"],T_K=77.0)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species=["CH4"],T_K=100.0)).Cp0_idealgas == 44.0
    @test cp0_idealgas_joback((species=["C2H6"],T_K=100.0)).Cp0_idealgas == 4.6
    @test cp0_idealgas_joback((species=["C3H8"],T_K=89.49)).Cp0_idealgas ≈ -8.467
    for name in ["octane","ethylphenol","C4H10","benzene","C6H6","HCN","CH3CN"]
        @test isfinite(cp0_idealgas_joback((species=[name],T_K=300.0)).Cp0_idealgas)
    end
    @test cp_solid((species=["C6H6"],T_K=90)).Cpsolid ≈ 11.430*4.184
    @test cp_solid((species=["CH3CN"],T_K=220)).Cpsolid ≈ 17.73*4.184
    @test cp_solid((species=["C4H10"],T_K=268.14)).Cpsolid ≈ 31.46*4.184
    @test cp_solid((species=["HCN"],T_K=170.20)).Cpsolid ≈ 12.190*4.184
    @test_throws DomainError cp_solid((species=["HCN"],T_K=50))
    @test sum(length(t[1]) for t in values(TitanPCSAFT.SOLID_TABLES)) == 181
    for (t,c) in values(TitanPCSAFT.SOLID_TABLES)
        @test length(t) == length(c)
        @test all(diff(t) .> 0)
    end
    @test intext_linear((x=[1,2],y=[3,5],x0=2)).y0 == 5
    @test intext_linear((x=[1,2],y=[3,5],x0=3)).extrapolated
    @test resol_sys2x2((A=[2.0 1.0; 1.0 3.0],B=[5.0,5.0])).X ≈ [2.0,1.0]
    @test size(univ_cst((;)).a) == (3,7)
end

@testset "Invalid requests" begin
    @test_throws ArgumentError evaluate_pressure(0,1,[1.0],[1],[3],[100],zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(100,1,[0.5],[1],[3],[100],zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(100,1,[0.2,0.8],MM,SS,EE,[0.0 0.2;0.1 0.0])
    @test_throws ArgumentError evaluate_state(100,1e5,[1.0],[1],[3],[100],[16],zeros(1,1),"solid")
    @test_throws ArgumentError evaluate_state(100,-1,[1.0],[1],[3],[100],[16],zeros(1,1),"stable")
    @test_throws DomainError evaluate_pressure(100,1e9,[1.0],[1],[3],[100],zeros(1,1))
    @test_throws ArgumentError resol_sys2x2((A=[1 2;2 4],B=[1,2]))
end