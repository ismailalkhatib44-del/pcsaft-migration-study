using Test
using TitanPCSAFT

const PARAMS = Dict(
    "N2" => (28.0134,1.2414,3.2992,89.223),
    "CH4" => (16.0425,1.0000,3.7039,150.030),
    "propane" => (44.0956,2.0020,3.6184,208.110),
    "n-hexane" => (86.1754,3.0576,3.7983,236.770)
)

@testset "Public rounded observations and identities" begin
    for line in readlines(joinpath(@__DIR__,"public.csv"))[2:end]
        f = split(line,',';keepempty=true)
        T,P = parse.(Float64,f[2:3])
        names = isempty(f[5]) ? [f[4]] : [f[4],f[5]]
        x1,k = parse.(Float64,f[6:7])
        x = length(names)==1 ? [1.0] : [x1,1-x1]
        mass,m,sig,eng = ([PARAMS[name][i] for name in names] for i in 1:4)
        kij = length(names)==1 ? zeros(1,1) : [0.0 k; k 0.0]
        rho,rm,z,a,h,s = parse.(Float64,f[8:13])
        r = evaluate_state(T,P,x,m,sig,eng,mass,kij,"stable")
        @test r.converged
        if r.converged
            @test isapprox(r.rho_mol_m3,rho;rtol=3e-4,atol=0.02)
            @test isapprox(r.rho_kg_m3,rm;rtol=5e-4,atol=0.012)
            @test isapprox(r.Z,z;atol=2e-4)
            @test isapprox(r.Ares_J_mol,a;rtol=6e-4,atol=0.03)
            @test isapprox(r.Hres_J_mol,h;rtol=6e-4,atol=0.08)
            @test isapprox(r.Sres_J_mol_K,s;rtol=1e-3,atol=0.0005)
            forward = evaluate_pressure(T,r.rho_mol_m3,x,m,sig,eng,kij)
            @test isapprox(forward.P_Pa,P;rtol=1e-8)
            @test isapprox(sum(x .* r.lnphi),r.Gres_J_mol/(R*T);atol=1e-10)
            @test isapprox(r.Hres_J_mol-T*r.Sres_PT_J_mol_K,
                           r.Gres_J_mol;atol=1e-7)
            @test isapprox(r.Hres_J_mol-T*r.Sres_J_mol_K,
                           r.Ares_J_mol+R*T*(r.Z-1);atol=1e-7)
        end
    end
end

@testset "Titan database and source wrappers" begin
    db = read_database_pcsaft((;))
    @test length(db.compdatabase)==2
    @test length(db.compdatabase_interac)==1
    q = (species=["N2","CH4"],x=[0.2,0.8],T_K=90.0,P_Pa=150000.0,
         phase="liquid",database=db)
    @test extract_species_prop(q).species_prop[1].numseg == 1.2414
    @test interaction_parameters(q).k_ij == [0.0 0.03; 0.03 0.0]
    l = pcsaft_PT(q)
    v = pcsaft_PT(merge(q,(phase="vapor",)))
    @test l.converged && v.converged
    @test l.rho > v.rho
    @test isfinite(l.hressRT)
    qr = merge(q,(rho_kg_m3=l.rho,))
    @test isapprox(pcsaft_rhoT(qr).P,q.P_Pa;rtol=1e-7)
    @test isapprox(pcsaft_Prho(qr).T,q.T_K;atol=1e-6)
    @test isapprox(P_pcsaft_eta(merge(q,(eta=l.eta,))).rho,l.rho;rtol=1e-10)
    @test alphaV(q).converged
    heat = cpcv_ssound(q)
    @test heat.converged
    @test heat.ssound > 0
    @test isapprox(heat.Cp-heat.Cv,
        q.T_K*heat.alpha^2/heat.k_T/heat.rho*(0.0280134+0.0160425)/2;rtol=1e-10)
    @test_throws ArgumentError extract_species_prop((species=["unknown"],))
    @test_throws ArgumentError pcsaft_PT(merge(q,(x=[0.3,0.3],)))
    @test_throws ArgumentError pcsaft_PT(merge(q,(phase="solid",)))
    @test_throws ArgumentError pcsaft_PT(merge(q,(P_Pa=0.0,)))
    @test_throws ArgumentError evaluate_pressure(100.0,1.0,[1.0],[1.0],
                                                  [3.0],[100.0],ones(1,1))
end

@testset "Caloric data and interpolation" begin
    @test cp0_idealgas_joback((species=["N2"],T_K=77.0)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species=["CH4"],T_K=100.0)).Cp0_idealgas == 44.0
    @test isapprox(cp0_idealgas_joback((species=["C2H6"],T_K=90.36)).Cp0_idealgas,2.6)
    @test isapprox(cp_solid((species=["C6H6"],T_K=90.0)).Cpsolid,11.430*4.184)
    @test isapprox(cp_solid((species=["C4H10"],T_K=268.14)).Cpsolid,31.46*4.184)
    @test isapprox(cp_solid((species=["CH3CN"],T_K=217.5)).Cpsolid,18.44*4.184)
    @test isapprox(cp_solid((species=["HCN"],T_K=79.79)).Cpsolid,6.795*4.184)
    @test_throws DomainError cp_solid((species=["HCN"],T_K=50.0))
    @test intext_linear((x=[0.0,1.0],y=[1.0,3.0],x0=1.0)).y0 == 3.0
    @test resol_sys2x2((A=[2.0 0.0;0.0 3.0],B=[4.0,9.0])).X == [2.0,3.0]
    for name in ("ethylphenol","octane","C4H10","C6H6","benzene","CH3CN","HCN","C3H8")
        @test cp0_idealgas_joback((species=[name],T_K=200.0)).converged
    end
end

@testset "Bubble equilibrium and component reversal" begin
    x = [0.2,0.8]
    m = [1.2414,1.0]
    sig = [3.2992,3.7039]
    en = [89.223,150.03]
    mass = [28.0134,16.0425]
    k = [0.0 0.03;0.03 0.0]
    b = bubble_point(110.0,x,m,sig,en,mass,k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor),1.0;atol=1e-12)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(110.0,b.P_Pa,x,m,sig,en,mass,k,"liquid")
        v = evaluate_state(110.0,b.P_Pa,b.y_vapor,m,sig,en,mass,k,"vapor")
        @test maximum(abs.(log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi)) < 1e-6
        br = bubble_point(110.0,reverse(x),reverse(m),reverse(sig),
                          reverse(en),reverse(mass),k)
        @test br.converged
        @test isapprox(br.P_Pa,b.P_Pa;rtol=1e-6)
        @test isapprox(br.y_vapor,reverse(b.y_vapor);rtol=1e-6)
    end
end