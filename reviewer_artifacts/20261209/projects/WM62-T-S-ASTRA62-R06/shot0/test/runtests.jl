using Test
using TitanPCSAFT

const components = Dict{String,Vector{Float64}}()
for row in readlines(joinpath(@__DIR__,"components.csv"))[2:end]
    v = split(row,',')
    components[String(v[1])] = parse.(Float64,v[2:5])
end

@testset "Public homogeneous states" begin
    for line in readlines(joinpath(@__DIR__,"public.csv"))[2:end]
        f = split(line,',';keepempty=true)
        label = String(f[1])
        @testset "$label" begin
            T = parse(Float64,f[2])+273.15
            P = parse(Float64,f[3])*1e5
            x1 = parse(Float64,f[4])
            names = isempty(f[6]) ? [f[5]] : [f[5],f[6]]
            x = length(names)==1 ? [1.0] : [x1,1-x1]
            coeffs = [components[String(s)] for s in names]
            mass,m,sig,ee = ([c[j] for c in coeffs] for j in 1:4)
            k = zeros(length(x),length(x))
            if length(x)==2
                k[1,2] = k[2,1] = parse(Float64,f[7])
            end
            rho,mrho,z,ar,hr,sr = parse.(Float64,f[8:13])
            a = evaluate_state(T,P,x,m,sig,ee,mass,k,"stable")
            @test a.converged
            if a.converged
                @test isapprox(a.rho_mol_m3,rho;rtol=5e-4,atol=0.02)
                @test isapprox(a.rho_kg_m3,mrho;rtol=6e-4,atol=0.02)
                @test isapprox(a.Z,z;atol=0.0003)
                @test isapprox(a.Ares_J_mol,ar;rtol=8e-4,atol=0.03)
                @test isapprox(a.Hres_J_mol,hr;rtol=1e-3,atol=0.1)
                @test isapprox(a.Sres_J_mol_K,sr;rtol=1e-3,atol=0.002)
                b = evaluate_pressure(T,a.rho_mol_m3,x,m,sig,ee,k)
                @test b.converged
                @test isapprox(b.P_Pa,P;rtol=1e-9)
                @test isapprox(b.Ares_J_mol,a.Ares_J_mol;rtol=1e-10)
                @test isapprox(sum(x .* a.lnphi),a.Gres_J_mol/(R*T);atol=1e-10)
                @test isapprox(a.Hres_J_mol-T*a.Sres_PT_J_mol_K,
                               a.Gres_J_mol;atol=1e-8)
            end
        end
    end
end

@testset "EOS differential identities" begin
    T = 200.0
    rho = 4000.0
    x = [0.23,0.77]
    m = [1.18,1.74]
    s = [3.38,3.62]
    e = [97.5,166.2]
    mass = [26.0,31.0]
    k = [0.0 0.019; 0.019 0.0]
    a = evaluate_pressure(T,rho,x,m,s,e,k)
    dr = rho*1e-5
    fp = evaluate_pressure(T,rho+dr,x,m,s,e,k)
    fm = evaluate_pressure(T,rho-dr,x,m,s,e,k)
    @test isapprox(a.Z-1,rho*(fp.Ares_J_mol-fm.Ares_J_mol)/(2*dr*R*T);
                   rtol=1e-7,atol=1e-8)
    if a.P_Pa>0
        state = evaluate_state(T,a.P_Pa,x,m,s,e,mass,k,"vapor")
        @test state.converged
        if state.converged
            @test all(isfinite,state.lnphi)
        end
    end
    @test_throws ArgumentError evaluate_pressure(T,rho,[0.3,0.8],m,s,e,k)
    @test_throws ArgumentError evaluate_pressure(-1.0,rho,x,m,s,e,k)
    @test_throws ArgumentError evaluate_state(T,1e5,x,m,s,e,mass,[0.0 0.1; 0.2 0.0],"stable")
    @test_throws ArgumentError evaluate_state(T,1e5,x,m,s,e,mass,k,"unknown")
end

@testset "Titan database and native states" begin
    db = read_database_pcsaft((;))
    @test length(db.compdatabase)==2
    @test length(db.compdatabase_interac)==1
    @test extract_species_prop((species=["N2"],)).molmass[1] ≈ 0.0280134
    @test interaction_parameters((species=["CH4","N2"],T_K=90.0)).k_ij[2,1] ≈ 0.03
    @test interaction_parameters((species=["C2H6","N2"],T_K=90.0)).k_ij[1,2] ≈ 0.07
    @test_throws ArgumentError extract_species_prop((species=["missing"],))
    q = (species=["N2","CH4"],x=[0.2,0.8],phase="liquid",T_K=90.0,P_Pa=150000.0)
    l = pcsaft_PT(q)
    v = pcsaft_PT(merge(q,(phase="vapor",)))
    @test l.converged && v.converged
    if l.converged && v.converged
        @test l.rho > v.rho
        f = pcsaft_rhoT(merge(q,(rho_kg_m3=l.rho,)))
        @test f.converged
        @test isapprox(f.P,q.P_Pa;rtol=1e-8)
        @test isapprox(f.ln_phi_k,l.ln_phi_k;rtol=1e-7,atol=1e-7)
        invt = pcsaft_Prho(merge(q,(rho_kg_m3=l.rho,)))
        @test invt.converged
        if invt.converged
            @test isapprox(invt.T,q.T_K;atol=1e-6)
        end
        et = P_pcsaft_eta(merge(q,(eta=l.eta,)))
        @test isapprox(et.rho,l.rho;rtol=1e-11)
        @test alphaV(q).converged
        c = cpcv_ssound(q)
        @test c.converged
        if c.converged
            @test c.ssound>0
            @test c.Cp>c.Cv
        end
    end
    demo = pcsaft_demo((;))
    @test demo.converged
    if demo.converged
        @test isapprox(demo.T_Prho,90.0;atol=1e-5)
    end
end

@testset "Source heat correlations and numerical helpers" begin
    for (key,(temp,cp)) in TitanPCSAFT.SOLID_DATA
        @test length(temp)==length(cp)
        for i in eachindex(temp)
            result = cp_solid((species=[key],T_K=temp[i]))
            @test result.Cpsolid ≈ 4.184*cp[i]
        end
        @test_throws ArgumentError cp_solid((species=[key],T_K=temp[1]-1))
    end
    @test cp0_idealgas_joback((species=["N2"],T_K=77.0)).Cp0_idealgas==16.8
    @test cp0_idealgas_joback((species=["CH4"],T_K=90.729)).Cp0_idealgas ≈ 43.5
    @test cp0_idealgas_joback((species=["C2H6"],T_K=100.0)).Cp0_idealgas ≈ 4.6
    @test cp0_idealgas_joback((species=["C3H8"],T_K=89.49)).Cp0_idealgas ≈ -8.467
    for name in ("ethylphenol","octane","C4H10","C6H6","benzene","CH3CN","HCN")
        @test isfinite(cp0_idealgas_joback((species=[name],T_K=150.0)).Cp0_idealgas)
    end
    @test intext_linear((x=[1,2],y=[2,4],x0=2)).y0==4
    @test intext_linear((x=[1,2],y=[2,4],x0=3)).extrapolated
    @test resol_sys2x2((A=[2.0 0.0;0.0 3.0],B=[4,9])).X ≈ [2,3]
    @test !resol_sys2x2((A=ones(2,2),B=[1,1])).converged
end

@testset "Bubble fugacity and pressure equalities" begin
    m = [1.2414,1.0]
    s = [3.2992,3.7039]
    e = [89.223,150.03]
    mass = [28.0134,16.0425]
    k = [0.0 0.03;0.03 0.0]
    for x1 in (0.05,0.2,0.5,0.8)
        x = [x1,1-x1]
        b = bubble_point(110.0,x,m,s,e,mass,k)
        @test b.converged
        if b.converged
            @test sum(b.y_vapor) ≈ 1
            @test b.rho_liquid_mol_m3>b.rho_vapor_mol_m3
            @test b.P_Pa>0
            @test maximum(abs,log.(x) .+ b.lnphi_liquid .-
                          log.(b.y_vapor) .- b.lnphi_vapor) < 1e-7
            for (rho,xx) in ((b.rho_liquid_mol_m3,x),(b.rho_vapor_mol_m3,b.y_vapor))
                p = evaluate_pressure(110.0,rho,xx,m,s,e,k)
                @test isapprox(p.P_Pa,b.P_Pa;rtol=1e-7,atol=1e-4)
            end
        end
    end
    curve = binary_N2CH4_demo((x_grid=[0.1,0.2,0.3],))
    @test curve.converged
    @test curve.points_completed==3
end