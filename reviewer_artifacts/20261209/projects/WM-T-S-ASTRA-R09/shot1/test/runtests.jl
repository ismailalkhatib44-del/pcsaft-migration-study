using Test
using TitanPCSAFT

@testset "Source data and correlations" begin
    db = read_database_pcsaft((;))
    @test length(db.compdatabase) == 2
    p = extract_species_prop((species=["N2","CH4"],)).species_prop
    @test p[1].numseg == 1.2414
    @test p[2].segdiam == 3.7039
    @test cp0_idealgas_joback((species=["N2"],T_K=90.0)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species=["CH4"],T_K=100.0)).Cp0_idealgas ≈ 44.0
    @test cp0_idealgas_joback((species=["C2H6"],T_K=100.0)).Cp0_idealgas ≈ 4.6
    @test cp_solid((species=["C6H6"],T_K=90.0)).Cpsolid ≈ 11.430*4.184
    @test cp_solid((species=["CH3CN"],T_K=235.0)).Cpsolid ≈ 20.96*4.184
    @test_throws ArgumentError cp_solid((species=["HCN"],T_K=50.0))
    z = intext_linear((x=[1.0,2.0],y=[4.0,7.0],x0=2.0))
    @test z.y0 == 7
    @test z.dydx0 == 3
    @test resol_sys2x2((A=[2.0 1;1 3],B=[4.0,7])).X ≈ [1.0,2.0]
end

@testset "Public reference states (rounded independent reference)" begin
    pars = Dict{String,Vector{Float64}}()
    for line in readlines(joinpath(@__DIR__,"..","data","component_parameters.csv"))[2:end]
        f = split(line,',')
        pars[f[1]] = parse.(Float64,f[2:5])
    end
    for line in readlines(joinpath(@__DIR__,"..","data","public_reference.csv"))[2:end]
        f = split(line,',';keepempty=true)
        T, P, x1 = parse.(Float64,f[2:4])
        names = isempty(f[6]) ? [f[5]] : [f[5],f[6]]
        x = length(names)==1 ? [1.0] : [x1,1-x1]
        vals = [pars[n] for n in names]
        mass,m,sig,en = ([v[j] for v in vals] for j in 1:4)
        K = zeros(length(names),length(names))
        if length(names)==2
            K[1,2] = K[2,1] = parse(Float64,f[7])
        end
        s = evaluate_state(T,P,x,m,sig,en,mass,K,"stable")
        @test s.converged
        if s.converged
            @test isapprox(s.rho_mol_m3,parse(Float64,f[8]);rtol=3e-4,atol=0.03)
            @test isapprox(s.Z,parse(Float64,f[11]);atol=1.5e-4)
            @test isapprox(s.Ares_J_mol,parse(Float64,f[12]);rtol=5e-4,atol=0.2)
            @test isapprox(s.Hres_J_mol,parse(Float64,f[13]);rtol=5e-4,atol=0.5)
            @test isapprox(s.Sres_J_mol_K,parse(Float64,f[14]);rtol=1e-3,atol=0.01)
            pr = evaluate_pressure(T,s.rho_mol_m3,x,m,sig,en,K)
            @test isapprox(pr.P_Pa,P;rtol=1e-8)
            @test isapprox(sum(x .* s.muskT_k),s.a_reduced+s.Z-1;atol=2e-11)
            @test isapprox(s.Hres_J_mol-T*s.Sres_J_mol_K,
                           s.Ares_J_mol+TitanPCSAFT.R*T*(s.Z-1);atol=1e-8)
            @test isapprox(s.Hres_J_mol-T*s.Sres_PT_J_mol_K,
                           s.Ares_J_mol+TitanPCSAFT.R*T*(s.Z-1-log(s.Z));atol=1e-8)
            @test isapprox(s.Sres_PT_J_mol_K-s.Sres_J_mol_K,
                           TitanPCSAFT.R*log(s.Z);atol=1e-12)
        end
    end
end

@testset "Independent thermodynamic identities" begin
    x,m,sig,en,mass,K = [0.2,0.8],[1.2414,1.0],[3.2992,3.7039],
        [89.223,150.03],[28.0134,16.0425],[0.0 0.03;0.03 0.0]
    T,rho = 250.0,2000.0
    h = 0.02
    lo = evaluate_pressure(T,rho-h,x,m,sig,en,K)
    hi = evaluate_pressure(T,rho+h,x,m,sig,en,K)
    mid = evaluate_pressure(T,rho,x,m,sig,en,K)
    @test isapprox(mid.Z-1,rho*(hi.Ares_J_mol-lo.Ares_J_mol)/(2h*TitanPCSAFT.R*T);rtol=1e-7)
    rev = evaluate_pressure(T,rho,reverse(x),reverse(m),reverse(sig),reverse(en),K[[2,1],[2,1]])
    @test isapprox(mid.P_Pa,rev.P_Pa;rtol=1e-12)
    # Entropy at the density reference is minus the dimensional Helmholtz
    # temperature derivative, with density fixed throughout the difference.
    st = evaluate_state(T,mid.P_Pa,x,m,sig,en,mass,K,"stable")
    @test st.converged
    if st.converged
        hT = T*1e-5
        am = evaluate_pressure(T-hT,st.rho_mol_m3,x,m,sig,en,K).Ares_J_mol
        ap = evaluate_pressure(T+hT,st.rho_mol_m3,x,m,sig,en,K).Ares_J_mol
        @test isapprox(st.Sres_J_mol_K,-(ap-am)/(2hT);rtol=1e-7,atol=1e-8)
    end
    s = evaluate_state(90.0,150000.0,x,m,sig,en,mass,K,"liquid")
    @test s.converged
    if s.converged
        invs = pcsaft_Prho((species=["N2","CH4"],x=x,phase="liquid",
                           P_Pa=150000.0,rho_kg_m3=s.rho_kg_m3,T_guess_K=90.0))
        @test invs.converged
        @test isapprox(invs.T,90.0;atol=1e-5)
    end
    @test_throws ArgumentError evaluate_state(0.0,1e5,x,m,sig,en,mass,K,"liquid")
    @test_throws ArgumentError evaluate_pressure(200.0,10.0,[0.2,0.7],m,sig,en,K)
end

@testset "Binary coexistence" begin
    x = [0.2,0.8]
    m,sig,en,mass,K = [1.2414,1.0],[3.2992,3.7039],
        [89.223,150.03],[28.0134,16.0425],[0.0 0.03;0.03 0.0]
    b = bubble_point(110.0,x,m,sig,en,mass,K)
    @test b.converged
    if b.converged
        @test sum(b.y_vapor) ≈ 1.0
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        @test maximum(abs.(log.(x)+b.lnphi_liquid-log.(b.y_vapor)-b.lnphi_vapor)) < 1e-6
        pl = evaluate_pressure(110.0,b.rho_liquid_mol_m3,x,m,sig,en,K)
        pv = evaluate_pressure(110.0,b.rho_vapor_mol_m3,b.y_vapor,m,sig,en,K)
        @test isapprox(pl.P_Pa,pv.P_Pa;rtol=1e-6)
    end
end