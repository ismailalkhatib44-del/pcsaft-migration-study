using Test
using TitanPCSAFT

@testset "thermodynamic identities and interfaces" begin
    x = [0.3,0.7]
    m = [1.2414,1.0]
    sig = [3.2992,3.7039]
    e = [89.223,150.03]
    M = [28.0134,16.0425]
    k = [0.0 0.03;0.03 0.0]
    T,P = 298.15,8e6
    s = evaluate_state(T,P,x,m,sig,e,M,k,"stable")
    @test s.converged
    if s.converged
        r = evaluate_pressure(T,s.rho_mol_m3,x,m,sig,e,k)
        @test isapprox(r.P_Pa,P;rtol=1e-8)
        @test isapprox(s.Hres_J_mol-T*s.Sres_J_mol_K,
            s.Ares_J_mol+TitanPCSAFT.R*T*(s.Z-1);rtol=1e-10)
        @test isapprox(s.Hres_J_mol-T*s.Sres_TP_J_mol_K,
            s.Ares_J_mol+TitanPCSAFT.R*T*(s.Z-1-log(s.Z));rtol=1e-10)
        @test isapprox(s.Sres_TP_J_mol_K-s.Sres_J_mol_K,
            TitanPCSAFT.R*log(s.Z);atol=1e-12)
        @test isapprox(sum(x.*s.lnphi),
            s.a_reduced+s.Z-1-log(s.Z);atol=1e-11)
        h = 1e-4*T
        ap = evaluate_pressure(T+h,s.rho_mol_m3,x,m,sig,e,k).Ares_J_mol
        am = evaluate_pressure(T-h,s.rho_mol_m3,x,m,sig,e,k).Ares_J_mol
        @test isapprox(s.Sres_J_mol_K,-(ap-am)/(2h);rtol=2e-6,atol=1e-8)
        @test isapprox(s.Hres_J_mol,
            s.Ares_J_mol-T*(ap-am)/(2h)+TitanPCSAFT.R*T*(s.Z-1);rtol=2e-6)
        rev = [2,1]
        z = evaluate_state(T,P,x[rev],m[rev],sig[rev],e[rev],M[rev],k[rev,rev],"stable")
        @test z.converged
        @test isapprox(z.rho_mol_m3,s.rho_mol_m3;rtol=1e-10)
        @test isapprox(z.lnphi,s.lnphi[rev];rtol=1e-9)
    end
    dilute = evaluate_state(300.0,1.0,x,m,sig,e,M,k,"vapor")
    @test dilute.converged
    @test abs(dilute.Z-1)<1e-6
    @test maximum(abs.(dilute.lnphi))<1e-6
    @test_throws ArgumentError evaluate_state(0.0,P,x,m,sig,e,M,k,"stable")
    @test_throws ArgumentError evaluate_pressure(T,1.0,[0.1,0.1],m,sig,e,k)
    @test_throws ArgumentError evaluate_pressure(T,1.0,x,m,sig,e,[0.0 0.1;0.0 0.0])
end

@testset "source correlations and data boundaries" begin
    @test cp0_idealgas_joback((species=["N2"],T_K=90.0)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species=["CH4"],T_K=100.0)).Cp0_idealgas ≈ 44.0
    @test cp0_idealgas_joback((species=["C2H6"],T_K=90.36)).Cp0_idealgas ≈ 2.6
    @test cp_solid((species=["CH3CN"],T_K=220.0)).Cpsolid ≈ 17.73*4.184
    @test cp_solid((species=["C4H10"],T_K=268.14)).Cpsolid ≈ 31.46*4.184
    @test cp_solid((species=["HCN"],T_K=266.57)).Cpsolid ≈ 16.920*4.184
    @test_throws DomainError cp_solid((species=["C6H6"],T_K=281.0))
    @test length(read_database_pcsaft((;)).compdatabase)==2
    @test_throws ArgumentError extract_species_prop((species=["C2H6"],))
    @test length(reference_parameters((;)).parameters)==78
    @test paper_alkane_parameters((molar_mass_g_mol=16.043,)).sigma_A==3.7039
    @test univ_cst((;)).a[1,1]==0.9105631445
    @test intext_linear((x=[1.0,2.0],y=[3.0,5.0],x0=2.0)).y0==5.0
    @test resol_sys2x2((A=[1.0 2.0;3.0 4.0],B=[5.0,11.0])).X ≈ [1.0,2.0]
end

@testset "source density inversion" begin
    q = (species=["N2","CH4"],x=[0.2,0.8],phase="liquid",T_K=90.0,P_Pa=1.5e5)
    s = pcsaft_PT(q)
    @test s.converged
    if s.converged
        back = pcsaft_Prho(merge(q,(rho_kg_m3=s.rho,T_guess_K=90.0)))
        @test back.converged
        @test isapprox(back.T,90.0;rtol=1e-7)
    end
end

@testset "public frozen rows" begin
    pars = Dict{String,Vector{Float64}}()
    root = joinpath(@__DIR__,"..","data")
    for line in readlines(joinpath(root,"component_parameters.csv"))[2:end]
        t = split(line,',')
        pars[t[1]] = parse.(Float64,t[2:5])
    end
    for line in readlines(joinpath(root,"public_states.csv"))[2:end]
        t = split(line,',')
        T,P,xx = parse.(Float64,t[2:4])
        names = isempty(t[6]) ? [t[5]] : [t[5],t[6]]
        x = length(names)==1 ? [1.0] : [xx,1-xx]
        rows = [pars[n] for n in names]
        k = zeros(length(names),length(names))
        if length(names)==2
            k[1,2]=k[2,1]=parse(Float64,t[7])
        end
        z = evaluate_state(T,P,x,[r[2] for r in rows],[r[3] for r in rows],
            [r[4] for r in rows],[r[1] for r in rows],k,"stable")
        @test z.converged
        if z.converged
            # Captured values are rounded and originate from a different implementation.
            @test isapprox(z.rho_mol_m3,parse(Float64,t[8]);rtol=3e-3,atol=0.03)
            @test isapprox(z.Z,parse(Float64,t[10]);rtol=3e-3,atol=6e-5)
            @test isapprox(z.Ares_J_mol,parse(Float64,t[11]);rtol=5e-3,atol=0.2)
            @test isapprox(z.Hres_J_mol,parse(Float64,t[12]);rtol=5e-3,atol=0.5)
            @test isapprox(z.Sres_J_mol_K,parse(Float64,t[13]);rtol=5e-3,atol=0.005)
        end
    end
end

# More expensive VLE check, opt in with TITAN_TEST_BUBBLE=1.
if get(ENV,"TITAN_TEST_BUBBLE","0")=="1"
    @testset "binary fugacity equality" begin
        q = (species=["N2","CH4"],x=[0.2,0.8],T_K=110.0)
        b = binary_N2CH4_demo(q)
        @test b.converged
        if b.converged
            l = pcsaft_PT(merge(q,(phase="liquid",P_Pa=b.P)))
            v = pcsaft_PT(merge(q,(x=b.y,phase="vapor",P_Pa=b.P)))
            @test maximum(abs.(log.(q.x).+l.ln_phi_k.-log.(b.y).-v.ln_phi_k))<1e-6
            @test b.rho_liquid_mol_m3>b.rho_vapor_mol_m3
        end
    end
end