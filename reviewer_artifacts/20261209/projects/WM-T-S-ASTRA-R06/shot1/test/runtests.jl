using Test
using TitanPCSAFT

const TP = TitanPCSAFT

@testset "Data and standalone source correlations" begin
    d = read_database_pcsaft((;))
    @test length(d.compdatabase) == 2
    @test length(d.compdatabase_interac) == 1
    @test extract_species_prop((species=["CH4"],)).species_prop[1].molmass == 0.0160425
    @test cp0_idealgas_joback((species=["N2"],T_K=90.0)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species=["CH4"],T_K=100.0)).Cp0_idealgas == 44.0
    @test cp0_idealgas_joback((species=["C2H6"],T_K=100.0)).Cp0_idealgas == 4.60
    @test cp_solid((species=["C4H10"],T_K=268.14)).Cpsolid ≈ 31.46*4.184
    @test cp_solid((species=["C6H6"],T_K=100.0)).Cpsolid ≈ 12.050*4.184
    @test cp_solid((species=["CH3CN"],T_K=220.0)).Cpsolid ≈ 17.73*4.184
    @test cp_solid((species=["HCN"],T_K=79.79)).Cpsolid ≈ 6.795*4.184
    @test_throws ArgumentError cp_solid((species=["C4H10"],T_K=300.0))
    @test_throws ArgumentError extract_species_prop((species=["C2H6"],))
    @test intext_linear((x=[0.,1.],y=[1.,3.],x0=1.)).y0 == 3
    @test resol_sys2x2((A=[2. 0.;0. 4.],B=[4.,8.])).X == [2.,2.]
    @test size(univ_cst((;)).a) == (3,7)
end

@testset "Public rounded reference values" begin
    file = joinpath(@__DIR__,"..","data","public_states.csv")
    for line in readlines(file)[2:end]
        v = split(line,',')
        names = isempty(v[6]) ? [String(v[5])] : String.([v[5],v[6]])
        x1 = parse(Float64,v[4])
        x = length(names)==1 ? [1.0] : [x1,1-x1]
        T,P = parse(Float64,v[2]),parse(Float64,v[3])
        model = TP.named_model((species=names,x=x,dataset="protocol"),T)
        p = model.p
        r = evaluate_state(T,P,x,p.m,p.s,p.e,p.M,p.k,"stable")
        @test r.converged
        if r.converged
            @test isapprox(r.rho_mol_m3,parse(Float64,v[8]);rtol=0.003)
            @test isapprox(r.Z,parse(Float64,v[11]);atol=0.0006,rtol=0.002)
            @test isapprox(r.Ares_J_mol,parse(Float64,v[12]);atol=0.1,rtol=0.003)
            @test isapprox(r.Hres_J_mol,parse(Float64,v[13]);atol=0.3,rtol=0.003)
            @test isapprox(r.Sres_J_mol_K,parse(Float64,v[14]);atol=0.004,rtol=0.003)
            back = evaluate_pressure(T,r.rho_mol_m3,x,p.m,p.s,p.e,p.k)
            @test isapprox(back.P_Pa,P;rtol=3e-9)
            @test isapprox(r.Hres_J_mol-T*r.Sres_PT_J_mol_K,r.Gres_J_mol;atol=1e-8)
            @test isapprox(r.Sres_PT_J_mol_K-r.Sres_J_mol_K,TP.R*log(r.Z);atol=1e-12)
            @test isapprox(r.Hres_J_mol-T*r.Sres_J_mol_K,
                           r.Ares_J_mol+TP.R*T*(r.Z-1);atol=1e-8)
            @test isapprox(TP.R*T*sum(x.*r.lnphi),r.Gres_J_mol;atol=1e-8)
        end
    end
end

@testset "Independent thermodynamic identities and component ordering" begin
    p = TP.parameters([0.3,0.7],[1.2414,1.0],[3.2992,3.7039],
                      [89.223,150.03],[28.0134,16.0425],[0.0 0.03;0.03 0.0])
    T,n = 180.0,4000.0
    z = TP.eos(T,n,p)
    h = n*1e-5
    derivative = (TP.eos(T,n+h,p).a-TP.eos(T,n-h,p).a)/(2h)
    @test isapprox(z.Z,1+n*derivative;rtol=1e-7,atol=1e-8)
    dt = T*1e-5
    entropy_fd = -(TP.R*(T+dt)*TP.eos(T+dt,n,p).a -
                   TP.R*(T-dt)*TP.eos(T-dt,n,p).a)/(2dt)
    fixed = TP.at_density(T,n,p)
    @test fixed.converged
    @test isapprox(fixed.Sres_J_mol_K,entropy_fd;rtol=1e-7,atol=1e-8)
    q = (species=["N2","CH4"],x=[0.2,0.8],T_K=90.0,P_Pa=150000.0,phase="liquid")
    a = pcsaft_PT(q)
    b = pcsaft_PT(merge(q,(species=["CH4","N2"],x=[0.8,0.2])))
    @test a.converged && b.converged
    if a.converged && b.converged
        @test isapprox(a.rho,b.rho;rtol=1e-10)
        @test isapprox(a.ln_phi_k,reverse(b.ln_phi_k);rtol=1e-9,atol=1e-9)
        inverse = pcsaft_Prho(merge(q,(rho_kg_m3=a.rho,)))
        @test inverse.converged
        @test isapprox(inverse.T,90.0;rtol=1e-7)
    end
    dilute = evaluate_pressure(300.0,1e-5,p.x,p.m,p.s,p.e,p.k)
    @test abs(dilute.Z-1) < 1e-7
    @test_throws ArgumentError evaluate_pressure(-1.0,1.0,p.x,p.m,p.s,p.e,p.k)
    @test_throws ArgumentError evaluate_pressure(300.0,1.0,[0.2,0.2],p.m,p.s,p.e,p.k)
end

@testset "Binary coexistence" begin
    p = TP.named_model((species=["N2","CH4"],x=[0.2,0.8]),110.0).p
    r = bubble_point(110.,p.x,p.m,p.s,p.e,p.M,p.k)
    @test r.converged
    if r.converged
        @test sum(r.y_vapor) ≈ 1
        @test r.rho_liquid_mol_m3 > r.rho_vapor_mol_m3
        l = evaluate_state(110.,r.P_Pa,p.x,p.m,p.s,p.e,p.M,p.k,"liquid")
        v = evaluate_state(110.,r.P_Pa,r.y_vapor,p.m,p.s,p.e,p.M,p.k,"vapor")
        @test maximum(abs.(log.(p.x).+l.lnphi.-log.(r.y_vapor).-v.lnphi)) < 1e-7
    end
end