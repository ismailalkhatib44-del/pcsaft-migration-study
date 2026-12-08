using Test
using TitanPCSAFT

const K = [0.0 0.03; 0.03 0.0]
const m = [1.2414,1.0]
const diam = [3.2992,3.7039]
const en = [89.223,150.03]
const mass = [28.0134,16.0425]
const x = [0.2,0.8]

@testset "Database and unit conventions" begin
    db = read_database_pcsaft((;))
    @test length(db.compdatabase)==2
    @test length(db.compdatabase_interac)==1
    p = extract_species_prop((species=["CH4","N2"],))
    @test p.molmass ≈ [0.0160425,0.0280134]
    @test p.species_prop[1].x == -99
    @test interaction_parameters((species=["CH4","N2"],T_K=90.0)).k_ij == K
    @test length(read_database_pcsaft((catalog="cordier",)).compdatabase)==3
    @test size(univ_cst((;)).a)==(3,7)
    @test_throws ArgumentError extract_species_prop((species=["absent"],))
    @test_throws ArgumentError interaction_parameters((species=["N2","propane"],
                                                       T_K=300.0,catalog="protocol"))
end

@testset "Homogeneous state and independent derivatives" begin
    for ph in ("vapor","liquid","stable")
        s = evaluate_state(90.0,1.5e5,x,m,diam,en,mass,K,ph)
        @test s.converged
        if s.converged
            p = evaluate_pressure(90.0,s.rho_mol_m3,x,m,diam,en,K)
            @test p.P_Pa ≈ 1.5e5 rtol=1e-8
            @test p.Z ≈ s.Z rtol=1e-8
            @test p.Ares_J_mol ≈ s.Ares_J_mol rtol=1e-10
            @test sum(x .* s.lnphi) ≈ s.Gres_J_mol/(R*90) atol=1e-10
            @test s.Hres_J_mol-90*s.Sres_PT_J_mol_K ≈ s.Gres_J_mol atol=1e-8
            @test s.Sres_PT_J_mol_K ≈ s.Sres_J_mol_K+R*log(s.Z) atol=1e-10
        end
    end
    s = evaluate_state(298.15,8.0e6,x,m,diam,en,mass,K,"stable")
    @test s.converged
    if s.converged
        r = s.rho_mol_m3
        h = 1e-5
        a(t,d) = evaluate_pressure(t,d,x,m,diam,en,K).Ares_J_mol
        dadr = (a(298.15,r*(1+h))-a(298.15,r*(1-h)))/(2*h*r)
        dadt = (a(298.15*(1+h),r)-a(298.15*(1-h),r))/(2*h*298.15)
        @test s.Z ≈ 1+r*dadr/(R*298.15) rtol=1e-7
        @test -dadt ≈ s.Sres_J_mol_K rtol=1e-7
        sr = evaluate_state(298.15,8.0e6,reverse(x),reverse(m),reverse(diam),
                            reverse(en),reverse(mass),K,"stable")
        @test sr.rho_mol_m3 ≈ s.rho_mol_m3 rtol=1e-10
        @test sr.lnphi ≈ reverse(s.lnphi) rtol=1e-9
    end
    d = evaluate_pressure(300.0,1e-5,x,m,diam,en,K)
    @test abs(d.Z-1)<1e-7
    @test abs(d.Ares_J_mol)<1e-4
end

@testset "Supplied public homogeneous states" begin
    db = read_database_pcsaft((catalog="protocol",))
    lookup = Dict(r.name=>r for r in db.compdatabase)
    rows = readlines(joinpath(@__DIR__,"public_states.csv"))[2:end]
    @test length(rows)==20
    for row in rows
        a = split(row,',';keepempty=true)
        vals = parse.(Float64,a[8:13])
        T = parse(Float64,a[2])+273.15
        P = parse(Float64,a[3])*1e5
        x1 = parse(Float64,a[4])
        components = isempty(a[6]) ? [lookup[a[5]]] : [lookup[a[5]],lookup[a[6]]]
        xx = length(components)==1 ? [1.0] : [x1,1-x1]
        kij = zeros(length(xx),length(xx))
        if length(xx)==2
            kij[1,2] = kij[2,1] = parse(Float64,a[7])
        end
        s = evaluate_state(T,P,xx,[r.numseg for r in components],
            [r.segdiam for r in components],[r.segenerg for r in components],
            [1000*r.molmass for r in components],kij,"stable")
        @test s.converged
        if s.converged
            @test isapprox(s.rho_mol_m3,vals[1];rtol=5e-4,atol=0.02)
            @test isapprox(s.rho_kg_m3,vals[2];rtol=1e-3,atol=0.02)
            @test isapprox(s.Z,vals[3];rtol=5e-4,atol=1e-4)
            @test isapprox(s.Ares_J_mol,vals[4];rtol=1e-3,atol=0.02)
            @test isapprox(s.Hres_J_mol,vals[5];rtol=1e-3,atol=0.05)
            @test isapprox(s.Sres_J_mol_K,vals[6];rtol=1e-3,atol=0.001)
        end
    end
end

@testset "Native routines" begin
    q = (species=["N2","CH4"],x=x,phase="liquid",T_K=90.0,P_Pa=1.5e5)
    a = pcsaft_PT(q)
    @test a.converged
    if a.converged
        qr = merge(q,(rho_kg_m3=a.rho,))
        b = pcsaft_rhoT(qr)
        @test b.P ≈ q.P_Pa rtol=1e-8
        @test b.ln_phi_k ≈ a.ln_phi_k atol=1e-8
        p = P_pcsaft_eta(merge(q,(eta=a.eta,)))
        @test p.rho ≈ a.rho rtol=1e-12
        t = pcsaft_Prho(qr)
        @test t.converged
        if t.converged
            @test t.T ≈ 90.0 atol=1e-5
        end
        @test isfinite(a.hressRT)
        @test alphaV(q).alpha_V>0
        c = cpcv_ssound(q)
        @test c.converged
        if c.converged
            @test c.Cp>c.Cv
            @test c.ssound>0
        end
    end
    demo = pcsaft_demo((;))
    @test demo.converged
    if demo.converged
        @test demo.liquid.rho>demo.vapor.rho
        @test demo.T_Prho ≈ 90.0 atol=1e-5
    end
end

@testset "Correlations and interpolation" begin
    @test cp0_idealgas_joback((species=["N2"],T_K=77.0)).Cp0_idealgas==16.8
    @test cp0_idealgas_joback((species=["CH4"],T_K=100.0)).Cp0_idealgas==44.0
    @test cp0_idealgas_joback((species=["C2H6"],T_K=90.36)).Cp0_idealgas ≈ 2.6
    @test cp0_idealgas_joback((species=["C3H8"],T_K=89.49)).Cp0_idealgas ≈ -8.467
    for name in ("ethylphenol","octane","benzene","C6H6","CH3CN","HCN","C4H10")
        @test isfinite(cp0_idealgas_joback((species=[name],T_K=300.0)).Cp0_idealgas)
    end
    for (name,T,cal) in (("C4H10",12.73,0.484),("C6H6",280.0,31.59),
                        ("CH3CN",220.0,17.73),("HCN",170.20,12.190))
        @test cp_solid((species=[name],T_K=T)).Cpsolid ≈ 4.184*cal
    end
    @test cp_solid((species=["C6H6"],T_K=17.5)).Cpsolid ≈ 4.184*(0.995+2.0)/2
    @test_throws ArgumentError cp_solid((species=["HCN"],T_K=70.0))
    b = intext_linear((x=[1,2],y=[4,7],x0=2.0))
    @test b.y0==7 && b.dydx0==3 && b.d2ydx20==0
    @test intext_linear((x=[1,2],y=[4,7],x0=3.0)).extrapolated
    @test resol_sys2x2((A=[2.0 1.0; 1.0 2.0],B=[3.0,3.0])).X ≈ [1,1]
    @test !resol_sys2x2((A=ones(2,2),B=ones(2))).converged
end

@testset "Binary coexistence" begin
    for z in (0.05,0.3,0.7,0.95)
        xx = [z,1-z]
        b = bubble_point(110.0,xx,m,diam,en,mass,K)
        @test b.converged
        if b.converged
            @test sum(b.y_vapor) ≈ 1.0
            @test b.rho_liquid_mol_m3>b.rho_vapor_mol_m3
            pl = evaluate_pressure(110.0,b.rho_liquid_mol_m3,xx,m,diam,en,K)
            pv = evaluate_pressure(110.0,b.rho_vapor_mol_m3,b.y_vapor,m,diam,en,K)
            @test pl.P_Pa ≈ b.P_Pa rtol=1e-7
            @test pv.P_Pa ≈ b.P_Pa rtol=1e-7
            @test log.(xx) .+ b.lnphi_liquid ≈ log.(b.y_vapor) .+ b.lnphi_vapor atol=1e-7
        end
    end
    curve = binary_N2CH4_demo((T_K=110.0,x_grid=[0.1,0.2,0.3],))
    @test curve.converged
    @test curve.completed==3
end

@testset "Input checks" begin
    @test_throws ArgumentError evaluate_pressure(-1,100,x,m,diam,en,K)
    @test_throws ArgumentError evaluate_pressure(100,0,x,m,diam,en,K)
    @test_throws ArgumentError evaluate_pressure(100,100,[0.1,0.3],m,diam,en,K)
    @test_throws ArgumentError evaluate_pressure(100,100,x,m,diam,en,[0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(100,1e5,x,m,diam,en,mass,K,"solid")
    @test_throws ArgumentError evaluate_state(100,0,x,m,diam,en,mass,K,"liquid")
    @test_throws ArgumentError evaluate_pressure(100,100,x,m,[3.0],en,K)
    @test_throws ArgumentError evaluate_pressure(100,1e10,x,m,diam,en,K)
end