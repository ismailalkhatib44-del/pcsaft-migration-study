using Test
using TitanPCSAFT

const TESTROOT = normpath(joinpath(@__DIR__, ".."))
function csvrows(path)
    lines = readlines(path)
    header = split(lines[1], ',')
    # Used only for unquoted protocol numeric columns.
    [Dict(header[i] => fields[i] for i in eachindex(header))
     for fields in (split(line, ',') for line in lines[2:end])]
end

@testset "Invalid inputs and retained correlations" begin
    @test_throws ArgumentError evaluate_pressure(0., 100., [1.], [1.], [3.], [100.], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(100., 100., [0.8], [1.], [3.], [100.], zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(100., 100., [1.], [1.,2.], [3.], [100.], zeros(1,1))
    @test cp0_idealgas_joback((species=["N2"], T_K=77.)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species=["CH4"], T_K=100.)).Cp0_idealgas ≈ 44.0
    @test cp0_idealgas_joback((species=["C2H6"], T_K=90.36)).Cp0_idealgas ≈ 2.6
    @test cp_solid((species=["C4H10"], T_K=268.14)).Cpsolid ≈ 31.46*4.184
    @test cp_solid((species=["C6H6"], T_K=13.)).Cpsolid ≈ 0.685*4.184
    @test cp_solid((species=["CH3CN"], T_K=220.)).Cpsolid ≈ 17.73*4.184
    @test cp_solid((species=["HCN"], T_K=266.57)).Cpsolid ≈ 16.920*4.184
    @test_throws DomainError cp_solid((species=["HCN"], T_K=20.))
    @test intext_linear((grid_x=[1.,2.], grid_y=[4.,6.], x0=2.)).y0 == 6.
    @test resol_sys2x2((A=[2. 0.;0. 3.], B=[4.,9.])).X ≈ [2.,3.]
    db = read_database_pcsaft((;))
    @test length(db.compdatabase) == 2
    @test db.compdatabase[1].assoflag == 0
    @test extract_species_prop((species=["CH4"],)).species_prop[1].x == -99.
    @test size(univ_cst((;)).a) == (3,7)
end

@testset "Thermodynamic identities independent of reference rows" begin
    m, sig, eps, mass = [1.2414,1.], [3.2992,3.7039], [89.223,150.03], [28.0134,16.0425]
    x, k = [0.3,0.7], [0. 0.03;0.03 0.]
    T, rho = 298.15, 2500.
    p = evaluate_pressure(T,rho,x,m,sig,eps,k)
    @test p.converged
    h = rho*1e-5
    am = evaluate_pressure(T,rho-h,x,m,sig,eps,k).Ares_J_mol
    ap = evaluate_pressure(T,rho+h,x,m,sig,eps,k).Ares_J_mol
    @test p.Z ≈ 1+rho*(ap-am)/(2h*TitanPCSAFT.R*T) rtol=1e-7
    s = evaluate_state(T,p.P_Pa,x,m,sig,eps,mass,k,"stable")
    @test s.converged
    @test s.rho_mol_m3 ≈ rho rtol=1e-8
    @test sum(x .* s.muskT_k) ≈ s.a_reduced+s.Z-1 atol=1e-10
    @test s.Hres_J_mol ≈ s.Ares_J_mol+T*s.Sres_V_J_mol_K+
          TitanPCSAFT.R*T*(s.Z-1) atol=1e-9
    @test s.Sres_PT_J_mol_K ≈ s.Sres_V_J_mol_K+TitanPCSAFT.R*log(s.Z)
    dilute = evaluate_pressure(300.,1e-6,x,m,sig,eps,k)
    @test dilute.Z ≈ 1 atol=1e-8
    @test abs(dilute.Ares_J_mol) < 1e-5
end

@testset "Frozen public reference rows (rounded observations)" begin
    pars = Dict(
        "N2" => (28.0134,1.2414,3.2992,89.223),
        "CH4" => (16.0425,1.,3.7039,150.030),
        "propane" => (44.0956,2.0020,3.6184,208.110),
        "n-hexane" => (86.1754,3.0576,3.7983,236.770))
    cases = csvrows(joinpath(TESTROOT,"data","public_tests_egichem.csv"))
    expected = csvrows(joinpath(TESTROOT,"data","expected_results.csv"))
    for (c,e) in zip(cases,expected)
        names = c["system"] == "pure" ? [c["component_1"]] :
                                            [c["component_1"],c["component_2"]]
        pp = [pars[n] for n in names]
        x1 = parse(Float64,c["x_component_1"])
        x = length(names)==1 ? [1.] : [x1,1-x1]
        k = zeros(length(names),length(names))
        if length(names)==2
            k[1,2] = k[2,1] = parse(Float64,c["kij"])
        end
        s = evaluate_state(parse(Float64,c["T_C"])+273.15,
                           parse(Float64,c["P_bar"])*1e5,x,
                           [r[2] for r in pp],[r[3] for r in pp],
                           [r[4] for r in pp],[r[1] for r in pp],k,"stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3,parse(Float64,e["molar_density_mol_m3"]);rtol=5e-4,atol=0.02)
        @test isapprox(s.Z,parse(Float64,e["Z_derived"]);atol=2e-4)
        @test isapprox(s.Ares_J_mol,parse(Float64,e["Ares_J_mol"]);rtol=8e-4,atol=0.05)
        @test isapprox(s.Hres_J_mol,parse(Float64,e["Hres_J_mol"]);rtol=8e-4,atol=0.1)
        @test isapprox(s.Sres_J_mol_K,parse(Float64,e["Sres_J_mol_K"]);rtol=0.003,atol=0.003)
    end
end

@testset "Source demo inversion and binary fugacity equality" begin
    q = (species=["N2","CH4"],x=[0.2,0.8],phase="liquid",T_K=90.,P_Pa=1.5e5)
    s = pcsaft_PT(q)
    @test s.converged
    inv = pcsaft_Prho((species=q.species,x=q.x,phase=q.phase,P_Pa=q.P_Pa,rho_kg_m3=s.rho))
    @test inv.converged
    @test inv.T ≈ q.T_K rtol=1e-7
    m,sig,eps,mass,k = [1.2414,1.], [3.2992,3.7039], [89.223,150.03],
                      [28.0134,16.0425], [0. 0.03;0.03 0.]
    x = [0.2,0.8]
    b = bubble_point(110.,x,m,sig,eps,mass,k)
    @test b.converged
    if b.converged
        @test sum(b.y_vapor) ≈ 1.
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(110.,b.P_Pa,x,m,sig,eps,mass,k,"liquid")
        v = evaluate_state(110.,b.P_Pa,b.y_vapor,m,sig,eps,mass,k,"vapor")
        @test maximum(abs.(log.(x)+l.lnphi-log.(b.y_vapor)-v.lnphi)) < 1e-7
    end
end