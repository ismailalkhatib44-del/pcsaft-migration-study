using Test
using TitanPCSAFT

const TP = TitanPCSAFT

m = [1.2414, 1.0]
sig = [3.2992, 3.7039]
epsk = [89.223, 150.03]
mass = [28.0134, 16.0425]
k = [0.0 0.03; 0.03 0.0]

@testset "Input validation and tabulated source behavior" begin
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(100.0, 1.0, [0.8], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(100.0, 1.0, [0.5, 0.5], m, sig, epsk, [0.0 0.03; 0.04 0.0])
    @test cp_solid((species=["C4H10"], T_K=268.14)).Cpsolid ≈ 31.46 * 4.184
    @test cp_solid((species=["C6H6"], T_K=13.0)).Cpsolid ≈ 0.685 * 4.184
    @test cp_solid((species=["CH3CN"], T_K=220.0)).Cpsolid ≈ 17.73 * 4.184
    @test cp_solid((species=["HCN"], T_K=266.57)).Cpsolid ≈ 16.920 * 4.184
    @test_throws DomainError cp_solid((species=["HCN"], T_K=60.0))
    @test cp0_idealgas_joback((species=["N2"], T_K=77.0)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species=["CH4"], T_K=90.729)).Cp0_idealgas ≈ 43.5
    @test cp0_idealgas_joback((species=["C2H6"], T_K=100.0)).Cp0_idealgas ≈ 4.60
    @test_throws ArgumentError cp0_idealgas_joback((species=["Xe"], T_K=90.0))
    @test intext_linear((grid_x=[1.0,2.0], grid_y=[3.0,5.0], x0=2.0)).y0 == 5.0
    @test intext_linear((grid_x=[1.0,2.0], grid_y=[3.0,5.0], x0=3.0)).extrapolated
    @test resol_sys2x2((A=[1.0 2.0; 2.0 4.0], B=[1.0,2.0])).converged == false
    @test resol_sys2x2((A=[2.0 0.0; 0.0 3.0], B=[4.0,9.0])).X ≈ [2.0,3.0]
    c = univ_cst((;))
    @test size(c.a) == (3,7)
    @test c.b[3,7] == -29.666905585
    @test length(TP.SOLID_TABLES["C4H10"][1]) == 49
    @test length(TP.SOLID_TABLES["C6H6"][1]) == 39
    @test length(TP.SOLID_TABLES["CH3CN"][1]) == 44
    @test length(TP.SOLID_TABLES["HCN"][1]) == 49
end

@testset "Independent thermodynamic identities" begin
    x = [0.35,0.65]
    s = evaluate_state(298.15, 8.0e6, x, m, sig, epsk, mass, k, "stable")
    @test s.converged
    p = evaluate_pressure(298.15, s.rho_mol_m3, x, m, sig, epsk, k)
    @test p.P_Pa ≈ 8.0e6 rtol=1.0e-7
    @test s.P_Pa ≈ s.Z * TP.R * s.T_K * s.rho_mol_m3 rtol=1.0e-12
    @test s.rho_kg_m3 ≈ s.rho_mol_m3 * sum(x .* mass) / 1000
    gres = s.Ares_J_mol + TP.R * s.T_K * (s.Z - 1 - log(s.Z))
    @test s.Hres_J_mol - s.T_K * s.Sres_PT_J_mol_K ≈ gres rtol=1.0e-10
    @test s.Sres_PT_J_mol_K ≈ s.Sres_J_mol_K + TP.R * log(s.Z) rtol=1.0e-12
    @test s.Hres_J_mol - s.T_K * s.Sres_J_mol_K ≈
          s.Ares_J_mol + TP.R * s.T_K * (s.Z - 1) rtol=1.0e-10
    @test sum(x .* s.lnphi) * TP.R * s.T_K ≈ gres rtol=1.0e-10

    pp = TP.parameters(x, m, sig, epsk, k)
    d = 1.0e-5
    ap = TP.pz(s.T_K, s.rho_mol_m3 * (1 + d), pp).a
    am = TP.pz(s.T_K, s.rho_mol_m3 * (1 - d), pp).a
    @test 1 + (ap - am) / (2 * d) ≈ s.Z rtol=2.0e-7
    tp = TP.pz(s.T_K * (1 + d), s.rho_mol_m3, pp).a
    tm = TP.pz(s.T_K * (1 - d), s.rho_mol_m3, pp).a
    h = TP.R * s.T_K * (-(tp - tm) / (2 * d) + s.Z - 1)
    @test s.Hres_J_mol ≈ h rtol=2.0e-7
    # Entropy is minus the dimensional Helmholtz derivative at fixed density.
    entropy_fd = -TP.R * (
        s.T_K * (1 + d) * tp - s.T_K * (1 - d) * tm
    ) / (2 * d * s.T_K)
    @test s.Sres_J_mol_K ≈ entropy_fd rtol=2.0e-7
    # Composition derivative independently approximated at fixed number density.
    pplus = TP.withx(pp, x + [d,-d])
    pminus = TP.withx(pp, x + [-d,d])
    diffmu = (TP.pz(s.T_K, s.rho_mol_m3, pplus).a -
              TP.pz(s.T_K, s.rho_mol_m3, pminus).a) / (2 * d)
    @test s.muskT_k[1] - s.muskT_k[2] ≈ diffmu rtol=2.0e-7

    dilute = evaluate_state(300.0, 1.0, [1.0], [1.0], [3.7039],
                            [150.03], [16.0425], zeros(1,1), "vapor")
    @test dilute.converged
    @test dilute.Z ≈ 1.0 atol=1.0e-6
    @test abs(dilute.Ares_J_mol) < 1.0e-3
end

@testset "Named source interfaces and inverse state" begin
    q = (species=["N2","CH4"], x=[0.2,0.8], phase="liquid", T_K=90.0, P_Pa=1.5e5)
    db = read_database_pcsaft((;))
    @test length(db.compdatabase) == 2
    @test db.compdatabase[1].assoflag == 0
    props = extract_species_prop((species=["N2"],))
    @test props.species_prop[1].x == -99.0
    l = pcsaft_PT(q)
    v = pcsaft_PT(merge(q, (phase="vapor",)))
    @test l.converged && v.converged
    @test l.rho > v.rho
    r = pcsaft_rhoT(merge(q, (rho_kg_m3=l.rho,)))
    @test r.converged
    @test r.P ≈ q.P_Pa rtol=1.0e-7
    inv = pcsaft_Prho(merge(q, (rho_kg_m3=l.rho,)))
    @test inv.converged
    @test inv.T ≈ q.T_K rtol=2.0e-7
    @test alphaV(q).converged
    @test_throws ArgumentError pcsaft_PT(merge(q, (species=["N2","C2H6"],)))
end

@testset "Distinct-phase bubble equilibrium" begin
    b = bubble_point(110.0, [0.3,0.7], m, sig, epsk, mass, k)
    @test b.converged
    if b.converged
        @test sum(b.y_vapor) ≈ 1.0
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(110.0, b.P_Pa, [0.3,0.7], m, sig, epsk, mass, k, "liquid")
        v = evaluate_state(110.0, b.P_Pa, b.y_vapor, m, sig, epsk, mass, k, "vapor")
        @test maximum(abs.(log.([0.3,0.7]) + l.lnphi -
                           log.(b.y_vapor) - v.lnphi)) < 1.0e-7
    end
end

@testset "All supplied public reference states" begin
    datadir = joinpath(@__DIR__, "..", "data")
    parameter_rows = [split(line, ',') for line in readlines(joinpath(datadir, "component_parameters.csv"))[2:end]]
    dict = Dict(String(row[1]) => parse.(Float64, row[2:5]) for row in parameter_rows)
    cases = [split(line, ','; keepempty=true) for line in readlines(joinpath(datadir, "public_tests_egichem.csv"))[2:end]]
    refs = [split(line, ',') for line in readlines(joinpath(datadir, "expected_results.csv"))[2:end]]
    for (q, ref) in zip(cases, refs)
        @test q[1] == ref[1]
        names = q[2] == "pure" ? [q[6]] : [q[6],q[7]]
        components = [dict[String(n)] for n in names]
        M = [c[1] for c in components]
        mm = [c[2] for c in components]
        ss = [c[3] for c in components]
        ee = [c[4] for c in components]
        x = length(names) == 1 ? [1.0] : [parse(Float64,q[5]), 1 - parse(Float64,q[5])]
        kk = zeros(length(names),length(names))
        if length(names) == 2
            kk[1,2] = kk[2,1] = parse(Float64,q[8])
        end
        s = evaluate_state(parse(Float64,q[3]) + 273.15, parse(Float64,q[4]) * 1.0e5,
                           x, mm, ss, ee, M, kk, "stable")
        @test s.converged
        @test s.rho_mol_m3 ≈ parse(Float64,ref[2]) rtol=8.0e-4
        @test s.Z ≈ parse(Float64,ref[5]) atol=1.5e-4
        @test s.Ares_J_mol ≈ parse(Float64,ref[6]) rtol=1.5e-3 atol=0.1
        @test s.Hres_J_mol ≈ parse(Float64,ref[7]) rtol=1.5e-3 atol=0.15
        @test s.Sres_J_mol_K ≈ parse(Float64,ref[8]) rtol=2.0e-3 atol=2.0e-3
    end
end