using Test
using TitanPCSAFT

const TP = TitanPCSAFT
const m = [1.2414, 1.0]
const sig = [3.2992, 3.7039]
const en = [89.223, 150.03]
const masses = [28.0134, 16.0425]
const K = [0.0 0.03; 0.03 0.0]
const x = [0.2, 0.8]

@testset "Thermodynamic identities and pressure derivatives" begin
    s = evaluate_state(298.15, 2e6, x, m, sig, en, masses, K, "stable")
    @test s.converged
    @test isapprox(s.P_Pa, 2e6; rtol = 1e-8)
    p = evaluate_pressure(298.15, s.rho_mol_m3, x, m, sig, en, K)
    @test p.converged
    @test isapprox(p.Z, s.Z; rtol = 1e-12)
    @test isapprox(s.P_Pa, s.rho_mol_m3 * TP.R * 298.15 * s.Z; rtol = 1e-12)
    @test isapprox(s.rho_kg_m3, s.rho_mol_m3 * sum(x .* masses) / 1000; rtol = 1e-12)
    @test isapprox(s.Hres_J_mol,
                   s.Ares_J_mol + 298.15 * s.Sres_J_mol_K +
                   TP.R * 298.15 * (s.Z - 1); atol = 1e-9)
    @test isapprox(s.Gres_J_mol,
                   s.Hres_J_mol - 298.15 * s.Sres_PT_J_mol_K; atol = 1e-9)
    @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol / (TP.R * 298.15); atol = 1e-10)

    h = s.rho_mol_m3 * 1e-4
    a1 = evaluate_pressure(298.15, s.rho_mol_m3 - h, x, m, sig, en, K).Ares_J_mol
    a2 = evaluate_pressure(298.15, s.rho_mol_m3 + h, x, m, sig, en, K).Ares_J_mol
    zfd = 1 + s.rho_mol_m3 * (a2 - a1) / (2h * TP.R * 298.15)
    @test isapprox(zfd, s.Z; rtol = 1e-7)

    hT = 298.15 * 1e-4
    aT1 = evaluate_pressure(298.15 - hT, s.rho_mol_m3, x, m, sig, en, K).Ares_J_mol
    aT2 = evaluate_pressure(298.15 + hT, s.rho_mol_m3, x, m, sig, en, K).Ares_J_mol
    @test isapprox(-(aT2 - aT1) / (2hT), s.Sres_J_mol_K; rtol = 1e-6)

    dilute = evaluate_state(300.0, 0.01, x, m, sig, en, masses, K, "vapor")
    @test dilute.converged
    @test abs(dilute.Z - 1) < 1e-7
    @test maximum(abs.(dilute.lnphi)) < 1e-7
end

@testset "Source interfaces and correlations" begin
    q = (species = ["N2", "CH4"], x = x, phase = "liquid", T_K = 90.0, P_Pa = 1.5e5)
    s = pcsaft_PT(q)
    v = pcsaft_PT(merge(q, (phase = "vapor",)))
    @test s.converged && v.converged
    @test s.rho > v.rho
    direct = pcsaft_rhoT(merge(q, (rho_kg_m3 = s.rho,)))
    @test direct.converged
    @test isapprox(direct.P, q.P_Pa; rtol = 1e-8)
    invs = pcsaft_Prho(merge(q, (rho_kg_m3 = s.rho, T_guess_K = 90.0)))
    @test invs.converged
    @test isapprox(invs.T, 90.0; rtol = 1e-7)
    @test alphaV(q).converged

    @test cp0_idealgas_joback((species = ["N2"], T_K = 77.0)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species = ["CH4"], T_K = 90.729)).Cp0_idealgas ≈ 43.5
    @test cp0_idealgas_joback((species = ["C2H6"], T_K = 100.0)).Cp0_idealgas ≈ 4.6
    @test cp0_idealgas_joback((species = ["C3H8"], T_K = 89.49)).Cp0_idealgas ≈ -8.467
    @test cp_solid((species = ["C4H10"], T_K = 268.14)).Cpsolid ≈ 31.46 * 4.184
    @test cp_solid((species = ["C6H6"], T_K = 13.0)).Cpsolid ≈ 0.685 * 4.184
    @test cp_solid((species = ["CH3CN"], T_K = 220.0)).Cpsolid ≈ 17.73 * 4.184
    @test cp_solid((species = ["HCN"], T_K = 266.57)).Cpsolid ≈ 16.920 * 4.184

    props = extract_species_prop((species = ["CH4"],))
    @test props.species_prop[1].x == -99
    @test props.species_prop[1].molmass == 0.0160425
    @test length(read_database_pcsaft((;)).compdatabase) == 2
    @test size(univ_cst((;)).a) == (3, 7)
    @test intext_linear((x_grid = [1.,2.], y_grid = [3.,5.], x0 = 2.)).y0 == 5
    @test intext_linear((x_grid = [1.,2.], y_grid = [3.,5.], x0 = 3.)).extrapolated
    @test resol_sys2x2((A = [2. 0.; 0. 4.], B = [4.,8.])).X == [2.,2.]
    @test !resol_sys2x2((A = ones(2,2), B = ones(2))).converged
    @test alkane_parameters((molar_mass_g_mol = [16.043],)).sigma_i[1] ≈ 3.7039
    @test gross_parameters((species = ["nitrogen"],)).parameters[1].m == 1.2053
end

@testset "Invalid inputs" begin
    @test_throws ArgumentError evaluate_state(0., 1e5, x, m, sig, en, masses, K, "liquid")
    @test_throws ArgumentError evaluate_state(300., -1., x, m, sig, en, masses, K, "vapor")
    @test_throws ArgumentError evaluate_state(300., 1e5, [0.1,0.1], m, sig, en, masses, K, "stable")
    @test_throws ArgumentError evaluate_state(300., 1e5, [-0.1,1.1], m, sig, en, masses, K, "stable")
    @test_throws ArgumentError evaluate_state(300., 1e5, x, [1.], sig, en, masses, K, "stable")
    @test_throws ArgumentError evaluate_state(300., 1e5, x, m, sig, en, masses, [0. 0.1;0.2 0.], "stable")
    @test_throws ArgumentError pcsaft_PT((species=["N2","C2H6"], x=x, phase="liquid", T_K=90., P_Pa=1e5))
    @test_throws DomainError cp_solid((species=["HCN"], T_K=10.,))
end

@testset "Binary fugacity balance" begin
    b = bubble_point(110.0, x, m, sig, en, masses, K)
    @test b.converged
    if b.converged
        @test sum(b.y_vapor) ≈ 1
        @test all(b.y_vapor .>= 0)
        l = evaluate_state(110., b.P_Pa, x, m, sig, en, masses, K, "liquid")
        v = evaluate_state(110., b.P_Pa, b.y_vapor, m, sig, en, masses, K, "vapor")
        @test l.converged && v.converged
        @test l.rho_mol_m3 > v.rho_mol_m3 * 1.0001
        @test maximum(abs.(log.(x) + l.lnphi - log.(b.y_vapor) - v.lnphi)) < 1e-6
    end
end

@testset "Twenty supplied public states" begin
    folder = joinpath(@__DIR__, "..", "data")
    params = Dict{String,Vector{Float64}}()
    for line in readlines(joinpath(folder, "component_parameters.csv"))[2:end]
        f = split(line, ',')
        params[f[1]] = parse.(Float64, f[2:5])
    end
    expected = Dict{String,Vector{Float64}}()
    for line in readlines(joinpath(folder, "expected_results.csv"))[2:end]
        f = split(line, ',')
        expected[f[1]] = parse.(Float64, f[2:8])
    end
    for line in readlines(joinpath(folder, "public_tests_egichem.csv"))[2:end]
        f = split(line, ','; keepempty = true)
        names = isempty(f[7]) ? [String(f[6])] : [String(f[6]), String(f[7])]
        rows = [params[name] for name in names]
        xx = length(names) == 1 ? [1.0] : [parse(Float64, f[5]), 1 - parse(Float64, f[5])]
        kk = length(names) == 1 ? zeros(1,1) : [0. parse(Float64,f[8]); parse(Float64,f[8]) 0.]
        s = evaluate_state(parse(Float64,f[3]) + 273.15, parse(Float64,f[4]) * 1e5,
                           xx, [r[2] for r in rows], [r[3] for r in rows],
                           [r[4] for r in rows], [r[1] for r in rows], kk, "stable")
        e = expected[f[1]]
        @test s.converged
        @test isapprox(s.rho_mol_m3, e[1]; rtol = 8e-4)
        @test isapprox(s.Z, e[4]; atol = 2e-4)
        @test isapprox(s.Ares_J_mol, e[5]; rtol = 2e-3, atol = 0.1)
        @test isapprox(s.Hres_J_mol, e[6]; rtol = 2e-3, atol = 0.2)
        @test isapprox(s.Sres_J_mol_K, e[7]; rtol = 3e-3, atol = 0.005)
    end
end