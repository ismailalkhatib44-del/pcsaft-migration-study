using Test
using TitanPCSAFT

const m = [1.2414, 1.0]
const sigma = [3.2992, 3.7039]
const epsilon = [89.223, 150.030]
const mass = [28.0134, 16.0425]
const kij = [0.0 0.03; 0.03 0.0]
const x = [0.2,0.8]

@testset "validation" begin
    @test_throws ArgumentError evaluate_state(-1., 1e5, x, m, sigma, epsilon, mass, kij, "liquid")
    @test_throws ArgumentError evaluate_state(90., 1e5, [0.2,0.7], m, sigma, epsilon, mass, kij, "liquid")
    @test_throws ArgumentError evaluate_state(90., 1e5, x, m, sigma, epsilon, mass, [0.0 0.1; 0.0 0.0], "liquid")
    @test_throws ArgumentError pcsaft_PT((species=["C2H6"], x=[1.], phase="liquid", T_K=90., P_Pa=1e5))
end

@testset "thermodynamic identities and ordering" begin
    s = evaluate_state(90., 150000., x, m, sigma, epsilon, mass, kij, "liquid")
    v = evaluate_state(90., 150000., x, m, sigma, epsilon, mass, kij, "vapor")
    @test s.converged
    @test v.converged
    @test s.rho_mol_m3 > v.rho_mol_m3
    p = evaluate_pressure(90., s.rho_mol_m3, x, m, sigma, epsilon, kij)
    @test p.P_Pa ≈ 150000. rtol=2e-8
    @test s.Hres_J_mol ≈ s.Ares_J_mol + 90*s.Sres_J_mol_K + TitanPCSAFT.R*90*(s.Z-1) rtol=1e-10
    @test s.Gres_J_mol ≈ s.Hres_J_mol - 90*s.Sres_TP_J_mol_K rtol=1e-10
    @test sum(x .* s.lnphi)*TitanPCSAFT.R*90 ≈ s.Gres_J_mol rtol=1e-9
    order = [2,1]
    t = evaluate_state(90., 150000., x[order], m[order], sigma[order],
                       epsilon[order], mass[order], kij[order,order], "liquid")
    @test t.rho_mol_m3 ≈ s.rho_mol_m3 rtol=1e-9
    @test t.lnphi ≈ s.lnphi[order] rtol=1e-8
    rho = 1e-5
    ideal = evaluate_pressure(400., rho, x, m, sigma, epsilon, kij)
    @test ideal.Z ≈ 1.0 atol=1e-7
    @test ideal.P_Pa ≈ rho*TitanPCSAFT.R*400 rtol=1e-7
end

@testset "source inverse and tables" begin
    q = (species=["N2","CH4"], x=x, phase="liquid", T_K=90., P_Pa=150000.)
    s = pcsaft_PT(q)
    inverse = pcsaft_Prho(merge(q, (rho_kg_m3=s.rho,)))
    @test inverse.converged
    @test inverse.T ≈ 90. rtol=2e-6
    @test length(read_database_pcsaft((;)).compdatabase) == 2
    @test cp0_idealgas_joback((species=["N2"], T_K=90.)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species=["CH4"], T_K=100.)).Cp0_idealgas ≈ 44.
    @test cp_solid((species=["C6H6"], T_K=280.)).Cpsolid ≈ 31.59*4.184
    @test cp_solid((species=["C4H10"], T_K=12.73)).Cpsolid ≈ 0.484*4.184
    @test_throws DomainError cp_solid((species=["HCN"], T_K=20.))
    npoints = sum(length(v[1]) for v in values(TitanPCSAFT.SOLID_CP))
    @test npoints == 181
    @test all(length(v[1]) == length(v[2]) for v in values(TitanPCSAFT.SOLID_CP))
    l = intext_linear((grid_x=[0.,1.], grid_y=[1.,3.], x0=1.))
    @test l.y0 == 3.
    @test l.dydx0 == 2.
end

@testset "public methane and bubble" begin
    s = evaluate_state(298.15, 1e6, [1.], [1.], [3.7039], [150.03],
                       [16.0425], zeros(1,1), "stable")
    @test s.converged
    @test s.rho_mol_m3 ≈ 411.07 rtol=0.002
    @test s.Ares_J_mol ≈ -46.8815 rtol=0.005
    @test s.Sres_J_mol_K ≈ -0.2367 atol=0.005
    b = bubble_point(110., [0.2,0.8], m, sigma, epsilon, mass, kij)
    @test b.converged
    if b.converged
        @test sum(b.y_vapor) ≈ 1.
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(110., b.P_Pa, [0.2,0.8], m, sigma, epsilon, mass, kij, "liquid")
        v = evaluate_state(110., b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, kij, "vapor")
        @test maximum(abs.(log.([0.2,0.8]) + l.lnphi - log.(b.y_vapor) - v.lnphi)) < 1e-6
    end
end