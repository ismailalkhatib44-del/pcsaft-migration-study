using Test
using TitanPCSAFT

@testset "Scalar derivative execution protocol" begin
    a = TitanPCSAFT.Jet(2.0, [1.0, 0.0])
    @test (a^0).v == 1.0
    @test (a^0).d == [0.0, 0.0]
    @test (a^2).v == 4.0
    @test (a^2).d == [4.0, 0.0]
    @test (a^-1).d == [-0.25, 0.0]
    @test inv(a).d == [-0.25, 0.0]
    @test exp(a).d[1] ≈ exp(2.0)
    @test log1p(a).d[1] ≈ 1/3
    @test isfinite(a)
end

@testset "Pure and binary finite output boundary" begin
    for (x,m,sig,en,masses,kij) in (
        ([1.0],[1.2414],[3.2992],[89.223],[28.0134],zeros(1,1)),
        ([1.0],[1.0],[3.7039],[150.030],[16.0425],zeros(1,1)),
        ([0.5,0.5],[1.2414,1.0],[3.2992,3.7039],
         [89.223,150.030],[28.0134,16.0425],[0.0 0.03;0.03 0.0]))
        s = evaluate_state(298.15, 1e6, x, m, sig, en, masses, kij, "stable")
        @test s.converged
        @test all(isfinite, (s.rho_mol_m3,s.rho_kg_m3,s.Z,
                             s.Ares_J_mol,s.Hres_J_mol,s.Sres_J_mol_K,
                             s.Sres_PT_J_mol_K))
        @test all(isfinite, s.lnphi)
        @test s.molar_density_mol_m3 == s.rho_mol_m3
        @test s.mass_density_kg_m3 == s.rho_kg_m3
    end
end

@testset "Derivative and thermodynamic identities" begin
    m = [1.2414, 1.0]
    sig = [3.2992, 3.7039]
    en = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.35, 0.65]
    T = 298.15
    P = 2e6
    s = evaluate_state(T, P, x, m, sig, en, masses, kij, "stable")
    @test s.converged
    p = evaluate_pressure(T, s.rho_mol_m3, x, m, sig, en, kij)
    @test p.P_Pa ≈ P rtol=1e-7
    @test p.Z ≈ s.Z rtol=1e-9
    R = TitanPCSAFT.R
    G = s.Ares_J_mol + R * T * (s.Z - 1 - log(s.Z))
    @test s.Hres_J_mol - T * s.Sres_PT_J_mol_K ≈ G atol=1e-8
    @test R * T * sum(x .* s.lnphi) ≈ G atol=1e-8
    @test s.Sres_J_mol_K == s.Sres_V_J_mol_K
    @test s.Sres_PT_J_mol_K - s.Sres_V_J_mol_K ≈ R * log(s.Z) atol=1e-12
    dc = s.rho_mol_m3 * 1e-5
    ap = evaluate_pressure(T, s.rho_mol_m3 + dc, x, m, sig, en, kij).Ares_J_mol
    am = evaluate_pressure(T, s.rho_mol_m3 - dc, x, m, sig, en, kij).Ares_J_mol
    @test s.Z - 1 ≈ s.rho_mol_m3 * (ap - am) / (2 * dc * R * T) rtol=2e-6
    dt = T * 1e-5
    ap = evaluate_pressure(T + dt, s.rho_mol_m3, x, m, sig, en, kij).Ares_J_mol
    am = evaluate_pressure(T - dt, s.rho_mol_m3, x, m, sig, en, kij).Ares_J_mol
    Hfd = s.Ares_J_mol - T * (ap - am) / (2 * dt) + R * T * (s.Z - 1)
    @test Hfd ≈ s.Hres_J_mol rtol=2e-6
    @test -(ap - am) / (2 * dt) ≈ s.Sres_V_J_mol_K rtol=2e-6
    order = [2, 1]
    reversed = evaluate_state(T, P, x[order], m[order], sig[order],
                              en[order], masses[order], kij[order, order], "stable")
    @test reversed.rho_mol_m3 ≈ s.rho_mol_m3 rtol=1e-8
    @test reversed.lnphi[order] ≈ s.lnphi rtol=1e-8
    @test reversed.Sres_J_mol_K ≈ s.Sres_J_mol_K rtol=1e-8
end

@testset "Entropy references at dense arbitrary states" begin
    for (T,P,x,m,sig,en,masses,kij) in (
        (410.0,7e6,[1.0],[2.1],[3.65],[205.0],[45.0],zeros(1,1)),
        (520.0,9e6,[0.4,0.6],[2.0,3.2],[3.6,3.85],
         [208.0,240.0],[44.0,88.0],[0.0 0.02;0.02 0.0]))
        s = evaluate_state(T,P,x,m,sig,en,masses,kij,"stable")
        dt = T * 1e-5
        Aplus = evaluate_pressure(T+dt,s.rho_mol_m3,x,m,sig,en,kij).Ares_J_mol
        Aminus = evaluate_pressure(T-dt,s.rho_mol_m3,x,m,sig,en,kij).Ares_J_mol
        @test s.Sres_J_mol_K ≈ -(Aplus-Aminus)/(2*dt) rtol=3e-6
        @test s.Sres_PT_J_mol_K ≈ s.Sres_J_mol_K + TitanPCSAFT.R*log(s.Z) atol=1e-12
        @test s.Hres_J_mol - T*s.Sres_J_mol_K ≈
              s.Ares_J_mol + TitanPCSAFT.R*T*(s.Z-1) atol=1e-8
    end
end

@testset "Native source scope, inverse and tables" begin
    db = read_database_pcsaft((;))
    @test [row.name for row in db.compdatabase] == ["N2", "CH4"]
    extracted = extract_species_prop((species=["N2"],))
    @test extracted.species_prop[1].x == -99
    @test extracted.species_prop[1].segenerg == 89.223
    q = (species=["N2","CH4"], x=[0.2,0.8],
         phase="liquid", T_K=90.0, P_Pa=150000.0)
    s = pcsaft_PT(q)
    @test s.converged
    p = pcsaft_rhoT(merge(q, (rho_kg_m3=s.rho,)))
    @test p.P ≈ q.P_Pa rtol=1e-7
    @test p.Sres_J_mol_K ≈ s.Sres_J_mol_K rtol=1e-7
    @test s.Sres_PT_J_mol_K - s.Sres_J_mol_K ≈
          TitanPCSAFT.R_source * log(s.Z) atol=1e-12
    inverse = pcsaft_Prho(merge(q, (rho_kg_m3=s.rho, T_guess_K=100.0)))
    @test inverse.T ≈ q.T_K rtol=1e-6
    @test isfinite(alphaV(q).alpha_V)
    @test cp0_idealgas_joback((species=["N2"],T_K=77.0)).Cp0_idealgas == 16.8
    @test cp0_idealgas_joback((species=["CH4"],T_K=100.0)).Cp0_idealgas ≈ 44.0
    @test cp0_idealgas_joback((species=["C2H6"],T_K=90.36)).Cp0_idealgas ≈ 2.6
    for (name, count) in (("C4H10",49),("C6H6",39),("CH3CN",44),("HCN",49))
        tt, cp = TitanPCSAFT.SOLID_TABLES[name]
        @test length(tt) == length(cp) == count
        @test cp_solid((species=[name],T_K=last(tt))).Cpsolid ≈ 4.184 * last(cp)
        @test_throws DomainError cp_solid((species=[name],T_K=last(tt)+1))
    end
    @test intext_linear((grid_x=[1.0,2.0],grid_y=[3.0,5.0],x0=2.0)).y0 == 5.0
    @test resol_sys2x2((A=[2.0 0.0;0.0 3.0],B=[4.0,9.0])).X == [2.0,3.0]
    @test !resol_sys2x2((A=[1.0 1.0;1.0 1.0],B=[2.0,2.0])).converged
    @test size(univ_cst((;)).a) == (3,7)
    @test alkane_parameters((M_g_mol=16.043,)).sigma_A == 3.7039
    @test_throws ArgumentError pcsaft_PT(merge(q, (species=["N2","C2H6"],)))
end

@testset "Input rejection" begin
    @test_throws ArgumentError evaluate_pressure(0.0,1.0,[1.0],[1.0],[3.7],[150.0],zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(90.0,-1.0,[1.0],[1.0],[3.7],[150.0],zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(90.0,1.0,[0.8],[1.0],[3.7],[150.0],zeros(1,1))
    @test_throws ArgumentError evaluate_pressure(90.0,1.0,[0.5,0.5],[1.0,1.0],[3.7,3.7],[150.0,150.0],[0.0 0.1;0.0 0.0])
end

@testset "Bubble equilibrium is nontrivial" begin
    q = (species=["N2","CH4"], x=[0.2,0.8], T_K=110.0)
    b = native_bubble_point(q)
    @test b.converged
    if b.converged
        @test sum(b.y) ≈ 1 atol=1e-12
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 * 1.0001
        @test maximum(abs.(log.(q.x) + b.lnphi_liquid -
                           log.(b.y) - b.lnphi_vapor)) < 1e-8
    end
end

@testset "Entry-file direct inclusion" begin
    sandbox = Module(:PCSAFTDirectIncludeCheck)
    Base.include(sandbox, joinpath(@__DIR__, "..", "src", "TitanPCSAFT.jl"))
    api = getproperty(sandbox, :TitanPCSAFT)
    s = Base.invokelatest(api.evaluate_state, 298.15, 1e6,
                         [1.0], [1.0], [3.7039], [150.030],
                         [16.0425], zeros(1,1), "stable")
    @test s.converged
    @test isfinite(s.Hres_J_mol)
    @test isfinite(s.Sres_J_mol_K)
end