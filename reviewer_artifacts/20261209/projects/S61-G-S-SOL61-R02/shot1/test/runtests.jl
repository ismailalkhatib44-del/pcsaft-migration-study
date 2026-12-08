using Test
using PCSAFT

const R = PCSAFT.R

@testset "Input validation and ideal limit" begin
    k = zeros(1, 1)
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0],
                                                 [1.0], [3.7], [150.0], k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.8],
                                                 [1.0], [3.7], [150.0], k)
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [1.0],
        [1.0], [3.7], [150.0], [16.0], k, "stable")
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.5],
        [1.0, 2.0], [3.7, 3.6], [150.0, 200.0], [0.0 0.1; 0.2 0.0])
    p = evaluate_pressure(300.0, 0.0, [1.0], [1.0], [3.7039], [150.03], k)
    @test p.converged
    @test p.P_Pa == 0.0
    @test p.Z == 1.0
    @test p.Ares_J_mol == 0.0
end

@testset "Public volumetric, Helmholtz, and entropy references" begin
    # Rounded independent public values; no reference values enter the EOS.
    cases = (
        (298.15, 1.0e6, [1.0], [1.2414], [3.2992], [89.223],
         [28.0134], zeros(1, 1), 404.64, -7.9182, -0.1768),
        (298.15, 1.0e7, [1.0], [1.0], [3.7039], [150.03],
         [16.0425], zeros(1, 1), 4815.90, -478.8895, -2.7223),
        (423.15, 1.0e7, [1.0], [2.0020], [3.6184], [208.11],
         [44.0956], zeros(1, 1), 5864.61, -2836.5004, -9.5284),
        (298.15, 8.0e6, [0.5, 0.5], [1.2414, 1.0],
         [3.2992, 3.7039], [89.223, 150.03], [28.0134, 16.0425],
         [0.0 0.03; 0.03 0.0], 3431.49, -177.2957, -1.7182)
    )
    for (T, P, x, m, sig, eps, mass, k, rho_ref, A_ref, S_ref) in cases
        s = evaluate_state(T, P, x, m, sig, eps, mass, k, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho_ref; rtol=0.003)
        @test isapprox(s.Ares_J_mol, A_ref; rtol=0.003, atol=0.02)
        @test isapprox(s.Sres_J_mol_K, S_ref; rtol=0.005, atol=0.005)
        p = evaluate_pressure(T, s.rho_mol_m3, x, m, sig, eps, k)
        @test isapprox(p.P_Pa, P; rtol=2.0e-8)
        @test isapprox(s.Z, P / (s.rho_mol_m3 * R * T); rtol=2.0e-8)
        @test isapprox(s.Sres_TP_J_mol_K,
                       s.Sres_J_mol_K + R * log(s.Z); atol=1.0e-12)
        @test isapprox(s.Gres_J_mol,
                       s.Hres_J_mol - T * s.Sres_TP_J_mol_K; atol=1.0e-8)
        @test isapprox(s.Hres_J_mol - T * s.Sres_J_mol_K,
                       s.Ares_J_mol + R * T * (s.Z - 1.0); atol=1.0e-8)
        @test isapprox(s.Gres_J_mol / (R * T),
                       sum(x .* s.lnphi); atol=1.0e-9)
    end
end

@testset "Independent thermodynamic derivative checks" begin
    T, rho = 310.0, 3200.0
    x = [0.3, 0.7]
    m = [1.0, 2.0020]
    sig = [3.7039, 3.6184]
    eps = [150.03, 208.11]
    mass = [16.0425, 44.0956]
    k = [0.0 0.015; 0.015 0.0]
    p = evaluate_pressure(T, rho, x, m, sig, eps, k)
    dr = rho * 1.0e-5
    ap = evaluate_pressure(T, rho + dr, x, m, sig, eps, k).Ares_J_mol
    am = evaluate_pressure(T, rho - dr, x, m, sig, eps, k).Ares_J_mol
    @test isapprox(p.Z, 1.0 + rho * (ap - am) / (2.0 * dr * R * T);
                   rtol=1.0e-7, atol=1.0e-7)
    if p.P_Pa > 0.0
        state = evaluate_state(T, p.P_Pa, x, m, sig, eps, mass, k, "vapor")
        # Use the returned density: the pressure isotherm may have several roots.
        rd = state.rho_mol_m3
        dt = 0.003
        Ap = evaluate_pressure(T + dt, rd, x, m, sig, eps, k).Ares_J_mol
        Am = evaluate_pressure(T - dt, rd, x, m, sig, eps, k).Ares_J_mol
        fp = Ap / (R * (T + dt))
        fm = Am / (R * (T - dt))
        derivative = (fp - fm) / (2.0 * dt)
        expectedH = R * T * (-T * derivative + state.Z - 1.0)
        @test isapprox(state.Hres_J_mol, expectedH; rtol=2.0e-7, atol=0.002)
        # At fixed density, residual entropy is the negative temperature
        # derivative of dimensional residual Helmholtz energy.
        expectedS = -(Ap - Am) / (2.0 * dt)
        @test isapprox(state.Sres_J_mol_K, expectedS;
                       rtol=2.0e-7, atol=2.0e-5)
    end
end

@testset "Identical components and trace fractions" begin
    pure = evaluate_state(300.0, 2.0e6, [1.0], [1.0], [3.7039],
                          [150.03], [16.0425], zeros(1, 1), "stable")
    for x in ([0.25, 0.75], [0.0, 1.0])
        mix = evaluate_state(300.0, 2.0e6, x, [1.0, 1.0],
            [3.7039, 3.7039], [150.03, 150.03], [16.0425, 16.0425],
            zeros(2, 2), "stable")
        @test isapprox(mix.rho_mol_m3, pure.rho_mol_m3; rtol=1.0e-9)
        @test all(isfinite, mix.lnphi)
        @test isapprox(mix.lnphi[1], mix.lnphi[2]; atol=1.0e-10)
    end
end

@testset "Binary bubble equilibrium" begin
    T = 300.0
    x = [0.5, 0.5]
    m = [2.0020, 3.0576]
    sig = [3.6184, 3.7983]
    eps = [208.11, 236.77]
    mass = [44.0956, 86.1754]
    k = zeros(2, 2)
    b = bubble_point(T, x, m, sig, eps, mass, k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        L = evaluate_state(T, b.P_Pa, x, m, sig, eps, mass, k, "liquid")
        V = evaluate_state(T, b.P_Pa, b.y_vapor, m, sig, eps, mass, k, "vapor")
        @test maximum(abs, log.(x) + L.lnphi -
                           log.(b.y_vapor) - V.lnphi) < 1.0e-7
        @test isapprox(L.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1.0e-6)
        @test isapprox(V.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1.0e-6)
    end
    endpoint = bubble_point(T, [1.0, 0.0], m, sig, eps, mass, k)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end