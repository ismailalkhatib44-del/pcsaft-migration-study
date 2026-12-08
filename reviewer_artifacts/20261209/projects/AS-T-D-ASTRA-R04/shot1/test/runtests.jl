using Test
using TitanPCSAFT

const RGAS = TitanPCSAFT.R

@testset "Parameter validation and limiting behavior" begin
    one = [1.0]
    k1 = zeros(1, 1)

    zero_density = evaluate_pressure(300.0, 0.0, one, one, [3.7], [150.0], k1)
    @test zero_density.converged
    @test zero_density.P_Pa == 0.0
    @test zero_density.Z == 1.0
    @test zero_density.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1.0e-7, one, one, [3.7], [150.0], k1)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-8)
    @test abs(dilute.Ares_J_mol) < 1.0e-5

    rho = 2000.0
    sigma = 3.7
    hs = evaluate_pressure(300.0, rho, one, one, [sigma], [0.0], k1)
    d = 0.88 * sigma
    eta = (pi / 6.0) * TitanPCSAFT.NUMBER_DENSITY_FACTOR * rho * d^3
    zcs = (1.0 + eta + eta^2 - eta^3) / (1.0 - eta)^3
    @test hs.converged
    @test isapprox(hs.Z, zcs; rtol=1.0e-12)

    @test_throws ArgumentError evaluate_pressure(
        0.0, 10.0, one, one, [3.7], [150.0], k1)
    @test_throws ArgumentError evaluate_pressure(
        300.0, -10.0, one, one, [3.7], [150.0], k1)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [0.4, 0.4], [1.0, 1.2], [3.7, 3.3],
        [150.0, 90.0], zeros(2, 2))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [-0.1, 1.1], [1.0, 1.2], [3.7, 3.3],
        [150.0, 90.0], zeros(2, 2))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [0.5, 0.5], [1.0], [3.7, 3.3],
        [150.0, 90.0], zeros(2, 2))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [0.5, 0.5], [1.0, 1.2], [3.7, 3.3],
        [150.0, 90.0], [0.0 0.03; 0.04 0.0])
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, one, one, [3.7], [150.0], [16.0], k1, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, one, one, [3.7], [150.0], [16.0], k1, "unknown")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, one, one, [3.7], [150.0], [-16.0], k1, "stable")
    @test_throws DomainError evaluate_pressure(
        300.0, 1.0e8, one, one, [3.7], [150.0], k1)
end

@testset "Pure-fluid state and thermodynamic identities" begin
    T = 298.15
    P = 1.0e6
    x, m, sigma, epsilon, mass, kij =
        [1.0], [1.0], [3.7039], [150.030], [16.0425], zeros(1, 1)
    state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    @test state.converged
    if state.converged
        @test state.rho_mol_m3 > 0.0
        @test state.Z > 0.0
        @test isapprox(state.rho_mass_kg_m3,
            state.rho_mol_m3 * mass[1] * 1.0e-3; rtol=1.0e-14)
        pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test pressure.converged
        @test isapprox(pressure.P_Pa, P; rtol=1.0e-7)
        @test isapprox(pressure.Ares_J_mol, state.Ares_J_mol; rtol=1.0e-12)
        @test isapprox(state.lnphi[1],
            state.Ares_J_mol / (RGAS * T) + state.Z - 1.0 - log(state.Z);
            atol=1.0e-12)
        sid = (state.Hres_J_mol - state.Ares_J_mol) / T -
              RGAS * (state.Z - 1.0)
        @test isapprox(state.Sres_J_mol_K, sid; atol=1.0e-11)
        @test isapprox(state.Sres_PT_J_mol_K,
            sid + RGAS * log(state.Z); atol=1.0e-11)
        @test isapprox(state.Hres_J_mol - T * state.Sres_PT_J_mol_K,
            RGAS * T * state.lnphi[1]; atol=1.0e-9)

        dt = T * 1.0e-4
        lower = evaluate_pressure(T - dt, state.rho_mol_m3, x, m, sigma, epsilon, kij)
        upper = evaluate_pressure(T + dt, state.rho_mol_m3, x, m, sigma, epsilon, kij)
        dA_dT = (upper.Ares_J_mol - lower.Ares_J_mol) / (2.0 * dt)
        h_fd = state.Ares_J_mol - T * dA_dT + RGAS * T * (state.Z - 1.0)
        @test isapprox(state.Hres_J_mol, h_fd; rtol=2.0e-6, atol=1.0e-5)
        @test isapprox(state.Sres_J_mol_K, -dA_dT;
                       rtol=2.0e-6, atol=1.0e-7)

        drho = state.rho_mol_m3 * 1.0e-4
        lower = evaluate_pressure(T, state.rho_mol_m3 - drho, x, m, sigma, epsilon, kij)
        upper = evaluate_pressure(T, state.rho_mol_m3 + drho, x, m, sigma, epsilon, kij)
        z_fd = 1.0 + state.rho_mol_m3 / (RGAS * T) *
               (upper.Ares_J_mol - lower.Ares_J_mol) / (2.0 * drho)
        @test isapprox(state.Z, z_fd; rtol=2.0e-7, atol=1.0e-9)

        changed_mass = evaluate_state(
            T, P, x, m, sigma, epsilon, 2.0 .* mass, kij, "stable")
        @test changed_mass.converged
        @test isapprox(changed_mass.rho_mol_m3, state.rho_mol_m3; rtol=1.0e-12)
        @test isapprox(changed_mass.rho_mass_kg_m3,
                       2.0 * state.rho_mass_kg_m3; rtol=1.0e-12)
    end
end

@testset "Mixture permutation and chemical potentials" begin
    T, P = 345.0, 1.8e6
    x = [0.37, 0.63]
    m = [1.13, 2.73]
    sigma = [3.24, 3.91]
    epsilon = [113.0, 224.0]
    mass = [24.0, 69.0]
    kij = [0.0 0.017; 0.017 0.0]
    original_x = copy(x)
    original_kij = copy(kij)
    state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    reversed = evaluate_state(
        T, P, reverse(x), reverse(m), reverse(sigma), reverse(epsilon),
        reverse(mass), kij[[2, 1], [2, 1]], "stable")
    @test state.converged
    @test reversed.converged
    @test x == original_x
    @test kij == original_kij
    if state.converged && reversed.converged
        @test isapprox(state.rho_mol_m3, reversed.rho_mol_m3; rtol=1.0e-9)
        @test isapprox(state.Ares_J_mol, reversed.Ares_J_mol; rtol=1.0e-9)
        @test isapprox(state.Hres_J_mol, reversed.Hres_J_mol; rtol=1.0e-9)
        @test isapprox(state.lnphi, reverse(reversed.lnphi); rtol=1.0e-8, atol=1.0e-9)
        g = state.Ares_J_mol + RGAS * T * (state.Z - 1.0 - log(state.Z))
        @test isapprox(g, RGAS * T * sum(x .* state.lnphi); atol=1.0e-8)
        @test isapprox(g, state.Hres_J_mol - T * state.Sres_PT_J_mol_K;
                       atol=1.0e-8)

        dt = T * 1.0e-4
        lower = evaluate_pressure(T - dt, state.rho_mol_m3, x, m, sigma, epsilon, kij)
        upper = evaluate_pressure(T + dt, state.rho_mol_m3, x, m, sigma, epsilon, kij)
        s_fd = -(upper.Ares_J_mol - lower.Ares_J_mol) / (2.0 * dt)
        @test isapprox(state.Sres_J_mol_K, s_fd; rtol=2.0e-6, atol=1.0e-7)

        # Independent partial derivative of total residual Gibbs energy at T,P.
        step = 2.0e-5
        for k in 1:2
            np = copy(x)
            nm = copy(x)
            np[k] += step
            nm[k] -= step
            Np, Nm = sum(np), sum(nm)
            xp, xm = np ./ Np, nm ./ Nm
            sp = evaluate_state(T, P, xp, m, sigma, epsilon, mass, kij, "stable")
            sm = evaluate_state(T, P, xm, m, sigma, epsilon, mass, kij, "stable")
            @test sp.converged && sm.converged
            if sp.converged && sm.converged
                Gp = Np * RGAS * T * sum(xp .* sp.lnphi)
                Gm = Nm * RGAS * T * sum(xm .* sm.lnphi)
                mu_fd = (Gp - Gm) / (2.0 * step)
                @test isapprox(mu_fd, RGAS * T * state.lnphi[k];
                               rtol=3.0e-5, atol=2.0e-3)
            end
        end
    end
end

@testset "Titan density branches and binary coexistence" begin
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    liquid = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")
    vapor = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "vapor")
    @test liquid.converged && vapor.converged
    if liquid.converged && vapor.converged
        @test liquid.rho_mol_m3 > vapor.rho_mol_m3
        stable = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "stable")
        @test stable.converged
        if stable.converged
            @test sum(x .* stable.lnphi) <=
                  min(sum(x .* liquid.lnphi), sum(x .* vapor.lnphi)) + 1.0e-9
        end
    end

    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
        @test all(v -> v > 0.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        pl = evaluate_pressure(
            110.0, bubble.rho_liquid_mol_m3, x, m, sigma, epsilon, kij)
        pv = evaluate_pressure(
            110.0, bubble.rho_vapor_mol_m3, bubble.y_vapor, m, sigma, epsilon, kij)
        @test isapprox(pl.P_Pa, bubble.P_Pa; rtol=1.0e-7)
        @test isapprox(pv.P_Pa, bubble.P_Pa; rtol=1.0e-7)
        sl = evaluate_state(110.0, bubble.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        sv = evaluate_state(
            110.0, bubble.P_Pa, bubble.y_vapor, m, sigma, epsilon, mass, kij, "vapor")
        @test sl.converged && sv.converged
        if sl.converged && sv.converged
            residual = log.(x) .+ sl.lnphi .- log.(bubble.y_vapor) .- sv.lnphi
            @test maximum(abs.(residual)) < 1.0e-6
        end
    end

    endpoint = bubble_point(110.0, [0.0, 1.0], m, sigma, epsilon, mass, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
        @test endpoint.fugacity_residual <= 1.0e-8
    end
end