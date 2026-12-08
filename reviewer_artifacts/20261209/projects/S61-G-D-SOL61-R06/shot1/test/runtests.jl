using Test
using PCSAFT

const GAS_R = 8.31446261815324

# The frozen reference data is used only in this test file.
const COMPONENTS = (
    (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    (mass=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770),
)

# component indices, T/K, P/Pa, x1, rho/mol m^-3, Z, Ares, Hres, Sres(T,v)
const PUBLIC_ROWS = (
    (1, 0, 298.15, 1.0e6, 1.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 1.0e7, 1.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 1.0e6, 1.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 1.0e7, 1.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 1.0e6, 1.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 1.0e7, 1.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 1.0e6, 1.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 1.0e7, 1.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 2.0e6, 0.50, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 8.0e6, 0.25, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 8.0e6, 0.50, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 8.0e6, 0.75, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 2.0e6, 0.50, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 8.0e6, 0.25, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 8.0e6, 0.50, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 8.0e6, 0.75, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 2.0e6, 0.50, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 8.0e6, 0.25, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 8.0e6, 0.50, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 8.0e6, 0.75, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
)

function fixture(first_component, second_component, x1)
    ids = second_component == 0 ?
          [first_component] : [first_component, second_component]
    components = [COMPONENTS[i] for i in ids]
    x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
    m = [c.m for c in components]
    sigma = [c.sigma for c in components]
    epsilon = [c.epsilon for c in components]
    masses = [c.mass for c in components]
    kij = zeros(length(ids), length(ids))
    if first_component == 1 && second_component == 2
        kij[1, 2] = kij[2, 1] = 0.030
    end
    return (x=x, m=m, sigma=sigma, epsilon=epsilon, masses=masses, kij=kij)
end

@testset "Frozen public homogeneous states" begin
    for (number, row) in enumerate(PUBLIC_ROWS)
        i, j, T, P, x1, density, Z, A, H, S = row
        f = fixture(i, j, x1)
        @testset "Reference row $number" begin
            q = evaluate_state(
                T, P, f.x, f.m, f.sigma, f.epsilon, f.masses, f.kij, "stable"
            )
            @test q.converged
            if q.converged
                # Allow displayed rounding and the change to the required R
                # and exact modern Avogadro constant.
                @test isapprox(q.rho_mol_m3, density; rtol=5.0e-4, atol=0.03)
                @test isapprox(q.Z, Z; rtol=3.0e-4, atol=1.0e-4)
                @test isapprox(q.Ares_J_mol, A; rtol=5.0e-4, atol=0.15)
                @test isapprox(q.Hres_J_mol, H; rtol=8.0e-4, atol=0.5)
                @test isapprox(q.Sres_J_mol_K, S; rtol=8.0e-4, atol=0.005)
                @test isapprox(P, q.rho_mol_m3 * GAS_R * T * q.Z; rtol=2.0e-9)
                fixed = evaluate_pressure(
                    T, q.rho_mol_m3, f.x, f.m, f.sigma, f.epsilon, f.kij
                )
                @test fixed.converged
                @test isapprox(fixed.P_Pa, P; rtol=2.0e-9)
                @test isapprox(fixed.Ares_J_mol, q.Ares_J_mol; rtol=2.0e-11, atol=1.0e-8)
            end
        end
    end
end

@testset "Thermodynamic derivatives and identities" begin
    f = fixture(2, 3, 0.4)
    T = 423.15
    P = 8.0e6
    q = evaluate_state(
        T, P, f.x, f.m, f.sigma, f.epsilon, f.masses, f.kij, "stable"
    )
    @test q.converged
    if q.converged
        density = q.rho_mol_m3
        dr = density * 1.0e-5
        plus = evaluate_pressure(T, density + dr, f.x, f.m, f.sigma, f.epsilon, f.kij)
        minus = evaluate_pressure(T, density - dr, f.x, f.m, f.sigma, f.epsilon, f.kij)
        middle = evaluate_pressure(T, density, f.x, f.m, f.sigma, f.epsilon, f.kij)
        da_dr = (plus.Ares_J_mol - minus.Ares_J_mol) / (2.0 * dr * GAS_R * T)
        @test isapprox(1.0 + density * da_dr, q.Z; rtol=2.0e-6, atol=1.0e-8)
        dp_dr = (plus.P_Pa - minus.P_Pa) / (2.0 * dr)
        @test isapprox(dp_dr, middle.dP_drho_Pa_m3_mol; rtol=2.0e-6)

        dt = T * 1.0e-5
        hot = evaluate_pressure(T + dt, density, f.x, f.m, f.sigma, f.epsilon, f.kij)
        cold = evaluate_pressure(T - dt, density, f.x, f.m, f.sigma, f.epsilon, f.kij)
        da_dt = (
            hot.Ares_J_mol / (GAS_R * (T + dt)) -
            cold.Ares_J_mol / (GAS_R * (T - dt))
        ) / (2.0 * dt)
        calculated_h = GAS_R * T * (-T * da_dt + q.Z - 1.0)
        @test isapprox(calculated_h, q.Hres_J_mol; rtol=2.0e-6, atol=1.0e-5)

        # Sres(T,v) is the negative fixed-density derivative of Ares.
        calculated_s = -(hot.Ares_J_mol - cold.Ares_J_mol) / (2.0 * dt)
        @test isapprox(calculated_s, q.Sres_J_mol_K; rtol=2.0e-6, atol=1.0e-7)
        @test isapprox(
            q.Sres_PT_J_mol_K,
            q.Sres_J_mol_K + GAS_R * log(q.Z);
            rtol=1.0e-12, atol=1.0e-12
        )
        @test isapprox(
            q.Hres_J_mol - T * q.Sres_J_mol_K,
            q.Ares_J_mol + GAS_R * T * (q.Z - 1.0);
            rtol=1.0e-10, atol=1.0e-8
        )

        # Gibbs energy requires the entropy with the same T,P reference.
        gibbs_from_caloric = q.Hres_J_mol - T * q.Sres_PT_J_mol_K
        gibbs_from_fugacity = GAS_R * T * sum(f.x .* q.lnphi)
        @test isapprox(gibbs_from_caloric, gibbs_from_fugacity; rtol=1.0e-10, atol=1.0e-8)
        @test isapprox(q.Gres_J_mol, gibbs_from_caloric; rtol=1.0e-10, atol=1.0e-8)
        @test isapprox(q.rho_mass_kg_m3,
                       density * sum(f.x .* f.masses) / 1000.0; rtol=1.0e-12)

        permutation = [2, 1]
        reversed = evaluate_state(
            T, P, f.x[permutation], f.m[permutation],
            f.sigma[permutation], f.epsilon[permutation],
            f.masses[permutation], f.kij[permutation, permutation], "stable"
        )
        @test reversed.converged
        if reversed.converged
            @test isapprox(reversed.rho_mol_m3, density; rtol=1.0e-10)
            @test isapprox(reversed.Hres_J_mol, q.Hres_J_mol; rtol=1.0e-10)
            @test isapprox(reversed.lnphi, q.lnphi[permutation]; rtol=1.0e-10, atol=1.0e-11)
        end
    end
end

@testset "Dilute limit and input validation" begin
    f = fixture(2, 0, 1.0)
    q = evaluate_pressure(300.0, 0.0, f.x, f.m, f.sigma, f.epsilon, f.kij)
    @test q.converged
    @test q.P_Pa == 0.0
    @test q.Z == 1.0
    @test q.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1.0e-7, f.x, f.m, f.sigma, f.epsilon, f.kij)
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-10)

    @test_throws ArgumentError evaluate_state(
        0.0, 1.0e5, f.x, f.m, f.sigma, f.epsilon, f.masses, f.kij, "stable"
    )
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, f.x, f.m, f.sigma, f.epsilon, f.masses, f.kij, "stable"
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [0.5], f.m, f.sigma, f.epsilon, f.masses, f.kij, "stable"
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, f.x, f.m, f.sigma, f.epsilon, f.masses, f.kij, "unknown"
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, f.x, f.m, f.sigma, f.epsilon, f.kij
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0e9, f.x, f.m, f.sigma, f.epsilon, f.kij
    )

    b = fixture(1, 2, 0.5)
    asymmetric = [0.0 0.03; 0.02 0.0]
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, b.x, b.m, b.sigma, b.epsilon, asymmetric
    )
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, b.x, b.m, b.sigma, b.epsilon, zeros(1, 1)
    )
    @test_throws ArgumentError bubble_point(
        300.0, f.x, f.m, f.sigma, f.epsilon, f.masses, f.kij
    )
end

@testset "Binary bubble equilibrium and pure endpoint" begin
    f = fixture(3, 4, 0.5)
    T = 300.0
    bubble = bubble_point(T, f.x, f.m, f.sigma, f.epsilon, f.masses, f.kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
        @test all(v -> 0.0 < v < 1.0, bubble.y_vapor)
        liquid = evaluate_state(
            T, bubble.P_Pa, f.x, f.m, f.sigma, f.epsilon, f.masses, f.kij, "liquid"
        )
        vapor = evaluate_state(
            T, bubble.P_Pa, bubble.y_vapor, f.m, f.sigma,
            f.epsilon, f.masses, f.kij, "vapor"
        )
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            @test isapprox(liquid.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=2.0e-8)
            @test isapprox(vapor.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=2.0e-8)
            residual = log.(f.x) + liquid.lnphi -
                       log.(bubble.y_vapor) - vapor.lnphi
            @test maximum(abs, residual) <= 2.0e-7
        end
    end

    endpoint = [1.0, 0.0]
    pure = bubble_point(T, endpoint, f.m, f.sigma, f.epsilon, f.masses, f.kij)
    @test pure.converged
    if pure.converged
        @test pure.y_vapor == endpoint
        @test pure.rho_liquid_mol_m3 > pure.rho_vapor_mol_m3
        liquid = evaluate_state(
            T, pure.P_Pa, endpoint, f.m, f.sigma,
            f.epsilon, f.masses, f.kij, "liquid"
        )
        vapor = evaluate_state(
            T, pure.P_Pa, endpoint, f.m, f.sigma,
            f.epsilon, f.masses, f.kij, "vapor"
        )
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            @test abs(liquid.lnphi[1] - vapor.lnphi[1]) <= 1.0e-7
        end
    end

    supercritical = bubble_point(
        1000.0, endpoint, f.m, f.sigma, f.epsilon, f.masses, f.kij
    )
    @test !supercritical.converged
end