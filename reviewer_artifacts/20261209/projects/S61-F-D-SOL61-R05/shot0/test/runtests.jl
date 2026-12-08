using Test

include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

# Validation fixtures occur only in tests. Production code accepts parameters.
const FIXTURES = (
    (M=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    (M=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    (M=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    (M=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770),
)

# (component 1, component 2 or zero, T, P, x1, kij, rho, Z, Ares, Hres, Sres)
const PUBLIC_ROWS = [
    (1, 0, 298.15, 1.0e6, 1.00, 0.000, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 1.0e7, 1.00, 0.000, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 1.0e6, 1.00, 0.000, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 1.0e7, 1.00, 0.000, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 1.0e6, 1.00, 0.000, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 1.0e7, 1.00, 0.000, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 1.0e6, 1.00, 0.000, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 1.0e7, 1.00, 0.000, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 2.0e6, 0.50, 0.030, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 8.0e6, 0.25, 0.030, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 8.0e6, 0.50, 0.030, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 8.0e6, 0.75, 0.030, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 2.0e6, 0.50, 0.000, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 8.0e6, 0.25, 0.000, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 8.0e6, 0.50, 0.000, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 8.0e6, 0.75, 0.000, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 2.0e6, 0.50, 0.000, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 8.0e6, 0.25, 0.000, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 8.0e6, 0.50, 0.000, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 8.0e6, 0.75, 0.000, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
]

function fixture_parameters(ids)
    return (
        [FIXTURES[i].m for i in ids],
        [FIXTURES[i].sigma for i in ids],
        [FIXTURES[i].epsilon for i in ids],
        [FIXTURES[i].M for i in ids],
    )
end

@testset "Supplied public reference" begin
    for (index, row) in enumerate(PUBLIC_ROWS)
        i, j, T, P, x1, k, erho, ez, ea, eh, es = row
        ids = j == 0 ? [i] : [i, j]
        m, sigma, epsilon, mass = fixture_parameters(ids)
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        kij = j == 0 ? zeros(1, 1) : [0.0 k; k 0.0]
        @testset "PUB-$index" begin
            state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
            @test state.converged
            @test isapprox(state.rho_mol_m3, erho; rtol=0.003, atol=0.05)
            @test isapprox(state.Z, ez; rtol=0.0005, atol=0.0004)
            @test isapprox(state.Ares_J_mol, ea; rtol=0.005, atol=0.5)
            @test isapprox(state.Hres_J_mol, eh; rtol=0.005, atol=1.0)
            @test isapprox(state.Sres_J_mol_K, es; rtol=0.005, atol=0.005)
            pressure = evaluate_pressure(
                T, state.rho_mol_m3, x, m, sigma, epsilon, kij)
            @test pressure.converged
            @test isapprox(pressure.P_Pa, P; rtol=3.0e-9)
            @test isapprox(pressure.Z, state.Z; rtol=1.0e-12)
            @test isapprox(
                state.rho_mass_kg_m3,
                state.rho_mol_m3 * sum(x .* mass) * 1.0e-3;
                rtol=1.0e-13)
        end
    end
end

@testset "Independent thermodynamic consistency" begin
    m, sigma, epsilon, mass = fixture_parameters([3, 4])
    x = [0.3, 0.7]
    kij = [0.0 0.025; 0.025 0.0]
    T, rho = 600.0, 1000.0
    base = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    state = evaluate_state(
        T, base.P_Pa, x, m, sigma, epsilon, mass, kij, "stable")
    @test state.converged
    @test isapprox(state.rho_mol_m3, rho; rtol=3.0e-9)

    drho = rho * 1.0e-4
    plus = evaluate_pressure(T, rho + drho, x, m, sigma, epsilon, kij)
    minus = evaluate_pressure(T, rho - drho, x, m, sigma, epsilon, kij)
    a_rho = (plus.Ares_J_mol - minus.Ares_J_mol) / (2.0 * drho * R * T)
    @test isapprox(base.Z - 1.0, rho * a_rho; rtol=2.0e-6, atol=2.0e-9)
    fd_slope = (plus.P_Pa - minus.P_Pa) / (2.0 * drho)
    @test isapprox(base.dP_drho, fd_slope; rtol=2.0e-6)

    dT = 0.02
    ap = evaluate_pressure(T + dT, rho, x, m, sigma, epsilon, kij).Ares_J_mol /
        (R * (T + dT))
    am = evaluate_pressure(T - dT, rho, x, m, sigma, epsilon, kij).Ares_J_mol /
        (R * (T - dT))
    aT = (ap - am) / (2.0 * dT)
    expected_h = R * T * (-T * aT + base.Z - 1.0)
    @test isapprox(state.Hres_J_mol, expected_h; rtol=2.0e-6, atol=0.002)
    @test isapprox(
        state.Hres_J_mol - state.Ares_J_mol,
        T * state.Sres_J_mol_K + R * T * (state.Z - 1.0);
        rtol=1.0e-11, atol=1.0e-7)
    gres = state.Ares_J_mol + R * T * (state.Z - 1.0 - log(state.Z))
    @test isapprox(
        state.Hres_J_mol - T * state.Sres_PT_J_mol_K,
        gres; rtol=1.0e-11, atol=1.0e-7)
    @test isapprox(
        sum(x .* state.lnphi), gres / (R * T);
        rtol=1.0e-10, atol=1.0e-10)

    # Differentiate extensive residual free energy by changing component
    # mole counts at fixed volume. This independently checks chemical potential.
    volume = 1.0 / rho
    function extensive_residual(moles)
        total = sum(moles)
        xx = moles ./ total
        answer = evaluate_pressure(
            T, total / volume, xx, m, sigma, epsilon, kij)
        return total * answer.Ares_J_mol
    end
    delta = 1.0e-5
    for k in 1:2
        np = copy(x)
        nm = copy(x)
        np[k] += delta
        nm[k] -= delta
        mu = (extensive_residual(np) - extensive_residual(nm)) /
            (2.0 * delta * R * T)
        @test isapprox(
            state.lnphi[k], mu - log(state.Z);
            rtol=2.0e-6, atol=2.0e-8)
    end

    reversed = evaluate_state(
        T, base.P_Pa, reverse(x), reverse(m), reverse(sigma),
        reverse(epsilon), reverse(mass), kij[[2, 1], [2, 1]], "stable")
    @test reversed.converged
    @test isapprox(reversed.rho_mol_m3, state.rho_mol_m3; rtol=2.0e-10)
    @test isapprox(reversed.Hres_J_mol, state.Hres_J_mol; rtol=1.0e-10)
    @test all(isapprox.(reversed.lnphi, reverse(state.lnphi);
        rtol=1.0e-10, atol=1.0e-10))

    zero = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, kij)
    @test zero.converged
    @test zero.P_Pa == 0.0
    @test zero.Z == 1.0
    @test zero.Ares_J_mol == 0.0
    dilute = evaluate_pressure(T, 1.0e-7, x, m, sigma, epsilon, kij)
    @test dilute.converged
    @test abs(dilute.Z - 1.0) < 1.0e-8
    @test abs(dilute.Ares_J_mol) < 1.0e-5

    # Parameters distinct from the public fixtures.
    arbitrary = evaluate_state(
        450.0, 2.0e6, [0.37, 0.63], [0.95, 2.47], [3.12, 4.07],
        [108.4, 217.6], [24.7, 71.3], [0.0 -0.04; -0.04 0.0], "stable")
    @test arbitrary.converged
    arbitrary_pressure = evaluate_pressure(
        450.0, arbitrary.rho_mol_m3, [0.37, 0.63], [0.95, 2.47],
        [3.12, 4.07], [108.4, 217.6], [0.0 -0.04; -0.04 0.0])
    @test isapprox(arbitrary_pressure.P_Pa, 2.0e6; rtol=3.0e-9)
end

@testset "Homogeneous root selection" begin
    m, sigma, epsilon, mass = fixture_parameters([2])
    x, kij = [1.0], zeros(1, 1)
    vapor = evaluate_state(150.0, 8.0e5, x, m, sigma, epsilon, mass, kij, "vapor")
    liquid = evaluate_state(150.0, 8.0e5, x, m, sigma, epsilon, mass, kij, "liquid")
    stable = evaluate_state(150.0, 8.0e5, x, m, sigma, epsilon, mass, kij, "stable")
    @test vapor.converged && liquid.converged && stable.converged
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    @test isapprox(
        stable.lnphi[1], min(vapor.lnphi[1], liquid.lnphi[1]);
        atol=1.0e-8)
end

@testset "Bubble-point coexistence" begin
    for (ids, T, x) in (
        ([2, 3], 150.0, [0.2, 0.8]),
        ([3, 4], 300.0, [0.5, 0.5]),
        ([2, 3], 150.0, [1.0, 0.0]),
    )
        m, sigma, epsilon, mass = fixture_parameters(ids)
        kij = zeros(2, 2)
        bubble = bubble_point(T, x, m, sigma, epsilon, mass, kij)
        @test bubble.converged
        if bubble.converged
            @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
            @test all(z -> z >= 0.0, bubble.y_vapor)
            @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
            lp = evaluate_pressure(
                T, bubble.rho_liquid_mol_m3, x, m, sigma, epsilon, kij)
            vp = evaluate_pressure(
                T, bubble.rho_vapor_mol_m3, bubble.y_vapor,
                m, sigma, epsilon, kij)
            @test isapprox(lp.P_Pa, bubble.P_Pa; rtol=3.0e-9)
            @test isapprox(vp.P_Pa, bubble.P_Pa; rtol=3.0e-9)
            liquid = evaluate_state(
                T, bubble.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
            vapor = evaluate_state(
                T, bubble.P_Pa, bubble.y_vapor,
                m, sigma, epsilon, mass, kij, "vapor")
            @test liquid.converged && vapor.converged
            for k in 1:2
                if x[k] > 0.0
                    @test abs(
                        log(x[k]) + liquid.lnphi[k] -
                        log(bubble.y_vapor[k]) - vapor.lnphi[k]) < 2.0e-7
                end
            end
        end
    end
end

@testset "Input rejection and explicit failures" begin
    m, sigma, epsilon, mass = fixture_parameters([2])
    kij = zeros(1, 1)
    @test_throws ArgumentError evaluate_state(
        0.0, 1.0e5, [1.0], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, [1.0], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [0.8], m, sigma, epsilon, mass, kij, "stable")
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 1000.0, [1.0], [1.0, 2.0], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, [1.0], [0.0], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [1.0], m, sigma, epsilon, mass, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, [0.5, 0.5], [1.0, 2.0], [3.7, 3.6],
        [150.0, 208.0], [0.0 0.02; 0.03 0.0])
    @test_throws DomainError evaluate_pressure(
        300.0, 1.0e8, [1.0], m, sigma, epsilon, kij)

    failure = evaluate_state(
        300.0, 1.0e15, [1.0], m, sigma, epsilon, mass, kij, "stable")
    @test !failure.converged
    @test isnan(failure.rho_mol_m3)

    m2, s2, e2, mass2 = fixture_parameters([2, 3])
    no_saturation = bubble_point(
        500.0, [1.0, 0.0], m2, s2, e2, mass2, zeros(2, 2))
    @test !no_saturation.converged
end