using Test

include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

const PARAMS = (
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function parameters(indices, interaction=0.0)
    m = [PARAMS[i].m for i in indices]
    sigma = [PARAMS[i].sigma for i in indices]
    epsilon = [PARAMS[i].epsilon for i in indices]
    mass = [PARAMS[i].mass for i in indices]
    k = zeros(length(indices), length(indices))
    if length(indices) == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    return m, sigma, epsilon, mass, k
end

# Public identifiers occur only in validation fixtures, never in the EOS.
# T [K], P [Pa], component indices, x1, kij, rho, Z, Ares, Hres, Sres.
# Sres uses the same-temperature, same-density ideal-gas reference.
const PUBLIC_ROWS = (
    (298.15, 1.0e6, (1,), 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1.0e7, (1,), 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1.0e6, (2,), 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1.0e7, (2,), 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1.0e6, (3,), 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1.0e7, (3,), 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1.0e6, (4,), 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1.0e7, (4,), 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2.0e6, (1, 2), 0.50, 0.030, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8.0e6, (1, 2), 0.25, 0.030, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8.0e6, (1, 2), 0.50, 0.030, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8.0e6, (1, 2), 0.75, 0.030, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2.0e6, (2, 3), 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8.0e6, (2, 3), 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8.0e6, (2, 3), 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8.0e6, (2, 3), 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2.0e6, (3, 4), 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8.0e6, (3, 4), 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8.0e6, (3, 4), 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8.0e6, (3, 4), 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
)

@testset "Public states" begin
    for row in PUBLIC_ROWS
        T, P, indices, x1, interaction, rho, Z, A, H, S = row
        m, sigma, epsilon, mass, k = parameters(indices, interaction)
        x = length(indices) == 1 ? [1.0] : [x1, 1.0 - x1]
        state = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
        @test state.converged
        if state.converged
            @test isapprox(state.rho_mol_m3, rho; rtol=5.0e-4)
            @test isapprox(state.Z, Z; atol=2.0e-4, rtol=5.0e-4)
            @test isapprox(state.Ares_J_mol, A; rtol=2.0e-3, atol=0.2)
            @test isapprox(state.Hres_J_mol, H; rtol=2.0e-3, atol=0.5)
            @test abs(state.Sres_J_mol_K - S) <= 0.005 + 0.005 * abs(S)
            @test isapprox(state.Sres_TP_J_mol_K,
                           state.Sres_J_mol_K + R * log(state.Z);
                           rtol=1.0e-12, atol=1.0e-12)
            @test isapprox(state.Gres_J_mol,
                           state.Hres_J_mol - T * state.Sres_TP_J_mol_K;
                           rtol=1.0e-11, atol=1.0e-9)
            @test isapprox(sum(x .* state.lnphi) * R * T,
                           state.Gres_J_mol; rtol=1.0e-11, atol=1.0e-9)
        end
    end
end

@testset "Limits, derivatives, and pressure inversion" begin
    m, sigma, epsilon, mass, k = parameters((2, 3))
    x = [0.4, 0.6]
    T = 300.0

    zero = evaluate_pressure(T, 0.0, x, m, sigma, epsilon, k)
    @test zero.converged
    @test zero.P_Pa == 0.0
    @test zero.Z == 1.0
    @test zero.Ares_J_mol == 0.0

    dilute = evaluate_state(T, 0.01, x, m, sigma, epsilon, mass, k, "vapor")
    @test dilute.converged
    @test isapprox(dilute.rho_mol_m3, 0.01 / (R * T); rtol=1.0e-7)
    @test maximum(abs, dilute.lnphi) < 1.0e-6

    state = evaluate_state(T, 2.0e6, x, m, sigma, epsilon, mass, k, "stable")
    @test state.converged
    if state.converged
        rho = state.rho_mol_m3
        pressure = evaluate_pressure(T, rho, x, m, sigma, epsilon, k)
        @test pressure.converged
        @test isapprox(pressure.P_Pa, 2.0e6; rtol=1.0e-9)

        dr = rho * 1.0e-5
        plus = evaluate_pressure(T, rho + dr, x, m, sigma, epsilon, k)
        minus = evaluate_pressure(T, rho - dr, x, m, sigma, epsilon, k)
        numeric_da = (plus.Ares_J_mol - minus.Ares_J_mol) /
                     (2.0 * dr * R * T)
        @test isapprox(1.0 + rho * numeric_da, state.Z; rtol=1.0e-7)
        numeric_dp = (plus.P_Pa - minus.P_Pa) / (2.0 * dr)
        @test isapprox(numeric_dp, pressure.dP_drho_mol_m3; rtol=1.0e-7)

        dt = 0.002
        tp = evaluate_pressure(T + dt, rho, x, m, sigma, epsilon, k)
        tm = evaluate_pressure(T - dt, rho, x, m, sigma, epsilon, k)
        ap = tp.Ares_J_mol / (R * (T + dt))
        am = tm.Ares_J_mol / (R * (T - dt))
        dadt = (ap - am) / (2.0 * dt)
        h_numeric = R * T * (-T * dadt + state.Z - 1.0)
        @test isapprox(h_numeric, state.Hres_J_mol; rtol=1.0e-7)

        # Independent thermodynamic definition of same-density entropy.
        s_numeric = -(tp.Ares_J_mol - tm.Ares_J_mol) / (2.0 * dt)
        @test isapprox(s_numeric, state.Sres_J_mol_K;
                       rtol=1.0e-7, atol=1.0e-8)
        @test isapprox(state.Gres_J_mol,
                       state.Hres_J_mol - T * state.Sres_J_mol_K -
                       R * T * log(state.Z);
                       rtol=1.0e-11, atol=1.0e-9)

        dx = 1.0e-5
        xp = [x[1] + dx, x[2] - dx]
        xm = [x[1] - dx, x[2] + dx]
        cp = evaluate_pressure(T, rho, xp, m, sigma, epsilon, k)
        cm = evaluate_pressure(T, rho, xm, m, sigma, epsilon, k)
        da_dx = (cp.Ares_J_mol - cm.Ares_J_mol) / (2.0 * dx * R * T)
        @test isapprox(state.lnphi[1] - state.lnphi[2], da_dx;
                       rtol=1.0e-7, atol=1.0e-8)

        reversed = evaluate_state(T, 2.0e6, reverse(x), reverse(m),
                                  reverse(sigma), reverse(epsilon), reverse(mass),
                                  k[[2, 1], [2, 1]], "stable")
        @test reversed.converged
        @test isapprox(reversed.rho_mol_m3, rho; rtol=1.0e-10)
        @test isapprox(reversed.lnphi, reverse(state.lnphi); rtol=1.0e-9)
        @test isapprox(reversed.Sres_J_mol_K, state.Sres_J_mol_K;
                       rtol=1.0e-10, atol=1.0e-10)
    end
end

@testset "Binary coexistence with identical components" begin
    # A binary mixture with identical methane parameters must reduce
    # to pure methane saturation, with y equal to the specified x.
    m = [1.0, 1.0]
    sigma = [3.7039, 3.7039]
    epsilon = [150.03, 150.03]
    mass = [16.0425, 16.0425]
    k = zeros(2, 2)
    x = [0.4, 0.6]
    bubble = bubble_point(150.0, x, m, sigma, epsilon, mass, k)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
        @test isapprox(bubble.y_vapor, x; atol=1.0e-7)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3

        liquid = evaluate_state(150.0, bubble.P_Pa, x, m, sigma, epsilon,
                                mass, k, "liquid")
        vapor = evaluate_state(150.0, bubble.P_Pa, bubble.y_vapor,
                               m, sigma, epsilon, mass, k, "vapor")
        @test liquid.converged && vapor.converged
        @test isapprox(liquid.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=2.0e-6)
        @test isapprox(vapor.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=2.0e-6)
        @test maximum(abs, log.(x) + liquid.lnphi -
                           log.(bubble.y_vapor) - vapor.lnphi) < 1.0e-6
    end

    endpoint = bubble_point(150.0, [1.0, 0.0], m, sigma, epsilon, mass, k)
    @test endpoint.converged
    if endpoint.converged && bubble.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        @test isapprox(endpoint.P_Pa, bubble.P_Pa; rtol=2.0e-6)
    end
end

@testset "Input validation" begin
    m, sigma, epsilon, mass, k = parameters((2, 3))
    x = [0.4, 0.6]
    @test_throws ArgumentError evaluate_state(
        0.0, 1.0e5, x, m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, x, m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [0.4, 0.5], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, x, m, sigma, epsilon, mass, [0.0 0.1; 0.0 0.0], "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, x, m, sigma, epsilon, mass, k, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0e9, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, x, m, sigma[1:1], epsilon, k)
end