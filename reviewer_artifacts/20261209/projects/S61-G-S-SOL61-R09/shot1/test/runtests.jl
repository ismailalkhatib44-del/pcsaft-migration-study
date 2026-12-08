using Test
using PCSAFT

const PARAMS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754),
]

function inputs(indices, interaction=0.0)
    components = PARAMS[collect(indices)]
    m = [c.m for c in components]
    sigma = [c.sigma for c in components]
    epsilon = [c.epsilon for c in components]
    mass = [c.mass for c in components]
    k = zeros(length(indices), length(indices))
    if length(indices) == 2
        k[1, 2] = k[2, 1] = interaction
    end
    m, sigma, epsilon, mass, k
end

@testset "validation and zero density" begin
    m, s, e, w, k = inputs((2,))
    p = evaluate_pressure(300.0, 0.0, [1.0], m, s, e, k)
    @test p.converged
    @test p.P_Pa == 0
    @test p.Z == 1
    @test p.Ares_J_mol == 0
    @test_throws ArgumentError evaluate_pressure(0.0, 10.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.9], m, s, e, k)
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], m, s, e, w, k, "stable",
    )
    @test_throws ArgumentError evaluate_state(
        300.0, 1e5, [1.0], m, s, e, w, k, "unknown",
    )
    m, s, e, w, k = inputs((1, 2), 0.03)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], m, s, e, [0.0 0.03; 0.02 0.0],
    )
end

# Supplied public rows, for validation only. No production function reads
# these rows or selects equations using compound names or case identifiers.
const PUBLIC_ROWS = [
    ((1,), 298.15, 1e6, 1.00, 0.000, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ((1,), 298.15, 1e7, 1.00, 0.000, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ((2,), 298.15, 1e6, 1.00, 0.000, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ((2,), 298.15, 1e7, 1.00, 0.000, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ((3,), 423.15, 1e6, 1.00, 0.000, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ((3,), 423.15, 1e7, 1.00, 0.000, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ((4,), 548.15, 1e6, 1.00, 0.000, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ((4,), 548.15, 1e7, 1.00, 0.000, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ((1, 2), 298.15, 2e6, 0.50, 0.030, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ((1, 2), 298.15, 8e6, 0.25, 0.030, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ((1, 2), 298.15, 8e6, 0.50, 0.030, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ((1, 2), 298.15, 8e6, 0.75, 0.030, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ((2, 3), 423.15, 2e6, 0.50, 0.000, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ((2, 3), 423.15, 8e6, 0.25, 0.000, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ((2, 3), 423.15, 8e6, 0.50, 0.000, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ((2, 3), 423.15, 8e6, 0.75, 0.000, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ((3, 4), 548.15, 2e6, 0.50, 0.000, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ((3, 4), 548.15, 8e6, 0.25, 0.000, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ((3, 4), 548.15, 8e6, 0.50, 0.000, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ((3, 4), 548.15, 8e6, 0.75, 0.000, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
]

@testset "public density, Z, Helmholtz, enthalpy and entropy rows" begin
    for row in PUBLIC_ROWS
        indices, T, P, x1, interaction, rho, Z, A, H, S = row
        m, s, e, w, k = inputs(indices, interaction)
        x = length(indices) == 1 ? [1.0] : [x1, 1 - x1]
        result = evaluate_state(T, P, x, m, s, e, w, k, "stable")
        @test result.converged
        @test isapprox(result.rho_mol_m3, rho; rtol=5e-4)
        @test isapprox(result.Z, Z; atol=1e-4)
        @test isapprox(result.Ares_J_mol, A; rtol=2e-3, atol=0.1)
        @test isapprox(result.Hres_J_mol, H; rtol=2e-3, atol=0.2)
        @test abs(result.Sres_J_mol_K - S) <= 0.005 + 0.005 * abs(S)

        pressure = evaluate_pressure(T, result.rho_mol_m3, x, m, s, e, k)
        @test pressure.converged
        @test isapprox(pressure.P_Pa, P; rtol=3e-8)
        @test isapprox(
            result.Sres_PT_J_mol_K,
            result.Sres_J_mol_K + PCSAFT.R * log(result.Z);
            rtol=2e-12, atol=1e-12,
        )
        @test isapprox(
            result.Hres_J_mol - T * result.Sres_J_mol_K,
            result.Ares_J_mol + PCSAFT.R * T * (result.Z - 1);
            rtol=2e-12, atol=1e-9,
        )
        @test isapprox(
            result.Gres_J_mol,
            result.Hres_J_mol - T * result.Sres_PT_J_mol_K;
            rtol=2e-12, atol=1e-9,
        )
        @test isapprox(
            result.Gres_J_mol,
            PCSAFT.R * T * sum(x .* result.lnphi);
            rtol=2e-12, atol=1e-9,
        )
    end
end

@testset "independent thermodynamic derivative checks" begin
    m, s, e, w, k = inputs((1, 2), 0.03)
    T, P, x = 298.15, 8e6, [0.4, 0.6]
    state = evaluate_state(T, P, x, m, s, e, w, k, "stable")
    @test state.converged
    rho = state.rho_mol_m3
    h = rho * 1e-4
    plus = evaluate_pressure(T, rho + h, x, m, s, e, k)
    minus = evaluate_pressure(T, rho - h, x, m, s, e, k)
    derivative = (plus.Ares_J_mol - minus.Ares_J_mol) / (2 * h)
    @test isapprox(rho * derivative / (PCSAFT.R * T), state.Z - 1; rtol=2e-6)

    ht = 0.01
    pressure_plus = evaluate_pressure(T + ht, rho, x, m, s, e, k)
    pressure_minus = evaluate_pressure(T - ht, rho, x, m, s, e, k)
    ap = pressure_plus.Ares_J_mol / (PCSAFT.R * (T + ht))
    am = pressure_minus.Ares_J_mol / (PCSAFT.R * (T - ht))
    dadt = (ap - am) / (2 * ht)
    predicted_H = PCSAFT.R * T * (-T * dadt + state.Z - 1)
    @test isapprox(predicted_H, state.Hres_J_mol; rtol=2e-6)

    # Entropy at equal T and density is -dAres/dT at fixed rho,x.
    predicted_S = -(pressure_plus.Ares_J_mol - pressure_minus.Ares_J_mol) /
                  (2 * ht)
    @test isapprox(predicted_S, state.Sres_J_mol_K; rtol=2e-6)
    @test isapprox(
        predicted_S + PCSAFT.R * log(state.Z),
        state.Sres_PT_J_mol_K; rtol=2e-6,
    )

    hx = 1e-5
    axp = evaluate_pressure(T, rho, [x[1] + hx, x[2] - hx], m, s, e, k).Ares_J_mol
    axm = evaluate_pressure(T, rho, [x[1] - hx, x[2] + hx], m, s, e, k).Ares_J_mol
    chemical_difference = (axp - axm) / (2 * hx * PCSAFT.R * T)
    @test isapprox(
        chemical_difference, state.lnphi[1] - state.lnphi[2]; rtol=2e-6,
    )
end

@testset "bubble equilibrium and pure endpoint" begin
    m, s, e, w, k = inputs((3, 4))
    T, x = 330.0, [0.5, 0.5]
    bubble = bubble_point(T, x, m, s, e, w, k)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-14)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        liquid = evaluate_state(T, bubble.P_Pa, x, m, s, e, w, k, "liquid")
        vapor = evaluate_state(
            T, bubble.P_Pa, bubble.y_vapor, m, s, e, w, k, "vapor",
        )
        @test liquid.converged && vapor.converged
        @test maximum(abs.(
            log.(x) .+ liquid.lnphi .-
            log.(bubble.y_vapor) .- vapor.lnphi
        )) < 1e-6
    end

    m, s, e, w, k = inputs((2, 3))
    saturation = bubble_point(150.0, [1.0, 0.0], m, s, e, w, k)
    @test saturation.converged
    if saturation.converged
        @test saturation.y_vapor == [1.0, 0.0]
        @test saturation.rho_liquid_mol_m3 > saturation.rho_vapor_mol_m3
        liquid = evaluate_state(
            150.0, saturation.P_Pa, [1.0, 0.0], m, s, e, w, k, "liquid",
        )
        vapor = evaluate_state(
            150.0, saturation.P_Pa, [1.0, 0.0], m, s, e, w, k, "vapor",
        )
        @test isapprox(liquid.lnphi[1], vapor.lnphi[1]; atol=1e-6)
    end

    above_critical = bubble_point(500.0, [1.0, 0.0], m, s, e, w, k)
    @test !above_critical.converged
end