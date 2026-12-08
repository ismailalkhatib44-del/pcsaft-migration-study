using Test
using TitanPCSAFT

const COMPONENTS = (
    (28.0134, 1.2414, 3.2992, 89.223),
    (16.0425, 1.0000, 3.7039, 150.030),
    (44.0956, 2.0020, 3.6184, 208.110),
    (86.1754, 3.0576, 3.7983, 236.770),
)

function parameters(indices)
    return (
        mass=[COMPONENTS[i][1] for i in indices],
        m=[COMPONENTS[i][2] for i in indices],
        sigma=[COMPONENTS[i][3] for i in indices],
        energy=[COMPONENTS[i][4] for i in indices],
    )
end

# Supplied public reference values. Each tuple contains:
# component indices, T/K, P/Pa, x1, kij, density, Z, Ares, Hres, Sres.
const PUBLIC_CASES = (
    ((1,), 298.15, 1.0e6, 1.00, 0.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ((1,), 298.15, 1.0e7, 1.00, 0.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ((2,), 298.15, 1.0e6, 1.00, 0.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ((2,), 298.15, 1.0e7, 1.00, 0.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ((3,), 423.15, 1.0e6, 1.00, 0.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ((3,), 423.15, 1.0e7, 1.00, 0.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ((4,), 548.15, 1.0e6, 1.00, 0.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ((4,), 548.15, 1.0e7, 1.00, 0.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ((1, 2), 298.15, 2.0e6, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ((1, 2), 298.15, 8.0e6, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ((1, 2), 298.15, 8.0e6, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ((1, 2), 298.15, 8.0e6, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ((2, 3), 423.15, 2.0e6, 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ((2, 3), 423.15, 8.0e6, 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ((2, 3), 423.15, 8.0e6, 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ((2, 3), 423.15, 8.0e6, 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ((3, 4), 548.15, 2.0e6, 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ((3, 4), 548.15, 8.0e6, 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ((3, 4), 548.15, 8.0e6, 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ((3, 4), 548.15, 8.0e6, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
)

@testset "Supplied public reference states" begin
    for row in PUBLIC_CASES
        indices, T, P, x1, interaction, density, Z, A, H, S = row
        p = parameters(indices)
        n = length(indices)
        x = n == 1 ? [1.0] : [x1, 1 - x1]
        kij = n == 1 ? zeros(1, 1) : [0.0 interaction; interaction 0.0]
        state = evaluate_state(T, P, x, p.m, p.sigma, p.energy,
                               p.mass, kij, "stable")
        @test state.converged
        # The published density and Z fields are rounded.
        @test isapprox(state.rho_mol_m3, density; rtol=5.0e-5, atol=0.01)
        @test isapprox(state.Z, Z; atol=6.0e-5)
        @test isapprox(state.Ares_J_mol, A; rtol=5.0e-4, atol=0.025)
        @test isapprox(state.Hres_J_mol, H; rtol=8.0e-4, atol=0.1)
        @test isapprox(state.Sres_J_mol_K, S; rtol=8.0e-4, atol=5.0e-4)

        back = evaluate_pressure(T, state.rho_mol_m3, x,
                                 p.m, p.sigma, p.energy, kij)
        @test back.converged
        @test isapprox(back.P_Pa, P; rtol=2.0e-8, atol=1.0e-4)
        @test isapprox(state.Hres_J_mol,
                       state.Ares_J_mol + T * state.Sres_J_mol_K +
                       R * T * (state.Z - 1); rtol=2.0e-12, atol=1.0e-9)
    end
end

@testset "Thermodynamic derivatives and component ordering" begin
    p = parameters((1, 2))
    x = [0.3, 0.7]
    kij = [0.0 0.03; 0.03 0.0]
    T = 298.15
    P = 6.0e6
    state = evaluate_state(T, P, x, p.m, p.sigma, p.energy,
                           p.mass, kij, "stable")
    rho = state.rho_mol_m3

    dt = T * 1.0e-4
    low = evaluate_pressure(T - dt, rho, x, p.m, p.sigma, p.energy, kij)
    high = evaluate_pressure(T + dt, rho, x, p.m, p.sigma, p.energy, kij)
    @test isapprox(-(high.Ares_J_mol - low.Ares_J_mol) / (2 * dt),
                   state.Sres_J_mol_K; rtol=2.0e-6, atol=1.0e-7)

    drho = rho * 1.0e-4
    low = evaluate_pressure(T, rho - drho, x, p.m, p.sigma, p.energy, kij)
    high = evaluate_pressure(T, rho + drho, x, p.m, p.sigma, p.energy, kij)
    density_derivative = (high.Ares_J_mol - low.Ares_J_mol) / (2 * drho)
    @test isapprox(1 + rho * density_derivative / (R * T),
                   state.Z; rtol=2.0e-7, atol=1.0e-8)

    # Differentiate total residual Helmholtz energy with respect to each
    # component amount at fixed T,V and all other component amounts.
    dn = 1.0e-5
    for i in 1:2
        nplus = copy(x)
        nminus = copy(x)
        nplus[i] += dn
        nminus[i] -= dn
        totalplus = sum(nplus)
        totalminus = sum(nminus)
        plus = evaluate_pressure(T, rho * totalplus, nplus ./ totalplus,
                                 p.m, p.sigma, p.energy, kij)
        minus = evaluate_pressure(T, rho * totalminus, nminus ./ totalminus,
                                  p.m, p.sigma, p.energy, kij)
        mu = (totalplus * plus.Ares_J_mol -
              totalminus * minus.Ares_J_mol) / (2 * dn * R * T)
        @test isapprox(mu, state.lnphi[i] + log(state.Z);
                       rtol=2.0e-6, atol=2.0e-8)
    end

    order = [2, 1]
    reversed = evaluate_state(T, P, x[order], p.m[order], p.sigma[order],
                              p.energy[order], p.mass[order],
                              kij[order, order], "stable")
    @test isapprox(reversed.rho_mol_m3, rho; rtol=1.0e-11)
    @test isapprox(reversed.lnphi[order], state.lnphi; rtol=1.0e-10)
end

@testset "Titan liquid and vapor branches" begin
    p = parameters((1, 2))
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    liquid = evaluate_state(90.0, 1.5e5, x, p.m, p.sigma, p.energy,
                            p.mass, kij, "liquid")
    vapor = evaluate_state(90.0, 1.5e5, x, p.m, p.sigma, p.energy,
                           p.mass, kij, "vapor")
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    stable = evaluate_state(90.0, 1.5e5, x, p.m, p.sigma, p.energy,
                            p.mass, kij, "stable")
    @test isapprox(sum(x .* stable.lnphi),
                   min(sum(x .* liquid.lnphi), sum(x .* vapor.lnphi));
                   atol=1.0e-9)
end

@testset "Binary bubble fugacity equality" begin
    p = parameters((1, 2))
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    bubble = bubble_point(110.0, x, p.m, p.sigma, p.energy, p.mass, kij)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1.0e-14)
        @test all(y -> 0 < y < 1, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        liquid = evaluate_state(110.0, bubble.P_Pa, x,
                                p.m, p.sigma, p.energy, p.mass, kij, "liquid")
        vapor = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor,
                               p.m, p.sigma, p.energy, p.mass, kij, "vapor")
        residual = log.(x) .+ liquid.lnphi .-
                   log.(bubble.y_vapor) .- vapor.lnphi
        @test maximum(abs.(residual)) < 1.0e-7
        @test isapprox(liquid.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1.0e-9)
        @test isapprox(vapor.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1.0e-9)
    end
end

@testset "Limits and invalid input" begin
    p = parameters((2,))
    kij = zeros(1, 1)
    zero_state = evaluate_pressure(300.0, 0.0, [1.0],
                                   p.m, p.sigma, p.energy, kij)
    @test zero_state.P_Pa == 0
    @test zero_state.Z == 1
    @test zero_state.Ares_J_mol == 0
    dilute = evaluate_state(300.0, 0.01, [1.0], p.m, p.sigma, p.energy,
                            p.mass, kij, "vapor")
    @test isapprox(dilute.Z, 1; atol=1.0e-8)
    @test abs(dilute.lnphi[1]) < 1.0e-8

    @test_throws ArgumentError evaluate_pressure(
        -1.0, 100.0, [1.0], p.m, p.sigma, p.energy, kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.8], p.m, p.sigma, p.energy, kij)
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], p.m, p.sigma, p.energy, kij)
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], p.m, p.sigma, p.energy, p.mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [1.0], p.m, p.sigma, p.energy, p.mass, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [1.0], p.m, p.sigma, p.energy, ones(1, 1))
end