using Test
using TitanPCSAFT

const masses = [28.0134, 16.0425, 44.0956, 86.1754]
const segments = [1.2414, 1.0000, 2.0020, 3.0576]
const diameters = [3.2992, 3.7039, 3.6184, 3.7983]
const energies = [89.223, 150.030, 208.110, 236.770]

# Validation data only. No reference rows are accessible from the EOS module.
# Columns: component indices, T(K), P(Pa), x1, kij, rho, Ares, Hres, Sres(v,T).
const public_rows = [
    (1, 0, 298.15, 1e6, 1.00, 0.00, 404.64, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 1e7, 1.00, 0.00, 4062.73, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 1e6, 1.00, 0.00, 411.07, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 1e7, 1.00, 0.00, 4815.90, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 1e6, 1.00, 0.00, 301.06, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 1e7, 1.00, 0.00, 5864.61, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 1e6, 1.00, 0.00, 243.31, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 1e7, 1.00, 0.00, 4475.52, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 2e6, 0.50, 0.03, 822.09, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 8e6, 0.25, 0.03, 3561.67, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 8e6, 0.50, 0.03, 3431.49, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 8e6, 0.75, 0.03, 3333.73, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 2e6, 0.50, 0.00, 596.37, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 8e6, 0.25, 0.00, 3259.66, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 8e6, 0.50, 0.00, 2751.76, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 8e6, 0.75, 0.00, 2483.84, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 2e6, 0.50, 0.00, 491.64, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 8e6, 0.25, 0.00, 3525.82, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 8e6, 0.50, 0.00, 2820.63, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 8e6, 0.75, 0.00, 2363.49, -1472.5881, -5068.77, -4.4211),
]

@testset "Frozen public states" begin
    for row in public_rows
        i, j, T, P, x1, interaction, rho, A, H, S = row
        indices = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        kij = zeros(length(x), length(x))
        if j != 0
            kij[1, 2] = kij[2, 1] = interaction
        end
        state = evaluate_state(T, P, x, segments[indices], diameters[indices],
                               energies[indices], masses[indices], kij, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=2e-3, atol=0.02)
        @test isapprox(state.Ares_J_mol, A; rtol=3e-3, atol=0.1)
        @test isapprox(state.Hres_J_mol, H; rtol=3e-3, atol=0.2)
        @test isapprox(state.Sres_J_mol_K, S; rtol=4e-3, atol=0.003)
        @test isapprox(state.Z, P / (R * T * state.rho_mol_m3); rtol=1e-8)
        pressure = evaluate_pressure(T, state.rho_mol_m3, x,
                                     segments[indices], diameters[indices],
                                     energies[indices], kij)
        @test pressure.converged
        @test isapprox(pressure.P_Pa, P; rtol=1e-8)
        @test isapprox(pressure.Ares_J_mol, state.Ares_J_mol; rtol=1e-12)
    end
end

@testset "Thermodynamic identities and component order" begin
    T, P = 298.15, 8e6
    x = [0.25, 0.75]
    mm, ss, ee, mass = segments[1:2], diameters[1:2], energies[1:2], masses[1:2]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(T, P, x, mm, ss, ee, mass, kij, "stable")
    @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol / (R * T); atol=2e-12)
    @test isapprox(s.Hres_J_mol - T * s.Sres_PT_J_mol_K,
                   s.Gres_J_mol; atol=2e-9)
    @test isapprox(s.Sres_PT_J_mol_K - s.Sres_J_mol_K,
                   R * log(s.Z); atol=1e-12)
    @test isapprox(s.rho_kg_m3,
                   s.rho_mol_m3 * sum(x .* mass) / 1000; rtol=1e-12)

    permutation = [2, 1]
    reversed = evaluate_state(T, P, x[permutation], mm[permutation],
                              ss[permutation], ee[permutation],
                              mass[permutation], kij[permutation, permutation],
                              "stable")
    @test isapprox(reversed.rho_mol_m3, s.rho_mol_m3; rtol=1e-10)
    @test isapprox(reversed.lnphi, s.lnphi[permutation]; rtol=1e-10)

    # Chemical potentials from the total residual Helmholtz energy at fixed
    # volume, perturbing mole amounts rather than normalized mole fractions.
    volume = 1.0 / s.rho_mol_m3
    function total_A(n)
        total = sum(n)
        r = evaluate_pressure(T, total / volume, n ./ total, mm, ss, ee, kij)
        total * r.Ares_J_mol
    end
    step = 1e-5
    for k in 1:2
        plus, minus = copy(x), copy(x)
        plus[k] += step
        minus[k] -= step
        derivative = (total_A(plus) - total_A(minus)) / (2 * step)
        @test isapprox(derivative / (R * T), s.mu_res_over_kT[k];
                       rtol=2e-7, atol=2e-8)
    end

    # Independent temperature derivative of dimensional A at fixed density.
    stepT = T * 1e-4
    aplus = evaluate_pressure(T + stepT, s.rho_mol_m3, x, mm, ss, ee, kij).Ares_J_mol
    aminus = evaluate_pressure(T - stepT, s.rho_mol_m3, x, mm, ss, ee, kij).Ares_J_mol
    @test isapprox(-(aplus - aminus) / (2 * stepT),
                   s.Sres_J_mol_K; rtol=2e-7, atol=2e-8)
end

@testset "Limits and input validation" begin
    vacuum = evaluate_pressure(300.0, 0.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0
    dilute = evaluate_state(300.0, 1.0, [1.0], [1.0], [3.7],
                            [150.0], [16.0], zeros(1, 1), "vapor")
    @test abs(dilute.Z - 1) < 1e-6
    @test abs(dilute.lnphi[1]) < 1e-6

    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, [1.0], [1.0],
                                                 [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], [1.0],
                                                 [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [1.0], [1.0],
                                             [3.7], [150.0], [16.0],
                                             zeros(1, 1), "stable")
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.4, 0.4],
                                                 [1.0, 1.0], [3.7, 3.7],
                                                 [150.0, 150.0], zeros(2, 2))
    @test_throws ArgumentError evaluate_pressure(300.0, 100.0, [0.5, 0.5],
                                                 [1.0, 1.0], [3.7, 3.7],
                                                 [150.0, 150.0],
                                                 [0.0 0.1; 0.2 0.0])
end

@testset "Cryogenic phases and binary bubble point" begin
    mm, ss, ee, mass = segments[1:2], diameters[1:2], energies[1:2], masses[1:2]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    vapor = evaluate_state(90.0, 1.5e5, x, mm, ss, ee, mass, kij, "vapor")
    liquid = evaluate_state(90.0, 1.5e5, x, mm, ss, ee, mass, kij, "liquid")
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    stable = evaluate_state(90.0, 1.5e5, x, mm, ss, ee, mass, kij, "stable")
    @test stable.Gres_J_mol <= min(vapor.Gres_J_mol, liquid.Gres_J_mol) + 1e-7

    bubble = bubble_point(110.0, x, mm, ss, ee, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-14)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        L = evaluate_state(110.0, bubble.P_Pa, x, mm, ss, ee, mass, kij, "liquid")
        V = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor,
                           mm, ss, ee, mass, kij, "vapor")
        residual = log.(x) .+ L.lnphi .- log.(bubble.y_vapor) .- V.lnphi
        @test maximum(abs.(residual)) < 1e-6
    end

    unavailable = bubble_point(1000.0, [0.0, 1.0], mm, ss, ee, mass, kij)
    @test !unavailable.converged
end