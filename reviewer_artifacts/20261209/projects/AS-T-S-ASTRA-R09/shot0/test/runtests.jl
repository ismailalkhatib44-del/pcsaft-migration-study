using Test
using TitanPCSAFT

# These reference values are validation data only. Production source contains
# no compound names, public case identifiers, or tabulated property results.
const COMPONENTS = (
    (M = 28.0134, m = 1.2414, sigma = 3.2992, epsilon = 89.2230),
    (M = 16.0425, m = 1.0000, sigma = 3.7039, epsilon = 150.0300),
    (M = 44.0956, m = 2.0020, sigma = 3.6184, epsilon = 208.1100),
    (M = 86.1754, m = 3.0576, sigma = 3.7983, epsilon = 236.7700),
)

function parameters(indices, interaction = 0.0)
    c = [COMPONENTS[i] for i in indices]
    n = length(c)
    k = zeros(n, n)
    if n == 2
        k[1, 2] = k[2, 1] = interaction
    end
    return (
        m = [v.m for v in c],
        sigma = [v.sigma for v in c],
        epsilon = [v.epsilon for v in c],
        M = [v.M for v in c],
        k = k,
    )
end

const PUBLIC_EXPECTED = [
    404.64   0.9969    -7.9182    -68.22    -0.1768
    4062.73  0.9929   -50.5755   -608.18    -1.8113
    411.07   0.9813   -46.8815   -163.74    -0.2367
    4815.90  0.8376  -478.8895  -1693.05    -2.7223
    301.06   0.9441  -199.8159   -615.21    -0.5170
    5864.61  0.4847 -2836.5004  -8681.56    -9.5284
    243.31   0.9018  -462.6493  -1444.48    -0.9745
    4475.52  0.4903 -5208.2323 -17111.90   -17.4778
    822.09   0.9814   -47.8709   -216.35    -0.4103
    3561.67  0.9061  -269.2326  -1067.81    -1.8976
    3431.49  0.9405  -177.2957   -837.18    -1.7182
    3333.73  0.9680  -103.8937   -651.16    -1.5698
    596.37   0.9532  -169.1060   -580.44    -0.5830
    3259.66  0.6976 -1287.0971  -4100.81    -4.1349
    2751.76  0.8263  -706.2933  -2441.60    -2.6569
    2483.84  0.9155  -339.8320  -1374.14    -1.7414
    491.64   0.8926  -512.7661  -1676.75    -1.2304
    3525.82  0.4978 -3623.4371 -11748.81   -10.6481
    2820.63  0.6223 -2363.0848  -7785.79    -6.7525
    2363.49  0.7427 -1472.5881  -5068.77    -4.4211
]

function compare_reference(T, pressure, x, p, row)
    s = evaluate_state(T, pressure, x, p.m, p.sigma, p.epsilon, p.M, p.k, "stable")
    @test s.converged
    @test isapprox(s.rho_mol_m3, row[1]; rtol = 7.0e-4, atol = 0.02)
    @test isapprox(s.Z, row[2]; atol = 6.0e-4)
    @test isapprox(s.Ares_J_mol, row[3]; rtol = 1.0e-3, atol = 0.08)
    @test isapprox(s.Hres_J_mol, row[4]; rtol = 1.0e-3, atol = 0.15)
    @test isapprox(s.Sres_J_mol_K, row[5]; rtol = 2.0e-3, atol = 0.003)
    @test isapprox(
        sum(x .* s.lnphi),
        s.Ares_J_mol / (R * T) + s.Z - 1.0 - log(s.Z);
        atol = 2.0e-11,
    )
end

@testset "Supplied public homogeneous states" begin
    temperatures = (298.15, 298.15, 423.15, 548.15)
    row = 0
    for i in 1:4
        p = parameters([i])
        for pressure in (1.0e6, 1.0e7)
            row += 1
            compare_reference(temperatures[i], pressure, [1.0], p,
                              PUBLIC_EXPECTED[row, :])
        end
    end
    for (indices, T, interaction) in (
        ([1, 2], 298.15, 0.03),
        ([2, 3], 423.15, 0.0),
        ([3, 4], 548.15, 0.0),
    )
        p = parameters(indices, interaction)
        for (pressure, x1) in ((2.0e6, 0.5), (8.0e6, 0.25),
                               (8.0e6, 0.5), (8.0e6, 0.75))
            row += 1
            compare_reference(T, pressure, [x1, 1.0 - x1], p,
                              PUBLIC_EXPECTED[row, :])
        end
    end
end

@testset "Thermodynamic identities and SI units" begin
    p = parameters([1, 2], 0.03)
    T, rho, x = 300.0, 1000.0, [0.3, 0.7]
    pressure_at(t, r) = evaluate_pressure(t, r, x, p.m, p.sigma, p.epsilon, p.k)
    v = pressure_at(T, rho)
    @test v.converged
    h = 1.0e-4
    dr = rho * h
    dA_drho = (pressure_at(T, rho + dr).Ares_J_mol -
               pressure_at(T, rho - dr).Ares_J_mol) / (2.0 * dr)
    @test isapprox(v.Z - 1.0, rho * dA_drho / (R * T); atol = 1.0e-8)

    s = evaluate_state(T, v.P_Pa, x, p.m, p.sigma, p.epsilon, p.M, p.k, "vapor")
    @test s.converged
    @test isapprox(s.rho_mol_m3, rho; rtol = 1.0e-9)
    @test isapprox(v.P_Pa, rho * R * T * v.Z; rtol = 1.0e-14)
    @test isapprox(s.rho_kg_m3, rho * sum(x .* p.M) / 1000.0; rtol = 1.0e-9)
    dt = T * h
    dA_dT = (pressure_at(T + dt, rho).Ares_J_mol -
             pressure_at(T - dt, rho).Ares_J_mol) / (2.0 * dt)
    @test isapprox(s.Sres_J_mol_K, -dA_dT; atol = 1.0e-6)
    @test isapprox(s.Hres_J_mol,
                   v.Ares_J_mol - T * dA_dT + R * T * (v.Z - 1.0);
                   atol = 1.0e-3)
    @test isapprox(
        s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
        s.Ares_J_mol + R * T * (s.Z - 1.0 - log(s.Z));
        atol = 1.0e-8,
    )

    vacuum = pressure_at(T, 0.0)
    @test vacuum.converged
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0
end

@testset "Phase branches and permutation invariance" begin
    p = parameters([1, 2], 0.03)
    x = [0.2, 0.8]
    vapor = evaluate_state(90.0, 1.5e5, x, p.m, p.sigma, p.epsilon, p.M, p.k, "vapor")
    liquid = evaluate_state(90.0, 1.5e5, x, p.m, p.sigma, p.epsilon, p.M, p.k, "liquid")
    @test vapor.converged && liquid.converged
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    reversed = evaluate_state(90.0, 1.5e5, reverse(x), reverse(p.m),
                              reverse(p.sigma), reverse(p.epsilon), reverse(p.M),
                              p.k[[2, 1], [2, 1]], "liquid")
    @test reversed.converged
    @test isapprox(reversed.rho_mol_m3, liquid.rho_mol_m3; rtol = 1.0e-9)
    @test isapprox(reversed.lnphi, reverse(liquid.lnphi); atol = 1.0e-9)
end

@testset "Binary bubble equilibrium" begin
    p = parameters([1, 2], 0.03)
    T, x = 110.0, [0.2, 0.8]
    b = bubble_point(T, x, p.m, p.sigma, p.epsilon, p.M, p.k)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol = 1.0e-14)
        @test all(v -> v > 0.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(T, b.P_Pa, x, p.m, p.sigma, p.epsilon, p.M, p.k, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, p.m, p.sigma, p.epsilon, p.M, p.k, "vapor")
        @test l.converged && v.converged
        @test maximum(abs, log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi) < 1.0e-6
    end
end

@testset "Input rejection" begin
    p = parameters([1, 2], 0.03)
    @test_throws ArgumentError evaluate_pressure(
        0.0, 100.0, [0.5, 0.5], p.m, p.sigma, p.epsilon, p.k)
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [0.5, 0.5], p.m, p.sigma, p.epsilon, p.k)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.2, 0.2], p.m, p.sigma, p.epsilon, p.k)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], [1.0], p.sigma, p.epsilon, p.k)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], p.m, p.sigma, p.epsilon, [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, [0.5, 0.5], p.m, p.sigma, p.epsilon, p.M, p.k, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [0.5, 0.5], p.m, p.sigma, p.epsilon, p.M, p.k, "solid")
end