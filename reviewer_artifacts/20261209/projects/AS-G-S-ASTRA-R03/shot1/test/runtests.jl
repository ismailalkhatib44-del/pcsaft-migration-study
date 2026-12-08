using Test
using PCSAFT

const M = [1.2414, 1.0, 2.0020, 3.0576]
const SIGMA = [3.2992, 3.7039, 3.6184, 3.7983]
const ENERGY = [89.223, 150.030, 208.110, 236.770]
const MASS = [28.0134, 16.0425, 44.0956, 86.1754]

# Frozen public rows: temperature, pressure, component indices,
# first-component mole fraction, kij, molar density, total Z.
const PUBLIC_ROWS = [
    (298.15, 1e6, 1, 0, 1.00, 0.00, 404.64, 0.9969),
    (298.15, 1e7, 1, 0, 1.00, 0.00, 4062.73, 0.9929),
    (298.15, 1e6, 2, 0, 1.00, 0.00, 411.07, 0.9813),
    (298.15, 1e7, 2, 0, 1.00, 0.00, 4815.90, 0.8376),
    (423.15, 1e6, 3, 0, 1.00, 0.00, 301.06, 0.9441),
    (423.15, 1e7, 3, 0, 1.00, 0.00, 5864.61, 0.4847),
    (548.15, 1e6, 4, 0, 1.00, 0.00, 243.31, 0.9018),
    (548.15, 1e7, 4, 0, 1.00, 0.00, 4475.52, 0.4903),
    (298.15, 2e6, 1, 2, 0.50, 0.03, 822.09, 0.9814),
    (298.15, 8e6, 1, 2, 0.25, 0.03, 3561.67, 0.9061),
    (298.15, 8e6, 1, 2, 0.50, 0.03, 3431.49, 0.9405),
    (298.15, 8e6, 1, 2, 0.75, 0.03, 3333.73, 0.9680),
    (423.15, 2e6, 2, 3, 0.50, 0.00, 596.37, 0.9532),
    (423.15, 8e6, 2, 3, 0.25, 0.00, 3259.66, 0.6976),
    (423.15, 8e6, 2, 3, 0.50, 0.00, 2751.76, 0.8263),
    (423.15, 8e6, 2, 3, 0.75, 0.00, 2483.84, 0.9155),
    (548.15, 2e6, 3, 4, 0.50, 0.00, 491.64, 0.8926),
    (548.15, 8e6, 3, 4, 0.25, 0.00, 3525.82, 0.4978),
    (548.15, 8e6, 3, 4, 0.50, 0.00, 2820.63, 0.6223),
    (548.15, 8e6, 3, 4, 0.75, 0.00, 2363.49, 0.7427),
]

# Same-temperature, same-density residual entropy from the public table.
# Reference data are used only in tests.
const PUBLIC_ENTROPY = [
    -0.1768, -1.8113, -0.2367, -2.7223, -0.5170,
    -9.5284, -0.9745, -17.4778, -0.4103, -1.8976,
    -1.7182, -1.5698, -0.5830, -4.1349, -2.6569,
    -1.7414, -1.2304, -10.6481, -6.7525, -4.4211,
]

@testset "Public density, compressibility, and entropy references" begin
    for (row_index, row) in enumerate(PUBLIC_ROWS)
        T, P, i, j, x1, k, rho_reference, z_reference = row
        ids = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1 - x1]
        kij = zeros(length(ids), length(ids))
        if j != 0
            kij[1, 2] = kij[2, 1] = k
        end
        s = evaluate_state(T, P, x, M[ids], SIGMA[ids], ENERGY[ids],
                           MASS[ids], kij, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho_reference; rtol=2e-3)
        @test isapprox(s.Z, z_reference; rtol=2e-3)
        entropy_reference = PUBLIC_ENTROPY[row_index]
        @test abs(s.Sres_J_mol_K - entropy_reference) <=
              0.005 + 0.005 * abs(entropy_reference)
        @test isapprox(s.P_Pa, P; rtol=1e-8)
        @test isapprox(s.Sres_TP_J_mol_K,
                       s.Sres_J_mol_K + R * log(s.Z);
                       rtol=2e-12, atol=1e-12)
        @test isapprox(s.Gres_J_mol, s.Hres_J_mol - T * s.Sres_TP_J_mol_K;
                       rtol=2e-12, atol=1e-8)
        @test isapprox(s.Hres_J_mol - T * s.Sres_J_mol_K,
                       s.Ares_J_mol + R * T * (s.Z - 1);
                       rtol=2e-12, atol=1e-8)
        @test isapprox(sum(x .* s.lnphi), s.Gres_J_mol / (R * T);
                       rtol=2e-11, atol=1e-12)
    end
end

@testset "Helmholtz derivatives and reference conventions" begin
    T, P = 300.0, 5e6
    x = [0.4, 0.6]
    ids = [1, 2]
    kij = [0.0 0.03; 0.03 0.0]
    m, sigma, energy, mass = M[ids], SIGMA[ids], ENERGY[ids], MASS[ids]
    s = evaluate_state(T, P, x, m, sigma, energy, mass, kij, "stable")
    rho = s.rho_mol_m3
    h = rho * 1e-5
    ap = evaluate_pressure(T, rho + h, x, m, sigma, energy, kij).Ares_J_mol / (R * T)
    am = evaluate_pressure(T, rho - h, x, m, sigma, energy, kij).Ares_J_mol / (R * T)
    @test isapprox(s.Z, 1 + rho * (ap - am) / (2 * h); atol=1e-8, rtol=1e-7)

    ht = T * 1e-5
    atp = evaluate_pressure(T + ht, rho, x, m, sigma, energy, kij).Ares_J_mol / (R * (T + ht))
    atm = evaluate_pressure(T - ht, rho, x, m, sigma, energy, kij).Ares_J_mol / (R * (T - ht))
    h_from_derivative = R * T * (-T * (atp - atm) / (2 * ht) + s.Z - 1)
    @test isapprox(s.Hres_J_mol, h_from_derivative; rtol=1e-7, atol=1e-5)

    # Sres at fixed density is minus the temperature derivative of Ares.
    ares_plus = R * (T + ht) * atp
    ares_minus = R * (T - ht) * atm
    s_from_derivative = -(ares_plus - ares_minus) / (2 * ht)
    @test isapprox(s.Sres_J_mol_K, s_from_derivative; rtol=1e-7, atol=1e-7)
    @test isapprox(s.Sres_TP_J_mol_K,
                   s_from_derivative + R * log(s.Z); rtol=1e-7, atol=1e-7)

    hx = 1e-5
    xp, xm = [x[1] + hx, x[2] - hx], [x[1] - hx, x[2] + hx]
    sp = evaluate_state(T, P, xp, m, sigma, energy, mass, kij, "stable")
    sm = evaluate_state(T, P, xm, m, sigma, energy, mass, kij, "stable")
    @test abs(sum(x .* ((sp.lnphi - sm.lnphi) / (2 * hx)))) < 1e-6

    reversed = evaluate_state(T, P, reverse(x), reverse(m), reverse(sigma),
                             reverse(energy), reverse(mass), kij, "stable")
    @test isapprox(reversed.rho_mol_m3, rho; rtol=1e-10)
    @test isapprox(reversed.lnphi, reverse(s.lnphi); rtol=1e-9, atol=1e-11)
end

@testset "Ideal limit and hard spheres" begin
    z = evaluate_pressure(300.0, 0.0, [1.0], [1.0], [3.5], [0.0], zeros(1, 1))
    @test z.P_Pa == 0
    @test z.Z == 1
    @test z.Ares_J_mol == 0

    # epsilon=0 gives d=0.88 sigma and the Carnahan-Starling EOS for m=1.
    eta = 0.2
    rho = eta / ((NA * 1e-30) * (pi / 6) * (0.88 * 3.5)^3)
    q = evaluate_pressure(300.0, rho, [1.0], [1.0], [3.5], [0.0], zeros(1, 1))
    zcs = (1 + eta + eta^2 - eta^3) / (1 - eta)^3
    acs = (4 * eta - 3 * eta^2) / (1 - eta)^2
    @test isapprox(q.Z, zcs; rtol=1e-13)
    @test isapprox(q.Ares_J_mol / (R * 300), acs; rtol=1e-13)

    # A temperature-independent hard-sphere a gives Sres(T,rho) = -R a.
    hs = evaluate_state(300.0, q.P_Pa, [1.0], [1.0], [3.5], [0.0],
                        [20.0], zeros(1, 1), "stable")
    @test isapprox(hs.Sres_J_mol_K, -R * acs; rtol=1e-9, atol=1e-9)
    @test isapprox(hs.Sres_TP_J_mol_K, R * (-acs + log(zcs));
                   rtol=1e-9, atol=1e-9)
end

@testset "Pure and binary coexistence" begin
    for (T, ids, x) in ((150.0, [2], [1.0]), (200.0, [2, 3], [0.4, 0.6]))
        n = length(ids)
        k = zeros(n, n)
        m, sigma, energy, mass = M[ids], SIGMA[ids], ENERGY[ids], MASS[ids]
        b = bubble_point(T, x, m, sigma, energy, mass, k)
        @test b.converged
        if b.converged
            @test sum(b.y_vapor) ≈ 1
            @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
            pl = evaluate_pressure(T, b.rho_liquid_mol_m3, x, m, sigma, energy, k)
            pv = evaluate_pressure(T, b.rho_vapor_mol_m3, b.y_vapor, m, sigma, energy, k)
            @test isapprox(pl.P_Pa, b.P_Pa; rtol=2e-6, atol=1e-4)
            @test isapprox(pv.P_Pa, b.P_Pa; rtol=2e-6, atol=1e-4)
            sl = evaluate_state(T, b.P_Pa, x, m, sigma, energy, mass, k, "liquid")
            sv = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, energy, mass, k, "vapor")
            @test maximum(abs.(log.(x) + sl.lnphi - log.(b.y_vapor) - sv.lnphi)) < 2e-6
        end
    end
end

@testset "Invalid inputs" begin
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws DimensionMismatch evaluate_pressure(300.0, 1.0, [1.0], [1.0, 2.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.5], [1.0, 2.0],
                                                [3.7, 3.6], [150.0, 200.0], [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [1.0], [1.0], [3.7],
                                              [150.0], [16.0], zeros(1, 1), "stable")
end