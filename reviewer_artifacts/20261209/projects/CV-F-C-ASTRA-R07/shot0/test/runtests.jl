using Test
using PCSAFT

const R = PCSAFT.R
const M = [1.2414, 1.0000, 2.0020, 3.0576]
const SIGMA = [3.2992, 3.7039, 3.6184, 3.7983]
const EPSILON = [89.223, 150.030, 208.110, 236.770]
const MASS = [28.0134, 16.0425, 44.0956, 86.1754]

# Supplied public reference rows are validation data only.
const REFERENCES = [
    (1, 0, 298.15, 1e6, 1.0, 0.0, 404.64, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 1e7, 1.0, 0.0, 4062.73, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 1e6, 1.0, 0.0, 411.07, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 1e7, 1.0, 0.0, 4815.90, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 1e6, 1.0, 0.0, 301.06, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 1e7, 1.0, 0.0, 5864.61, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 1e6, 1.0, 0.0, 243.31, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 1e7, 1.0, 0.0, 4475.52, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 2e6, 0.50, 0.03, 822.09, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 8e6, 0.25, 0.03, 3561.67, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 8e6, 0.50, 0.03, 3431.49, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 8e6, 0.75, 0.03, 3333.73, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 2e6, 0.50, 0.0, 596.37, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 8e6, 0.25, 0.0, 3259.66, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 8e6, 0.50, 0.0, 2751.76, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 8e6, 0.75, 0.0, 2483.84, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 2e6, 0.50, 0.0, 491.64, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 8e6, 0.25, 0.0, 3525.82, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 8e6, 0.50, 0.0, 2820.63, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 8e6, 0.75, 0.0, 2363.49, -1472.5881, -5068.77, -4.4211)
]

@testset "Public rounded reference values" begin
    for row in REFERENCES
        i, j, T, P, x1, interaction, rho, A, H, S = row
        indices = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1 - x1]
        n = length(indices)
        kij = zeros(n, n)
        if n == 2
            kij[1, 2] = kij[2, 1] = interaction
        end
        s = evaluate_state(T, P, x, M[indices], SIGMA[indices],
                           EPSILON[indices], MASS[indices], kij, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, rho; rtol=1e-3, atol=0.03)
        @test isapprox(s.Ares_J_mol, A; rtol=2e-3, atol=0.1)
        @test isapprox(s.Hres_J_mol, H; rtol=2e-3, atol=0.15)
        @test isapprox(s.Sres_J_mol_K, S; rtol=3e-3, atol=0.003)
        fixed = evaluate_pressure(T, s.rho_mol_m3, x, M[indices],
                                  SIGMA[indices], EPSILON[indices], kij)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=2e-9)
        @test isapprox(sum(x .* s.lnphi) * R * T, s.Gres_J_mol; atol=1e-7)
        @test isapprox(s.Hres_J_mol - T * s.Sres_TP_J_mol_K,
                       s.Gres_J_mol; atol=1e-7)
    end
end

@testset "Thermodynamic derivatives and permutation" begin
    T, P = 298.15, 8e6
    x = [0.3, 0.7]
    m, sig, eps, mass = M[1:2], SIGMA[1:2], EPSILON[1:2], MASS[1:2]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(T, P, x, m, sig, eps, mass, kij, "stable")
    rho = s.rho_mol_m3
    ared(t, r, xx) = evaluate_pressure(t, r, xx, m, sig, eps, kij).Ares_J_mol / (R * t)

    dr = rho * 1e-5
    ar = (ared(T, rho + dr, x) - ared(T, rho - dr, x)) / (2 * dr)
    @test isapprox(1 + rho * ar, s.Z; atol=2e-8)

    dt = T * 1e-5
    at = (ared(T + dt, rho, x) - ared(T - dt, rho, x)) / (2 * dt)
    @test isapprox(R * T * (-T * at + s.Z - 1), s.Hres_J_mol; atol=2e-5)
    @test isapprox(-R * (ared(T, rho, x) + T * at), s.Sres_J_mol_K; atol=1e-7)

    # Differentiate total residual Helmholtz energy with respect to amounts
    # at fixed total volume; this independently checks the fugacity conversion.
    for i in 1:2
        dn = 1e-6
        np, nm = copy(x), copy(x)
        np[i] += dn
        nm[i] -= dn
        ntp, ntm = sum(np), sum(nm)
        ap = ntp * ared(T, rho * ntp, np ./ ntp)
        am = ntm * ared(T, rho * ntm, nm ./ ntm)
        mu = (ap - am) / (2 * dn)
        @test isapprox(mu - log(s.Z), s.lnphi[i]; atol=2e-7)
    end

    rev = [2, 1]
    sr = evaluate_state(T, P, x[rev], m[rev], sig[rev], eps[rev],
                        mass[rev], kij[rev, rev], "stable")
    @test isapprox(sr.rho_mol_m3, rho; rtol=1e-11)
    @test isapprox(sr.lnphi[rev], s.lnphi; atol=1e-11)
end

@testset "Limits and validation" begin
    z = evaluate_pressure(300.0, 0.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0
    dilute = evaluate_pressure(300.0, 1e-6, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test abs(dilute.Z - 1) < 1e-8
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], [1.0], [3.7], [150.0], [16.0], zeros(1, 1), "stable")
end

@testset "Binary bubble equilibrium" begin
    T = 300.0
    x = [0.5, 0.5]
    m, sig, eps, mass = M[3:4], SIGMA[3:4], EPSILON[3:4], MASS[3:4]
    kij = zeros(2, 2)
    b = bubble_point(T, x, m, sig, eps, mass, kij)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(T, b.P_Pa, x, m, sig, eps, mass, kij, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sig, eps, mass, kij, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi)) < 1e-7
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-8)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-8)
    end

    endpoint = bubble_point(150.0, [1.0, 0.0], M[2:3], SIGMA[2:3],
                            EPSILON[2:3], MASS[2:3], zeros(2, 2))
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end