using Test
using PCSAFT

const M = [1.2414, 1.0000, 2.0020, 3.0576]
const SIGMA = [3.2992, 3.7039, 3.6184, 3.7983]
const EPSILON = [89.223, 150.030, 208.110, 236.770]
const MASS = [28.0134, 16.0425, 44.0956, 86.1754]

# Supplied public data are validation fixtures only, never runtime inputs
# selected by the EOS implementation.
const PUBLIC_CASES = [
    (298.15, 1e6, [1.0], [1], 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, [1.0], [1], 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, [1.0], [2], 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, [1.0], [2], 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, [1.0], [3], 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, [1.0], [3], 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, [1.0], [4], 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, [1.0], [4], 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, [0.50, 0.50], [1, 2], 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, [0.25, 0.75], [1, 2], 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, [0.50, 0.50], [1, 2], 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, [0.75, 0.25], [1, 2], 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, [0.50, 0.50], [2, 3], 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, [0.25, 0.75], [2, 3], 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, [0.50, 0.50], [2, 3], 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, [0.75, 0.25], [2, 3], 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, [0.50, 0.50], [3, 4], 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, [0.25, 0.75], [3, 4], 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, [0.50, 0.50], [3, 4], 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, [0.75, 0.25], [3, 4], 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
]

@testset "Public reference, including its entropy convention" begin
    for (t, pressure, x, ids, rho, z, a, h, s) in PUBLIC_CASES
        k = zeros(length(ids), length(ids))
        if ids == [1, 2]
            k[1, 2] = k[2, 1] = 0.030
        end
        v = evaluate_state(t, pressure, x, M[ids], SIGMA[ids],
                           EPSILON[ids], MASS[ids], k, "stable")
        @test v.converged
        @test isapprox(v.rho_mol_m3, rho; rtol=8e-4, atol=0.02)
        @test isapprox(v.Z, z; rtol=8e-4, atol=6e-5)
        @test isapprox(v.Ares_J_mol, a; rtol=1e-3, atol=0.03)
        @test isapprox(v.Hres_J_mol, h; rtol=1e-3, atol=0.05)
        @test isapprox(v.Sres_J_mol_K, s; rtol=1e-3, atol=3e-4)
        pr = evaluate_pressure(t, v.rho_mol_m3, x, M[ids],
                               SIGMA[ids], EPSILON[ids], k)
        @test pr.converged
        @test isapprox(pr.P_Pa, pressure; rtol=2e-8)
    end
end

@testset "Thermodynamic derivatives and conventions" begin
    t, pressure = 300.0, 5e6
    x = [0.4, 0.6]
    ids = [2, 3]
    k = [0.0 0.017; 0.017 0.0]
    m, sigma, epsilon, mass = M[ids], SIGMA[ids], EPSILON[ids], MASS[ids]
    v = evaluate_state(t, pressure, x, m, sigma, epsilon, mass, k, "stable")
    @test v.converged
    rho = v.rho_mol_m3
    helm(tt, rr, xx) =
        evaluate_pressure(tt, rr, xx, m, sigma, epsilon, k).Ares_J_mol

    dr = rho * 1e-4
    dadensity = (helm(t, rho + dr, x) - helm(t, rho - dr, x)) / (2dr)
    @test isapprox(rho * dadensity / (R * t), v.Z - 1; rtol=3e-6, atol=1e-8)

    dt = 0.002
    reduced_plus = helm(t + dt, rho, x) / (R * (t + dt))
    reduced_minus = helm(t - dt, rho, x) / (R * (t - dt))
    dadt = (reduced_plus - reduced_minus) / (2dt)
    @test isapprox(v.Hres_J_mol, R * t * (-t * dadt + v.Z - 1); rtol=2e-7)
    @test isapprox(v.Hres_J_mol,
                   v.Ares_J_mol + t * v.Sres_J_mol_K + R * t * (v.Z - 1);
                   rtol=2e-12, atol=1e-9)
    @test isapprox(v.Sres_TP_J_mol_K,
                   v.Sres_J_mol_K + R * log(v.Z); atol=1e-12)
    @test isapprox(v.Gres_J_mol,
                   v.Hres_J_mol - t * v.Sres_TP_J_mol_K; atol=1e-8)
    @test isapprox(sum(x .* v.lnphi), v.Gres_J_mol / (R * t); atol=1e-11)

    # Differentiate extensive residual Helmholtz energy at fixed T,V.
    dn = 1e-5
    for i in 1:2
        np, nm = copy(x), copy(x)
        np[i] += dn
        nm[i] -= dn
        ap = sum(np) * helm(t, rho * sum(np), np ./ sum(np))
        am = sum(nm) * helm(t, rho * sum(nm), nm ./ sum(nm))
        numerical_mu = (ap - am) / (2dn * R * t)
        @test isapprox(numerical_mu, v.lnphi[i] + log(v.Z);
                       rtol=3e-7, atol=3e-8)
    end

    order = [2, 1]
    w = evaluate_state(t, pressure, x[order], m[order], sigma[order],
                       epsilon[order], mass[order], k[order, order], "stable")
    @test isapprox(w.rho_mol_m3, v.rho_mol_m3; rtol=1e-11)
    @test isapprox(w.lnphi, v.lnphi[order]; rtol=1e-10, atol=1e-11)
end

@testset "Limits and input validation" begin
    zero_state = evaluate_pressure(300.0, 0.0, [1.0], [1.0], [3.7],
                                   [150.0], zeros(1, 1))
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1e-5, [1.0], [1.0], [3.7],
                               [150.0], zeros(1, 1))
    @test isapprox(dilute.P_Pa, 1e-5 * R * 300.0; rtol=1e-8)
    @test_throws ArgumentError evaluate_pressure(
        -1.0, 100.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.8], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], [1.0], [3.7], [150.0], zeros(2, 2))
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], [1.0], [3.7], [150.0], [16.0], zeros(1, 1), "stable")
end

@testset "Binary bubble closure and pure endpoint" begin
    ids = [3, 4]
    t, x = 300.0, [0.5, 0.5]
    m, sigma, epsilon, mass = M[ids], SIGMA[ids], EPSILON[ids], MASS[ids]
    k = zeros(2, 2)
    b = bubble_point(t, x, m, sigma, epsilon, mass, k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(t, b.P_Pa, x, m, sigma, epsilon, mass, k, "liquid")
        v = evaluate_state(t, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, k, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) + l.lnphi -
                           log.(b.y_vapor) - v.lnphi)) < 2e-6
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=2e-6)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=2e-6)
    end

    endpoint = bubble_point(150.0, [1.0, 0.0], M[[2, 3]], SIGMA[[2, 3]],
                            EPSILON[[2, 3]], MASS[[2, 3]], zeros(2, 2))
    @test endpoint.converged
    @test endpoint.y_vapor == [1.0, 0.0]
end