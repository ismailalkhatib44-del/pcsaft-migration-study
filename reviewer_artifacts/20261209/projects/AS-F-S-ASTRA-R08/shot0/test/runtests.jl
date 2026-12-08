using Test
using PCSAFTFrozen

const MM = [1.2414, 1.0000, 2.0020, 3.0576]
const SS = [3.2992, 3.7039, 3.6184, 3.7983]
const EE = [89.223, 150.030, 208.110, 236.770]
const MW = [28.0134, 16.0425, 44.0956, 86.1754]

# Public rows are validation data only. The runtime module never reads them.
# T, P, component indices, composition, kij, rho, Z, Ares, Hres, Sres(T,rho).
const PUBLIC_ROWS = [
    (298.15, 1e6, [1], [1.0], 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, [1], [1.0], 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, [2], [1.0], 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, [2], [1.0], 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, [3], [1.0], 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, [3], [1.0], 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, [4], [1.0], 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, [4], [1.0], 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, [1,2], [0.5,0.5], 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, [1,2], [0.25,0.75], 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, [1,2], [0.5,0.5], 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, [1,2], [0.75,0.25], 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, [2,3], [0.5,0.5], 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, [2,3], [0.25,0.75], 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, [2,3], [0.5,0.5], 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, [2,3], [0.75,0.25], 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, [3,4], [0.5,0.5], 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, [3,4], [0.25,0.75], 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, [3,4], [0.5,0.5], 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, [3,4], [0.75,0.25], 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public rounded reference states" begin
    for (index, row) in enumerate(PUBLIC_ROWS)
        T, P, ids, x, k, rho, z, ar, hr, sr = row
        n = length(ids)
        kij = zeros(n, n)
        if n == 2
            kij[1, 2] = kij[2, 1] = k
        end
        @testset "Public row $index" begin
            s = evaluate_state(T, P, x, MM[ids], SS[ids], EE[ids],
                               MW[ids], kij, "stable")
            @test s.converged
            if s.converged
                @test isapprox(s.rho_mol_m3, rho; rtol=5e-4, atol=0.02)
                @test isapprox(s.Z, z; rtol=2e-4, atol=8e-5)
                @test isapprox(s.Ares_J_mol, ar; rtol=1e-3, atol=0.15)
                @test isapprox(s.Hres_J_mol, hr; rtol=1e-3, atol=0.5)
                @test isapprox(s.Sres_J_mol_K, sr; rtol=3e-3, atol=0.004)
                fixed = evaluate_pressure(T, s.rho_mol_m3, x,
                                          MM[ids], SS[ids], EE[ids], kij)
                @test fixed.converged
                @test isapprox(fixed.P_Pa, P; rtol=1e-8, atol=2e-5)
            end
        end
    end
end

@testset "Limits and input rejection" begin
    zero_state = evaluate_pressure(300.0, 0.0, [1.0], [1.0],
                                   [3.7039], [150.03], zeros(1, 1))
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
    dilute = evaluate_pressure(300.0, 1e-7, [1.0], [1.0],
                               [3.7039], [150.03], zeros(1, 1))
    @test isapprox(dilute.Z, 1.0; atol=1e-10)

    @test_throws ArgumentError evaluate_pressure(
        -1.0, 10.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [0.4, 0.4], [1.0, 2.0], [3.7, 3.8],
        [150.0, 200.0], zeros(2, 2))
    @test_throws DimensionMismatch evaluate_pressure(
        300.0, 10.0, [1.0], [1.0, 2.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 10.0, [0.5, 0.5], [1.0, 2.0], [3.7, 3.8],
        [150.0, 200.0], [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], [1.0], [3.7], [150.0], [16.0],
        zeros(1, 1), "stable")
end

@testset "Independent thermodynamic differentiation" begin
    T, P = 360.0, 4.0e6
    ids = [2, 3]
    x = [0.4, 0.6]
    kij = [0.0 0.015; 0.015 0.0]
    m, sig, en, mass = MM[ids], SS[ids], EE[ids], MW[ids]
    s = evaluate_state(T, P, x, m, sig, en, mass, kij, "stable")
    @test s.converged
    if s.converged
        rho = s.rho_mol_m3
        h = rho * 1e-5
        ap = evaluate_pressure(T, rho + h, x, m, sig, en, kij).Ares_J_mol
        am = evaluate_pressure(T, rho - h, x, m, sig, en, kij).Ares_J_mol
        @test isapprox(1.0 + rho * (ap - am) / (2h * R * T), s.Z; atol=2e-7)

        dt = 0.01
        atp = evaluate_pressure(T + dt, rho, x, m, sig, en, kij).Ares_J_mol
        atm = evaluate_pressure(T - dt, rho, x, m, sig, en, kij).Ares_J_mol
        dAdT = (atp - atm) / (2dt)
        @test isapprox(-dAdT, s.Sres_J_mol_K; rtol=2e-7, atol=1e-6)
        hcheck = s.Ares_J_mol - T * dAdT + R * T * (s.Z - 1.0)
        @test isapprox(hcheck, s.Hres_J_mol; rtol=2e-7, atol=1e-3)
        @test isapprox(s.Sres_PT_J_mol_K,
                       s.Sres_J_mol_K + R * log(s.Z); atol=1e-11)

        # Extensive Helmholtz differentiation at fixed T,V checks each mu_i,
        # including the explicit derivative of the chain bond weight.
        dn = 1e-5
        for i in 1:2
            np, nm = copy(x), copy(x)
            np[i] += dn
            nm[i] -= dn
            xp, xm = np / sum(np), nm / sum(nm)
            apn = sum(np) * evaluate_pressure(
                T, rho * sum(np), xp, m, sig, en, kij).Ares_J_mol
            amn = sum(nm) * evaluate_pressure(
                T, rho * sum(nm), xm, m, sig, en, kij).Ares_J_mol
            mu_numerical = (apn - amn) / (2dn * R * T)
            @test isapprox(mu_numerical, s.lnphi[i] + log(s.Z);
                           rtol=2e-6, atol=2e-7)
        end
        @test isapprox(sum(x .* s.lnphi),
                       s.Ares_J_mol / (R * T) + s.Z - 1.0 - log(s.Z);
                       atol=2e-12)

        perm = [2, 1]
        reversed = evaluate_state(T, P, x[perm], m[perm], sig[perm],
                                  en[perm], mass[perm], kij[perm, perm], "stable")
        @test reversed.converged
        @test isapprox(reversed.rho_mol_m3, rho; rtol=1e-10)
        @test isapprox(reversed.lnphi[perm], s.lnphi; rtol=1e-9, atol=1e-10)
    end
end

@testset "Vapor-liquid equilibrium closure" begin
    ids = [3, 4]
    T = 300.0
    x = [0.5, 0.5]
    kij = zeros(2, 2)
    b = bubble_point(T, x, MM[ids], SS[ids], EE[ids], MW[ids], kij)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-13)
        @test b.y_vapor[1] > x[1]
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(T, b.P_Pa, x, MM[ids], SS[ids], EE[ids],
                           MW[ids], kij, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, MM[ids], SS[ids], EE[ids],
                           MW[ids], kij, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) + l.lnphi - log.(b.y_vapor) - v.lnphi)) < 5e-6
    end

    ids = [2, 3]
    endpoint = bubble_point(150.0, [1.0, 0.0], MM[ids], SS[ids],
                            EE[ids], MW[ids], zeros(2, 2))
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end