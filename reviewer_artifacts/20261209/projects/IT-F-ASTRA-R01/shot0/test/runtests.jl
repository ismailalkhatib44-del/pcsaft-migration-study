using Test
include(joinpath(@__DIR__, "..", "src", "TitanPCSAFT.jl"))
using .TitanPCSAFT

const MS = [1.2414, 1.0000, 2.0020, 3.0576]
const SIG = [3.2992, 3.7039, 3.6184, 3.7983]
const EPSK = [89.223, 150.030, 208.110, 236.770]
const MASS = [28.0134, 16.0425, 44.0956, 86.1754]

# Public reference data are used only here, never in the EOS implementation.
# Fields: system, T/K, P/Pa, x1, rho, Z, Ares, Hres, Sres(T,density).
const SYSTEMS = ([1], [2], [3], [4], [1, 2], [2, 3], [3, 4])
const PUBLIC_ROWS = [
    (1, 298.15, 1.0e6, 1.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 298.15, 1.0e7, 1.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 298.15, 1.0e6, 1.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 298.15, 1.0e7, 1.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 423.15, 1.0e6, 1.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 423.15, 1.0e7, 1.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 548.15, 1.0e6, 1.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 548.15, 1.0e7, 1.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (5, 298.15, 2.0e6, 0.50, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (5, 298.15, 8.0e6, 0.25, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (5, 298.15, 8.0e6, 0.50, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (5, 298.15, 8.0e6, 0.75, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (6, 423.15, 2.0e6, 0.50, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (6, 423.15, 8.0e6, 0.25, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (6, 423.15, 8.0e6, 0.50, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (6, 423.15, 8.0e6, 0.75, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (7, 548.15, 2.0e6, 0.50, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (7, 548.15, 8.0e6, 0.25, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (7, 548.15, 8.0e6, 0.50, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (7, 548.15, 8.0e6, 0.75, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public reference states" begin
    for row in PUBLIC_ROWS
        system, T, P, x1, rho_ref, z_ref, a_ref, h_ref, s_ref = row
        ids = SYSTEMS[system]
        n = length(ids)
        x = n == 1 ? [1.0] : [x1, 1.0 - x1]
        K = zeros(n, n)
        if system == 5
            K[1, 2] = K[2, 1] = 0.03
        end
        s = evaluate_state(T, P, x, MS[ids], SIG[ids], EPSK[ids],
                           MASS[ids], K, "stable")
        @test s.converged
        if s.converged
            # Accommodate rounding of the supplied display values.
            @test isapprox(s.rho_mol_m3, rho_ref; rtol=5e-4, atol=0.03)
            @test isapprox(s.Z, z_ref; rtol=5e-4, atol=6e-5)
            @test isapprox(s.Ares_J_mol, a_ref; rtol=1e-3, atol=0.05)
            @test isapprox(s.Hres_J_mol, h_ref; rtol=2e-3, atol=0.5)
            @test isapprox(s.Sres_J_mol_K, s_ref; rtol=4e-3, atol=0.003)
            p = evaluate_pressure(T, s.rho_mol_m3, x,
                                  MS[ids], SIG[ids], EPSK[ids], K)
            @test p.converged
            @test isapprox(p.P_Pa, P; rtol=3e-9, atol=1e-5)
        end
    end
end

@testset "Limits and input validation" begin
    K = zeros(1, 1)
    p = evaluate_pressure(300.0, 0.0, [1.0], [1.0], [3.7], [150.0], K)
    @test p.converged
    @test p.P_Pa == 0.0
    @test p.Z == 1.0
    @test p.Ares_J_mol == 0.0
    dilute = evaluate_pressure(300.0, 1e-7, [1.0], [1.0], [3.7], [150.0], K)
    @test isapprox(dilute.Z, 1.0; atol=1e-10)
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0],
                                                 [1.0], [3.7], [150.0], K)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0],
                                                 [1.0], [3.7], [150.0], K)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.9],
                                                 [1.0], [3.7], [150.0], K)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [-0.1, 1.1],
                                                 MS[1:2], SIG[1:2], EPSK[1:2],
                                                 zeros(2, 2))
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.5],
                                                 MS[1:2], SIG[1:2], EPSK[1:2],
                                                 [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0],
                                              [1.0], [3.7], [150.0],
                                              [16.0], K, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0],
                                              [1.0], [3.7], [150.0],
                                              [16.0], K, "unknown")
end

@testset "Independent finite-difference thermodynamic identities" begin
    T, P = 298.15, 8.0e6
    x = [0.3, 0.7]
    m, sig, e, mass = MS[1:2], SIG[1:2], EPSK[1:2], MASS[1:2]
    K = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(T, P, x, m, sig, e, mass, K, "stable")
    @test s.converged
    if s.converged
        rho = s.rho_mol_m3
        a(t, r, z) = evaluate_pressure(t, r, z, m, sig, e, K).Ares_J_mol
        dt = T * 1e-4
        dAdT = (a(T + dt, rho, x) - a(T - dt, rho, x)) / (2dt)
        @test isapprox(s.Sres_J_mol_K, -dAdT; rtol=2e-6, atol=2e-6)
        @test isapprox(s.Hres_J_mol,
                       s.Ares_J_mol - T*dAdT + R*T*(s.Z - 1);
                       rtol=2e-6, atol=2e-4)
        dr = rho * 1e-5
        dAdr = (a(T, rho + dr, x) - a(T, rho - dr, x)) / (2dr)
        @test isapprox(s.Z, 1 + rho*dAdr/(R*T); rtol=2e-7)
        @test isapprox(s.Gres_J_mol,
                       s.Hres_J_mol - T*s.Sres_TP_J_mol_K; atol=1e-8)
        @test isapprox(s.Gres_J_mol, R*T*sum(x .* s.lnphi); atol=1e-8)

        # Differentiate extensive residual Helmholtz energy with respect
        # to mole number at fixed V, independently of the internal derivative.
        V = 1.0 / rho
        function total_reduced_A(moles)
            N = sum(moles)
            z = moles ./ N
            return N * a(T, N/V, z) / (R*T)
        end
        dn = 1e-5
        for k in 1:2
            plus, minus = copy(x), copy(x)
            plus[k] += dn
            minus[k] -= dn
            mu = (total_reduced_A(plus) - total_reduced_A(minus)) / (2dn)
            @test isapprox(mu, s.lnphi[k] + log(s.Z); rtol=2e-6, atol=2e-7)
        end

        perm = [2, 1]
        swapped = evaluate_state(T, P, x[perm], m[perm], sig[perm],
                                 e[perm], mass[perm], K[perm, perm], "stable")
        @test swapped.converged
        @test isapprox(swapped.rho_mol_m3, rho; rtol=1e-10)
        @test isapprox(swapped.lnphi, s.lnphi[perm]; rtol=1e-9, atol=1e-10)
        @test isapprox(s.rho_kg_m3, rho*sum(x .* mass)*1e-3; rtol=1e-13)
    end
end

@testset "Titan binary bubble and pure endpoint" begin
    T = 110.0
    x = [0.2, 0.8]
    m, sig, e, mass = MS[1:2], SIG[1:2], EPSK[1:2], MASS[1:2]
    K = [0.0 0.03; 0.03 0.0]
    b = bubble_point(T, x, m, sig, e, mass, K)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test all(y -> 0.0 < y < 1.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        L = evaluate_state(T, b.P_Pa, x, m, sig, e, mass, K, "liquid")
        V = evaluate_state(T, b.P_Pa, b.y_vapor, m, sig, e, mass, K, "vapor")
        @test L.converged && V.converged
        if L.converged && V.converged
            @test maximum(abs.(log.(x) .+ L.lnphi .-
                                log.(b.y_vapor) .- V.lnphi)) < 1e-7
            @test isapprox(L.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-9)
            @test isapprox(V.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-9)
        end
    end
    endpoint = bubble_point(T, [0.0, 1.0], m, sig, e, mass, K)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
        @test endpoint.max_log_fugacity_residual < 1e-8
    end
    supercritical = bubble_point(500.0, [1.0], [1.0], [3.7039],
                                 [150.03], [16.0425], zeros(1, 1))
    @test !supercritical.converged
end