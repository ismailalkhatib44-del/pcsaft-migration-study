using Test
include(joinpath(@__DIR__, "..", "src", "PCSAFT.jl"))
using .PCSAFT

# Public values are validation fixtures only. They are never used by src.
const COMPONENTS = (
    (28.0134, 1.2414, 3.2992, 89.223),
    (16.0425, 1.0000, 3.7039, 150.030),
    (44.0956, 2.0020, 3.6184, 208.110),
    (86.1754, 3.0576, 3.7983, 236.770),
)

function parameters(ids; interaction=0.0)
    mass = [COMPONENTS[i][1] for i in ids]
    m = [COMPONENTS[i][2] for i in ids]
    sigma = [COMPONENTS[i][3] for i in ids]
    energy = [COMPONENTS[i][4] for i in ids]
    k = zeros(length(ids), length(ids))
    if length(ids) == 2
        k[1, 2] = k[2, 1] = interaction
    end
    return m, sigma, energy, mass, k
end

# id, components, T/K, P/Pa, x1, rho/mol m^-3, total Z, A, H, S(rho,T)
const PUBLIC_ROWS = (
    ("PUB-01", (1,), 298.15, 1.0e6, 1.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ("PUB-02", (1,), 298.15, 1.0e7, 1.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ("PUB-03", (2,), 298.15, 1.0e6, 1.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ("PUB-04", (2,), 298.15, 1.0e7, 1.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ("PUB-05", (3,), 423.15, 1.0e6, 1.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ("PUB-06", (3,), 423.15, 1.0e7, 1.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ("PUB-07", (4,), 548.15, 1.0e6, 1.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ("PUB-08", (4,), 548.15, 1.0e7, 1.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ("PUB-09", (1, 2), 298.15, 2.0e6, 0.50, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ("PUB-10", (1, 2), 298.15, 8.0e6, 0.25, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ("PUB-11", (1, 2), 298.15, 8.0e6, 0.50, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ("PUB-12", (1, 2), 298.15, 8.0e6, 0.75, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ("PUB-13", (2, 3), 423.15, 2.0e6, 0.50, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ("PUB-14", (2, 3), 423.15, 8.0e6, 0.25, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ("PUB-15", (2, 3), 423.15, 8.0e6, 0.50, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ("PUB-16", (2, 3), 423.15, 8.0e6, 0.75, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ("PUB-17", (3, 4), 548.15, 2.0e6, 0.50, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ("PUB-18", (3, 4), 548.15, 8.0e6, 0.25, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ("PUB-19", (3, 4), 548.15, 8.0e6, 0.50, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ("PUB-20", (3, 4), 548.15, 8.0e6, 0.75, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
)

@testset "Frozen public states and pressure round trips" begin
    for row in PUBLIC_ROWS
        id, ids, T, P, x1, density, Z, A, H, S = row
        @testset "$id" begin
            interaction = ids == (1, 2) ? 0.03 : 0.0
            m, sigma, energy, mass, k = parameters(ids; interaction=interaction)
            x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
            state = evaluate_state(T, P, x, m, sigma, energy, mass, k, "stable")
            @test state.converged
            if state.converged
                @test isapprox(state.rho_mol_m3, density; rtol=5.0e-4, atol=0.02)
                @test isapprox(state.Z, Z; rtol=5.0e-4, atol=1.0e-4)
                @test isapprox(state.Ares_J_mol, A; rtol=3.0e-3, atol=0.02)
                @test isapprox(state.Hres_J_mol, H; rtol=3.0e-3, atol=0.1)
                @test isapprox(state.Sres_J_mol_K, S; rtol=3.0e-3, atol=0.002)
                fixed = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, energy, k)
                @test fixed.converged
                @test isapprox(fixed.P_Pa, P; rtol=2.0e-8)
                @test isapprox(fixed.Z, state.Z; rtol=2.0e-12)
                @test isapprox(fixed.Ares_J_mol, state.Ares_J_mol; rtol=2.0e-12)
                @test isapprox(
                    sum(x .* state.lnphi),
                    state.Gres_J_mol / (R * T); atol=2.0e-10)
            end
        end
    end
end

@testset "Independent finite-difference thermodynamic checks" begin
    m, sigma, energy, mass, k = parameters((1, 2); interaction=0.03)
    x, T, P = [0.35, 0.65], 298.15, 8.0e6
    s = evaluate_state(T, P, x, m, sigma, energy, mass, k, "stable")
    @test s.converged
    if s.converged
        rho = s.rho_mol_m3
        hr = rho * 1.0e-5
        plus = evaluate_pressure(T, rho + hr, x, m, sigma, energy, k)
        minus = evaluate_pressure(T, rho - hr, x, m, sigma, energy, k)
        da_drho = (plus.Ares_J_mol - minus.Ares_J_mol) / (2.0 * hr * R * T)
        @test isapprox(s.Z - 1.0, rho * da_drho; rtol=2.0e-6, atol=2.0e-8)

        ht = 0.001
        ap = evaluate_pressure(T + ht, rho, x, m, sigma, energy, k)
        am = evaluate_pressure(T - ht, rho, x, m, sigma, energy, k)
        at = (ap.Ares_J_mol / (R * (T + ht)) -
              am.Ares_J_mol / (R * (T - ht))) / (2.0 * ht)
        a = s.Ares_J_mol / (R * T)
        @test isapprox(s.Hres_J_mol, R * T * (s.Z - 1.0 - T * at);
                       rtol=2.0e-6, atol=2.0e-5)
        @test isapprox(s.Sres_J_mol_K, -R * (a + T * at);
                       rtol=2.0e-6, atol=2.0e-6)
        @test isapprox(s.Hres_J_mol - T * s.Sres_PT_J_mol_K,
                       s.Gres_J_mol; rtol=2.0e-12, atol=2.0e-9)
        @test isapprox(s.Sres_PT_J_mol_K - s.Sres_J_mol_K,
                       R * log(s.Z); atol=2.0e-12)
    end
end

@testset "Parameterization, limits, and component order" begin
    m, sigma, energy, mass, k = parameters((1, 2); interaction=0.03)
    x = [0.3, 0.7]
    s = evaluate_state(300.0, 5.0e6, x, m, sigma, energy, mass, k, "stable")
    rev = evaluate_state(300.0, 5.0e6, reverse(x), reverse(m), reverse(sigma),
                         reverse(energy), reverse(mass), k[[2, 1], [2, 1]],
                         "stable")
    @test s.converged && rev.converged
    if s.converged && rev.converged
        @test isapprox(s.rho_mol_m3, rev.rho_mol_m3; rtol=2.0e-10)
        @test isapprox(s.Ares_J_mol, rev.Ares_J_mol; rtol=2.0e-10)
        @test all(isapprox.(s.lnphi, reverse(rev.lnphi);
                            rtol=2.0e-9, atol=2.0e-10))
    end

    zero = evaluate_pressure(300.0, 0.0, x, m, sigma, energy, k)
    @test zero.converged
    @test zero.P_Pa == 0.0
    @test zero.Z == 1.0
    @test zero.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1.0e-6, x, m, sigma, energy, k)
    @test dilute.converged
    @test abs(dilute.Z - 1.0) < 1.0e-8
    @test abs(dilute.Ares_J_mol) < 1.0e-4

    mixture_endpoint = evaluate_pressure(300.0, 1000.0, [1.0, 0.0],
                                         m, sigma, energy, k)
    pure = evaluate_pressure(300.0, 1000.0, [1.0], m[1:1], sigma[1:1],
                             energy[1:1], zeros(1, 1))
    @test isapprox(mixture_endpoint.P_Pa, pure.P_Pa; rtol=2.0e-12)
    @test isapprox(mixture_endpoint.Ares_J_mol, pure.Ares_J_mol; rtol=2.0e-12)

    # Recreate the source's intended fixed-number-density example using
    # explicit public parameters, rather than its ambiguous "dense" argument.
    rho = 0.00099912374 / (N_A * 1.0e-30)
    example = evaluate_pressure(300.0, rho, [0.4, 0.6], m, sigma, energy, k)
    @test example.converged
    @test isapprox(example.P_Pa, rho * R * 300.0 * example.Z; rtol=2.0e-12)

    athermal = evaluate_pressure(300.0, 1000.0, [1.0], [1.0], [3.0],
                                  [0.0], zeros(1, 1))
    @test athermal.converged
    @test athermal.Z > 1.0
end

@testset "Bubble equilibrium and pure endpoints" begin
    m, sigma, energy, mass, k = parameters((3, 4))
    x, T = [0.4, 0.6], 350.0
    b = bubble_point(T, x, m, sigma, energy, mass, k)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=2.0e-14)
        @test all(v -> 0.0 < v < 1.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(T, b.P_Pa, x, m, sigma, energy, mass, k, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, energy, mass, k, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=2.0e-6)
            @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=2.0e-6)
            mismatch = log.(x) + l.lnphi - log.(b.y_vapor) - v.lnphi
            @test maximum(abs.(mismatch)) < 3.0e-7
        end
    end

    m, sigma, energy, mass, k = parameters((2, 3))
    endpoint = bubble_point(150.0, [1.0, 0.0], m, sigma, energy, mass, k)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
        l = evaluate_state(150.0, endpoint.P_Pa, [1.0, 0.0],
                           m, sigma, energy, mass, k, "liquid")
        v = evaluate_state(150.0, endpoint.P_Pa, [1.0, 0.0],
                           m, sigma, energy, mass, k, "vapor")
        @test l.converged && v.converged
        if l.converged && v.converged
            @test abs(l.lnphi[1] - v.lnphi[1]) < 3.0e-7
        end
    end

    supercritical = bubble_point(300.0, [1.0], [1.0], [3.7039],
                                 [150.03], [16.0425], zeros(1, 1))
    @test !supercritical.converged
end

@testset "Clear input rejection" begin
    m, sigma, energy, mass, k = parameters((1, 2); interaction=0.03)
    x = [0.5, 0.5]
    @test_throws ArgumentError evaluate_state(
        0.0, 1.0e6, x, m, sigma, energy, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, x, m, sigma, energy, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e6, [0.2, 0.2], m, sigma, energy, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e6, [-0.1, 1.1], m, sigma, energy, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e6, x, m, sigma, energy, mass, k, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, x, m, sigma, energy, k)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, x, m, sigma[1:1], energy, k)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, x, m, sigma, energy, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1000.0, x, m, sigma, energy, [0.1 0.0; 0.0 0.0])
    @test_throws DomainError evaluate_pressure(
        300.0, 1.0e6, x, m, sigma, energy, k)
end