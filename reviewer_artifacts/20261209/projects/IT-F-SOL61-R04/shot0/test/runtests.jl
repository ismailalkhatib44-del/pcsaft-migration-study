using Test
include("../src/TitanPCSAFT.jl")
using .TitanPCSAFT

const COMPONENTS = (
    (28.0134, 1.2414, 3.2992, 89.223),
    (16.0425, 1.0, 3.7039, 150.030),
    (44.0956, 2.0020, 3.6184, 208.110),
    (86.1754, 3.0576, 3.7983, 236.770),
)

function parameters(ids, interaction=0.0)
    mass = [COMPONENTS[i][1] for i in ids]
    m = [COMPONENTS[i][2] for i in ids]
    sigma = [COMPONENTS[i][3] for i in ids]
    epsilon = [COMPONENTS[i][4] for i in ids]
    k = zeros(length(ids), length(ids))
    if length(ids) == 2
        k[1, 2] = k[2, 1] = interaction
    end
    return m, sigma, epsilon, mass, k
end

# Public references are rounded displayed outputs. They are used only here.
# ids, Celsius, bar, x1, kij, density, Z, Ares, Hres, Sres(same density)
const PUBLIC_ROWS = (
    ([1], 25.0, 10.0, 1.0, 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    ([1], 25.0, 100.0, 1.0, 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    ([2], 25.0, 10.0, 1.0, 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    ([2], 25.0, 100.0, 1.0, 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    ([3], 150.0, 10.0, 1.0, 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    ([3], 150.0, 100.0, 1.0, 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    ([4], 275.0, 10.0, 1.0, 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    ([4], 275.0, 100.0, 1.0, 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    ([1, 2], 25.0, 20.0, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    ([1, 2], 25.0, 80.0, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    ([1, 2], 25.0, 80.0, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    ([1, 2], 25.0, 80.0, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    ([2, 3], 150.0, 20.0, 0.50, 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    ([2, 3], 150.0, 80.0, 0.25, 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    ([2, 3], 150.0, 80.0, 0.50, 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    ([2, 3], 150.0, 80.0, 0.75, 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    ([3, 4], 275.0, 20.0, 0.50, 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    ([3, 4], 275.0, 80.0, 0.25, 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    ([3, 4], 275.0, 80.0, 0.50, 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    ([3, 4], 275.0, 80.0, 0.75, 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
)

@testset "Public reference states" begin
    for row in PUBLIC_ROWS
        ids, tc, bar, x1, interaction, density, z, ar, hr, sr = row
        m, sigma, epsilon, mass, k = parameters(ids, interaction)
        x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
        T, P = tc + 273.15, bar * 1.0e5
        s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
        @test s.converged
        @test isapprox(s.rho_mol_m3, density; rtol=3.0e-3, atol=0.02)
        @test isapprox(s.Z, z; rtol=3.0e-3, atol=6.0e-5)
        @test isapprox(s.Ares_J_mol, ar; rtol=3.0e-3, atol=0.03)
        @test isapprox(s.Hres_J_mol, hr; rtol=3.0e-3, atol=0.1)
        @test isapprox(s.Sres_J_mol_K, sr; rtol=4.0e-3, atol=0.001)
        q = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, k)
        @test q.converged
        @test isapprox(q.P_Pa, P; rtol=1.0e-7)
        @test isapprox(q.Ares_J_mol, s.Ares_J_mol; rtol=1.0e-12)
    end
end

@testset "Thermodynamic identities and permutation" begin
    m, sigma, epsilon, mass, k = parameters([1, 2], 0.03)
    x = [0.3, 0.7]
    T, P = 298.15, 8.0e6
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
    @test s.converged
    @test isapprox(P, s.rho_mol_m3 * R * T * s.Z; rtol=1.0e-7)

    gibbs = s.Ares_J_mol + R * T * (s.Z - 1.0 - log(s.Z))
    @test isapprox(R * T * sum(x .* s.lnphi), gibbs; atol=1.0e-8)
    @test isapprox(s.Hres_J_mol - T * s.Sres_PT_J_mol_K,
                   gibbs; atol=1.0e-8)
    @test isapprox(s.Hres_J_mol - T * s.Sres_J_mol_K,
                   s.Ares_J_mol + R * T * (s.Z - 1.0); atol=1.0e-8)

    h = 1.0e-4
    rho = s.rho_mol_m3
    am = evaluate_pressure(T, rho * (1.0 - h), x, m, sigma, epsilon, k).Ares_J_mol
    ap = evaluate_pressure(T, rho * (1.0 + h), x, m, sigma, epsilon, k).Ares_J_mol
    z_from_a = 1.0 + (ap - am) / (2.0 * h * R * T)
    @test isapprox(z_from_a, s.Z; rtol=1.0e-6)

    tr = 0.01
    am = evaluate_pressure(T - tr, rho, x, m, sigma, epsilon, k).Ares_J_mol
    ap = evaluate_pressure(T + tr, rho, x, m, sigma, epsilon, k).Ares_J_mol
    h_from_a = s.Ares_J_mol - T * (ap - am) / (2.0 * tr) +
               R * T * (s.Z - 1.0)
    @test isapprox(h_from_a, s.Hres_J_mol; rtol=1.0e-6)

    rev = [2, 1]
    t = evaluate_state(T, P, x[rev], m[rev], sigma[rev], epsilon[rev],
                       mass[rev], k[rev, rev], "stable")
    @test isapprox(t.rho_mol_m3, s.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(t.Hres_J_mol, s.Hres_J_mol; rtol=1.0e-10)
    @test all(isapprox.(t.lnphi[rev], s.lnphi; atol=1.0e-10))
end

@testset "Limits and input validation" begin
    m, sigma, epsilon, mass, k = parameters([2])
    zero_state = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, k)
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
    dilute = evaluate_state(300.0, 1.0, [1.0], m, sigma, epsilon, mass, k, "stable")
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1.0e-6)
    @test abs(dilute.lnphi[1]) < 1.0e-6

    @test_throws ArgumentError evaluate_state(
        0.0, 1.0e5, [1.0], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.9], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [1.0], m, sigma, epsilon, mass, k, "unknown")

    m, sigma, epsilon, mass, k = parameters([1, 2], 0.03)
    bad = [0.0 0.03; 0.02 0.0]
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5, 0.5], m, sigma, epsilon, bad)
end

@testset "Titan branches and bubble point" begin
    m, sigma, epsilon, mass, k = parameters([1, 2], 0.03)
    x = [0.2, 0.8]
    l = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, k, "liquid")
    v = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, k, "vapor")
    @test l.converged && v.converged
    @test l.rho_mol_m3 > v.rho_mol_m3

    b = bubble_point(110.0, x, m, sigma, epsilon, mass, k)
    @test b.converged
    if b.converged
        @test b.P_Pa > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-12)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        sl = evaluate_state(110.0, b.P_Pa, x, m, sigma, epsilon, mass, k, "liquid")
        sv = evaluate_state(110.0, b.P_Pa, b.y_vapor,
                            m, sigma, epsilon, mass, k, "vapor")
        residual = log.(x) .+ sl.lnphi .- log.(b.y_vapor) .- sv.lnphi
        @test maximum(abs.(residual)) < 2.0e-6
        @test isapprox(sl.rho_mol_m3, b.rho_liquid_mol_m3; rtol=2.0e-6)
        @test isapprox(sv.rho_mol_m3, b.rho_vapor_mol_m3; rtol=2.0e-6)
    end
end