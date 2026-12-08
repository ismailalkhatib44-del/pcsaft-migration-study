using Test
using TitanPCSAFT

const GAS_R = 8.31446261815324

# Explicit parameters from the supplied component table.
const nitrogen = (1.2414, 3.2992, 89.223, 28.0134)
const methane = (1.0000, 3.7039, 150.030, 16.0425)
const propane = (2.0020, 3.6184, 208.110, 44.0956)
const hexane = (3.0576, 3.7983, 236.770, 86.1754)

function parameters(components, k=0.0)
    m = [v[1] for v in components]
    sigma = [v[2] for v in components]
    epsilon = [v[3] for v in components]
    masses = [v[4] for v in components]
    kij = length(m) == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
    return m, sigma, epsilon, masses, kij
end

# Frozen EgiChem results, used exclusively for validation.
# Columns are T, P in bar, x1, components, kij, rho, Z, Ares, Hres, Sres.
const reference = [
    (298.15, 10, 1.0, (nitrogen,), 0.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15, 100, 1.0, (nitrogen,), 0.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 10, 1.0, (methane,), 0.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15, 100, 1.0, (methane,), 0.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 10, 1.0, (propane,), 0.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15, 100, 1.0, (propane,), 0.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 10, 1.0, (hexane,), 0.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15, 100, 1.0, (hexane,), 0.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 20, 0.50, (nitrogen, methane), 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 80, 0.25, (nitrogen, methane), 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 80, 0.50, (nitrogen, methane), 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 80, 0.75, (nitrogen, methane), 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 20, 0.50, (methane, propane), 0.0, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 80, 0.25, (methane, propane), 0.0, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 80, 0.50, (methane, propane), 0.0, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 80, 0.75, (methane, propane), 0.0, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 20, 0.50, (propane, hexane), 0.0, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 80, 0.25, (propane, hexane), 0.0, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 80, 0.50, (propane, hexane), 0.0, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 80, 0.75, (propane, hexane), 0.0, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Public reference states" begin
    for row in reference
        T, bar, x1, components, k, rho, z, a, h, s = row
        m, sigma, epsilon, masses, kij = parameters(components, k)
        x = length(m) == 1 ? [1.0] : [x1, 1.0 - x1]
        P = bar * 1.0e5
        state = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=3.0e-4, atol=0.02)
        @test isapprox(state.Z, z; rtol=3.0e-4, atol=1.0e-4)
        @test isapprox(state.Ares_J_mol, a; rtol=5.0e-4, atol=0.02)
        @test isapprox(state.Hres_J_mol, h; rtol=5.0e-4, atol=0.05)
        @test isapprox(state.Sres_J_mol_K, s; rtol=5.0e-4, atol=0.0003)
        check = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test isapprox(check.P_Pa, P; rtol=1.0e-10)
        @test isapprox(check.Ares_J_mol, state.Ares_J_mol; rtol=1.0e-10)
        @test isapprox(state.Hres_J_mol,
                       state.Ares_J_mol + T * state.Sres_J_mol_K +
                       GAS_R * T * (state.Z - 1.0); atol=1.0e-9)
        @test isapprox(sum(x .* state.lnphi),
                       state.Ares_J_mol / (GAS_R * T) +
                       state.Z - 1.0 - log(state.Z); atol=1.0e-11)
    end
end

@testset "Helmholtz derivatives and component ordering" begin
    m, sigma, epsilon, masses, kij = parameters((nitrogen, methane), 0.03)
    x = [0.35, 0.65]
    T = 180.0
    rho = 2500.0
    f(t, r, y) = evaluate_pressure(t, r, y, m, sigma, epsilon, kij)
    center = f(T, rho, x)
    delta = 1.0e-5
    plus = f(T, rho * (1.0 + delta), x)
    minus = f(T, rho * (1.0 - delta), x)
    znum = 1.0 + (plus.Ares_J_mol - minus.Ares_J_mol) /
           (2.0 * delta * GAS_R * T)
    @test isapprox(znum, center.Z; rtol=1.0e-8)

    st = evaluate_state(T, center.P_Pa, x, m, sigma, epsilon,
                        masses, kij, "vapor")
    @test isapprox(st.rho_mol_m3, rho; rtol=1.0e-9)
    ap = f(T * (1.0 + delta), rho, x).Ares_J_mol
    am = f(T * (1.0 - delta), rho, x).Ares_J_mol
    @test isapprox(-(ap - am) / (2.0 * delta * T),
                   st.Sres_J_mol_K; rtol=1.0e-7)

    xp = x .+ [delta, -delta]
    xm = x .- [delta, -delta]
    ax = (f(T, rho, xp).Ares_J_mol - f(T, rho, xm).Ares_J_mol) /
         (2.0 * delta * GAS_R * T)
    @test isapprox(ax, st.lnphi[1] - st.lnphi[2]; atol=1.0e-8)

    rev = evaluate_state(T, center.P_Pa, reverse(x), reverse(m),
                         reverse(sigma), reverse(epsilon), reverse(masses),
                         kij, "vapor")
    @test isapprox(st.rho_mol_m3, rev.rho_mol_m3; rtol=1.0e-11)
    @test isapprox(st.lnphi, reverse(rev.lnphi); atol=1.0e-10)
end

@testset "Titan density branches and bubble equilibrium" begin
    m, sigma, epsilon, masses, kij = parameters((nitrogen, methane), 0.03)
    x = [0.2, 0.8]
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, masses, kij, "vapor")
    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, masses, kij, "liquid")
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    for state in (liquid, vapor)
        pp = evaluate_pressure(90.0, state.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test isapprox(pp.P_Pa, 1.5e5; rtol=1.0e-8)
    end

    b = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)
    @test b.converged
    @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
    @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
    @test b.y_vapor[1] > x[1]
    l = evaluate_state(110.0, b.P_Pa, x, m, sigma, epsilon, masses, kij, "liquid")
    v = evaluate_state(110.0, b.P_Pa, b.y_vapor, m, sigma, epsilon,
                       masses, kij, "vapor")
    @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1.0e-8)
    @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1.0e-8)
    @test maximum(abs.(log.(x) .+ l.lnphi .-
                       log.(b.y_vapor) .- v.lnphi)) < 1.0e-7

    pure = bubble_point(110.0, [0.0, 1.0], m, sigma, epsilon, masses, kij)
    @test pure.y_vapor == [0.0, 1.0]
    @test pure.rho_liquid_mol_m3 > pure.rho_vapor_mol_m3
end

@testset "Input validation and dilute limit" begin
    m, sigma, epsilon, masses, kij = parameters((methane,))
    @test_throws ArgumentError evaluate_pressure(0.0, 10.0, [1.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.8], m, sigma, epsilon, kij)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 10.0, [1.0], m, sigma, epsilon, zeros(2, 2))
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, sigma, epsilon, masses, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [1.0], m, sigma, epsilon, masses, kij, "unknown")
    @test_throws DimensionMismatch bubble_point(110.0, [1.0], m, sigma, epsilon, masses, kij)
    dilute = evaluate_state(300.0, 0.01, [1.0], m, sigma, epsilon, masses, kij, "stable")
    @test abs(dilute.Z - 1.0) < 1.0e-8
    @test abs(dilute.lnphi[1]) < 1.0e-8
end