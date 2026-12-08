using Test
using TitanPCSAFT

const RTEST = 8.31446261815324

# Explicit parameter fixtures from the supplied study.
const components = (
    (1.2414, 3.2992, 89.223, 28.0134),
    (1.0000, 3.7039, 150.030, 16.0425),
    (2.0020, 3.6184, 208.110, 44.0956),
    (3.0576, 3.7983, 236.770, 86.1754)
)

function fixture(i, j, fraction, k)
    ids = j == 0 ? [i] : [i, j]
    x = j == 0 ? [1.0] : [fraction, 1.0 - fraction]
    m = [components[a][1] for a in ids]
    sigma = [components[a][2] for a in ids]
    epsilon = [components[a][3] for a in ids]
    mass = [components[a][4] for a in ids]
    kij = j == 0 ? zeros(1, 1) : [0.0 k; k 0.0]
    return x, m, sigma, epsilon, mass, kij
end

# T, pressure in bar, component indices, x1, kij, density, Z, Ares, Hres, Sres.
# These rounded public observations are used exclusively in the test suite.
const observations = (
    (298.15, 10, 1, 0, 1.00, 0.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (298.15,100, 1, 0, 1.00, 0.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (298.15, 10, 2, 0, 1.00, 0.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (298.15,100, 2, 0, 1.00, 0.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (423.15, 10, 3, 0, 1.00, 0.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (423.15,100, 3, 0, 1.00, 0.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (548.15, 10, 4, 0, 1.00, 0.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (548.15,100, 4, 0, 1.00, 0.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (298.15, 20, 1, 2, 0.50, 0.03, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (298.15, 80, 1, 2, 0.25, 0.03, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (298.15, 80, 1, 2, 0.50, 0.03, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (298.15, 80, 1, 2, 0.75, 0.03, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (423.15, 20, 2, 3, 0.50, 0.00, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (423.15, 80, 2, 3, 0.25, 0.00, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (423.15, 80, 2, 3, 0.50, 0.00, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (423.15, 80, 2, 3, 0.75, 0.00, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (548.15, 20, 3, 4, 0.50, 0.00, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (548.15, 80, 3, 4, 0.25, 0.00, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (548.15, 80, 3, 4, 0.50, 0.00, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (548.15, 80, 3, 4, 0.75, 0.00, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
)

@testset "Published reference states and thermodynamic identities" begin
    for row in observations
        T, bar, i, j, x1, k, rho, z, a, h, s = row
        x, m, sigma, epsilon, mass, kij = fixture(i, j, x1, k)
        P = bar * 1.0e5
        st = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        @test st.converged
        @test isapprox(st.rho_mol_m3, rho; rtol=5e-4, atol=0.01)
        @test isapprox(st.Z, z; atol=3e-4)
        @test isapprox(st.Ares_J_mol, a; rtol=1e-3, atol=0.02)
        @test isapprox(st.Hres_J_mol, h; rtol=1e-3, atol=0.05)
        @test isapprox(st.Sres_J_mol_K, s; rtol=1e-3, atol=0.001)

        fixed = evaluate_pressure(T, st.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=1e-10)
        @test isapprox(fixed.Z, st.Z; rtol=1e-11)
        @test isapprox(fixed.Ares_J_mol, st.Ares_J_mol; rtol=1e-11)
        @test isapprox(st.Hres_J_mol - T * st.Sres_J_mol_K,
                       st.Ares_J_mol + RTEST * T * (st.Z - 1.0);
                       rtol=1e-10, atol=1e-9)
        @test isapprox(sum(x .* st.lnphi) * RTEST * T,
                       st.Gres_J_mol; rtol=1e-10, atol=1e-9)
        @test isapprox(st.Hres_J_mol - T * st.Sres_TP_J_mol_K,
                       st.Gres_J_mol; rtol=1e-10, atol=1e-9)
    end
end

@testset "Helmholtz derivatives and component ordering" begin
    x, m, sigma, epsilon, mass, kij = fixture(1, 2, 0.32, 0.03)
    T = 170.0
    rho = 5000.0
    delta = 1e-5
    state = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    plus = evaluate_pressure(T, rho * (1 + delta), x, m, sigma, epsilon, kij)
    minus = evaluate_pressure(T, rho * (1 - delta), x, m, sigma, epsilon, kij)
    zfd = 1.0 + (plus.Ares_J_mol - minus.Ares_J_mol) /
                 (2.0 * delta * RTEST * T)
    @test isapprox(state.Z, zfd; rtol=1e-7, atol=1e-8)

    T = 240.0
    P = 3e6
    st = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    rev = evaluate_state(T, P, reverse(x), reverse(m), reverse(sigma),
                         reverse(epsilon), reverse(mass), kij[2:-1:1, 2:-1:1],
                         "stable")
    @test isapprox(st.rho_mol_m3, rev.rho_mol_m3; rtol=1e-10)
    @test isapprox(st.lnphi, reverse(rev.lnphi); rtol=1e-9)

    rho = st.rho_mol_m3
    tp = evaluate_pressure(T * (1 + delta), rho, x, m, sigma, epsilon, kij)
    tm = evaluate_pressure(T * (1 - delta), rho, x, m, sigma, epsilon, kij)
    sfd = -(tp.Ares_J_mol - tm.Ares_J_mol) / (2.0 * T * delta)
    @test isapprox(sfd, st.Sres_J_mol_K; rtol=1e-7, atol=1e-8)

    xp = x .+ [delta, -delta]
    xm = x .- [delta, -delta]
    ap = evaluate_pressure(T, rho, xp, m, sigma, epsilon, kij).Ares_J_mol
    am = evaluate_pressure(T, rho, xm, m, sigma, epsilon, kij).Ares_J_mol
    dfd = (ap - am) / (2.0 * delta * RTEST * T)
    @test isapprox(dfd, st.lnphi[1] - st.lnphi[2]; rtol=1e-7, atol=1e-8)
end

@testset "Titan liquid and vapor roots" begin
    x, m, sigma, epsilon, mass, kij = fixture(1, 2, 0.20, 0.03)
    vapor = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "vapor")
    liquid = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")
    stable = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "stable")
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    @test stable.Gres_J_mol <= min(vapor.Gres_J_mol, liquid.Gres_J_mol) + 1e-7
    for phase in (liquid, vapor)
        result = evaluate_pressure(90.0, phase.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test isapprox(result.P_Pa, 150000.0; rtol=1e-8)
    end
end

@testset "Binary bubble equilibrium" begin
    for fraction in (0.0, 0.20, 0.50, 0.80, 1.0)
        x, m, sigma, epsilon, mass, kij = fixture(1, 2, fraction, 0.03)
        T = 110.0
        bubble = bubble_point(T, x, m, sigma, epsilon, mass, kij)
        @test bubble.converged
        if bubble.converged
            y = bubble.y_vapor
            @test isapprox(sum(y), 1.0; atol=1e-12)
            @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
            @test bubble.P_Pa > 0.0
            liq = evaluate_state(T, bubble.P_Pa, x, m, sigma, epsilon,
                                 mass, kij, "liquid")
            vap = evaluate_state(T, bubble.P_Pa, y, m, sigma, epsilon,
                                 mass, kij, "vapor")
            @test isapprox(liq.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1e-8)
            @test isapprox(vap.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1e-8)
            @test isapprox(x .* exp.(liq.lnphi), y .* exp.(vap.lnphi);
                           rtol=1e-7, atol=1e-10)
        end
    end
end

@testset "Input validation" begin
    x, m, sigma, epsilon, mass, kij = fixture(1, 2, 0.2, 0.03)
    @test_throws ArgumentError evaluate_pressure(0.0, 100.0, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(100.0, -1.0, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_state(100.0, 0.0, x, m, sigma, epsilon,
                                               mass, kij, "vapor")
    @test_throws ArgumentError evaluate_state(100.0, 1e5, x, m, sigma, epsilon,
                                               mass, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(100.0, 100.0, [0.2, 0.7],
                                                  m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(100.0, 100.0, [-0.1, 1.1],
                                                  m, sigma, epsilon, kij)
    @test_throws DimensionMismatch evaluate_pressure(100.0, 100.0, x,
                                                      [1.0], sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(100.0, 100.0, x, m, sigma,
                                                  epsilon, [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_pressure(100.0, 100.0, x, m, sigma,
                                                  epsilon, [0.1 0.0; 0.0 0.0])
end