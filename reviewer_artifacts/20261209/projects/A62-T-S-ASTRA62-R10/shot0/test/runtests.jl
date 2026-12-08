using Test
using TitanPCSAFT

const RG = 8.31446261815324
const NITROGEN = (1.2414, 3.2992, 89.223, 28.0134)
const METHANE = (1.0000, 3.7039, 150.030, 16.0425)
const PROPANE = (2.0020, 3.6184, 208.110, 44.0956)
const HEXANE = (3.0576, 3.7983, 236.770, 86.1754)

function parameters(components, interaction)
    n = length(components)
    m = [c[1] for c in components]
    sigma = [c[2] for c in components]
    epsilon = [c[3] for c in components]
    mass = [c[4] for c in components]
    k = zeros(n, n)
    if n == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    return m, sigma, epsilon, mass, k
end

# Public regression data are used exclusively by these tests.
# Each row contains T, pressure in bar, first mole fraction,
# molar density, Z, residual A, residual H and residual S(T,V).
const PUBLIC_GROUPS = (
    ((NITROGEN,), 0.0, (
        (298.15, 10.0, 1.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
        (298.15, 100.0, 1.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113)
    )),
    ((METHANE,), 0.0, (
        (298.15, 10.0, 1.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
        (298.15, 100.0, 1.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223)
    )),
    ((PROPANE,), 0.0, (
        (423.15, 10.0, 1.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
        (423.15, 100.0, 1.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284)
    )),
    ((HEXANE,), 0.0, (
        (548.15, 10.0, 1.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
        (548.15, 100.0, 1.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778)
    )),
    ((NITROGEN, METHANE), 0.030, (
        (298.15, 20.0, 0.50, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
        (298.15, 80.0, 0.25, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
        (298.15, 80.0, 0.50, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
        (298.15, 80.0, 0.75, 3333.73, 0.9680, -103.8937, -651.16, -1.5698)
    )),
    ((METHANE, PROPANE), 0.0, (
        (423.15, 20.0, 0.50, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
        (423.15, 80.0, 0.25, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
        (423.15, 80.0, 0.50, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
        (423.15, 80.0, 0.75, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414)
    )),
    ((PROPANE, HEXANE), 0.0, (
        (548.15, 20.0, 0.50, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
        (548.15, 80.0, 0.25, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
        (548.15, 80.0, 0.50, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
        (548.15, 80.0, 0.75, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
    ))
)

@testset "Public homogeneous states" begin
    for (components, interaction, rows) in PUBLIC_GROUPS
        m, sigma, epsilon, mass, k = parameters(components, interaction)
        for (T, bar, x1, rho, Z, A, H, S) in rows
            x = length(components) == 1 ? [1.0] : [x1, 1.0 - x1]
            P = bar * 1.0e5
            state = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
            @test state.converged
            @test isapprox(state.rho_mol_m3, rho; atol=0.02, rtol=5.0e-5)
            @test isapprox(state.Z, Z; atol=1.0e-4, rtol=5.0e-5)
            @test isapprox(state.Ares_J_mol, A; atol=0.02, rtol=2.0e-4)
            @test isapprox(state.Hres_J_mol, H; atol=0.05, rtol=2.0e-4)
            @test isapprox(state.Sres_J_mol_K, S; atol=2.0e-4, rtol=3.0e-4)
            @test length(state.lnphi) == length(x)
            @test all(isfinite, state.lnphi)
            @test isapprox(state.rho_kg_m3,
                           state.rho_mol_m3 * sum(x .* mass) / 1000;
                           rtol=1.0e-13)

            forward = evaluate_pressure(T, state.rho_mol_m3, x, m,
                                        sigma, epsilon, k)
            @test forward.converged
            @test isapprox(forward.P_Pa, P; rtol=1.0e-10)
            @test isapprox(forward.Ares_J_mol, state.Ares_J_mol; rtol=1.0e-12)
            @test isapprox(state.Hres_J_mol - T * state.Sres_J_mol_K,
                           state.Ares_J_mol + RG * T * (state.Z - 1.0);
                           atol=1.0e-9)
            @test isapprox(sum(x .* state.lnphi),
                           state.Ares_J_mol / (RG * T) + state.Z - 1.0 -
                           log(state.Z); atol=1.0e-11)
        end
    end
end

@testset "Thermodynamic derivatives and parameter order" begin
    m, sigma, epsilon, mass, k = parameters((NITROGEN, METHANE), 0.030)
    T, P = 215.0, 4.0e6
    x = [0.37, 0.63]
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
    rho = s.rho_mol_m3
    delta = 1.0e-5

    afun(t, r, z) = evaluate_pressure(t, r, z, m, sigma, epsilon, k).Ares_J_mol
    ar = (afun(T, rho * (1.0 + delta), x) -
          afun(T, rho * (1.0 - delta), x)) / (2.0 * delta * RG * T)
    @test isapprox(ar, s.Z - 1.0; atol=1.0e-8, rtol=1.0e-7)

    at = (afun(T * (1.0 + delta), rho, x) -
          afun(T * (1.0 - delta), rho, x)) / (2.0 * delta * T)
    @test isapprox(-at, s.Sres_J_mol_K; atol=1.0e-7, rtol=1.0e-7)

    xp = x .+ [delta, -delta]
    xm = x .+ [-delta, delta]
    ax = (afun(T, rho, xp) - afun(T, rho, xm)) / (2.0 * delta * RG * T)
    @test isapprox(ax, s.lnphi[1] - s.lnphi[2]; atol=1.0e-8)

    order = [2, 1]
    rev = evaluate_state(T, P, x[order], m[order], sigma[order],
                         epsilon[order], mass[order], k[order, order], "stable")
    @test isapprox(rev.rho_mol_m3, rho; rtol=1.0e-12)
    @test isapprox(rev.lnphi, s.lnphi[order]; atol=1.0e-11)
    @test isapprox(rev.Hres_J_mol, s.Hres_J_mol; rtol=1.0e-11)
end

@testset "Titan density branches" begin
    m, sigma, epsilon, mass, k = parameters((NITROGEN, METHANE), 0.030)
    x = [0.20, 0.80]
    T, P = 90.0, 150000.0
    l = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "liquid")
    v = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "vapor")
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
    @test l.rho_mol_m3 > v.rho_mol_m3
    @test l.Z < v.Z
    @test isapprox(sum(x .* s.lnphi),
                   min(sum(x .* l.lnphi), sum(x .* v.lnphi)); atol=1.0e-9)
    for state in (l, v)
        p = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, k)
        @test isapprox(p.P_Pa, P; rtol=1.0e-8)
    end
end

@testset "Bubble equilibrium" begin
    for (components, interaction, T, x) in (
        ((NITROGEN, METHANE), 0.030, 110.0, [0.20, 0.80]),
        ((PROPANE, HEXANE), 0.0, 300.0, [0.45, 0.55]),
        ((NITROGEN, METHANE), 0.030, 110.0, [0.0, 1.0])
    )
        m, sigma, epsilon, mass, k = parameters(components, interaction)
        b = bubble_point(T, x, m, sigma, epsilon, mass, k)
        @test b.converged
        @test b.P_Pa > 0.0
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
        @test isapprox(sum(b.y_vapor), 1.0; atol=1.0e-14)
        @test all(y -> 0.0 <= y <= 1.0, b.y_vapor)
        l = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, k, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon, mass, k, "vapor")
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1.0e-8)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1.0e-8)
        @test isapprox(x .* exp.(l.lnphi), b.y_vapor .* exp.(v.lnphi);
                       rtol=1.0e-7, atol=1.0e-10)
    end
end

@testset "Input validation and dilute limit" begin
    m, sigma, epsilon, mass, k = parameters((METHANE,), 0.0)
    x = [1.0]
    p = evaluate_pressure(300.0, 1.0e-7, x, m, sigma, epsilon, k)
    @test isapprox(p.Z, 1.0; atol=1.0e-9)
    @test abs(p.Ares_J_mol) < 1.0e-5
    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, x, m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.7], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_state(300.0, -1.0, x, m, sigma, epsilon,
                                              mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, x, m, sigma, epsilon,
                                              mass, k, "unknown")
    @test_throws DimensionMismatch evaluate_pressure(300.0, 1.0, x, [1.0, 2.0],
                                                     sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, m, sigma,
                                                 epsilon, ones(1, 1))
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.5],
                                                 [1.0, 1.0], [3.0, 3.0],
                                                 [100.0, 120.0], [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError bubble_point(110.0, x, m, sigma, epsilon, mass, k)
end