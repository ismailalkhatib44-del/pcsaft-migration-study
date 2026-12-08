using Test
using PCSAFT

const COMPONENTS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
]

function parameters(ids; interaction=0.0)
    c = COMPONENTS[ids]
    n = length(ids)
    k = zeros(n, n)
    if n == 2
        k[1, 2] = interaction
        k[2, 1] = interaction
    end
    return ([v.m for v in c], [v.sigma for v in c],
            [v.epsilon for v in c], [v.mass for v in c], k)
end

@testset "Input validation and ideal limit" begin
    m, s, e, mw, k = parameters([2])
    @test_throws ArgumentError evaluate_state(0.0, 1e5, [1.0], m, s, e, mw, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, -1.0, [1.0], m, s, e, mw, k, "stable")
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.7], m, s, e, k)
    @test_throws DimensionMismatch evaluate_pressure(300.0, 1.0, [0.5, 0.5], m, s, e, k)
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], m, s, e, mw, k, "unknown")
    z = evaluate_pressure(300.0, 0.0, [1.0], m, s, e, k)
    @test z.converged
    @test z.P_Pa == 0.0
    @test z.Z == 1.0
    @test z.Ares_J_mol == 0.0
    dilute = evaluate_pressure(300.0, 1e-8, [1.0], m, s, e, k)
    @test isapprox(dilute.Z, 1.0; atol=1e-10)

    m, s, e, mw, k = parameters([1, 2])
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.5],
                                                 m, s, e, [0.0 0.1; 0.0 0.0])
end

# Rounded public values are validation data only. The implementation
# contains no component names, case identifiers, or reference-state lookup.
const PUBLIC_ROWS = [
    ([1], 298.15, 1e6, 1.00, 0.000, 404.64, -7.9182, -68.22, -0.1768),
    ([1], 298.15, 1e7, 1.00, 0.000, 4062.73, -50.5755, -608.18, -1.8113),
    ([2], 298.15, 1e6, 1.00, 0.000, 411.07, -46.8815, -163.74, -0.2367),
    ([2], 298.15, 1e7, 1.00, 0.000, 4815.90, -478.8895, -1693.05, -2.7223),
    ([3], 423.15, 1e6, 1.00, 0.000, 301.06, -199.8159, -615.21, -0.5170),
    ([3], 423.15, 1e7, 1.00, 0.000, 5864.61, -2836.5004, -8681.56, -9.5284),
    ([4], 548.15, 1e6, 1.00, 0.000, 243.31, -462.6493, -1444.48, -0.9745),
    ([4], 548.15, 1e7, 1.00, 0.000, 4475.52, -5208.2323, -17111.90, -17.4778),
    ([1, 2], 298.15, 2e6, 0.50, 0.030, 822.09, -47.8709, -216.35, -0.4103),
    ([1, 2], 298.15, 8e6, 0.25, 0.030, 3561.67, -269.2326, -1067.81, -1.8976),
    ([1, 2], 298.15, 8e6, 0.50, 0.030, 3431.49, -177.2957, -837.18, -1.7182),
    ([1, 2], 298.15, 8e6, 0.75, 0.030, 3333.73, -103.8937, -651.16, -1.5698),
    ([2, 3], 423.15, 2e6, 0.50, 0.000, 596.37, -169.1060, -580.44, -0.5830),
    ([2, 3], 423.15, 8e6, 0.25, 0.000, 3259.66, -1287.0971, -4100.81, -4.1349),
    ([2, 3], 423.15, 8e6, 0.50, 0.000, 2751.76, -706.2933, -2441.60, -2.6569),
    ([2, 3], 423.15, 8e6, 0.75, 0.000, 2483.84, -339.8320, -1374.14, -1.7414),
    ([3, 4], 548.15, 2e6, 0.50, 0.000, 491.64, -512.7661, -1676.75, -1.2304),
    ([3, 4], 548.15, 8e6, 0.25, 0.000, 3525.82, -3623.4371, -11748.81, -10.6481),
    ([3, 4], 548.15, 8e6, 0.50, 0.000, 2820.63, -2363.0848, -7785.79, -6.7525),
    ([3, 4], 548.15, 8e6, 0.75, 0.000, 2363.49, -1472.5881, -5068.77, -4.4211)
]

@testset "Public density, Helmholtz energy, enthalpy, and entropy" begin
    for (ids, T, P, x1, kij, rho, ar, hr, sr) in PUBLIC_ROWS
        m, s, e, mw, k = parameters(ids; interaction=kij)
        x = length(ids) == 1 ? [1.0] : [x1, 1.0 - x1]
        state = evaluate_state(T, P, x, m, s, e, mw, k, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=1e-3, atol=0.02)
        @test isapprox(state.Ares_J_mol, ar; rtol=3e-3, atol=0.03)
        @test isapprox(state.Hres_J_mol, hr; rtol=3e-3, atol=0.1)
        @test abs(state.Sres_J_mol_K - sr) <= 0.005 + 0.005 * abs(sr)
        fixed = evaluate_pressure(T, state.rho_mol_m3, x, m, s, e, k)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=3e-8)
        @test isapprox(state.Hres_J_mol,
                       state.Ares_J_mol + T * state.Sres_J_mol_K +
                       R * T * (state.Z - 1.0);
                       rtol=1e-11, atol=1e-9)
        @test isapprox(state.Sres_TP_J_mol_K,
                       state.Sres_J_mol_K + R * log(state.Z);
                       rtol=1e-11, atol=1e-12)
        @test isapprox(state.Gres_J_mol,
                       state.Hres_J_mol - T * state.Sres_TP_J_mol_K;
                       rtol=1e-11, atol=1e-9)
        @test isapprox(state.Gres_J_mol, R * T * sum(x .* state.lnphi);
                       rtol=1e-11, atol=1e-9)
    end
end

@testset "Independent thermodynamic derivatives and permutation" begin
    m, s, e, mw, k = parameters([1, 2]; interaction=0.03)
    T, P, x = 298.15, 8e6, [0.25, 0.75]
    state = evaluate_state(T, P, x, m, s, e, mw, k, "stable")
    rho = state.rho_mol_m3
    dr = rho * 1e-5
    ap = evaluate_pressure(T, rho + dr, x, m, s, e, k).Ares_J_mol / (R * T)
    am = evaluate_pressure(T, rho - dr, x, m, s, e, k).Ares_J_mol / (R * T)
    @test isapprox(state.Z, 1.0 + rho * (ap - am) / (2dr); rtol=2e-7)

    dt = T * 1e-5
    Ap = evaluate_pressure(T + dt, rho, x, m, s, e, k).Ares_J_mol
    Am = evaluate_pressure(T - dt, rho, x, m, s, e, k).Ares_J_mol
    ap = Ap / (R * (T + dt))
    am = Am / (R * (T - dt))
    href = R * T * (state.Z - 1.0 - T * (ap - am) / (2dt))
    @test isapprox(state.Hres_J_mol, href; rtol=2e-7)
    # Differentiate dimensional Helmholtz energy independently at fixed rho.
    sref = -(Ap - Am) / (2dt)
    @test isapprox(state.Sres_J_mol_K, sref; rtol=2e-7, atol=1e-9)

    perm = [2, 1]
    reverse_state = evaluate_state(T, P, x[perm], m[perm], s[perm],
                                   e[perm], mw[perm], k[perm, perm], "stable")
    @test reverse_state.converged
    @test isapprox(state.rho_mol_m3, reverse_state.rho_mol_m3; rtol=1e-10)
    @test isapprox(state.lnphi[perm], reverse_state.lnphi; rtol=1e-9, atol=1e-11)
    @test isapprox(state.Sres_J_mol_K, reverse_state.Sres_J_mol_K;
                   rtol=1e-9, atol=1e-11)
end

@testset "Bubble equilibrium and pure endpoint" begin
    m, s, e, mw, k = parameters([3, 4])
    x = [0.4, 0.6]
    b = bubble_point(300.0, x, m, s, e, mw, k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        L = evaluate_state(300.0, b.P_Pa, x, m, s, e, mw, k, "liquid")
        V = evaluate_state(300.0, b.P_Pa, b.y_vapor, m, s, e, mw, k, "vapor")
        @test L.converged && V.converged
        residual = log.(x) .+ L.lnphi .- log.(b.y_vapor) .- V.lnphi
        @test maximum(abs, residual) < 2e-5
    end

    m, s, e, mw, k = parameters([2, 3])
    pure = bubble_point(150.0, [1.0, 0.0], m, s, e, mw, k)
    @test pure.converged
    if pure.converged
        @test pure.y_vapor == [1.0, 0.0]
        L = evaluate_state(150.0, pure.P_Pa, [1.0, 0.0], m, s, e, mw, k, "liquid")
        V = evaluate_state(150.0, pure.P_Pa, [1.0, 0.0], m, s, e, mw, k, "vapor")
        @test L.converged && V.converged
        @test abs(L.lnphi[1] - V.lnphi[1]) < 2e-6
    end
end