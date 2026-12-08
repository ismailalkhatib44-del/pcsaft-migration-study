using Test
using PCSAFT

const PARAMS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
]

function parameters(ids, interaction=0.0)
    m = [PARAMS[i].m for i in ids]
    s = [PARAMS[i].sigma for i in ids]
    e = [PARAMS[i].epsilon for i in ids]
    mass = [PARAMS[i].mass for i in ids]
    k = zeros(length(ids), length(ids))
    if length(ids) == 2
        k[1, 2] = k[2, 1] = interaction
    end
    return m, s, e, mass, k
end

# Public rows: T, P, first component, second component (0 means pure),
# x1, kij, rho, Ares, Hres, Sres(T,rho).
const PUBLIC = [
    (298.15, 1e6, 1, 0, 1.00, 0.00, 404.64, -7.9182, -68.22, -0.1768),
    (298.15, 1e7, 1, 0, 1.00, 0.00, 4062.73, -50.5755, -608.18, -1.8113),
    (298.15, 1e6, 2, 0, 1.00, 0.00, 411.07, -46.8815, -163.74, -0.2367),
    (298.15, 1e7, 2, 0, 1.00, 0.00, 4815.90, -478.8895, -1693.05, -2.7223),
    (423.15, 1e6, 3, 0, 1.00, 0.00, 301.06, -199.8159, -615.21, -0.5170),
    (423.15, 1e7, 3, 0, 1.00, 0.00, 5864.61, -2836.5004, -8681.56, -9.5284),
    (548.15, 1e6, 4, 0, 1.00, 0.00, 243.31, -462.6493, -1444.48, -0.9745),
    (548.15, 1e7, 4, 0, 1.00, 0.00, 4475.52, -5208.2323, -17111.90, -17.4778),
    (298.15, 2e6, 1, 2, 0.50, 0.03, 822.09, -47.8709, -216.35, -0.4103),
    (298.15, 8e6, 1, 2, 0.25, 0.03, 3561.67, -269.2326, -1067.81, -1.8976),
    (298.15, 8e6, 1, 2, 0.50, 0.03, 3431.49, -177.2957, -837.18, -1.7182),
    (298.15, 8e6, 1, 2, 0.75, 0.03, 3333.73, -103.8937, -651.16, -1.5698),
    (423.15, 2e6, 2, 3, 0.50, 0.00, 596.37, -169.1060, -580.44, -0.5830),
    (423.15, 8e6, 2, 3, 0.25, 0.00, 3259.66, -1287.0971, -4100.81, -4.1349),
    (423.15, 8e6, 2, 3, 0.50, 0.00, 2751.76, -706.2933, -2441.60, -2.6569),
    (423.15, 8e6, 2, 3, 0.75, 0.00, 2483.84, -339.8320, -1374.14, -1.7414),
    (548.15, 2e6, 3, 4, 0.50, 0.00, 491.64, -512.7661, -1676.75, -1.2304),
    (548.15, 8e6, 3, 4, 0.25, 0.00, 3525.82, -3623.4371, -11748.81, -10.6481),
    (548.15, 8e6, 3, 4, 0.50, 0.00, 2820.63, -2363.0848, -7785.79, -6.7525),
    (548.15, 8e6, 3, 4, 0.75, 0.00, 2363.49, -1472.5881, -5068.77, -4.4211)
]

@testset "Public reference states" begin
    for row in PUBLIC
        T, P, i, j, x1, kij, rho, A, H, S = row
        ids = j == 0 ? [i] : [i, j]
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        m, s, e, mass, k = parameters(ids, kij)
        state = evaluate_state(T, P, x, m, s, e, mass, k, "stable")
        @test state.converged
        if state.converged
            # Reference densities and entropy are displayed with limited precision.
            @test isapprox(state.rho_mol_m3, rho; rtol=2e-3, atol=0.03)
            @test isapprox(state.Ares_J_mol, A; rtol=3e-3, atol=0.05)
            @test isapprox(state.Hres_J_mol, H; rtol=3e-3, atol=0.1)
            @test isapprox(state.Sres_J_mol_K, S; rtol=5e-3, atol=0.002)
            fixed = evaluate_pressure(T, state.rho_mol_m3, x, m, s, e, k)
            @test fixed.converged
            @test isapprox(fixed.P_Pa, P; rtol=2e-7)
            @test isapprox(fixed.Z, state.Z; rtol=1e-10, atol=1e-11)
            @test isapprox(state.Hres_J_mol,
                           state.Ares_J_mol + T * state.Sres_J_mol_K +
                           R * T * (state.Z - 1); rtol=1e-11, atol=1e-8)
            @test isapprox(state.Gres_J_mol,
                           state.Hres_J_mol - T * state.Sres_TP_J_mol_K;
                           rtol=1e-11, atol=1e-8)
            @test isapprox(sum(x .* state.lnphi),
                           state.Gres_J_mol / (R * T); atol=1e-10)
        end
    end
end

@testset "Helmholtz derivatives and permutation" begin
    m, s, e, mass, k = parameters([2, 3], 0.017)
    T, rho, x = 350.0, 2200.0, [0.37, 0.63]
    f = evaluate_pressure(T, rho, x, m, s, e, k)
    h = rho * 1e-5
    ap = evaluate_pressure(T, rho + h, x, m, s, e, k).Ares_J_mol
    am = evaluate_pressure(T, rho - h, x, m, s, e, k).Ares_J_mol
    @test isapprox(f.Z, 1 + rho * (ap - am) / (2h * R * T);
                   rtol=1e-7, atol=1e-8)
    reversed = evaluate_pressure(T, rho, reverse(x), reverse(m), reverse(s),
                                 reverse(e), k[end:-1:1, end:-1:1])
    @test isapprox(f.P_Pa, reversed.P_Pa; rtol=1e-12)
    @test isapprox(f.Ares_J_mol, reversed.Ares_J_mol; rtol=1e-12)

    state = evaluate_state(T, 3e6, x, m, s, e, mass, k, "stable")
    @test state.converged
    if state.converged
        dt = 0.002
        aplus = evaluate_pressure(T + dt, state.rho_mol_m3, x, m, s, e, k).Ares_J_mol
        aminus = evaluate_pressure(T - dt, state.rho_mol_m3, x, m, s, e, k).Ares_J_mol
        @test isapprox(-(aplus - aminus) / (2dt), state.Sres_J_mol_K;
                       rtol=1e-6, atol=1e-6)
    end
end

@testset "Limits and validation" begin
    m, s, e, mass, k = parameters([2])
    zero_density = evaluate_pressure(300.0, 0.0, [1.0], m, s, e, k)
    @test zero_density.converged
    @test zero_density.P_Pa == 0.0
    @test zero_density.Z == 1.0
    @test zero_density.Ares_J_mol == 0.0

    dilute = evaluate_state(300.0, 1.0, [1.0], m, s, e, mass, k, "vapor")
    @test dilute.converged
    @test abs(dilute.Z - 1) < 1e-6
    @test abs(dilute.lnphi[1]) < 1e-6

    @test_throws ArgumentError evaluate_pressure(-1.0, 10.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, s, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.5], m, s, e, k)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, s, e, mass, k, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], m, s, e, mass, k, "bad")

    m2, s2, e2, mass2, k2 = parameters([2, 3])
    endpoint = evaluate_pressure(300.0, 1000.0, [1.0, 0.0], m2, s2, e2, k2)
    pure = evaluate_pressure(300.0, 1000.0, [1.0], m, s, e, k)
    @test isapprox(endpoint.Z, pure.Z; atol=1e-12)
    @test isapprox(endpoint.Ares_J_mol, pure.Ares_J_mol; atol=1e-10)
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.5, 0.5],
                                                 m2, s2, e2, [0.0 0.1; 0.0 0.0])
end

@testset "Bubble point equilibrium and pure endpoint" begin
    m, s, e, mass, k = parameters([3, 4])
    T, x = 330.0, [0.5, 0.5]
    b = bubble_point(T, x, m, s, e, mass, k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        L = evaluate_state(T, b.P_Pa, x, m, s, e, mass, k, "liquid")
        V = evaluate_state(T, b.P_Pa, b.y_vapor, m, s, e, mass, k, "vapor")
        @test L.converged && V.converged
        if L.converged && V.converged
            @test maximum(abs.(log.(x) + L.lnphi -
                               log.(b.y_vapor) - V.lnphi)) < 2e-6
        end
    end

    m, s, e, mass, k = parameters([2, 3])
    endpoint = bubble_point(150.0, [1.0, 0.0], m, s, e, mass, k)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        L = evaluate_state(150.0, endpoint.P_Pa, [1.0, 0.0], m, s, e, mass, k, "liquid")
        V = evaluate_state(150.0, endpoint.P_Pa, [1.0, 0.0], m, s, e, mass, k, "vapor")
        @test L.converged && V.converged
        if L.converged && V.converged
            @test abs(L.lnphi[1] - V.lnphi[1]) < 2e-6
        end
    end
end