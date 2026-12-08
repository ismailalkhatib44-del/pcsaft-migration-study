using Test
using PCSAFT

const PARAMS = [
    (m = 1.2414, sigma = 3.2992, epsilon = 89.223, mass = 28.0134),
    (m = 1.0000, sigma = 3.7039, epsilon = 150.030, mass = 16.0425),
    (m = 2.0020, sigma = 3.6184, epsilon = 208.110, mass = 44.0956),
    (m = 3.0576, sigma = 3.7983, epsilon = 236.770, mass = 86.1754)
]

function parameters(ids)
    return ([PARAMS[i].m for i in ids],
            [PARAMS[i].sigma for i in ids],
            [PARAMS[i].epsilon for i in ids],
            [PARAMS[i].mass for i in ids])
end

# Supplied public rows: rho, Z, Ares, Hres, Sres(T,rho).
const EXPECTED = [
    404.64  0.9969   -7.9182    -68.22    -0.1768
    4062.73 0.9929   -50.5755   -608.18   -1.8113
    411.07  0.9813   -46.8815   -163.74   -0.2367
    4815.90 0.8376   -478.8895  -1693.05  -2.7223
    301.06  0.9441   -199.8159  -615.21   -0.5170
    5864.61 0.4847   -2836.5004 -8681.56  -9.5284
    243.31  0.9018   -462.6493  -1444.48  -0.9745
    4475.52 0.4903   -5208.2323 -17111.90 -17.4778
    822.09  0.9814   -47.8709   -216.35   -0.4103
    3561.67 0.9061   -269.2326  -1067.81  -1.8976
    3431.49 0.9405   -177.2957  -837.18   -1.7182
    3333.73 0.9680   -103.8937  -651.16   -1.5698
    596.37  0.9532   -169.1060  -580.44   -0.5830
    3259.66 0.6976   -1287.0971 -4100.81  -4.1349
    2751.76 0.8263   -706.2933  -2441.60  -2.6569
    2483.84 0.9155   -339.8320  -1374.14  -1.7414
    491.64  0.8926   -512.7661  -1676.75  -1.2304
    3525.82 0.4978   -3623.4371 -11748.81 -10.6481
    2820.63 0.6223   -2363.0848 -7785.79  -6.7525
    2363.49 0.7427   -1472.5881 -5068.77  -4.4211
]

@testset "Supplied public reference states" begin
    cases = NamedTuple[]
    for (id, T) in ((1, 298.15), (2, 298.15), (3, 423.15), (4, 548.15))
        for P in (1.0e6, 1.0e7)
            push!(cases, (ids = [id], T = T, P = P, x = [1.0], k = 0.0))
        end
    end
    for (ids, T, k) in (([1, 2], 298.15, 0.03),
                        ([2, 3], 423.15, 0.0),
                        ([3, 4], 548.15, 0.0))
        for (P, x1) in ((2.0e6, 0.5), (8.0e6, 0.25),
                        (8.0e6, 0.5), (8.0e6, 0.75))
            push!(cases, (ids = ids, T = T, P = P, x = [x1, 1.0 - x1], k = k))
        end
    end
    for (row, case) in enumerate(cases)
        m, s, e, M = parameters(case.ids)
        kij = length(m) == 1 ? zeros(1, 1) : [0.0 case.k; case.k 0.0]
        state = evaluate_state(case.T, case.P, case.x, m, s, e, M, kij, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, EXPECTED[row, 1]; rtol = 3.0e-3)
        @test isapprox(state.Z, EXPECTED[row, 2]; rtol = 3.0e-3, atol = 6.0e-5)
        @test isapprox(state.Ares_J_mol, EXPECTED[row, 3]; rtol = 5.0e-3, atol = 0.03)
        @test isapprox(state.Hres_J_mol, EXPECTED[row, 4]; rtol = 5.0e-3, atol = 0.1)
        @test isapprox(state.Sres_J_mol_K, EXPECTED[row, 5]; rtol = 8.0e-3, atol = 0.004)
        pressure = evaluate_pressure(case.T, state.rho_mol_m3, case.x, m, s, e, kij)
        @test pressure.converged
        @test isapprox(pressure.P_Pa, case.P; rtol = 1.0e-8)
        @test isapprox(state.Hres_J_mol - case.T * state.Sres_PT_J_mol_K,
                       state.Gres_J_mol; atol = 2.0e-8)
        @test isapprox(sum(case.x .* state.lnphi) * R * case.T,
                       state.Gres_J_mol; atol = 2.0e-8)
    end
end

@testset "Limits, derivatives, permutations, validation" begin
    m, s, e, M = parameters([2, 3])
    x = [0.4, 0.6]
    kij = [0.0 0.017; 0.017 0.0]
    T = 330.0
    rho = 1800.0

    zero_state = evaluate_pressure(T, 0.0, x, m, s, e, kij)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    dilute = evaluate_pressure(T, 1.0e-7, x, m, s, e, kij)
    @test abs(dilute.Z - 1.0) < 1.0e-8

    fixed = evaluate_pressure(T, rho, x, m, s, e, kij)
    dr = rho * 1.0e-4
    ap = evaluate_pressure(T, rho + dr, x, m, s, e, kij).Ares_J_mol / (R * T)
    am = evaluate_pressure(T, rho - dr, x, m, s, e, kij).Ares_J_mol / (R * T)
    @test isapprox(fixed.Z, 1.0 + rho * (ap - am) / (2.0 * dr);
                   rtol = 2.0e-7, atol = 2.0e-8)

    state = evaluate_state(T, fixed.P_Pa, x, m, s, e, M, kij, "vapor")
    @test state.converged
    rt = state.rho_mol_m3
    dt = T * 1.0e-4
    aplus = evaluate_pressure(T + dt, rt, x, m, s, e, kij).Ares_J_mol / (R * (T + dt))
    aminus = evaluate_pressure(T - dt, rt, x, m, s, e, kij).Ares_J_mol / (R * (T - dt))
    aT = (aplus - aminus) / (2.0 * dt)
    @test isapprox(state.Hres_J_mol, R * T * (-T * aT + state.Z - 1.0);
                   rtol = 2.0e-7, atol = 1.0e-5)

    # Chemical potentials independently differentiated with particle amounts
    # at fixed physical volume, rather than with normalized mole fractions.
    V = 1.0 / rt
    function total_reduced_A(amounts)
        nt = sum(amounts)
        result = evaluate_pressure(T, nt / V, amounts ./ nt, m, s, e, kij)
        return nt * result.Ares_J_mol / (R * T)
    end
    for i in 1:2
        dh = 1.0e-5
        np, nm = copy(x), copy(x)
        np[i] += dh
        nm[i] -= dh
        numerical_mu = (total_reduced_A(np) - total_reduced_A(nm)) / (2.0 * dh)
        @test isapprox(numerical_mu, state.lnphi[i] + log(state.Z);
                       rtol = 1.0e-7, atol = 2.0e-8)
    end

    rev = evaluate_state(T, fixed.P_Pa, reverse(x), reverse(m), reverse(s),
                         reverse(e), reverse(M), kij, "vapor")
    @test isapprox(rev.rho_mol_m3, state.rho_mol_m3; rtol = 1.0e-10)
    @test isapprox(rev.lnphi, reverse(state.lnphi); rtol = 1.0e-9, atol = 1.0e-10)

    @test_throws ArgumentError evaluate_pressure(0.0, rho, x, m, s, e, kij)
    @test_throws ArgumentError evaluate_pressure(T, -1.0, x, m, s, e, kij)
    @test_throws ArgumentError evaluate_pressure(T, rho, [0.2, 0.2], m, s, e, kij)
    @test_throws ArgumentError evaluate_pressure(T, rho, [-0.1, 1.1], m, s, e, kij)
    @test_throws ArgumentError evaluate_pressure(T, rho, x, m, s, e, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(T, 0.0, x, m, s, e, M, kij, "stable")
    @test_throws ArgumentError evaluate_state(T, 1.0e5, x, m, s, e, M, kij, "unknown")
end

@testset "Pure saturation and binary bubble fugacity equality" begin
    m, s, e, M = parameters([2])
    kij = zeros(1, 1)
    bp = bubble_point(150.0, [1.0], m, s, e, M, kij)
    @test bp.converged
    if bp.converged
        @test 5.0e5 < bp.P_Pa < 2.0e6
        @test bp.rho_liquid_mol_m3 > bp.rho_vapor_mol_m3
        l = evaluate_state(150.0, bp.P_Pa, [1.0], m, s, e, M, kij, "liquid")
        v = evaluate_state(150.0, bp.P_Pa, [1.0], m, s, e, M, kij, "vapor")
        @test abs(l.lnphi[1] - v.lnphi[1]) < 2.0e-7
    end

    m, s, e, M = parameters([2, 3])
    x = [0.35, 0.65]
    kij = zeros(2, 2)
    bp = bubble_point(200.0, x, m, s, e, M, kij)
    @test bp.converged
    if bp.converged
        @test isapprox(sum(bp.y_vapor), 1.0; atol = 2.0e-15)
        @test all(v -> 0.0 < v < 1.0, bp.y_vapor)
        l = evaluate_state(200.0, bp.P_Pa, x, m, s, e, M, kij, "liquid")
        v = evaluate_state(200.0, bp.P_Pa, bp.y_vapor, m, s, e, M, kij, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                           log.(bp.y_vapor) .- v.lnphi)) < 2.0e-7
        @test isapprox(l.rho_mol_m3, bp.rho_liquid_mol_m3; rtol = 1.0e-8)
        @test isapprox(v.rho_mol_m3, bp.rho_vapor_mol_m3; rtol = 1.0e-8)
    end
end