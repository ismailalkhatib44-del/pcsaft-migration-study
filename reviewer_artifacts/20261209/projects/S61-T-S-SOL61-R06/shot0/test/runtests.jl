using Test
using TitanPCSAFT

const COMPONENTS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
]

function parameters(indices, interaction=0.0)
    cs = COMPONENTS[indices]
    n = length(cs)
    kij = zeros(n, n)
    if n == 2
        kij[1, 2] = kij[2, 1] = interaction
    end
    return ([c.m for c in cs], [c.sigma for c in cs],
            [c.epsilon for c in cs], [c.mass for c in cs], kij)
end

# Public values are validation data only; production code never reads them.
# Columns: molar density, Z, residual A, residual H, residual S(T,rho).
const EXPECTED = [
    404.64  0.9969    -7.9182     -68.22    -0.1768
    4062.73 0.9929   -50.5755    -608.18    -1.8113
    411.07  0.9813   -46.8815    -163.74    -0.2367
    4815.90 0.8376  -478.8895   -1693.05    -2.7223
    301.06  0.9441  -199.8159    -615.21    -0.5170
    5864.61 0.4847 -2836.5004   -8681.56    -9.5284
    243.31  0.9018  -462.6493   -1444.48    -0.9745
    4475.52 0.4903 -5208.2323  -17111.90   -17.4778
    822.09  0.9814   -47.8709    -216.35    -0.4103
    3561.67 0.9061  -269.2326   -1067.81    -1.8976
    3431.49 0.9405  -177.2957    -837.18    -1.7182
    3333.73 0.9680  -103.8937    -651.16    -1.5698
    596.37  0.9532  -169.1060    -580.44    -0.5830
    3259.66 0.6976 -1287.0971   -4100.81    -4.1349
    2751.76 0.8263  -706.2933   -2441.60    -2.6569
    2483.84 0.9155  -339.8320   -1374.14    -1.7414
    491.64  0.8926  -512.7661   -1676.75    -1.2304
    3525.82 0.4978 -3623.4371  -11748.81   -10.6481
    2820.63 0.6223 -2363.0848   -7785.79    -6.7525
    2363.49 0.7427 -1472.5881   -5068.77    -4.4211
]

@testset "Supplied public states" begin
    for row in 1:20
        if row <= 8
            component = (row + 1) ÷ 2
            m, sig, e, mass, k = parameters([component])
            T = (25.0, 25.0, 150.0, 275.0)[component] + 273.15
            P = isodd(row) ? 1.0e6 : 1.0e7
            x = [1.0]
        else
            group = (row - 9) ÷ 4 + 1
            position = (row - 9) % 4 + 1
            indices = ([1, 2], [2, 3], [3, 4])[group]
            interaction = group == 1 ? 0.03 : 0.0
            m, sig, e, mass, k = parameters(indices, interaction)
            T = (25.0, 150.0, 275.0)[group] + 273.15
            P = position == 1 ? 2.0e6 : 8.0e6
            x1 = (0.50, 0.25, 0.50, 0.75)[position]
            x = [x1, 1.0 - x1]
        end
        state = evaluate_state(T, P, x, m, sig, e, mass, k, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, EXPECTED[row, 1]; rtol=3e-4, atol=0.03)
        @test isapprox(state.Z, EXPECTED[row, 2]; atol=8e-5)
        @test isapprox(state.Ares_J_mol, EXPECTED[row, 3]; rtol=5e-4, atol=0.15)
        @test isapprox(state.Hres_J_mol, EXPECTED[row, 4]; rtol=5e-4, atol=0.2)
        @test isapprox(state.Sres_J_mol_K, EXPECTED[row, 5]; rtol=2e-3, atol=0.004)
        fixed = evaluate_pressure(T, state.rho_mol_m3, x, m, sig, e, k)
        @test isapprox(fixed.P_Pa, P; rtol=1e-8)
        @test isapprox(state.Hres_J_mol,
                       state.Ares_J_mol + T * state.Sres_J_mol_K +
                       R * T * (state.Z - 1.0); rtol=1e-12, atol=1e-9)
        @test isapprox(state.Gres_J_mol,
                       state.Hres_J_mol - T * state.Sres_PT_J_mol_K;
                       rtol=1e-12, atol=1e-9)
        @test isapprox(sum(x .* state.lnphi) * R * T,
                       state.Gres_J_mol; rtol=1e-11, atol=1e-8)
    end
end

@testset "Vacuum and input validation" begin
    m, sig, e, mass, k = parameters([2])
    vacuum = evaluate_pressure(300.0, 0.0, [1.0], m, sig, e, k)
    @test vacuum.P_Pa == 0.0
    @test vacuum.Z == 1.0
    @test vacuum.Ares_J_mol == 0.0
    dilute = evaluate_pressure(300.0, 1e-6, [1.0], m, sig, e, k)
    @test isapprox(dilute.Z, 1.0; atol=1e-9)
    @test_throws DomainError evaluate_pressure(0.0, 10.0, [1.0], m, sig, e, k)
    @test_throws DomainError evaluate_pressure(300.0, -1.0, [1.0], m, sig, e, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.5], m, sig, e, k)
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], m, sig, e,
                                              mass, k, "unknown")
    @test_throws DomainError evaluate_state(300.0, 0.0, [1.0], m, sig, e,
                                            mass, k, "stable")
    m, sig, e, mass, k = parameters([1, 2], 0.03)
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [0.5, 0.5],
                                                  m, sig, e, [0.0 0.03; 0.0 0.0])
    @test_throws ArgumentError evaluate_pressure(300.0, 10.0, [-0.1, 1.1],
                                                  m, sig, e, k)
end

@testset "Derivatives of extensive Helmholtz energy" begin
    m, sig, e, mass, k = parameters([1, 2], 0.03)
    T, rho = 300.0, 3000.0
    x = [0.25, 0.75]
    base = evaluate_pressure(T, rho, x, m, sig, e, k)
    state = evaluate_state(T, base.P_Pa, x, m, sig, e, mass, k, "stable")
    @test isapprox(state.rho_mol_m3, rho; rtol=1e-8)
    dt = 0.01
    plus = evaluate_pressure(T + dt, rho, x, m, sig, e, k)
    minus = evaluate_pressure(T - dt, rho, x, m, sig, e, k)
    aT = (plus.Ares_J_mol / (R * (T + dt)) -
          minus.Ares_J_mol / (R * (T - dt))) / (2.0 * dt)
    @test isapprox(state.Hres_J_mol,
                   R * T * (-T * aT + state.Z - 1.0); rtol=2e-7, atol=1e-5)
    dr = 0.01
    ap = evaluate_pressure(T, rho + dr, x, m, sig, e, k).Ares_J_mol
    am = evaluate_pressure(T, rho - dr, x, m, sig, e, k).Ares_J_mol
    @test isapprox(base.Z - 1.0, rho * (ap - am) / (2.0 * dr * R * T);
                   rtol=2e-7, atol=1e-9)
    function extensive(N)
        total = sum(N)
        a = evaluate_pressure(T, rho * total, N ./ total, m, sig, e, k).Ares_J_mol
        return total * a / (R * T)
    end
    dn = 1e-6
    for i in 1:2
        np, nm = copy(x), copy(x)
        np[i] += dn
        nm[i] -= dn
        derivative = (extensive(np) - extensive(nm)) / (2.0 * dn)
        @test isapprox(derivative, state.mures_RT[i]; rtol=1e-6, atol=1e-8)
    end
end

@testset "Titan phase branches and binary bubble" begin
    m, sig, e, mass, k = parameters([1, 2], 0.03)
    x = [0.2, 0.8]
    liquid = evaluate_state(90.0, 150000.0, x, m, sig, e, mass, k, "liquid")
    vapor = evaluate_state(90.0, 150000.0, x, m, sig, e, mass, k, "vapor")
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    bubble = bubble_point(110.0, x, m, sig, e, mass, k)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-14)
        @test all(z -> z > 0.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = evaluate_state(110.0, bubble.P_Pa, x, m, sig, e, mass, k, "liquid")
        v = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor,
                           m, sig, e, mass, k, "vapor")
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                           log.(bubble.y_vapor) .- v.lnphi)) < 2e-8
        @test isapprox(l.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1e-8)
        @test isapprox(v.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1e-8)
    end
end