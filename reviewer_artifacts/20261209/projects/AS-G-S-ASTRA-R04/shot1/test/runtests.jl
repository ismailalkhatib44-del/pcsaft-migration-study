using Test
using PCSAFT

const PARAMETERS = [
    (m=1.2414, s=3.2992, e=89.223, mass=28.0134),
    (m=1.0000, s=3.7039, e=150.030, mass=16.0425),
    (m=2.0020, s=3.6184, e=208.110, mass=44.0956),
    (m=3.0576, s=3.7983, e=236.770, mass=86.1754),
]

function vectors(indices)
    p = PARAMETERS[indices]
    return (
        m=[q.m for q in p], s=[q.s for q in p],
        e=[q.e for q in p], mass=[q.mass for q in p],
    )
end

# Supplied rounded public rows: density, Z, Ares, Hres, Sres(T,density).
# Reference data are used only in tests.
const PUBLIC = [
    (404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (2363.49, 0.7427, -1472.5881, -5068.77, -4.4211),
]

function check_public(index, T, P, x, p, k)
    reference = PUBLIC[index]
    state = evaluate_state(T, P, x, p.m, p.s, p.e, p.mass, k, "stable")
    @test state.converged
    @test isapprox(state.rho_mol_m3, reference[1]; rtol=1.0e-3, atol=0.02)
    @test isapprox(state.Z, reference[2]; rtol=1.0e-3, atol=6.0e-5)
    @test isapprox(state.Ares_J_mol, reference[3]; rtol=1.0e-3, atol=0.03)
    @test isapprox(state.Hres_J_mol, reference[4]; rtol=1.0e-3, atol=0.05)
    @test abs(state.Sres_J_mol_K - reference[5]) <=
          0.005 + 0.005 * abs(reference[5])
    @test isapprox(P, state.rho_mol_m3 * R * T * state.Z; rtol=3.0e-9)
    @test isapprox(state.Hres_J_mol - T * state.Sres_TP_J_mol_K,
                   state.Gres_J_mol; atol=1.0e-8, rtol=1.0e-11)
    @test isapprox(state.Hres_J_mol - T * state.Sres_J_mol_K,
                   state.Ares_J_mol + R * T * (state.Z - 1.0);
                   atol=1.0e-8, rtol=1.0e-11)
    @test isapprox(state.Sres_TP_J_mol_K - state.Sres_J_mol_K,
                   R * log(state.Z); atol=1.0e-12, rtol=1.0e-11)
    @test isapprox(dot_product(x, state.lnphi) * R * T,
                   state.Gres_J_mol; atol=1.0e-8, rtol=1.0e-11)
end

dot_product(a, b) = sum(a .* b)

@testset "Frozen public density, pressure, energy and entropy rows" begin
    temperatures = [298.15, 298.15, 423.15, 548.15]
    for i in 1:4, j in 1:2
        p = vectors([i])
        check_public(2 * (i - 1) + j, temperatures[i],
                     j == 1 ? 1.0e6 : 1.0e7, [1.0], p, zeros(1, 1))
    end
    pairs = [([1, 2], 298.15, 0.03),
             ([2, 3], 423.15, 0.0),
             ([3, 4], 548.15, 0.0)]
    fractions = [0.5, 0.25, 0.5, 0.75]
    for i in 1:3, j in 1:4
        indices, T, kij = pairs[i]
        p = vectors(indices)
        k = [0.0 kij; kij 0.0]
        x = [fractions[j], 1.0 - fractions[j]]
        check_public(8 + 4 * (i - 1) + j, T,
                     j == 1 ? 2.0e6 : 8.0e6, x, p, k)
    end
end

@testset "Helmholtz derivatives and reference conventions" begin
    p = vectors([2, 3])
    k = [0.0 0.02; 0.02 0.0]
    x = [0.4, 0.6]
    T = 350.0
    state = evaluate_state(T, 2.0e6, x, p.m, p.s, p.e, p.mass, k, "stable")
    @test state.converged
    rho = state.rho_mol_m3
    energy(t, r, z) =
        evaluate_pressure(t, r, z, p.m, p.s, p.e, k).Ares_J_mol / (R * t)

    dr = rho * 1.0e-5
    a_rho = (energy(T, rho + dr, x) - energy(T, rho - dr, x)) / (2.0 * dr)
    @test isapprox(1.0 + rho * a_rho, state.Z; rtol=2.0e-7, atol=2.0e-8)

    dt = 0.001
    a_T = (energy(T + dt, rho, x) - energy(T - dt, rho, x)) / (2.0 * dt)
    h = R * T * (-T * a_T + state.Z - 1.0)
    s = R * (-T * a_T - energy(T, rho, x))
    s_tp = s + R * log(state.Z)
    @test isapprox(h, state.Hres_J_mol; rtol=2.0e-7, atol=1.0e-5)
    @test isapprox(s, state.Sres_J_mol_K; rtol=2.0e-7, atol=1.0e-7)
    @test isapprox(s_tp, state.Sres_TP_J_mol_K; rtol=2.0e-7, atol=1.0e-7)

    # Same-density residual entropy is minus the temperature derivative
    # of dimensional residual Helmholtz energy at fixed density.
    aplus = (T + dt) * R * energy(T + dt, rho, x)
    aminus = (T - dt) * R * energy(T - dt, rho, x)
    @test isapprox(-(aplus - aminus) / (2.0 * dt),
                   state.Sres_J_mol_K; rtol=2.0e-7, atol=1.0e-7)

    # Differentiate total residual Helmholtz energy with respect to moles,
    # at fixed volume and temperature; this also checks normalization terms.
    volume = 1.0 / rho
    function total_alpha(n)
        ntotal = sum(n)
        return ntotal * energy(T, ntotal / volume, n ./ ntotal)
    end
    for i in 1:2
        plus, minus = copy(x), copy(x)
        plus[i] += 1.0e-5
        minus[i] -= 1.0e-5
        mu = (total_alpha(plus) - total_alpha(minus)) / 2.0e-5
        @test isapprox(mu, state.lnphi[i] + log(state.Z);
                       rtol=2.0e-7, atol=2.0e-8)
    end

    permuted = evaluate_state(T, 2.0e6, reverse(x), reverse(p.m),
        reverse(p.s), reverse(p.e), reverse(p.mass), k[[2, 1], [2, 1]], "stable")
    @test isapprox(permuted.rho_mol_m3, rho; rtol=1.0e-10)
    @test isapprox(reverse(permuted.lnphi), state.lnphi; rtol=1.0e-10)

    zero_state = evaluate_pressure(T, 0.0, x, p.m, p.s, p.e, k)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    dilute = evaluate_pressure(T, 1.0e-6, x, p.m, p.s, p.e, k)
    @test abs(dilute.Z - 1.0) < 1.0e-8
end

@testset "Distinct density branches" begin
    p = vectors([2])
    v = evaluate_state(150.0, 1.0e6, [1.0], p.m, p.s, p.e, p.mass,
                       zeros(1, 1), "vapor")
    l = evaluate_state(150.0, 1.0e6, [1.0], p.m, p.s, p.e, p.mass,
                       zeros(1, 1), "liquid")
    @test v.converged && l.converged
    @test l.rho_mol_m3 > 2.0 * v.rho_mol_m3
    @test v.roots_found >= 2
end

@testset "Binary bubble equilibrium" begin
    p = vectors([3, 4])
    x = [0.5, 0.5]
    k = zeros(2, 2)
    T = 350.0
    b = bubble_point(T, x, p.m, p.s, p.e, p.mass, k)
    @test b.converged
    if b.converged
        @test sum(b.y_vapor) ≈ 1.0
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        l = evaluate_state(T, b.P_Pa, x, p.m, p.s, p.e, p.mass, k, "liquid")
        v = evaluate_state(T, b.P_Pa, b.y_vapor, p.m, p.s, p.e, p.mass, k, "vapor")
        @test l.converged && v.converged
        residual = log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi
        @test maximum(abs, residual) < 2.0e-6
    end
end

@testset "Input rejection" begin
    p = vectors([2])
    @test_throws ArgumentError evaluate_pressure(
        -1.0, 100.0, [1.0], p.m, p.s, p.e, zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, [1.0], p.m, p.s, p.e, zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5], p.m, p.s, p.e, zeros(1, 1))
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, [1.0], p.m, p.s, p.e, p.mass, zeros(1, 1), "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e5, [1.0], p.m, p.s, p.e, p.mass, zeros(1, 1), "unknown")
    q = vectors([2, 3])
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.4, 0.6], q.m, q.s, q.e, [0.0 0.1; 0.0 0.0])
end