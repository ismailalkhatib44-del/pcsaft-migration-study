using Test
using PCSAFT

const PARAMS = [
    1.2414 3.2992 89.223 28.0134;
    1.0000 3.7039 150.030 16.0425;
    2.0020 3.6184 208.110 44.0956;
    3.0576 3.7983 236.770 86.1754
]

@testset "Input validation" begin
    @test_throws ArgumentError evaluate_pressure(
        0.0, 100.0, [1.0], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5], [1.0], [3.7], [150.0], zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [-0.1, 1.1], [1.0, 2.0],
        [3.7, 3.6], [150.0, 208.0], zeros(2, 2))
    @test_throws ArgumentError evaluate_pressure(
        300.0, 100.0, [0.5, 0.5], [1.0, 2.0],
        [3.7, 3.6], [150.0, 208.0], [0.0 0.1; 0.0 0.0])
    @test_throws ArgumentError evaluate_state(
        300.0, -1.0, [1.0], [1.0], [3.7], [150.0],
        [16.0], zeros(1, 1), "stable")
end

@testset "Zero density and hard-sphere limits" begin
    q = evaluate_pressure(300.0, 0.0, [1.0], [1.0],
                          [3.5], [1e-12], zeros(1, 1))
    @test q.converged
    @test q.P_Pa == 0.0
    @test q.Z == 1.0
    @test q.Ares_J_mol == 0.0

    T = 300.0
    sigma = 3.5
    epsilon = 1e-12
    d = sigma * (1.0 - 0.12 * exp(-3.0 * epsilon / T))
    eta = 0.25
    rho = eta / ((pi / 6.0) * N_A * 1e-30 * d^3)
    q = evaluate_pressure(T, rho, [1.0], [1.0], [sigma], [epsilon], zeros(1, 1))
    cs_a = (4.0 * eta - 3.0 * eta^2) / (1.0 - eta)^2
    cs_z = (1.0 + eta + eta^2 - eta^3) / (1.0 - eta)^3
    @test q.converged
    @test isapprox(q.Z, cs_z; rtol=1e-10)
    @test isapprox(q.Ares_J_mol / (R * T), cs_a; rtol=1e-10)
end

# Supplied public values: density, Z, Ares, Hres, Sres(T,rho).
const PUBLIC = [
    404.64 0.9969 -7.9182 -68.22 -0.1768;
    4062.73 0.9929 -50.5755 -608.18 -1.8113;
    411.07 0.9813 -46.8815 -163.74 -0.2367;
    4815.90 0.8376 -478.8895 -1693.05 -2.7223;
    301.06 0.9441 -199.8159 -615.21 -0.5170;
    5864.61 0.4847 -2836.5004 -8681.56 -9.5284;
    243.31 0.9018 -462.6493 -1444.48 -0.9745;
    4475.52 0.4903 -5208.2323 -17111.90 -17.4778;
    822.09 0.9814 -47.8709 -216.35 -0.4103;
    3561.67 0.9061 -269.2326 -1067.81 -1.8976;
    3431.49 0.9405 -177.2957 -837.18 -1.7182;
    3333.73 0.9680 -103.8937 -651.16 -1.5698;
    596.37 0.9532 -169.1060 -580.44 -0.5830;
    3259.66 0.6976 -1287.0971 -4100.81 -4.1349;
    2751.76 0.8263 -706.2933 -2441.60 -2.6569;
    2483.84 0.9155 -339.8320 -1374.14 -1.7414;
    491.64 0.8926 -512.7661 -1676.75 -1.2304;
    3525.82 0.4978 -3623.4371 -11748.81 -10.6481;
    2820.63 0.6223 -2363.0848 -7785.79 -6.7525;
    2363.49 0.7427 -1472.5881 -5068.77 -4.4211
]

function check_public(result, row)
    @test result.converged
    if result.converged
        @test isapprox(result.rho_mol_m3, row[1]; rtol=1e-3, atol=0.02)
        @test isapprox(result.Z, row[2]; atol=1.5e-4)
        @test isapprox(result.Ares_J_mol, row[3]; rtol=2e-3, atol=0.05)
        @test isapprox(result.Hres_J_mol, row[4]; rtol=2e-3, atol=0.10)
        @test isapprox(result.Sres_J_mol_K, row[5]; rtol=5e-3, atol=0.01)
    end
end

@testset "Supplied twenty public states" begin
    temperatures = [298.15, 298.15, 423.15, 548.15]
    for i in 1:4, j in 1:2
        p = PARAMS[i, :]
        pressure = j == 1 ? 1e6 : 1e7
        s = evaluate_state(temperatures[i], pressure, [1.0], [p[1]],
                           [p[2]], [p[3]], [p[4]], zeros(1, 1), "stable")
        check_public(s, PUBLIC[2 * (i - 1) + j, :])
    end
    fractions = [0.5, 0.25, 0.5, 0.75]
    pressures = [2e6, 8e6, 8e6, 8e6]
    temperatures_mix = [298.15, 423.15, 548.15]
    for group in 1:3, j in 1:4
        rows = PARAMS[group:(group + 1), :]
        k = group == 1 ? 0.03 : 0.0
        x = [fractions[j], 1.0 - fractions[j]]
        s = evaluate_state(temperatures_mix[group], pressures[j], x,
                           rows[:, 1], rows[:, 2], rows[:, 3], rows[:, 4],
                           [0.0 k; k 0.0], "stable")
        check_public(s, PUBLIC[8 + 4 * (group - 1) + j, :])
    end
end

@testset "Thermodynamic identities and permutation" begin
    T, P = 350.0, 3e6
    x = [0.3, 0.7]
    rows = PARAMS[2:3, :]
    k = [0.0 0.012; 0.012 0.0]
    m, sigma, epsilon, mass = rows[:, 1], rows[:, 2], rows[:, 3], rows[:, 4]
    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, k, "stable")
    @test s.converged
    if s.converged
        q = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, k)
        @test q.converged
        @test isapprox(q.P_Pa, P; rtol=1e-8)
        @test isapprox(s.Z, P / (s.rho_mol_m3 * R * T); rtol=1e-8)
        @test isapprox(s.Hres_J_mol - T * s.Sres_PT_J_mol_K,
                       s.Gres_J_mol; rtol=1e-10)
        @test isapprox(sum(x .* s.lnphi) * R * T,
                       s.Gres_J_mol; rtol=1e-10)
        @test isapprox(s.Sres_PT_J_mol_K - s.Sres_J_mol_K,
                       R * log(s.Z); atol=1e-10)
        dt = 0.01
        qp = evaluate_pressure(T + dt, s.rho_mol_m3, x, m, sigma, epsilon, k)
        qm = evaluate_pressure(T - dt, s.rho_mol_m3, x, m, sigma, epsilon, k)
        aT = (qp.Ares_J_mol / (R * (T + dt)) -
              qm.Ares_J_mol / (R * (T - dt))) / (2.0 * dt)
        hfd = R * T * (-T * aT + s.Z - 1.0)
        @test isapprox(s.Hres_J_mol, hfd; rtol=1e-6, atol=1e-4)
        t = evaluate_state(T, P, reverse(x), reverse(m), reverse(sigma),
                           reverse(epsilon), reverse(mass), k, "stable")
        @test t.converged
        @test isapprox(t.rho_mol_m3, s.rho_mol_m3; rtol=1e-9)
        @test isapprox(t.lnphi, reverse(s.lnphi); rtol=1e-9, atol=1e-10)
    end
end

@testset "Binary equilibrium and pure endpoint" begin
    rows = PARAMS[3:4, :]
    x = [0.5, 0.5]
    k = zeros(2, 2)
    m, sigma, epsilon, mass = rows[:, 1], rows[:, 2], rows[:, 3], rows[:, 4]
    b = bubble_point(300.0, x, m, sigma, epsilon, mass, k)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=1e-12)
        l = evaluate_state(300.0, b.P_Pa, x, m, sigma, epsilon, mass, k, "liquid")
        v = evaluate_state(300.0, b.P_Pa, b.y_vapor, m, sigma,
                           epsilon, mass, k, "vapor")
        @test l.converged && v.converged
        @test maximum(abs.(log.(x) .+ l.lnphi .-
                            log.(b.y_vapor) .- v.lnphi)) < 1e-6
        @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-8)
        @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-8)
    end
    endpoint = bubble_point(300.0, [1.0, 0.0], m, sigma, epsilon, mass, k)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [1.0, 0.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end