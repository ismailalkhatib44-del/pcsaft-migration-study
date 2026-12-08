using Test
using PCSAFTModern

# Public rows are validation fixtures only. Production source has no
# compound-name database, state identifiers, or reference-result lookup.
const PARAMETERS = [
    (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754),
]

# i, j (zero for pure), T/K, P/Pa, x1, rho, Z, Ares, Hres, Sres
const PUBLIC_ROWS = [
    1 0 298.15 1.0e6 1.00 404.64 0.9969 -7.9182 -68.22 -0.1768;
    1 0 298.15 1.0e7 1.00 4062.73 0.9929 -50.5755 -608.18 -1.8113;
    2 0 298.15 1.0e6 1.00 411.07 0.9813 -46.8815 -163.74 -0.2367;
    2 0 298.15 1.0e7 1.00 4815.90 0.8376 -478.8895 -1693.05 -2.7223;
    3 0 423.15 1.0e6 1.00 301.06 0.9441 -199.8159 -615.21 -0.5170;
    3 0 423.15 1.0e7 1.00 5864.61 0.4847 -2836.5004 -8681.56 -9.5284;
    4 0 548.15 1.0e6 1.00 243.31 0.9018 -462.6493 -1444.48 -0.9745;
    4 0 548.15 1.0e7 1.00 4475.52 0.4903 -5208.2323 -17111.90 -17.4778;
    1 2 298.15 2.0e6 0.50 822.09 0.9814 -47.8709 -216.35 -0.4103;
    1 2 298.15 8.0e6 0.25 3561.67 0.9061 -269.2326 -1067.81 -1.8976;
    1 2 298.15 8.0e6 0.50 3431.49 0.9405 -177.2957 -837.18 -1.7182;
    1 2 298.15 8.0e6 0.75 3333.73 0.9680 -103.8937 -651.16 -1.5698;
    2 3 423.15 2.0e6 0.50 596.37 0.9532 -169.1060 -580.44 -0.5830;
    2 3 423.15 8.0e6 0.25 3259.66 0.6976 -1287.0971 -4100.81 -4.1349;
    2 3 423.15 8.0e6 0.50 2751.76 0.8263 -706.2933 -2441.60 -2.6569;
    2 3 423.15 8.0e6 0.75 2483.84 0.9155 -339.8320 -1374.14 -1.7414;
    3 4 548.15 2.0e6 0.50 491.64 0.8926 -512.7661 -1676.75 -1.2304;
    3 4 548.15 8.0e6 0.25 3525.82 0.4978 -3623.4371 -11748.81 -10.6481;
    3 4 548.15 8.0e6 0.50 2820.63 0.6223 -2363.0848 -7785.79 -6.7525;
    3 4 548.15 8.0e6 0.75 2363.49 0.7427 -1472.5881 -5068.77 -4.4211;
]

function parameters(indices)
    p = PARAMETERS[indices]
    return [z.m for z in p], [z.sigma for z in p],
           [z.epsilon for z in p], [z.mass for z in p]
end

@testset "Supplied public states" begin
    for row in eachrow(PUBLIC_ROWS)
        i, j = Int(row[1]), Int(row[2])
        indices = j == 0 ? [i] : [i, j]
        m, sigma, epsilon, mass = parameters(indices)
        x = j == 0 ? [1.0] : [row[5], 1.0 - row[5]]
        kij = zeros(length(x), length(x))
        if i == 1 && j == 2
            kij[1, 2] = kij[2, 1] = 0.030
        end
        T, P = row[3], row[4]
        st = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
        @test st.converged
        @test isapprox(st.rho_mol_m3, row[6]; rtol=3.0e-3)
        @test isapprox(st.Z, row[7]; rtol=3.0e-3, atol=1.0e-4)
        @test isapprox(st.Ares_J_mol, row[8]; rtol=3.0e-3, atol=0.02)
        @test isapprox(st.Hres_J_mol, row[9]; rtol=5.0e-3, atol=0.1)
        @test isapprox(st.Sres_J_mol_K, row[10]; rtol=5.0e-3, atol=0.002)
        fixed = evaluate_pressure(T, st.rho_mol_m3, x, m, sigma, epsilon, kij)
        @test fixed.converged
        @test isapprox(fixed.P_Pa, P; rtol=2.0e-8)
        @test isapprox(st.Z, P / (st.rho_mol_m3 * R * T); rtol=2.0e-8)
        # Public Sres uses the same-density reference; Gres uses T,P.
        Sres_TP = st.Sres_J_mol_K + R * log(st.Z)
        @test isapprox(st.Gres_J_mol, st.Hres_J_mol - T * Sres_TP;
                       atol=2.0e-8, rtol=2.0e-12)
        @test isapprox(st.Hres_J_mol - T * st.Sres_J_mol_K,
                       st.Ares_J_mol + R * T * (st.Z - 1.0);
                       atol=2.0e-8, rtol=2.0e-12)
        @test isapprox(st.Gres_J_mol, R * T * sum(x .* st.lnphi);
                       atol=2.0e-8, rtol=2.0e-12)
    end
end

@testset "Thermodynamic derivatives and component ordering" begin
    m, sigma, epsilon, mass = parameters([1, 2])
    x = [0.4, 0.6]
    kij = [0.0 0.03; 0.03 0.0]
    T, rho = 300.0, 2000.0
    h = rho * 1.0e-4
    base = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    plus = evaluate_pressure(T, rho + h, x, m, sigma, epsilon, kij)
    minus = evaluate_pressure(T, rho - h, x, m, sigma, epsilon, kij)
    da = (plus.Ares_J_mol - minus.Ares_J_mol) / (2.0 * h * R * T)
    @test isapprox(base.Z, 1.0 + rho * da; rtol=2.0e-6)
    dp = (plus.P_Pa - minus.P_Pa) / (2.0 * h)
    @test isapprox(base.dP_drho_mol_m3, dp; rtol=2.0e-6)

    st = evaluate_state(T, 2.0e6, x, m, sigma, epsilon, mass, kij, "stable")
    @test st.converged
    dt = 0.003
    ap = evaluate_pressure(T + dt, st.rho_mol_m3, x, m, sigma, epsilon, kij)
    am = evaluate_pressure(T - dt, st.rho_mol_m3, x, m, sigma, epsilon, kij)
    aT = (ap.Ares_J_mol / (R * (T + dt)) -
          am.Ares_J_mol / (R * (T - dt))) / (2.0 * dt)
    @test isapprox(st.Hres_J_mol, R * T * (-T * aT + st.Z - 1.0);
                   rtol=3.0e-6, atol=1.0e-5)
    # At fixed density Sres = -(∂Ares/∂T)rho,x.
    S_from_A = -(ap.Ares_J_mol - am.Ares_J_mol) / (2.0 * dt)
    @test isapprox(st.Sres_J_mol_K, S_from_A;
                   rtol=3.0e-6, atol=1.0e-7)
    @test isapprox(st.Sres_J_mol_K + R * log(st.Z),
                   R * (-T * aT - st.Ares_J_mol / (R * T) + log(st.Z));
                   rtol=3.0e-6, atol=1.0e-7)

    rev = [2, 1]
    permuted = evaluate_state(T, 2.0e6, x[rev], m[rev], sigma[rev],
                             epsilon[rev], mass[rev], kij[rev, rev], "stable")
    @test permuted.converged
    @test isapprox(permuted.rho_mol_m3, st.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(permuted.lnphi, st.lnphi[rev]; rtol=1.0e-9, atol=1.0e-10)

    pure_m, pure_s, pure_e, pure_w = parameters([1])
    pure = evaluate_state(T, 2.0e6, [1.0], pure_m, pure_s, pure_e,
                          pure_w, zeros(1, 1), "stable")
    endpoint = evaluate_state(T, 2.0e6, [1.0, 0.0], m, sigma, epsilon,
                              mass, kij, "stable")
    @test pure.converged && endpoint.converged
    @test isapprox(pure.rho_mol_m3, endpoint.rho_mol_m3; rtol=1.0e-10)
    @test isapprox(pure.lnphi[1], endpoint.lnphi[1]; atol=1.0e-10)
end

@testset "Dilute and hard-sphere limits" begin
    m = [1.0]
    sigma = [3.0]
    epsilon = [0.0]
    kij = zeros(1, 1)
    zero_state = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, kij)
    @test zero_state.converged
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0
    st = evaluate_pressure(300.0, 5000.0, [1.0], m, sigma, epsilon, kij)
    eta = st.eta
    expected_Z = (1.0 + eta + eta^2 - eta^3) / (1.0 - eta)^3
    expected_a = (4.0 * eta - 3.0 * eta^2) / (1.0 - eta)^2
    @test isapprox(st.Z, expected_Z; rtol=2.0e-13)
    @test isapprox(st.Ares_J_mol / (R * 300.0), expected_a; rtol=2.0e-13)

    mm, ss, ee, ww = parameters([2])
    gas = evaluate_state(300.0, 1.0, [1.0], mm, ss, ee, ww, kij, "vapor")
    @test gas.converged
    @test abs(gas.Z - 1.0) < 1.0e-6
    @test abs(gas.lnphi[1]) < 1.0e-6
end

@testset "Binary bubble and independent equilibrium verification" begin
    m, sigma, epsilon, mass = parameters([3, 4])
    x = [0.4, 0.6]
    kij = zeros(2, 2)
    T = 300.0
    b = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test b.converged
    if b.converged
        @test isapprox(sum(b.y_vapor), 1.0; atol=2.0e-14)
        @test all(z -> 0.0 < z < 1.0, b.y_vapor)
        @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
        L = evaluate_state(T, b.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        V = evaluate_state(T, b.P_Pa, b.y_vapor, m, sigma, epsilon,
                           mass, kij, "vapor")
        @test L.converged && V.converged
        residual = log.(x) .+ L.lnphi .- log.(b.y_vapor) .- V.lnphi
        @test maximum(abs.(residual)) < 2.0e-7
        @test isapprox(L.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1.0e-8)
        @test isapprox(V.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1.0e-8)
    end

    # A hard-sphere binary has no liquid-vapor attraction-driven bubble.
    absent = bubble_point(300.0, [0.5, 0.5], [1.0, 1.0],
                          [3.0, 3.0], [0.0, 0.0], [20.0, 30.0], kij)
    @test !absent.converged
end

@testset "Input rejection" begin
    m, sigma, epsilon, mass = parameters([1, 2])
    x, kij = [0.5, 0.5], zeros(2, 2)
    @test_throws ArgumentError evaluate_state(
        0.0, 1.0e6, x, m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 0.0, x, m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e6, [0.2, 0.2], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e6, [-0.1, 1.1], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e6, x, [1.0], sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e6, x, m, sigma, epsilon, mass,
        [0.0 0.1; 0.2 0.0], "stable")
    @test_throws ArgumentError evaluate_state(
        300.0, 1.0e6, x, m, sigma, epsilon, mass, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, -1.0, x, m, sigma, epsilon, kij)
end