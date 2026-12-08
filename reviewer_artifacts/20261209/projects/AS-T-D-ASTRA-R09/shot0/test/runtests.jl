using Test

include(joinpath(@__DIR__, "..", "src", "TitanPCSAFT.jl"))
using .TitanPCSAFT

# Fixtures from the supplied component and interaction parameter tables.
# These values and public reference rows are used only by tests.
const COMPONENTS = [
    (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    (mass=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770)
]

function fixture(i, j=0)
    ids = j == 0 ? [i] : [i, j]
    m = [COMPONENTS[k].m for k in ids]
    sigma = [COMPONENTS[k].sigma for k in ids]
    epsilon = [COMPONENTS[k].epsilon for k in ids]
    mass = [COMPONENTS[k].mass for k in ids]
    kij = zeros(length(ids), length(ids))
    if length(ids) == 2 && Set(ids) == Set([1, 2])
        kij[1, 2] = kij[2, 1] = 0.03
    end
    return (m=m, sigma=sigma, epsilon=epsilon, mass=mass, kij=kij)
end

# i, j, temperature K, pressure Pa, x_i, molar density, Z, Ares, Hres, Sres.
# Reference Sres uses the same-temperature, same-density ideal gas.
const PUBLIC_ROWS = [
    (1, 0, 298.15, 1.0e6, 1.00, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
    (1, 0, 298.15, 1.0e7, 1.00, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
    (2, 0, 298.15, 1.0e6, 1.00, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
    (2, 0, 298.15, 1.0e7, 1.00, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
    (3, 0, 423.15, 1.0e6, 1.00, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
    (3, 0, 423.15, 1.0e7, 1.00, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
    (4, 0, 548.15, 1.0e6, 1.00, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
    (4, 0, 548.15, 1.0e7, 1.00, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
    (1, 2, 298.15, 2.0e6, 0.50, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
    (1, 2, 298.15, 8.0e6, 0.25, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
    (1, 2, 298.15, 8.0e6, 0.50, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
    (1, 2, 298.15, 8.0e6, 0.75, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
    (2, 3, 423.15, 2.0e6, 0.50, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
    (2, 3, 423.15, 8.0e6, 0.25, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
    (2, 3, 423.15, 8.0e6, 0.50, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
    (2, 3, 423.15, 8.0e6, 0.75, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
    (3, 4, 548.15, 2.0e6, 0.50, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
    (3, 4, 548.15, 8.0e6, 0.25, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
    (3, 4, 548.15, 8.0e6, 0.50, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
    (3, 4, 548.15, 8.0e6, 0.75, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
]

@testset "Supplied public reference states" begin
    for (index, row) in enumerate(PUBLIC_ROWS)
        i, j, T, P, x1, expected_rho, expected_Z, expected_A, expected_H, expected_S = row
        f = fixture(i, j)
        x = j == 0 ? [1.0] : [x1, 1.0 - x1]
        @testset "Public row $index" begin
            s = evaluate_state(
                T, P, x, f.m, f.sigma, f.epsilon, f.mass, f.kij, "stable"
            )
            @test s.converged
            # Published values are rounded and originate from a separate
            # implementation. These tolerances allow rounding and small
            # implementation differences while detecting substantial errors.
            @test isapprox(s.rho_mol_m3, expected_rho; rtol=2e-4, atol=0.03)
            @test isapprox(s.Z, expected_Z; rtol=2e-4, atol=1e-4)
            @test isapprox(s.Ares_J_mol, expected_A; rtol=3e-4, atol=0.03)
            @test isapprox(s.Hres_J_mol, expected_H; rtol=8e-4, atol=0.3)
            @test isapprox(s.Sres_J_mol_K, expected_S; rtol=2e-3, atol=0.006)

            back = evaluate_pressure(
                T, s.rho_mol_m3, x, f.m, f.sigma, f.epsilon, f.kij
            )
            @test back.converged
            @test isapprox(back.P_Pa, P; rtol=1e-8, atol=0.01)
            @test isapprox(back.Ares_J_mol, s.Ares_J_mol; rtol=1e-11, atol=1e-8)
        end
    end
end

@testset "Thermodynamic derivatives and identities" begin
    f = fixture(1, 2)
    T, P = 300.0, 2.0e6
    x = [0.3, 0.7]
    s = evaluate_state(
        T, P, x, f.m, f.sigma, f.epsilon, f.mass, f.kij, "stable"
    )
    rho = s.rho_mol_m3
    gas_R = TitanPCSAFT.R

    reduced_a(temp, density) = evaluate_pressure(
        temp, density, x, f.m, f.sigma, f.epsilon, f.kij
    ).Ares_J_mol / (gas_R * temp)

    dr = rho * 1.0e-4
    derivative_rho = (reduced_a(T, rho + dr) - reduced_a(T, rho - dr)) / (2.0 * dr)
    @test isapprox(1.0 + rho * derivative_rho, s.Z; rtol=2e-7, atol=2e-8)

    dt = T * 1.0e-4
    derivative_T = (reduced_a(T + dt, rho) - reduced_a(T - dt, rho)) / (2.0 * dt)
    expected_H = gas_R * T * (-T * derivative_T + s.Z - 1.0)
    expected_S = gas_R * (-reduced_a(T, rho) - T * derivative_T)
    @test isapprox(s.Hres_J_mol, expected_H; rtol=2e-6, atol=1e-3)
    @test isapprox(s.Sres_J_mol_K, expected_S; rtol=2e-6, atol=1e-5)

    @test isapprox(
        s.Hres_J_mol - T * s.Sres_J_mol_K,
        s.Ares_J_mol + gas_R * T * (s.Z - 1.0);
        rtol=1e-11, atol=1e-8
    )
    @test isapprox(
        s.Hres_J_mol - T * s.Sres_PT_J_mol_K,
        gas_R * T * sum(x .* s.lnphi);
        rtol=1e-11, atol=1e-8
    )
    @test isapprox(
        s.rho_mass_kg_m3,
        rho * sum(x .* f.mass) * 1e-3;
        rtol=1e-13
    )

    # Independently perturb component mole numbers at fixed total volume.
    # This checks the chemical potential beyond its internal algebraic assembly.
    total_moles = 1.0
    volume = total_moles / rho
    base_n = copy(x)
    function dimensionless_total_A(amounts)
        ntotal = sum(amounts)
        composition = amounts ./ ntotal
        ar = evaluate_pressure(
            T, ntotal / volume, composition,
            f.m, f.sigma, f.epsilon, f.kij
        ).Ares_J_mol / (gas_R * T)
        return ntotal * ar
    end
    dn = 1.0e-5
    for i in 1:2
        np, nm = copy(base_n), copy(base_n)
        np[i] += dn
        nm[i] -= dn
        mu_fd = (dimensionless_total_A(np) - dimensionless_total_A(nm)) / (2.0 * dn)
        @test isapprox(mu_fd, s.lnphi[i] + log(s.Z); rtol=2e-6, atol=1e-7)
    end
end

@testset "Permutation invariance and limits" begin
    f = fixture(1, 2)
    x = [0.2, 0.8]
    s1 = evaluate_state(
        298.15, 8e6, x, f.m, f.sigma, f.epsilon, f.mass, f.kij, "stable"
    )
    perm = [2, 1]
    s2 = evaluate_state(
        298.15, 8e6, x[perm], f.m[perm], f.sigma[perm], f.epsilon[perm],
        f.mass[perm], f.kij[perm, perm], "stable"
    )
    @test isapprox(s1.rho_mol_m3, s2.rho_mol_m3; rtol=1e-10)
    @test isapprox(s1.Ares_J_mol, s2.Ares_J_mol; rtol=1e-10)
    @test isapprox(s1.lnphi, s2.lnphi[perm]; rtol=1e-9, atol=1e-10)

    zero_state = evaluate_pressure(300.0, 0.0, x, f.m, f.sigma, f.epsilon, f.kij)
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    dilute = evaluate_pressure(300.0, 1e-8, x, f.m, f.sigma, f.epsilon, f.kij)
    @test abs(dilute.Z - 1.0) < 1e-8
    @test abs(dilute.Ares_J_mol) < 1e-5

    # The two phase selectors may legitimately coincide in a one-root region.
    vapor = evaluate_state(
        350.0, 1e5, x, f.m, f.sigma, f.epsilon, f.mass, f.kij, "vapor"
    )
    liquid = evaluate_state(
        350.0, 1e5, x, f.m, f.sigma, f.epsilon, f.mass, f.kij, "liquid"
    )
    @test isapprox(vapor.rho_mol_m3, liquid.rho_mol_m3; rtol=1e-10)
end

@testset "Input rejection" begin
    f = fixture(1, 2)
    good_x = [0.2, 0.8]
    @test_throws ArgumentError evaluate_state(
        0.0, 1e5, good_x, f.m, f.sigma, f.epsilon, f.mass, f.kij, "stable"
    )
    @test_throws ArgumentError evaluate_state(
        100.0, 0.0, good_x, f.m, f.sigma, f.epsilon, f.mass, f.kij, "stable"
    )
    @test_throws ArgumentError evaluate_state(
        100.0, 1e5, [0.2, 0.7], f.m, f.sigma, f.epsilon, f.mass, f.kij, "stable"
    )
    @test_throws ArgumentError evaluate_state(
        100.0, 1e5, [-0.2, 1.2], f.m, f.sigma, f.epsilon, f.mass, f.kij, "stable"
    )
    @test_throws ArgumentError evaluate_state(
        100.0, 1e5, [1.0], f.m, f.sigma, f.epsilon, f.mass, f.kij, "stable"
    )
    @test_throws ArgumentError evaluate_state(
        100.0, 1e5, good_x, f.m, f.sigma, f.epsilon, f.mass, f.kij, "solid"
    )
    @test_throws ArgumentError evaluate_pressure(
        100.0, -1.0, good_x, f.m, f.sigma, f.epsilon, f.kij
    )
    @test_throws ArgumentError evaluate_pressure(
        100.0, 1.0, good_x, [0.0, 1.0], f.sigma, f.epsilon, f.kij
    )
    @test_throws ArgumentError evaluate_pressure(
        100.0, 1.0, good_x, f.m, f.sigma, f.epsilon, [0.0 0.03; 0.04 0.0]
    )
    @test_throws ArgumentError evaluate_pressure(
        100.0, 1.0, good_x, f.m, f.sigma, f.epsilon, [0.01 0.03; 0.03 0.0]
    )
    @test_throws ArgumentError evaluate_state(
        100.0, 1e5, good_x, f.m, f.sigma, f.epsilon, [28.0], f.kij, "stable"
    )
    @test_throws DomainError evaluate_pressure(
        100.0, 1e9, good_x, f.m, f.sigma, f.epsilon, f.kij
    )
end

@testset "Binary bubble equilibrium and pure endpoint" begin
    f = fixture(1, 2)
    T = 110.0
    x = [0.1, 0.9]
    b = bubble_point(T, x, f.m, f.sigma, f.epsilon, f.mass, f.kij)
    @test b.converged
    @test b.P_Pa > 0.0
    @test all(y -> 0.0 < y < 1.0, b.y_vapor)
    @test isapprox(sum(b.y_vapor), 1.0; atol=1e-14)
    @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3 > 0.0
    @test b.fugacity_residual < 1e-7

    l = evaluate_state(
        T, b.P_Pa, x, f.m, f.sigma, f.epsilon, f.mass, f.kij, "liquid"
    )
    v = evaluate_state(
        T, b.P_Pa, b.y_vapor, f.m, f.sigma, f.epsilon, f.mass, f.kij, "vapor"
    )
    @test isapprox(l.rho_mol_m3, b.rho_liquid_mol_m3; rtol=1e-8)
    @test isapprox(v.rho_mol_m3, b.rho_vapor_mol_m3; rtol=1e-8)
    log_fugacity_difference = log.(x) .+ l.lnphi .- log.(b.y_vapor) .- v.lnphi
    @test maximum(abs.(log_fugacity_difference)) < 1e-7

    endpoint = bubble_point(
        T, [0.0, 1.0], f.m, f.sigma, f.epsilon, f.mass, f.kij
    )
    @test endpoint.converged
    @test endpoint.y_vapor == [0.0, 1.0]
    @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    le = evaluate_state(
        T, endpoint.P_Pa, [0.0, 1.0],
        f.m, f.sigma, f.epsilon, f.mass, f.kij, "liquid"
    )
    ve = evaluate_state(
        T, endpoint.P_Pa, [0.0, 1.0],
        f.m, f.sigma, f.epsilon, f.mass, f.kij, "vapor"
    )
    @test abs(le.lnphi[2] - ve.lnphi[2]) < 1e-7
end

@testset "Identical components can coexist with equal compositions" begin
    m = [1.0, 1.0]
    sigma = [3.7039, 3.7039]
    epsilon = [150.03, 150.03]
    mass = [16.0425, 16.0425]
    x = [0.3, 0.7]
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, zeros(2, 2))
    @test b.converged
    @test isapprox(b.y_vapor, x; atol=1e-7)
    @test b.rho_liquid_mol_m3 > b.rho_vapor_mol_m3
end