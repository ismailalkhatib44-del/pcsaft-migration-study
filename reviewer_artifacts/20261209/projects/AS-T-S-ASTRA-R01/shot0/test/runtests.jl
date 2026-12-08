using Test
using TitanPCSAFT

const RGAS = TitanPCSAFT.R

@testset "Input validation and dilute limit" begin
    m = [1.0]
    sigma = [3.7039]
    energy = [150.03]
    mass = [16.0425]
    kij = zeros(1, 1)

    @test_throws ArgumentError evaluate_pressure(0.0, 1.0, [1.0], m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, [1.0], m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.9], m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_state(300.0, 0.0, [1.0], m, sigma, energy, mass, kij, "vapor")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [1.0], m, sigma, energy, mass, kij, "unknown")
    @test_throws ArgumentError evaluate_pressure(
        300.0, 1.0, [0.5, 0.5], [1.0, 2.0], [3.0, 4.0], [100.0, 200.0],
        [0.0 0.1; 0.2 0.0],
    )

    zero_density = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, energy, kij)
    @test zero_density.converged
    @test zero_density.P_Pa == 0.0
    @test zero_density.Z == 1.0
    @test zero_density.Ares_J_mol == 0.0

    dilute = evaluate_state(300.0, 0.01, [1.0], m, sigma, energy, mass, kij, "vapor")
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol = 1e-8)
    @test maximum(abs.(dilute.lnphi)) < 1e-8
    @test abs(dilute.Hres_J_mol) < 1e-4
end

# Supplied rounded EgiChem reference values. These are validation data only;
# neither the state implementation nor its numerical algorithms access them.
const COMPONENTS = (
    (m = 1.2414, sigma = 3.2992, energy = 89.223, mass = 28.0134),
    (m = 1.0000, sigma = 3.7039, energy = 150.030, mass = 16.0425),
    (m = 2.0020, sigma = 3.6184, energy = 208.110, mass = 44.0956),
    (m = 3.0576, sigma = 3.7983, energy = 236.770, mass = 86.1754),
)

# component indices, T/K, P/Pa, x1, kij, molar density, Ares, Hres, Sres(T,V)
const PUBLIC_ROWS = (
    ((1,), 298.15, 1e6, 1.00, 0.00, 404.64, -7.9182, -68.22, -0.1768),
    ((1,), 298.15, 1e7, 1.00, 0.00, 4062.73, -50.5755, -608.18, -1.8113),
    ((2,), 298.15, 1e6, 1.00, 0.00, 411.07, -46.8815, -163.74, -0.2367),
    ((2,), 298.15, 1e7, 1.00, 0.00, 4815.90, -478.8895, -1693.05, -2.7223),
    ((3,), 423.15, 1e6, 1.00, 0.00, 301.06, -199.8159, -615.21, -0.5170),
    ((3,), 423.15, 1e7, 1.00, 0.00, 5864.61, -2836.5004, -8681.56, -9.5284),
    ((4,), 548.15, 1e6, 1.00, 0.00, 243.31, -462.6493, -1444.48, -0.9745),
    ((4,), 548.15, 1e7, 1.00, 0.00, 4475.52, -5208.2323, -17111.90, -17.4778),
    ((1, 2), 298.15, 2e6, 0.50, 0.03, 822.09, -47.8709, -216.35, -0.4103),
    ((1, 2), 298.15, 8e6, 0.25, 0.03, 3561.67, -269.2326, -1067.81, -1.8976),
    ((1, 2), 298.15, 8e6, 0.50, 0.03, 3431.49, -177.2957, -837.18, -1.7182),
    ((1, 2), 298.15, 8e6, 0.75, 0.03, 3333.73, -103.8937, -651.16, -1.5698),
    ((2, 3), 423.15, 2e6, 0.50, 0.00, 596.37, -169.1060, -580.44, -0.5830),
    ((2, 3), 423.15, 8e6, 0.25, 0.00, 3259.66, -1287.0971, -4100.81, -4.1349),
    ((2, 3), 423.15, 8e6, 0.50, 0.00, 2751.76, -706.2933, -2441.60, -2.6569),
    ((2, 3), 423.15, 8e6, 0.75, 0.00, 2483.84, -339.8320, -1374.14, -1.7414),
    ((3, 4), 548.15, 2e6, 0.50, 0.00, 491.64, -512.7661, -1676.75, -1.2304),
    ((3, 4), 548.15, 8e6, 0.25, 0.00, 3525.82, -3623.4371, -11748.81, -10.6481),
    ((3, 4), 548.15, 8e6, 0.50, 0.00, 2820.63, -2363.0848, -7785.79, -6.7525),
    ((3, 4), 548.15, 8e6, 0.75, 0.00, 2363.49, -1472.5881, -5068.77, -4.4211),
)

@testset "Public reference states" begin
    for (indices, T, P, fraction, interaction, density, A, H, S) in PUBLIC_ROWS
        components = [COMPONENTS[i] for i in indices]
        m = [c.m for c in components]
        sigma = [c.sigma for c in components]
        energy = [c.energy for c in components]
        mass = [c.mass for c in components]
        n = length(components)
        x = n == 1 ? [1.0] : [fraction, 1 - fraction]
        kij = n == 1 ? zeros(1, 1) : [0.0 interaction; interaction 0.0]
        state = evaluate_state(T, P, x, m, sigma, energy, mass, kij, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, density; rtol = 3e-4, atol = 0.03)
        @test isapprox(state.Ares_J_mol, A; rtol = 5e-4, atol = 0.05)
        @test isapprox(state.Hres_J_mol, H; rtol = 5e-4, atol = 0.1)
        @test isapprox(state.Sres_J_mol_K, S; rtol = 8e-4, atol = 0.002)
        pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, energy, kij)
        @test isapprox(pressure.P_Pa, P; rtol = 3e-8)
        @test isapprox(sum(x .* state.lnphi) * RGAS * T,
                       state.Gres_J_mol; atol = 1e-8)
        @test isapprox(state.Hres_J_mol - T * state.Sres_PT_J_mol_K,
                       state.Gres_J_mol; atol = 1e-8)
    end
end

@testset "Independent thermodynamic identities and component permutation" begin
    T = 240.0
    rho = 1800.0
    x = [0.31, 0.69]
    m = [1.1, 2.4]
    sigma = [3.4, 3.8]
    energy = [130.0, 220.0]
    masses = [20.0, 51.0]
    kij = [0.0 0.017; 0.017 0.0]
    base = evaluate_pressure(T, rho, x, m, sigma, energy, kij)
    h = rho * 1e-4
    ap = evaluate_pressure(T, rho + h, x, m, sigma, energy, kij).Ares_J_mol
    am = evaluate_pressure(T, rho - h, x, m, sigma, energy, kij).Ares_J_mol
    @test isapprox(base.Z - 1, rho * (ap - am) / (2h * RGAS * T);
                   rtol = 2e-6, atol = 1e-8)

    # Test chemical potentials using an independent finite difference of
    # total residual Helmholtz energy, varying mole number at fixed volume.
    p = TitanPCSAFT._parameters(m, sigma, energy, kij)
    kernel = TitanPCSAFT._kernel(T, x, p)
    chemical = TitanPCSAFT._chemical(
        kernel, rho * TitanPCSAFT.NUMBER_PER_MOLAR_DENSITY, x, p,
    )
    function total_reduced_A(moles)
        total = sum(moles)
        state = evaluate_pressure(T, rho * total, moles ./ total, m, sigma, energy, kij)
        return total * state.Ares_J_mol / (RGAS * T)
    end
    for j in 1:2
        plus, minus = copy(x), copy(x)
        plus[j] += 1e-5
        minus[j] -= 1e-5
        derivative = (total_reduced_A(plus) - total_reduced_A(minus)) / 2e-5
        @test isapprox(derivative, chemical.mu[j]; rtol = 2e-6, atol = 2e-7)
    end

    state = evaluate_state(300.0, 2e6, x, m, sigma, energy, masses, kij, "stable")
    permutation = [2, 1]
    reversed = evaluate_state(
        300.0, 2e6, x[permutation], m[permutation], sigma[permutation],
        energy[permutation], masses[permutation], kij[permutation, permutation], "stable",
    )
    @test isapprox(state.rho_mol_m3, reversed.rho_mol_m3; rtol = 1e-10)
    @test isapprox(state.lnphi, reversed.lnphi[permutation]; rtol = 1e-9, atol = 1e-10)
end

@testset "Titan phase branches and binary equilibrium" begin
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    energy = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, energy, mass, kij, "vapor")
    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, energy, mass, kij, "liquid")
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    for state in (vapor, liquid)
        back = evaluate_pressure(90.0, state.rho_mol_m3, x, m, sigma, energy, kij)
        @test isapprox(back.P_Pa, 1.5e5; rtol = 3e-8)
    end

    bubble = bubble_point(110.0, x, m, sigma, energy, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol = 1e-14)
        @test all(y -> 0 <= y <= 1, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        sl = evaluate_state(110.0, bubble.P_Pa, x, m, sigma, energy, mass, kij, "liquid")
        sv = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor,
                            m, sigma, energy, mass, kij, "vapor")
        residual = log.(x) .+ sl.lnphi .- log.(bubble.y_vapor) .- sv.lnphi
        @test maximum(abs.(residual)) < 2e-7
    end

    endpoint = bubble_point(110.0, [0.0, 1.0], m, sigma, energy, mass, kij)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3
    end
end