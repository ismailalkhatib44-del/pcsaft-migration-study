using Test
using TitanPCSAFT

const nitrogen = (m=1.2414, sigma=3.2992, energy=89.223, mass=28.0134)
const methane = (m=1.0, sigma=3.7039, energy=150.030, mass=16.0425)
const propane = (m=2.0020, sigma=3.6184, energy=208.110, mass=44.0956)
const hexane = (m=3.0576, sigma=3.7983, energy=236.770, mass=86.1754)

function vectors(components)
    return ([c.m for c in components], [c.sigma for c in components],
            [c.energy for c in components], [c.mass for c in components])
end

@testset "Public reference states, rounded display tolerances" begin
    # Expected columns: density, Z, Ares, Hres, Sres(T,rho).
    # These are validation data only and are never used by the implementation.
    rows = [
        ((nitrogen,), 298.15, 1e6, [1.0], 0.0,
         (404.64, 0.9969, -7.9182, -68.22, -0.1768)),
        ((methane,), 298.15, 1e7, [1.0], 0.0,
         (4815.90, 0.8376, -478.8895, -1693.05, -2.7223)),
        ((propane,), 423.15, 1e7, [1.0], 0.0,
         (5864.61, 0.4847, -2836.5004, -8681.56, -9.5284)),
        ((hexane,), 548.15, 1e7, [1.0], 0.0,
         (4475.52, 0.4903, -5208.2323, -17111.90, -17.4778)),
        ((nitrogen, methane), 298.15, 8e6, [0.5, 0.5], 0.03,
         (3431.49, 0.9405, -177.2957, -837.18, -1.7182)),
        ((methane, propane), 423.15, 8e6, [0.25, 0.75], 0.0,
         (3259.66, 0.6976, -1287.0971, -4100.81, -4.1349)),
        ((propane, hexane), 548.15, 8e6, [0.75, 0.25], 0.0,
         (2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)),
    ]
    for (components, T, P, x, interaction, reference) in rows
        m, sigma, energy, mass = vectors(components)
        n = length(x)
        kij = zeros(n, n)
        if n == 2
            kij[1, 2] = kij[2, 1] = interaction
        end
        state = evaluate_state(T, P, x, m, sigma, energy, mass, kij, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, reference[1]; rtol=5e-4, atol=0.03)
        @test isapprox(state.Z, reference[2]; atol=2e-4)
        @test isapprox(state.Ares_J_mol, reference[3]; rtol=1e-3, atol=0.15)
        @test isapprox(state.Hres_J_mol, reference[4]; rtol=1e-3, atol=0.4)
        @test isapprox(state.Sres_J_mol_K, reference[5]; rtol=2e-3, atol=0.003)

        back = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, energy, kij)
        @test back.converged
        @test isapprox(back.P_Pa, P; rtol=3e-8, atol=2e-5)
        @test isapprox(state.Gres_J_mol,
                       state.Hres_J_mol - T * state.Sres_TP_J_mol_K;
                       rtol=2e-11, atol=1e-8)
        @test isapprox(sum(x .* state.lnphi) * R * T,
                       state.Gres_J_mol; rtol=2e-11, atol=1e-8)
    end
end

@testset "Independent thermodynamic derivatives and limits" begin
    m, sigma, energy, mass = vectors((nitrogen, methane))
    x = [0.3, 0.7]
    kij = [0.0 0.03; 0.03 0.0]
    T = 250.0
    rho = 2500.0
    result = evaluate_pressure(T, rho, x, m, sigma, energy, kij)
    h = rho * 1e-5
    am = evaluate_pressure(T, rho - h, x, m, sigma, energy, kij).Ares_J_mol
    ap = evaluate_pressure(T, rho + h, x, m, sigma, energy, kij).Ares_J_mol
    @test isapprox(result.Z, 1 + rho * (ap - am) / (2 * h * R * T);
                   rtol=2e-8)
    zero_state = evaluate_pressure(T, 0.0, x, m, sigma, energy, kij)
    @test zero_state.P_Pa == 0.0
    @test zero_state.Z == 1.0
    @test zero_state.Ares_J_mol == 0.0

    state = evaluate_state(T, 2e6, x, m, sigma, energy, mass, kij, "stable")
    @test state.converged
    ht = T * 1e-4
    aminus = evaluate_pressure(T - ht, state.rho_mol_m3, x, m, sigma, energy, kij).Ares_J_mol
    aplus = evaluate_pressure(T + ht, state.rho_mol_m3, x, m, sigma, energy, kij).Ares_J_mol
    @test isapprox(state.Sres_J_mol_K, -(aplus - aminus) / (2 * ht); rtol=2e-7)

    permuted = evaluate_state(T, 2e6, reverse(x), reverse(m), reverse(sigma),
                             reverse(energy), reverse(mass), kij, "stable")
    @test permuted.converged
    @test isapprox(state.rho_mol_m3, permuted.rho_mol_m3; rtol=2e-12)
    @test isapprox(state.lnphi, reverse(permuted.lnphi); rtol=2e-11, atol=1e-11)

    diluted = evaluate_state(300.0, 1.0, x, m, sigma, energy, mass, kij, "vapor")
    @test diluted.converged
    @test isapprox(diluted.Z, 1.0; atol=1e-6)
    @test maximum(abs, diluted.lnphi) < 1e-6
end

@testset "Binary bubble fugacity equality" begin
    m, sigma, energy, mass = vectors((nitrogen, methane))
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    bubble = bubble_point(110.0, x, m, sigma, energy, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-14)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        liquid = evaluate_state(110.0, bubble.P_Pa, x, m, sigma, energy, mass, kij, "liquid")
        vapor = evaluate_state(110.0, bubble.P_Pa, bubble.y_vapor,
                               m, sigma, energy, mass, kij, "vapor")
        @test liquid.converged && vapor.converged
        @test maximum(abs, log.(x) .+ liquid.lnphi .-
                            log.(bubble.y_vapor) .- vapor.lnphi) < 2e-7
    end
end

@testset "Clear input rejection" begin
    m, sigma, energy, mass = vectors((nitrogen, methane))
    kij = zeros(2, 2)
    @test_throws ArgumentError evaluate_pressure(0, 100, [0.5, 0.5], m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(300, -1, [0.5, 0.5], m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(300, 100, [0.2, 0.2], m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(300, 100, [-0.1, 1.1], m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(300, 100, [0.5, 0.5], m, sigma, energy, zeros(1, 1))
    @test_throws ArgumentError evaluate_pressure(300, 100, [0.5, 0.5], m, sigma, energy, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(300, 0, [0.5, 0.5], m, sigma, energy, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300, 1e5, [0.5, 0.5], m, sigma, energy, mass, kij, "unknown")
end