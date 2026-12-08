using Test
using TitanPCSAFT

const Rgas = 8.31446261815324

const nitrogen = (1.2414, 3.2992, 89.223, 28.0134)
const methane = (1.0000, 3.7039, 150.030, 16.0425)
const propane = (2.0020, 3.6184, 208.110, 44.0956)
const hexane = (3.0576, 3.7983, 236.770, 86.1754)

function parameters(species, k)
    m = [p[1] for p in species]
    sigma = [p[2] for p in species]
    energy = [p[3] for p in species]
    mass = [p[4] for p in species]
    kij = length(species) == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
    return m, sigma, energy, mass, kij
end

@testset "Public homogeneous reference states" begin
    # T in K, P in bar, x1, density, Z, Ares, Hres, Sres.
    cases = [
        ((nitrogen,), 0.0, 298.15, 10.0, 1.0, 404.64, 0.9969, -7.9182, -68.22, -0.1768),
        ((nitrogen,), 0.0, 298.15, 100.0, 1.0, 4062.73, 0.9929, -50.5755, -608.18, -1.8113),
        ((methane,), 0.0, 298.15, 10.0, 1.0, 411.07, 0.9813, -46.8815, -163.74, -0.2367),
        ((methane,), 0.0, 298.15, 100.0, 1.0, 4815.90, 0.8376, -478.8895, -1693.05, -2.7223),
        ((propane,), 0.0, 423.15, 10.0, 1.0, 301.06, 0.9441, -199.8159, -615.21, -0.5170),
        ((propane,), 0.0, 423.15, 100.0, 1.0, 5864.61, 0.4847, -2836.5004, -8681.56, -9.5284),
        ((hexane,), 0.0, 548.15, 10.0, 1.0, 243.31, 0.9018, -462.6493, -1444.48, -0.9745),
        ((hexane,), 0.0, 548.15, 100.0, 1.0, 4475.52, 0.4903, -5208.2323, -17111.90, -17.4778),
        ((nitrogen, methane), 0.03, 298.15, 20.0, 0.5, 822.09, 0.9814, -47.8709, -216.35, -0.4103),
        ((nitrogen, methane), 0.03, 298.15, 80.0, 0.25, 3561.67, 0.9061, -269.2326, -1067.81, -1.8976),
        ((nitrogen, methane), 0.03, 298.15, 80.0, 0.5, 3431.49, 0.9405, -177.2957, -837.18, -1.7182),
        ((nitrogen, methane), 0.03, 298.15, 80.0, 0.75, 3333.73, 0.9680, -103.8937, -651.16, -1.5698),
        ((methane, propane), 0.0, 423.15, 20.0, 0.5, 596.37, 0.9532, -169.1060, -580.44, -0.5830),
        ((methane, propane), 0.0, 423.15, 80.0, 0.25, 3259.66, 0.6976, -1287.0971, -4100.81, -4.1349),
        ((methane, propane), 0.0, 423.15, 80.0, 0.5, 2751.76, 0.8263, -706.2933, -2441.60, -2.6569),
        ((methane, propane), 0.0, 423.15, 80.0, 0.75, 2483.84, 0.9155, -339.8320, -1374.14, -1.7414),
        ((propane, hexane), 0.0, 548.15, 20.0, 0.5, 491.64, 0.8926, -512.7661, -1676.75, -1.2304),
        ((propane, hexane), 0.0, 548.15, 80.0, 0.25, 3525.82, 0.4978, -3623.4371, -11748.81, -10.6481),
        ((propane, hexane), 0.0, 548.15, 80.0, 0.5, 2820.63, 0.6223, -2363.0848, -7785.79, -6.7525),
        ((propane, hexane), 0.0, 548.15, 80.0, 0.75, 2363.49, 0.7427, -1472.5881, -5068.77, -4.4211)
    ]

    for row in cases
        species, k, T, pbar, x1, rho, z, A, H, S = row
        m, sigma, energy, mass, kij = parameters(species, k)
        x = length(m) == 1 ? [1.0] : [x1, 1.0 - x1]
        P = pbar * 1.0e5
        state = evaluate_state(T, P, x, m, sigma, energy, mass, kij, "stable")
        @test state.converged
        @test isapprox(state.rho_mol_m3, rho; rtol=5e-4, atol=0.02)
        @test isapprox(state.Z, z; rtol=5e-4, atol=1e-4)
        @test isapprox(state.Ares_J_mol, A; rtol=1e-3, atol=0.03)
        @test isapprox(state.Hres_J_mol, H; rtol=1e-3, atol=0.05)
        @test isapprox(state.Sres_J_mol_K, S; rtol=1e-3, atol=3e-4)
        fixed = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, energy, kij)
        @test isapprox(fixed.P_Pa, P; rtol=1e-10)
        @test isapprox(fixed.Ares_J_mol, state.Ares_J_mol; rtol=1e-11)
        @test isapprox(sum(x .* state.lnphi),
                       state.Ares_J_mol / (Rgas * T) + state.Z - 1 - log(state.Z);
                       atol=1e-11)
    end
end

@testset "Derivatives, symmetry and dilute limit" begin
    m, sigma, energy, mass, kij = parameters((nitrogen, methane), 0.03)
    x = [0.27, 0.73]
    T = 245.0
    rho = 3200.0
    p = evaluate_pressure(T, rho, x, m, sigma, energy, kij)
    h = rho * 1e-5
    am = evaluate_pressure(T, rho-h, x, m, sigma, energy, kij).Ares_J_mol
    ap = evaluate_pressure(T, rho+h, x, m, sigma, energy, kij).Ares_J_mol
    @test isapprox(p.Z - 1, rho * (ap-am) / (2h * Rgas * T); rtol=1e-7)

    state = evaluate_state(T, p.P_Pa, x, m, sigma, energy, mass, kij, "stable")
    dt = T * 1e-5
    at1 = evaluate_pressure(T-dt, rho, x, m, sigma, energy, kij).Ares_J_mol
    at2 = evaluate_pressure(T+dt, rho, x, m, sigma, energy, kij).Ares_J_mol
    @test isapprox(state.Sres_J_mol_K, -(at2-at1)/(2dt); rtol=1e-7)
    @test isapprox(state.Hres_J_mol,
                   state.Ares_J_mol + T * state.Sres_J_mol_K +
                   Rgas * T * (state.Z - 1); rtol=1e-11)

    dx = 1e-5
    ax1 = evaluate_pressure(T, rho, x .- [dx, -dx], m, sigma, energy, kij).Ares_J_mol
    ax2 = evaluate_pressure(T, rho, x .+ [dx, -dx], m, sigma, energy, kij).Ares_J_mol
    @test isapprox(state.lnphi[1] - state.lnphi[2],
                   (ax2 - ax1) / (2dx * Rgas * T); rtol=1e-7)

    swapped = evaluate_state(T, p.P_Pa, reverse(x), reverse(m),
                             reverse(sigma), reverse(energy), reverse(mass),
                             kij[[2,1], [2,1]], "stable")
    @test isapprox(state.rho_mol_m3, swapped.rho_mol_m3; rtol=1e-11)
    @test isapprox(state.lnphi, reverse(swapped.lnphi); atol=1e-11)

    dilute = evaluate_pressure(300.0, 1e-6, x, m, sigma, energy, kij)
    @test abs(dilute.Z - 1.0) < 1e-8
    @test abs(dilute.Ares_J_mol) < 1e-5
end

@testset "Titan phase branches and vapor-liquid equilibrium" begin
    m, sigma, energy, mass, kij = parameters((nitrogen, methane), 0.03)
    x = [0.2, 0.8]
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, energy, mass, kij, "vapor")
    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, energy, mass, kij, "liquid")
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    @test liquid.rho_kg_m3 > 100.0
    @test vapor.rho_kg_m3 < 20.0

    for x1 in (0.05, 0.2, 0.5, 0.8)
        xl = [x1, 1.0-x1]
        bubble = bubble_point(110.0, xl, m, sigma, energy, mass, kij)
        y = bubble.y_vapor
        @test bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(y), 1.0; atol=1e-13)
        @test y[1] > xl[1]
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        l = evaluate_state(110.0, bubble.P_Pa, xl, m, sigma, energy, mass, kij, "liquid")
        v = evaluate_state(110.0, bubble.P_Pa, y, m, sigma, energy, mass, kij, "vapor")
        @test isapprox(l.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol=1e-7)
        @test isapprox(v.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol=1e-7)
        @test maximum(abs.(log.(xl) .+ l.lnphi .- log.(y) .- v.lnphi)) < 1e-7
    end
end

@testset "Input rejection" begin
    m, sigma, energy, mass, kij = parameters((nitrogen, methane), 0.03)
    x = [0.2, 0.8]
    @test_throws ArgumentError evaluate_pressure(-1.0, 100.0, x, m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(90.0, 0.0, x, m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(90.0, 100.0, [0.2, 0.6], m, sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(90.0, 100.0, [-0.1, 1.1], m, sigma, energy, kij)
    @test_throws DimensionMismatch evaluate_pressure(90.0, 100.0, x, [1.0], sigma, energy, kij)
    @test_throws ArgumentError evaluate_pressure(90.0, 100.0, x, m, sigma, energy, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_state(90.0, 0.0, x, m, sigma, energy, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(90.0, 1.5e5, x, m, sigma, energy, mass, kij, "unknown")
end