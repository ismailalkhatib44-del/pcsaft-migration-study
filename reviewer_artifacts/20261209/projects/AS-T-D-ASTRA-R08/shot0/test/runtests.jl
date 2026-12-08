using Test
using TitanPCSAFT

const PARAMETERS = Dict(
    "N2" => (m = 1.2414, sigma = 3.2992, epsilon = 89.2230, mass = 28.0134),
    "CH4" => (m = 1.0000, sigma = 3.7039, epsilon = 150.0300, mass = 16.0425),
    "propane" => (m = 2.0020, sigma = 3.6184, epsilon = 208.1100, mass = 44.0956),
    "n-hexane" => (m = 3.0576, sigma = 3.7983, epsilon = 236.7700, mass = 86.1754)
)

function parameters(names)
    rows = [PARAMETERS[name] for name in names]
    return (
        m = [row.m for row in rows],
        sigma = [row.sigma for row in rows],
        epsilon = [row.epsilon for row in rows],
        mass = [row.mass for row in rows]
    )
end

@testset "Public reference states" begin
    rows = readlines(joinpath(@__DIR__, "public_states.csv"))
    for line in rows[2:end]
        isempty(strip(line)) && continue
        fields = split(line, ','; keepempty = true)
        id = fields[1]
        T = parse(Float64, fields[2])
        P = parse(Float64, fields[3])
        x1 = parse(Float64, fields[4])
        names = isempty(fields[6]) ? [String(fields[5])] :
                                    [String(fields[5]), String(fields[6])]
        p = parameters(names)
        x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
        k = parse(Float64, fields[7])
        kij = length(names) == 1 ? zeros(1, 1) : [0.0 k; k 0.0]
        expected = parse.(Float64, fields[8:12])

        @testset "$id" begin
            state = evaluate_state(
                T, P, x, p.m, p.sigma, p.epsilon, p.mass, kij, "stable"
            )
            @test state.converged
            @test isapprox(state.rho_mol_m3, expected[1]; rtol = 3.0e-4, atol = 0.03)
            @test isapprox(state.Z, expected[2]; rtol = 3.0e-4, atol = 8.0e-5)
            @test isapprox(state.Ares_J_mol, expected[3]; rtol = 5.0e-4, atol = 0.08)
            @test isapprox(state.Hres_J_mol, expected[4]; rtol = 5.0e-4, atol = 0.25)
            @test isapprox(state.Sres_J_mol_K, expected[5]; rtol = 8.0e-4, atol = 0.006)

            back = evaluate_pressure(
                T, state.rho_mol_m3, x, p.m, p.sigma, p.epsilon, kij
            )
            @test back.converged
            @test isapprox(back.P_Pa, P; rtol = 5.0e-8)
            @test isapprox(back.Ares_J_mol, state.Ares_J_mol; rtol = 1.0e-11, atol = 1.0e-9)
            @test isapprox(
                state.Gres_J_mol / (R * T),
                sum(x .* state.lnphi);
                rtol = 1.0e-10, atol = 1.0e-11
            )
        end
    end
end

@testset "Thermodynamic derivatives and parameterization" begin
    # These parameters are independent of the public reference case identifiers.
    T = 410.0
    P = 3.2e6
    x = [0.31, 0.69]
    m = [1.13, 1.72]
    sigma = [3.61, 3.83]
    epsilon = [143.0, 193.0]
    mass = [19.0, 34.0]
    kij = [0.0 0.017; 0.017 0.0]

    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    rho = s.rho_mol_m3

    hT = T * 2.0e-5
    ap = evaluate_pressure(T + hT, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    am = evaluate_pressure(T - hT, rho, x, m, sigma, epsilon, kij).Ares_J_mol
    entropy_from_derivative = -(ap - am) / (2.0 * hT)
    @test isapprox(entropy_from_derivative, s.Sres_J_mol_K; rtol = 3.0e-6, atol = 1.0e-7)
    @test isapprox(
        s.Hres_J_mol,
        s.Ares_J_mol + T * s.Sres_J_mol_K + R * T * (s.Z - 1.0);
        rtol = 1.0e-12, atol = 1.0e-9
    )
    @test isapprox(
        s.Sres_PT_J_mol_K,
        s.Sres_J_mol_K + R * log(s.Z);
        atol = 1.0e-12
    )
    @test isapprox(
        s.Gres_J_mol,
        s.Hres_J_mol - T * s.Sres_PT_J_mol_K;
        rtol = 1.0e-12, atol = 1.0e-9
    )

    hrho = rho * 2.0e-5
    arplus = evaluate_pressure(T, rho + hrho, x, m, sigma, epsilon, kij).Ares_J_mol
    arminus = evaluate_pressure(T, rho - hrho, x, m, sigma, epsilon, kij).Ares_J_mol
    Z_from_derivative = 1.0 + rho * (arplus - arminus) / (2.0 * hrho * R * T)
    @test isapprox(Z_from_derivative, s.Z; rtol = 3.0e-7, atol = 1.0e-8)

    # Differentiate total residual Helmholtz energy with respect to component
    # mole amounts at fixed total volume. This independently checks mu_res.
    volume = 1.0 / rho
    function total_residual_energy(amounts)
        total = sum(amounts)
        composition = amounts / total
        return total * evaluate_pressure(
            T, total / volume, composition, m, sigma, epsilon, kij
        ).Ares_J_mol
    end
    for i in eachindex(x)
        delta = 2.0e-6
        plus = copy(x)
        minus = copy(x)
        plus[i] += delta
        minus[i] -= delta
        mu = (total_residual_energy(plus) - total_residual_energy(minus)) /
             (2.0 * delta * R * T)
        @test isapprox(mu, s.lnphi[i] + log(s.Z); rtol = 3.0e-6, atol = 2.0e-7)
    end

    perm = [2, 1]
    reversed = evaluate_state(
        T, P, x[perm], m[perm], sigma[perm], epsilon[perm],
        mass[perm], kij[perm, perm], "stable"
    )
    @test isapprox(reversed.rho_mol_m3, rho; rtol = 1.0e-10)
    @test isapprox(reversed.lnphi, s.lnphi[perm]; rtol = 1.0e-9, atol = 1.0e-10)
    @test isapprox(reversed.Hres_J_mol, s.Hres_J_mol; rtol = 1.0e-10)

    different_mass = evaluate_state(
        T, P, x, m, sigma, epsilon, 2.0 .* mass, kij, "stable"
    )
    @test isapprox(different_mass.rho_mol_m3, rho; rtol = 1.0e-12)
    @test isapprox(different_mass.rho_kg_m3, 2.0 * s.rho_kg_m3; rtol = 1.0e-12)
end

@testset "Dilute limits and zero composition" begin
    m = [1.0, 1.6]
    sigma = [3.7, 3.5]
    epsilon = [150.0, 191.0]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.4, 0.6]

    zero_density = evaluate_pressure(300.0, 0.0, x, m, sigma, epsilon, kij)
    @test zero_density.P_Pa == 0.0
    @test zero_density.Z == 1.0
    @test zero_density.Ares_J_mol == 0.0

    dilute = evaluate_state(
        300.0, 0.01, x, m, sigma, epsilon, [16.0, 30.0], kij, "vapor"
    )
    @test isapprox(dilute.Z, 1.0; atol = 1.0e-7)
    @test maximum(abs, dilute.lnphi) < 1.0e-7
    @test abs(dilute.Ares_J_mol) < 1.0e-3
    @test abs(dilute.Hres_J_mol) < 1.0e-3

    endpoint = evaluate_pressure(300.0, 900.0, [1.0, 0.0], m, sigma, epsilon, kij)
    pure = evaluate_pressure(300.0, 900.0, [1.0], [m[1]], [sigma[1]], [epsilon[1]], zeros(1, 1))
    @test isapprox(endpoint.P_Pa, pure.P_Pa; rtol = 1.0e-12)
    @test isapprox(endpoint.Ares_J_mol, pure.Ares_J_mol; rtol = 1.0e-12)
end

@testset "Titan liquid and vapor branches" begin
    p = parameters(["N2", "CH4"])
    x = [0.2, 0.8]
    kij = [0.0 0.03; 0.03 0.0]
    T = 110.0
    P = 1.0e5
    vapor = evaluate_state(T, P, x, p.m, p.sigma, p.epsilon, p.mass, kij, "vapor")
    liquid = evaluate_state(T, P, x, p.m, p.sigma, p.epsilon, p.mass, kij, "liquid")
    stable = evaluate_state(T, P, x, p.m, p.sigma, p.epsilon, p.mass, kij, "stable")
    @test liquid.rho_mol_m3 > vapor.rho_mol_m3
    @test stable.Gres_J_mol <= min(liquid.Gres_J_mol, vapor.Gres_J_mol) + 1.0e-6
end

@testset "Binary bubble point and endpoint saturation" begin
    p = parameters(["N2", "CH4"])
    kij = [0.0 0.03; 0.03 0.0]
    T = 110.0

    for x in ([0.2, 0.8], [0.0, 1.0])
        bubble = bubble_point(T, x, p.m, p.sigma, p.epsilon, p.mass, kij)
        @test bubble.converged
        if bubble.converged
            @test bubble.P_Pa > 0.0
            @test isapprox(sum(bubble.y_vapor), 1.0; atol = 1.0e-12)
            @test all(v -> 0.0 <= v <= 1.0, bubble.y_vapor)
            @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3

            liquid = evaluate_state(
                T, bubble.P_Pa, x, p.m, p.sigma, p.epsilon, p.mass, kij, "liquid"
            )
            vapor = evaluate_state(
                T, bubble.P_Pa, bubble.y_vapor,
                p.m, p.sigma, p.epsilon, p.mass, kij, "vapor"
            )
            @test isapprox(liquid.rho_mol_m3, bubble.rho_liquid_mol_m3; rtol = 3.0e-5)
            @test isapprox(vapor.rho_mol_m3, bubble.rho_vapor_mol_m3; rtol = 3.0e-5)
            for i in eachindex(x)
                if x[i] > 0.0
                    mismatch = log(x[i]) + liquid.lnphi[i] -
                               log(bubble.y_vapor[i]) - vapor.lnphi[i]
                    @test abs(mismatch) < 3.0e-6
                else
                    @test bubble.y_vapor[i] == 0.0
                end
            end
        end
    end
end

@testset "Input validation" begin
    x = [0.3, 0.7]
    m = [1.0, 1.6]
    sigma = [3.7, 3.5]
    epsilon = [150.0, 191.0]
    mass = [16.0, 30.0]
    kij = [0.0 0.03; 0.03 0.0]

    @test_throws ArgumentError evaluate_state(0.0, 1.0e5, x, m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 0.0, x, m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, x, m, sigma, epsilon, mass, kij, "unknown")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [0.2, 0.2], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, [-0.1, 1.1], m, sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, x, [1.0], sigma, epsilon, mass, kij, "stable")
    @test_throws ArgumentError evaluate_state(300.0, 1.0e5, x, m, sigma, epsilon, [16.0], kij, "stable")
    @test_throws ArgumentError evaluate_pressure(300.0, -1.0, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, m, sigma, epsilon, [0.0 0.1; 0.2 0.0])
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, m, sigma, epsilon, [0.1 0.0; 0.0 0.0])
    @test_throws ArgumentError evaluate_pressure(NaN, 1.0, x, m, sigma, epsilon, kij)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, x, [-1.0, 1.6], sigma, epsilon, kij)
    @test_throws DomainError evaluate_pressure(300.0, 1.0e8, x, m, sigma, epsilon, kij)
end