using Test
using PCSAFT

const RGAS = 8.31446261815324

# These names and reference values are confined to validation.
const COMPONENTS = Dict(
    "N2" => (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    "CH4" => (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    "propane" => (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    "n-hexane" => (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

function parameters(names)
    components = [COMPONENTS[name] for name in names]
    ([c.m for c in components], [c.sigma for c in components],
     [c.epsilon for c in components], [c.mass for c in components])
end

@testset "Frozen public reference" begin
    rows = readlines(joinpath(@__DIR__, "public_reference.csv"))
    for row in rows[2:end]
        fields = split(row, ','; keepempty=true)
        id = fields[1]
        T = parse(Float64, fields[2])
        P = parse(Float64, fields[3])
        x1 = parse(Float64, fields[4])
        names = isempty(fields[6]) ? [fields[5]] : [fields[5], fields[6]]
        m, sigma, epsilon, mass = parameters(names)
        n = length(names)
        x = n == 1 ? [1.0] : [x1, 1.0 - x1]
        kij = zeros(n, n)
        if n == 2
            kij[1, 2] = kij[2, 1] = parse(Float64, fields[7])
        end
        reference = parse.(Float64, fields[8:12])
        @testset "$id" begin
            state = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
            @test state.converged
            if state.converged
                @test isapprox(state.rho_mol_m3, reference[1]; rtol=8e-4, atol=0.03)
                @test isapprox(state.Z, reference[2]; rtol=0.0, atol=2e-4)
                @test isapprox(state.Ares_J_mol, reference[3]; rtol=0.003, atol=0.12)
                @test isapprox(state.Hres_J_mol, reference[4]; rtol=0.003, atol=0.5)
                @test isapprox(state.Sres_J_mol_K, reference[5]; rtol=0.004, atol=0.008)
                pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)
                @test pressure.converged
                @test isapprox(pressure.P_Pa, P; rtol=2e-8, atol=1e-4)
                @test isapprox(sum(x .* state.lnphi),
                               state.Gres_J_mol / (RGAS * T);
                               atol=2e-10, rtol=2e-10)
            end
        end
    end
end

@testset "Dilute and zero-density limits" begin
    m, sigma, epsilon, mass = parameters(["CH4"])
    zero = evaluate_pressure(300.0, 0.0, [1.0], m, sigma, epsilon, zeros(1, 1))
    @test zero.converged
    @test zero.P_Pa == 0.0
    @test zero.Z == 1.0
    @test zero.Ares_J_mol == 0.0
    dilute = evaluate_state(300.0, 1.0, [1.0], m, sigma, epsilon,
                            mass, zeros(1, 1), "vapor")
    @test dilute.converged
    @test isapprox(dilute.Z, 1.0; atol=1e-6)
    @test isapprox(dilute.rho_mol_m3, 1.0 / (RGAS * 300.0); rtol=1e-6)
    @test abs(dilute.lnphi[1]) < 1e-6
end

@testset "Independent thermodynamic derivative checks" begin
    T = 450.0
    rho = 800.0
    x = [0.35, 0.65]
    m = [1.3, 2.7]
    sigma = [3.2, 3.9]
    epsilon = [130.0, 250.0]
    mass = [25.0, 70.0]
    kij = [0.0 0.04; 0.04 0.0]
    base = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    @test base.converged
    state = evaluate_state(T, base.P_Pa, x, m, sigma, epsilon, mass, kij, "stable")
    @test state.converged
    if state.converged
        rho = state.rho_mol_m3
        ar(temp, density, composition) =
            evaluate_pressure(temp, density, composition, m, sigma, epsilon, kij).Ares_J_mol /
            (RGAS * temp)
        dr = rho * 1.0e-4
        derivative_rho = (ar(T, rho + dr, x) - ar(T, rho - dr, x)) / (2.0 * dr)
        @test isapprox(state.Z, 1.0 + rho * derivative_rho; rtol=1e-7, atol=1e-8)
        dT = 0.01
        derivative_T = (ar(T + dT, rho, x) - ar(T - dT, rho, x)) / (2.0 * dT)
        numerical_H = RGAS * T * (-T * derivative_T + state.Z - 1.0)
        @test isapprox(state.Hres_J_mol, numerical_H; rtol=2e-7, atol=1e-5)
        @test isapprox(state.Sres_J_mol_K,
                       (state.Hres_J_mol - state.Ares_J_mol) / T -
                       RGAS * (state.Z - 1.0); atol=1e-10)
        @test isapprox(state.Sres_PT_J_mol_K,
                       state.Sres_J_mol_K + RGAS * log(state.Z); atol=1e-10)
        dn = 1.0e-5
        for i in 1:2
            plus = copy(x)
            minus = copy(x)
            plus[i] += dn
            minus[i] -= dn
            plus ./= 1.0 + dn
            minus ./= 1.0 - dn
            extensive_plus = (1.0 + dn) * ar(T, rho * (1.0 + dn), plus)
            extensive_minus = (1.0 - dn) * ar(T, rho * (1.0 - dn), minus)
            numerical_mu = (extensive_plus - extensive_minus) / (2.0 * dn)
            @test isapprox(state.lnphi[i] + log(state.Z), numerical_mu;
                           rtol=2e-6, atol=2e-7)
        end
        order = [2, 1]
        reversed = evaluate_state(T, base.P_Pa, x[order], m[order], sigma[order],
                                  epsilon[order], mass[order], kij[order, order], "stable")
        @test reversed.converged
        @test isapprox(reversed.rho_mol_m3, state.rho_mol_m3; rtol=1e-9)
        @test isapprox(reversed.Hres_J_mol, state.Hres_J_mol; rtol=1e-9, atol=1e-8)
        @test isapprox(reversed.lnphi[order], state.lnphi; rtol=1e-9, atol=1e-9)
    end
end

@testset "Multiple pure-fluid roots" begin
    m, sigma, epsilon, mass = parameters(["CH4"])
    args = (150.0, 1.0e6, [1.0], m, sigma, epsilon, mass, zeros(1, 1))
    vapor = evaluate_state(args..., "vapor")
    liquid = evaluate_state(args..., "liquid")
    stable = evaluate_state(args..., "stable")
    @test vapor.converged && liquid.converged && stable.converged
    if vapor.converged && liquid.converged && stable.converged
        @test liquid.rho_mol_m3 > vapor.rho_mol_m3
        @test stable.Gres_J_mol <= min(vapor.Gres_J_mol, liquid.Gres_J_mol) + 1e-6
    end
end

function check_bubble(T, x, names)
    m, sigma, epsilon, mass = parameters(names)
    kij = zeros(length(x), length(x))
    bubble = bubble_point(T, x, m, sigma, epsilon, mass, kij)
    @test bubble.converged
    if bubble.converged
        @test bubble.P_Pa > 0.0
        @test isapprox(sum(bubble.y_vapor), 1.0; atol=1e-14)
        @test all(y -> y >= 0.0, bubble.y_vapor)
        @test bubble.rho_liquid_mol_m3 > bubble.rho_vapor_mol_m3
        lp = evaluate_pressure(T, bubble.rho_liquid_mol_m3, x, m, sigma, epsilon, kij)
        vp = evaluate_pressure(T, bubble.rho_vapor_mol_m3, bubble.y_vapor,
                               m, sigma, epsilon, kij)
        @test isapprox(lp.P_Pa, vp.P_Pa; rtol=1e-7, atol=1e-4)
        liquid = evaluate_state(T, bubble.P_Pa, x, m, sigma, epsilon, mass, kij, "liquid")
        vapor = evaluate_state(T, bubble.P_Pa, bubble.y_vapor,
                               m, sigma, epsilon, mass, kij, "vapor")
        @test liquid.converged && vapor.converged
        if liquid.converged && vapor.converged
            for i in eachindex(x)
                if x[i] > 0.0
                    @test abs(log(x[i]) + liquid.lnphi[i] -
                              log(bubble.y_vapor[i]) - vapor.lnphi[i]) < 2e-6
                else
                    @test bubble.y_vapor[i] == 0.0
                end
            end
        end
    end
end

@testset "Vapor-liquid equilibrium" begin
    check_bubble(150.0, [1.0, 0.0], ["CH4", "propane"])
    check_bubble(350.0, [0.4, 0.6], ["propane", "n-hexane"])
end

@testset "Input validation" begin
    m, sigma, epsilon, mass = parameters(["CH4"])
    k = zeros(1, 1)
    @test_throws DomainError evaluate_pressure(-1.0, 10.0, [1.0], m, sigma, epsilon, k)
    @test_throws DomainError evaluate_pressure(300.0, -1.0, [1.0], m, sigma, epsilon, k)
    @test_throws DomainError evaluate_state(300.0, 0.0, [1.0], m, sigma, epsilon, mass, k, "stable")
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.8], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [0.5, 0.5], m, sigma, epsilon, k)
    @test_throws ArgumentError evaluate_pressure(300.0, 1.0, [1.0], m, sigma, epsilon, ones(1, 1))
    @test_throws ArgumentError evaluate_state(300.0, 1e5, [1.0], m, sigma, epsilon, mass, k, "unknown")
    # Segment counts below one are legitimate model parameters.
    p = evaluate_pressure(300.0, 100.0, [1.0], [0.9285], [3.4784], [122.23], k)
    @test p.converged
end