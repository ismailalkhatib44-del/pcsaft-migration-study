using Test
using PCSAFT

# Names and reference identifiers occur only in tests, never in the model.
const COMPONENTS = Dict(
    "N2" => (1.2414, 3.2992, 89.223, 28.0134),
    "CH4" => (1.0, 3.7039, 150.030, 16.0425),
    "propane" => (2.0020, 3.6184, 208.110, 44.0956),
    "hexane" => (3.0576, 3.7983, 236.770, 86.1754),
)

function fixture(names)
    rows = [COMPONENTS[name] for name in names]
    m = [row[1] for row in rows]
    sigma = [row[2] for row in rows]
    epsilon = [row[3] for row in rows]
    mass = [row[4] for row in rows]
    K = zeros(length(rows), length(rows))
    if length(rows) == 2 && Set(names) == Set(["N2", "CH4"])
        K[1, 2] = K[2, 1] = 0.03
    end
    return m, sigma, epsilon, mass, K
end

states = Dict{String, Any}()

@testset "Public density, energy and fixed-density entropy" begin
    for line in readlines(joinpath(@__DIR__, "public_states.csv"))[2:end]
        fields = split(line, ','; keepempty = true)
        id = fields[1]
        T = parse(Float64, fields[2]) + 273.15
        P = parse(Float64, fields[3]) * 1e5
        x1 = parse(Float64, fields[4])
        names = isempty(fields[6]) ? [fields[5]] : [fields[5], fields[6]]
        x = length(names) == 1 ? [1.0] : [x1, 1 - x1]
        m, sigma, epsilon, mass, K = fixture(names)
        reference = parse.(Float64, fields[7:11])
        state = evaluate_state(T, P, x, m, sigma, epsilon, mass, K, "stable")
        states[id] = state
        @test state.converged
        if state.converged
            @test isapprox(state.rho_mol_m3, reference[1]; rtol = 5e-4, atol = 0.1)
            @test isapprox(state.Z, reference[2]; rtol = 5e-4, atol = 5e-5)
            @test isapprox(state.Ares_J_mol, reference[3]; rtol = 1e-3, atol = 0.1)
            @test isapprox(state.Hres_J_mol, reference[4]; rtol = 1e-3, atol = 0.2)
            @test isapprox(state.Sres_J_mol_K, reference[5]; rtol = 3e-3, atol = 0.002)

            pressure = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, K)
            @test pressure.converged
            @test isapprox(pressure.P_Pa, P; rtol = 1e-8, atol = 1e-5)
            @test isapprox(pressure.Z, state.Z; rtol = 1e-12)
            @test isapprox(state.Hres_J_mol - T * state.Sres_TP_J_mol_K,
                           state.Gres_J_mol; rtol = 1e-10, atol = 1e-8)
            @test isapprox(sum(x .* state.lnphi),
                           state.Gres_J_mol / (R * T); rtol = 1e-10, atol = 1e-11)

            # Independent numerical density derivative checks the analytic Z.
            h = state.rho_mol_m3 * 1e-4
            plus = evaluate_pressure(T, state.rho_mol_m3 + h,
                                     x, m, sigma, epsilon, K)
            minus = evaluate_pressure(T, state.rho_mol_m3 - h,
                                      x, m, sigma, epsilon, K)
            derivative = (plus.Ares_J_mol - minus.Ares_J_mol) / (2 * h)
            inferred_Z = 1 + state.rho_mol_m3 * derivative / (R * T)
            @test isapprox(inferred_Z, state.Z; rtol = 2e-6, atol = 2e-7)
        end
    end
end

@testset "Public fugacity coefficients" begin
    references = (
        ("PUB-09", 0.99638409300051378, 0.96594491322778897),
        ("PUB-10", 1.0085434844332986, 0.86816902826881492),
        ("PUB-11", 0.99261692620723663, 0.87639600879985691),
        ("PUB-12", 0.98428009751892209, 0.8886797414182882),
        ("PUB-13", 1.0040696264200901, 0.90671171562744468),
        ("PUB-14", 1.137034581456116, 0.63532219578890803),
    )
    for (id, phi1, phi2) in references
        state = states[id]
        @test state.converged
        if state.converged
            phi = exp.(state.lnphi)
            @test isapprox(phi[1], phi1; rtol = 0.001, atol = 1e-5)
            @test isapprox(phi[2], phi2; rtol = 0.001, atol = 1e-5)
        end
    end
end

@testset "Public binary bubble points" begin
    references = (
        (110.0, "N2", "CH4", 0.2, 472579.46698263625,
         0.8243041722003566, 26193.127074656597, 566.9511016425299),
        (110.0, "N2", "CH4", 0.5, 852398.2826599112,
         0.9179732310657825, 25429.619792173275, 1104.2535359385286),
        (110.0, "N2", "CH4", 0.8, 1181814.649573612,
         0.9631577839247548, 23920.71290166181, 1657.1571345689167),
        (230.0, "CH4", "propane", 0.2, 1896717.7223157017,
         0.9344545956945454, 14056.40663214564, 1111.4098042329963),
        (230.0, "CH4", "propane", 0.5, 4772200.340716228,
         0.9575369907804114, 15309.891320543467, 3442.9827935899625),
        (230.0, "CH4", "propane", 0.65, 6287002.442730186,
         0.9527438055981285, 15545.320036513773, 5413.734386659328),
        (320.0, "propane", "hexane", 0.2, 303604.0263022044,
         0.8587860522549415, 7852.118129114919, 120.03412025846812),
        (320.0, "propane", "hexane", 0.5, 730617.8159013254,
         0.956006051786532, 8788.39269658902, 307.0783460380258),
        (320.0, "propane", "hexane", 0.8, 1219911.885996888,
         0.9865035641696666, 9816.185787641556, 557.6382807353906),
    )
    for (T, c1, c2, x1, pressure, y1, liquid_density, vapor_density) in references
        m, sigma, epsilon, mass, K = fixture([c1, c2])
        result = bubble_point(T, [x1, 1 - x1], m, sigma, epsilon, mass, K)
        @test result.converged
        if result.converged
            @test abs(result.P_Pa - pressure) <= 0.005 * pressure + 1000
            @test abs(result.y_vapor[1] - y1) <= 0.001
            @test abs(result.y_vapor[2] - (1 - y1)) <= 0.001
            @test abs(result.rho_liquid_mol_m3 - liquid_density) <=
                  0.005 * liquid_density + 0.1
            @test abs(result.rho_vapor_mol_m3 - vapor_density) <=
                  0.005 * vapor_density + 0.1
            @test isapprox(sum(result.y_vapor), 1.0; atol = 1e-14)
            @test result.rho_liquid_mol_m3 > result.rho_vapor_mol_m3 > 0
            @test maximum(abs.(result.fugacity_residual)) < 2e-8
            @test abs(result.pressure_residual_liquid) < 1e-8
            @test abs(result.pressure_residual_vapor) < 1e-8
        end
    end
end

@testset "Limits, ordering and invalid inputs" begin
    m, sigma, epsilon, mass, K = fixture(["N2", "CH4"])
    zero_density = evaluate_pressure(300.0, 0.0, [0.4, 0.6], m, sigma, epsilon, K)
    @test zero_density.converged
    @test zero_density.P_Pa == 0
    @test zero_density.Z == 1
    @test zero_density.Ares_J_mol == 0

    a = evaluate_state(300.0, 2e6, [0.4, 0.6], m, sigma, epsilon, mass, K, "stable")
    b = evaluate_state(300.0, 2e6, [0.6, 0.4], reverse(m), reverse(sigma),
                       reverse(epsilon), reverse(mass), K[2:-1:1, 2:-1:1], "stable")
    @test a.converged && b.converged
    @test isapprox(a.rho_mol_m3, b.rho_mol_m3; rtol = 1e-10)
    @test isapprox(a.lnphi, reverse(b.lnphi); rtol = 1e-10, atol = 1e-11)

    endpoint = bubble_point(110.0, [0.0, 1.0], m, sigma, epsilon, mass, K)
    @test endpoint.converged
    if endpoint.converged
        @test endpoint.y_vapor == [0.0, 1.0]
        @test endpoint.rho_liquid_mol_m3 > endpoint.rho_vapor_mol_m3 > 0
    end

    @test_throws ArgumentError evaluate_state(
        0, 2e6, [0.4, 0.6], m, sigma, epsilon, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(
        300, -1, [0.4, 0.6], m, sigma, epsilon, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(
        300, 2e6, [-0.1, 1.1], m, sigma, epsilon, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(
        300, 2e6, [0.4, 0.5], m, sigma, epsilon, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(
        300, 2e6, [1.0], m, sigma, epsilon, mass, K, "stable")
    @test_throws ArgumentError evaluate_state(
        300, 2e6, [0.4, 0.6], m, sigma, epsilon, mass,
        [0.0 0.03; 0.02 0.0], "stable")
    @test_throws ArgumentError evaluate_state(
        300, 2e6, [0.4, 0.6], m, sigma, epsilon, mass, K, "unknown")
end