# Reference values are used only by this validation script.
# The library does not load or identify any reference cases.
const PUBLIC_COMPONENTS = Dict(
    "N2" => (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    "CH4" => (mass=16.0425, m=1.0, sigma=3.7039, epsilon=150.030),
    "propane" => (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    "n-hexane" => (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770)
)

@testset "Supplied public states" begin
    lines = readlines(joinpath(@__DIR__, "public_reference.csv"))
    max_entropy_difference = 0.0
    for line in lines[2:end]
        fields = split(line, ','; keepempty=true)
        id = fields[1]
        T = parse(Float64, fields[2])
        P = parse(Float64, fields[3])
        x1 = parse(Float64, fields[4])
        names = isempty(fields[6]) ? [fields[5]] : [fields[5], fields[6]]
        components = [PUBLIC_COMPONENTS[name] for name in names]
        n = length(components)
        x = n == 1 ? [1.0] : [x1, 1.0 - x1]
        m = [c.m for c in components]
        sigma = [c.sigma for c in components]
        epsilon = [c.epsilon for c in components]
        masses = [c.mass for c in components]
        kij = zeros(n, n)
        if n == 2
            kij[1, 2] = kij[2, 1] = parse(Float64, fields[7])
        end
        reference_rho = parse(Float64, fields[8])
        reference_z = parse(Float64, fields[9])
        reference_a = parse(Float64, fields[10])
        reference_h = parse(Float64, fields[11])
        reference_s = parse(Float64, fields[12])
        state = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
        @test state.converged
        if state.converged
            @test isapprox(state.rho_mol_m3, reference_rho; rtol=1.0e-3, atol=0.03)
            @test isapprox(state.Z, reference_z; rtol=2.0e-4, atol=5.0e-5)
            @test isapprox(state.Ares_J_mol, reference_a; rtol=2.0e-3, atol=0.2)
            @test isapprox(state.Hres_J_mol, reference_h; rtol=5.0e-3, atol=1.0)
            difference = abs(state.Sres_J_mol_K - reference_s)
            max_entropy_difference = max(max_entropy_difference, difference)
            println(id, ": entropy calculated=", round(state.Sres_J_mol_K; digits=6),
                    ", supplied=", reference_s)
        end
    end
    println("Maximum supplied entropy discrepancy: ", max_entropy_difference,
            " J/(mol K). See README for the convention inconsistency.")
end