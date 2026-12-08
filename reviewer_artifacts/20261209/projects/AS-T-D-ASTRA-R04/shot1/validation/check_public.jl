using TitanPCSAFT
using Printf

# Supplied component parameters. These are inputs to validation only.
const COMPONENTS = Dict(
    "N2"       => (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    "CH4"      => (mass=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    "propane"  => (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    "n-hexane" => (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770),
)

function main()
    filename = joinpath(@__DIR__, "public_reference.csv")
    lines = readlines(filename)
    println("Differences are calculated minus supplied reference.")
    println("rho_rel is dimensionless; dA and dH are J/mol; dS is J/(mol K).")
    println("Entropy uses the ideal gas at the same temperature and density.")
    println("ref_S_defect = reference S minus S(T,rho) implied by reference A,H,Z.")
    println("The references are rounded; caloric consistency is assessed separately.")
    println()
    @printf("%-7s %12s %12s %12s %12s %12s %14s\n",
        "case", "rho_rel", "dZ", "dA", "dH", "dS", "ref_S_defect")

    failures = 0
    for line in lines[2:end]
        isempty(strip(line)) && continue
        fields = split(line, ','; keepempty=true)
        length(fields) == 12 || error("unexpected public-reference row format")
        case_id = fields[1]
        T = parse(Float64, fields[2])
        P = parse(Float64, fields[3])
        x1 = parse(Float64, fields[4])
        names = isempty(fields[6]) ? [fields[5]] : [fields[5], fields[6]]
        components = [COMPONENTS[name] for name in names]
        x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
        m = [c.m for c in components]
        sigma = [c.sigma for c in components]
        epsilon = [c.epsilon for c in components]
        masses = [c.mass for c in components]
        kij = zeros(length(names), length(names))
        if length(names) == 2
            kij[1, 2] = parse(Float64, fields[7])
            kij[2, 1] = kij[1, 2]
        end
        rho_ref = parse(Float64, fields[8])
        z_ref = parse(Float64, fields[9])
        a_ref = parse(Float64, fields[10])
        h_ref = parse(Float64, fields[11])
        s_ref = parse(Float64, fields[12])
        implied_s = (h_ref - a_ref) / T -
                    TitanPCSAFT.R * (z_ref - 1.0)
        result = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "stable")
        if !result.converged
            failures += 1
            println(case_id, " FAILED: ", result.message)
            continue
        end
        @printf("%-7s %12.4e %12.4e %12.4e %12.4e %12.4e %14.4e\n",
            case_id,
            result.rho_mol_m3 / rho_ref - 1.0,
            result.Z - z_ref,
            result.Ares_J_mol - a_ref,
            result.Hres_J_mol - h_ref,
            result.Sres_J_mol_K - s_ref,
            s_ref - implied_s)
    end
    println()
    println("State-solver failures: ", failures)
    println("This script reports comparisons; it does not fit or modify the EOS.")
    failures == 0 || error("one or more public-state calculations did not converge")
end

main()