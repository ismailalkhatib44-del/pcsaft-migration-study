using PCSAFT
using Printf

# Supplied parameters and public outputs are validation fixtures only.
# They are not imported by the scientific implementation.
const REFERENCE_COMPONENTS = Dict(
    "N2" => (mass=28.0134, m=1.2414, sigma=3.2992, epsilon=89.223),
    "CH4" => (mass=16.0425, m=1.0000, sigma=3.7039, epsilon=150.030),
    "propane" => (mass=44.0956, m=2.0020, sigma=3.6184, epsilon=208.110),
    "n-hexane" => (mass=86.1754, m=3.0576, sigma=3.7983, epsilon=236.770),
)

function public_rows()
    path = joinpath(@__DIR__, "..", "test", "public_reference.csv")
    rows = NamedTuple[]
    for line in readlines(path)[2:end]
        isempty(strip(line)) && continue
        f = split(line, ','; keepempty=true)
        names = isempty(f[6]) ? [String(f[5])] :
                               [String(f[5]), String(f[6])]
        parameters = [REFERENCE_COMPONENTS[name] for name in names]
        x1 = parse(Float64, f[4])
        x = length(names) == 1 ? [1.0] : [x1, 1.0 - x1]
        k = zeros(length(names), length(names))
        if length(names) == 2
            k[1, 2] = k[2, 1] = parse(Float64, f[7])
        end
        push!(rows, (
            id=String(f[1]), T=parse(Float64, f[2]),
            P=parse(Float64, f[3]), x=x,
            m=[p.m for p in parameters],
            sigma=[p.sigma for p in parameters],
            epsilon=[p.epsilon for p in parameters],
            mass=[p.mass for p in parameters], kij=k,
            rho=parse(Float64, f[8]), Z=parse(Float64, f[9]),
            A=parse(Float64, f[10]), H=parse(Float64, f[11]),
            S=parse(Float64, f[12]),
        ))
    end
    return rows
end

function report_public()
    println("Relative errors are percent; entropy differences are J/(mol K).")
    println("Entropy uses the same-temperature, same-density ideal-gas reference.")
    println("Sref identity measures rounding and consistency of the supplied row.")
    @printf("%-7s %10s %10s %10s %10s %12s %16s\n",
            "case", "rho %", "Z %", "A %", "H %", "S-Sref", "Sref identity")
    failures = 0
    for row in public_rows()
        state = evaluate_state(
            row.T, row.P, row.x, row.m, row.sigma, row.epsilon,
            row.mass, row.kij, "stable",
        )
        if !state.converged
            failures += 1
            println(row.id, " failed: ", state.message)
            continue
        end
        entropy_identity =
            (row.H - row.A) / row.T - PCSAFT.R * (row.Z - 1.0)
        @printf("%-7s %10.4g %10.4g %10.4g %10.4g %12.5g %16.5g\n",
                row.id,
                100.0 * (state.rho_mol_m3 / row.rho - 1.0),
                100.0 * (state.Z / row.Z - 1.0),
                100.0 * (state.Ares_J_mol / row.A - 1.0),
                100.0 * (state.Hres_J_mol / row.H - 1.0),
                state.Sres_J_mol_K - row.S,
                entropy_identity - row.S)
    end
    println("Unsuccessful state calculations: ", failures)
    return failures
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    report_public()
end