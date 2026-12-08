using PCSAFT

# These names and public rows are used only by this validation script.
# The EOS implementation accepts explicit parameters and contains no case lookup.
parameters = Dict(
    "N2" => (m=1.2414, sigma=3.2992, epsilon=89.223, mass=28.0134),
    "CH4" => (m=1.0000, sigma=3.7039, epsilon=150.030, mass=16.0425),
    "propane" => (m=2.0020, sigma=3.6184, epsilon=208.110, mass=44.0956),
    "n-hexane" => (m=3.0576, sigma=3.7983, epsilon=236.770, mass=86.1754)
)

path = joinpath(@__DIR__, "..", "test", "public_reference.csv")
lines = readlines(path)
println("case_id,rho_relative_error,Z_error,Ares_error_J_mol," *
        "Hres_error_J_mol,Sres_error_J_mol_K,public_G_identity_error_J_mol")

for line in lines[2:end]
    isempty(strip(line)) && continue
    f = split(line, ','; keepempty=true)
    T = parse(Float64, f[2])
    P = parse(Float64, f[3])
    x1 = parse(Float64, f[4])
    names = isempty(f[6]) ? [String(f[5])] : [String(f[5]), String(f[6])]
    rows = [parameters[name] for name in names]
    n = length(rows)
    x = n == 1 ? [1.0] : [x1, 1.0 - x1]
    kij = zeros(n, n)
    if n == 2
        kij[1, 2] = parse(Float64, f[7])
        kij[2, 1] = kij[1, 2]
    end

    expected_rho = parse(Float64, f[8])
    expected_Z = parse(Float64, f[9])
    expected_A = parse(Float64, f[10])
    expected_H = parse(Float64, f[11])
    expected_S = parse(Float64, f[12])
    # Public entropy uses the same-density ideal-gas reference.
    # Convert to the same-pressure reference before checking G = H - T*S.
    expected_S_TP = expected_S + PCSAFT.R * log(expected_Z)
    public_identity_error = expected_H - T * expected_S_TP -
        (expected_A + PCSAFT.R * T * (expected_Z - 1.0 - log(expected_Z)))

    try
        result = evaluate_state(
            T, P, x,
            [r.m for r in rows],
            [r.sigma for r in rows],
            [r.epsilon for r in rows],
            [r.mass for r in rows],
            kij, "stable"
        )
        values = (
            f[1],
            result.rho_mol_m3 / expected_rho - 1.0,
            result.Z - expected_Z,
            result.Ares_J_mol - expected_A,
            result.Hres_J_mol - expected_H,
            result.Sres_J_mol_K - expected_S,
            public_identity_error
        )
        println(join(values, ","))
    catch err
        println(stderr, f[1], ": ", sprint(showerror, err))
        println(join((f[1], "FAILED", "FAILED", "FAILED",
                      "FAILED", "FAILED", public_identity_error), ","))
    end
end