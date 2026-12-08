using TitanPCSAFT

root = joinpath(@__DIR__, "..", "data")
rows(name) = [split(line, ','; keepempty=true)
              for line in readlines(joinpath(root, name))[2:end]]

params = Dict(row[1] => parse.(Float64, row[2:5])
              for row in rows("component_parameters.csv"))
references = Dict(row[1] => row for row in rows("expected_results.csv"))

println("case,rho_error_mol_m3,Z_error,A_error_J_mol,H_error_J_mol,S_V_error_J_mol_K,reference_G_identity_error_J_mol")
for row in rows("public_tests_egichem.csv")
    names = isempty(row[7]) ? [row[6]] : [row[6], row[7]]
    ps = [params[name] for name in names]
    masses = [p[1] for p in ps]
    m = [p[2] for p in ps]
    sig = [p[3] for p in ps]
    en = [p[4] for p in ps]
    n = length(names)
    kij = zeros(n, n)
    n == 2 && (kij[1, 2] = kij[2, 1] = parse(Float64, row[8]))
    x1 = parse(Float64, row[5])
    x = n == 1 ? [1.0] : [x1, 1 - x1]
    T = parse(Float64, row[3]) + 273.15
    P = parse(Float64, row[4]) * 1e5
    r = evaluate_state(T, P, x, m, sig, en, masses, kij, "stable")
    ref = references[row[1]]
    c, Z, A, H, S_V = parse.(Float64, ref[[2, 5, 6, 7, 8]])
    R = TitanPCSAFT.R
    G = A + R * T * (Z - 1 - log(Z))
    S_PT = S_V + R * log(Z)
    errors = (r.rho_mol_m3 - c, r.Z - Z, r.Ares_J_mol - A,
              r.Hres_J_mol - H, r.Sres_J_mol_K - S_V,
              H - T * S_PT - G)
    println(row[1], ",", join(string.(errors), ","))
end