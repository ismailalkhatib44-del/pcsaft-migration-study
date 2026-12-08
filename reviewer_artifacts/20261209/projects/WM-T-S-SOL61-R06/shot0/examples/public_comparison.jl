using TitanPCSAFT

# Reference values are used only here, never by the EOS implementation.
root = normpath(joinpath(@__DIR__, ".."))
params = Dict{String,Vector{Float64}}()
for line in readlines(joinpath(root, "data", "component_parameters.csv"))[2:end]
    f = split(line, ',')
    params[String(f[1])] = parse.(Float64, f[2:5])
end
expected = Dict{String,Vector{Float64}}()
for line in readlines(joinpath(root, "data", "expected_results.csv"))[2:end]
    f = split(line, ',')
    expected[String(f[1])] = parse.(Float64, f[2:8])
end
println("case,rho_mol_m3,Z,Ares_J_mol,Hres_J_mol,Sres_paper_J_mol_K,delta_rho,delta_Z,delta_A,delta_H,delta_S_reference")
for line in readlines(joinpath(root, "data", "public_tests_egichem.csv"))[2:end]
    f = split(line, ',')
    names = isempty(f[7]) ? [String(f[6])] : [String(f[6]), String(f[7])]
    x = length(names) == 1 ? [1.0] : [parse(Float64,f[5]),1-parse(Float64,f[5])]
    pp = [params[n] for n in names]
    mass = [p[1] for p in pp]
    m, sig, eps = [p[2] for p in pp], [p[3] for p in pp], [p[4] for p in pp]
    k = zeros(length(names), length(names))
    if length(names) == 2
        k[1,2] = k[2,1] = parse(Float64,f[8])
    end
    r = evaluate_state(parse(Float64,f[3])+273.15, parse(Float64,f[4])*1e5,
                       x,m,sig,eps,mass,k,"stable")
    e = expected[String(f[1])]
    values = (f[1], r.rho_mol_m3, r.Z, r.Ares_J_mol, r.Hres_J_mol,
              r.Sres_J_mol_K, r.rho_mol_m3-e[1], r.Z-e[4],
              r.Ares_J_mol-e[5], r.Hres_J_mol-e[6], r.Sres_J_mol_K-e[7])
    println(join(values, ","))
end
println("# Reference entropy is preserved verbatim but conflicts with the paper Gibbs identity; see README.")