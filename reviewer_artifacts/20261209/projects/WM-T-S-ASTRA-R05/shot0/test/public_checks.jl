using TitanPCSAFT

root = normpath(joinpath(@__DIR__, "..", "reference"))
parameters = Dict{String,Vector{Float64}}()
for line in readlines(joinpath(root, "component_parameters.csv"))[2:end]
    v = split(line, ',')
    parameters[v[1]] = parse.(Float64, v[2:5])
end
expected = Dict{String,Vector{Float64}}()
for line in readlines(joinpath(root, "expected_results.csv"))[2:end]
    v = split(line, ',')
    expected[v[1]] = parse.(Float64, v[2:8])
end

println("case converged density_relative_error Ares_error Hres_error Sres_error")
for line in readlines(joinpath(root, "public_tests_egichem.csv"))[2:end]
    v = split(line, ',')
    names = isempty(v[7]) ? [v[6]] : [v[6], v[7]]
    p = [parameters[name] for name in names]
    n = length(names)
    xx = n == 1 ? [1.] : [parse(Float64,v[5]), 1-parse(Float64,v[5])]
    kij = zeros(n,n)
    if n == 2
        kij[1,2] = kij[2,1] = parse(Float64,v[8])
    end
    T, P = parse(Float64,v[3])+273.15, parse(Float64,v[4])*1e5
    s = evaluate_state(T,P,xx,[a[2] for a in p],[a[3] for a in p],
                       [a[4] for a in p],[a[1] for a in p],kij,"stable")
    e = expected[v[1]]
    println(v[1], " ", s.converged, " ", s.rho_mol_m3/e[1]-1, " ",
            s.Ares_J_mol-e[5], " ", s.Hres_J_mol-e[6], " ", s.Sres_J_mol_K-e[7])
end