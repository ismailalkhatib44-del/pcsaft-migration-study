using TitanPCSAFT

root = joinpath(@__DIR__,"..","data")
# These protocol files contain no quoted comma fields.
params = Dict{String,Vector{Float64}}()
for line in readlines(joinpath(root,"component_parameters.csv"))[2:end]
    v = split(line,',')
    params[v[1]] = parse.(Float64,v[2:5])
end
expected = Dict{String,Vector{Float64}}()
for line in readlines(joinpath(root,"expected_results.csv"))[2:end]
    v = split(line,',')
    expected[v[1]] = parse.(Float64,v[2:8])
end

println("case,converged,density_relative_error,Z_error,A_error_J_mol,H_error_J_mol,S_error_J_mol_K")
for line in readlines(joinpath(root,"public_tests_egichem.csv"))[2:end]
    v = split(line,',')
    names = isempty(v[7]) ? [v[6]] : [v[6],v[7]]
    pars = [params[s] for s in names]
    x1 = parse(Float64,v[5])
    x = length(names)==1 ? [1.0] : [x1,1-x1]
    kij = zeros(length(names),length(names))
    if length(names)==2
        kij[1,2] = kij[2,1] = parse(Float64,v[8])
    end
    T = parse(Float64,v[3])+273.15
    P = parse(Float64,v[4])*1e5
    z = evaluate_state(T,P,x,[p[2] for p in pars],[p[3] for p in pars],
                       [p[4] for p in pars],[p[1] for p in pars],kij,"stable")
    e = expected[v[1]]
    println(join((v[1],z.converged,z.rho_mol_m3/e[1]-1,
                  z.Z-e[4],z.Ares_J_mol-e[5],
                  z.Hres_J_mol-e[6],z.Sres_J_mol_K-e[7]),","))
end