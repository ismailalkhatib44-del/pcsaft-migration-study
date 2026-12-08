using TitanPCSAFT

# Optional diagnostic against rounded public observations. No production code
# uses these identifiers or reference values. Reports differences, not certification.
root = normpath(joinpath(@__DIR__,".."))
params = Dict{String,Vector{Float64}}()
for line in readlines(joinpath(root,"data","component_parameters.csv"))[2:end]
    f = split(line,",")
    params[f[1]] = parse.(Float64,f[2:5])
end

println("case,rho_error_mol_m3,Z_error,Ares_error_J_mol,Hres_error_J_mol,Sres_error_J_mol_K")
for line in readlines(joinpath(root,"data","public_reference.csv"))[2:end]
    f = split(line,",")
    names = isempty(f[6]) ? [String(f[5])] : [String(f[5]),String(f[6])]
    T = parse(Float64,f[2])+273.15
    P = parse(Float64,f[3])*1e5
    x1 = parse(Float64,f[4])
    x = length(names)==1 ? [1.0] : [x1,1-x1]
    M = [params[n][1] for n in names]
    m = [params[n][2] for n in names]
    s = [params[n][3] for n in names]
    e = [params[n][4] for n in names]
    k = zeros(length(names),length(names))
    if length(names)==2
        k[1,2] = k[2,1] = parse(Float64,f[7])
    end
    st = evaluate_state(T,P,x,m,s,e,M,k,"stable")
    if !st.converged
        println(f[1],",FAILED,",st.message)
        continue
    end
    expected = parse.(Float64,[f[8],f[11],f[12],f[13],f[14]])
    actual = [st.rho_mol_m3,st.Z,st.Ares_J_mol,st.Hres_J_mol,st.Sres_J_mol_K]
    println(f[1],",",join(actual-expected,","))
end