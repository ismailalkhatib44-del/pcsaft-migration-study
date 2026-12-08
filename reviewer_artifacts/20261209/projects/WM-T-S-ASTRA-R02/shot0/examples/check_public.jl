using TitanPCSAFT

# Independent reporting only. No reference value is used by an EOS routine.
path = joinpath(@__DIR__,"..","data","public_reference.csv")
println("case,converged,rho_relative_error,A_relative_error,H_relative_error,S_density_relative_error")
for line in readlines(path)[2:end]
    f = split(line,',')
    names = isempty(f[6]) ? [f[5]] : [f[5],f[6]]
    fraction = parse(Float64,f[4])
    xx = length(names)==1 ? [1.0] : [fraction,1-fraction]
    q = (species=names,x=xx,T_K=parse(Float64,f[2]),P_Pa=parse(Float64,f[3]),
         phase="stable",database="protocol")
    r = Zandmu_pcsaft_PT(q)
    ref = parse.(Float64,f[[8,11,12,13]])
    calc = [r.rho_mol_m3,r.Ares_J_mol,r.Hres_J_mol,r.Sres_J_mol_K]
    errors = (calc-ref)./abs.(ref)
    println(f[1],",",r.converged,",",join(errors,","))
end