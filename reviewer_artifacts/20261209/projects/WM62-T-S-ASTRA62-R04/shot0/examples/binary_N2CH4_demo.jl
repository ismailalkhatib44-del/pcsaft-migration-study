using TitanPCSAFT

T = isempty(ARGS) ? 110.0 : parse(Float64,ARGS[1])
dir = length(ARGS)>=2 ? ARGS[2] : pwd()
r = binary_N2CH4_demo((T_K=T,output_dir=dir))
println("Completed ",r.completed," of ",r.requested," equilibrium points")
println(r.file_out_L)
println(r.file_out_V)
r.converged || error(r.message)