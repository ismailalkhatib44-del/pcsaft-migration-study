using TitanPCSAFT

T = isempty(ARGS) ? 110.0 : parse(Float64,ARGS[1])
result = write_binary_diagram((T_K=T,output_dir=pwd()))
if result.converged
    println("Completed ",length(result.x)," equilibrium points")
    println(result.file_out_L)
    println(result.file_out_V)
else
    error("Equilibrium failed at point $(result.failed_index). $(result.message)")
end