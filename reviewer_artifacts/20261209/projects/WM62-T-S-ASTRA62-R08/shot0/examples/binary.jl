using TitanPCSAFT

T = isempty(ARGS) ? 110.0 : parse(Float64,ARGS[1])
N = length(ARGS) < 2 ? 3000 : parse(Int,ARGS[2])
result = write_binary_diagram((T_K=T,N_N2=N,output_dir=pwd()))
if result.converged
    println(result.file_out_L)
    println(result.file_out_V)
else
    error("Bubble solve failed at nitrogen mole fraction $(result.failed_xN2). $(result.reason)")
end