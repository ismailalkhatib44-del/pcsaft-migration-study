using TitanPCSAFT

T = isempty(ARGS) ? 110.0 : parse(Float64,ARGS[1])
result = write_binary_diagram((T_K=T,))
result.converged || error("Diagram stopped at point $(result.failed_index). $(result.message)")
println("Wrote ",length(result.points)," points to ",result.file_out_L," and ",result.file_out_V)