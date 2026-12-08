using TitanPCSAFT

T = isempty(ARGS) ? 110.0 : parse(Float64,ARGS[1])
result = binary_diagram((T_K=T,))
if result.converged
    println(write_diagram((result=result,)))
else
    error("Binary diagram failed at point $(result.failed_index) with $(result.message)")
end