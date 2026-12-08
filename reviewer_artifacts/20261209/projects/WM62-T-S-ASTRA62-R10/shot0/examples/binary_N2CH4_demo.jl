using TitanPCSAFT

result = binary_diagram((T_K=110.0,N_N2=3000))
if result.converged
    println(write_diagram((result=result,)))
else
    error("Equilibrium calculation failed at point $(result.failed_index)")
end