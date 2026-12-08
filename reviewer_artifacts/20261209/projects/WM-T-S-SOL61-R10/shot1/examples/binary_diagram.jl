using TitanPCSAFT

# Source grid defaults to 2999 computed points.
# Use N_N2=30 for an exploratory coarse diagram.
r = binary_N2CH4_demo((T_K=110.0, N_N2=3000,
                       write_files=true, output_directory="."))
println("Completed points: ", length(r.P_bar))
println("Converged: ", r.converged, "; failed index: ", r.failed_index)