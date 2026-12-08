using TitanPCSAFT

# The source uses npoints=3000 and writes 2999 rows.
# Start with a shorter diagram; each point solves a genuine equilibrium.
result = binary_N2CH4_demo((species=["N2","CH4"],T_K=110.0,
                           npoints=31,output_dir="binary_results"))
println("converged = ",result.converged)
println("reason = ",result.reason)
result.converged || error("binary diagram stopped; completed rows remain in returned tables")