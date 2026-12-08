using TitanPCSAFT

r = binary_diagram((T_K=110.0,))
r.converged || error(r.reason)
files = write_binary_diagram((diagram=r,))
println(files.file_out_L)
println(files.file_out_V)