using TitanPCSAFT

result = binary_N2CH4_demo((T_K=110.0,write_files=true,output_dir=pwd()))
println("Completed ",result.points_completed," points")
result.converged || error(result.message)