using TitanPCSAFT

s = pcsaft_demo((;))
println("Densities in kg/m3 for binary vapor, binary liquid and ternary liquid")
println(s.rho)
println("Recovered ternary temperature in K")
println(s.T_Prho)

q = (species=["N2","CH4"],x=[0.2,0.8],phase="liquid",P_Pa=150000.0,T_K=90.0)
println(alphaV(q))
println(cpcv_ssound(q))

point = binary_N2CH4_demo((T_K=110.0,x=[0.3,0.7],species=["N2","CH4"]))
println(point)