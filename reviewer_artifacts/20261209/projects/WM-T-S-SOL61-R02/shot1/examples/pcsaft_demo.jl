using TitanPCSAFT

println("Source binary demonstrations:")
result = pcsaft_demo((;))
println(result)

println("Explicit paper-supplemented ternary demonstration:")
result = pcsaft_demo((dataset="titan2021",))
println(result)

q = (species=["N2","CH4"],x=[0.2,0.8],
     phase="liquid",T_K=90.0,P_Pa=150000.0)
println("Expansion: ",alphaV(q))
println("Cp/Cv/sound: ",cpcv_ssound(q))