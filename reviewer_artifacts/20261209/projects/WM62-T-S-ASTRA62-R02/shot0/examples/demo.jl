using TitanPCSAFT

results = pcsaft_demo((;))
println("PC-SAFT Titan demonstration")
println("Converged = ",results.converged)
for key in (:vapor,:liquid,:ternary)
    state = getproperty(results,key)
    println(key," density (kg/m^3) = ",get(state,:rho,NaN))
end
println("Recovered ternary temperature (K) = ",get(results,:T_Prho,NaN))