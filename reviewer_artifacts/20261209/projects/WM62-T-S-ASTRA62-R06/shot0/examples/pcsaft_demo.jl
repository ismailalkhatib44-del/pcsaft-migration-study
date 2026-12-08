using TitanPCSAFT

result = pcsaft_demo((;))
for key in (:vapor,:liquid,:ternary)
    state = getproperty(result,key)
    println(key,"  ",state)
end
result.converged || error("demo did not converge")
println("Recovered ternary temperature = ",result.T_Prho," K")