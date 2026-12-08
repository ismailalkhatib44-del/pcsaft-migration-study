using TitanPCSAFT

result = pcsaft_demo((;))
println("Densities in kg/m3")
println("N2/CH4 vapor   ",result.vapor.rho)
println("N2/CH4 liquid  ",result.liquid.rho)
println("Ternary liquid ",result.ternary.rho)
println("Recovered temperature in K ",result.T_Prho)