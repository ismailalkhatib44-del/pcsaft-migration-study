using TitanPCSAFT

d = pcsaft_demo((;))
println("N2/CH4 vapor density = ",d.rho[1]," kg/m3")
println("N2/CH4 liquid density = ",d.rho[2]," kg/m3")
println("N2/CH4/C2H6 liquid density = ",d.rho[3]," kg/m3")
println("Recovered temperature = ",d.T_Prho," K")

b = binary_N2CH4_demo((T_K=110.0,x=[0.2,0.8]))
if b.converged
    println("Bubble pressure = ",b.P_bar," bar")
    println("Vapor mole fractions = ",b.y)
else
    println("Bubble calculation failed. ",b.reason)
end