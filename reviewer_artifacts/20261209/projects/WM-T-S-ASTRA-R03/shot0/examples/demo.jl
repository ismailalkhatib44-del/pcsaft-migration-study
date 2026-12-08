using TitanPCSAFT

println("Julia ", VERSION, "; Float64 epsilon = ", eps(Float64))
demo = pcsaft_demo((;))
println("Vapor density: ", demo.vapor.rho, " kg/m^3")
println("Liquid density: ", demo.liquid.rho, " kg/m^3")
println("Recovered temperature: ", demo.T_Prho, " K")
println(demo.ternary_status)

q = (species=["N2","CH4"], x=[0.2,0.8],
     phase="liquid", T_K=90.0, P_Pa=150000.0)
println("Expansion: ", alphaV(q))
println("Source caloric/acoustic calculation: ", cpcv_ssound(q))
println("Solid benzene Cp at 100 K: ",
        cp_solid((species=["C6H6"],T_K=100.0)).Cpsolid, " J/(mol K)")