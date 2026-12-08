using TitanPCSAFT

# Set x_grid explicitly for a short run; omit it to reproduce the source grid.
r = binary_N2CH4_demo((T_K=110.0,x_grid=collect(range(0.0001,0.8;length=25)),))
for (file,composition) in (("binary_diag_N2CH4_L.dat",r.x),
                           ("binary_diag_N2CH4_V.dat",r.y))
    open(file,"w") do io
        println(io,"# PC-SAFT-Titan Julia migration; T = 110 K")
        println(io,"# first-component mole fraction    P (bar)")
        for i in eachindex(r.P)
            println(io,composition[i]," ",r.P_bar[i])
        end
    end
end
println("converged = ",r.converged)
if !r.converged
    println(r.message)
end