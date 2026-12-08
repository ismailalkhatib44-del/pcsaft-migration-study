using TitanPCSAFT

q = (species=["N2","CH4"],T_K=110.0,N_N2=3000,
     x_N2_1=0.0001,x_N2_2=0.999)
r = binary_N2CH4_demo(q)
for (path,fractions) in (("binary_diag_N2CH4_L.dat",r.x),
                         ("binary_diag_N2CH4_V.dat",r.y))
    open(path,"w") do io
        println(io,"# PC-SAFT-Titan; migrated from Daniel Cordier")
        println(io,"# Temperature: $(q.T_K) K")
        println(io,"# component-1 mole fraction    pressure_bar")
        for i in eachindex(fractions)
            println(io,fractions[i]," ",r.P[i]/1e5)
        end
    end
end
println((converged=r.converged,points=length(r.P),message=r.message))