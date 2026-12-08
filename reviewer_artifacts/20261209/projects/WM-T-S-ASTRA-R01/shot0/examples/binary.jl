using TitanPCSAFT

# Set Npoints=3000 to reproduce the source composition grid.
r = binary_N2CH4_demo((T_K=110.0,Npoints=31))
for (path,field) in (("binary_diag_N2CH4_L.dat",:x_N2),
                     ("binary_diag_N2CH4_V.dat",:y_N2))
    open(path,"w") do io
        println(io,"# PC-SAFT Titan migration; T=110 K")
        println(io,"# mole_fraction P_bar")
        for row in r.rows
            println(io,row[field]," ",row.P_bar)
        end
    end
end
println((converged=r.converged,completed=length(r.rows),
         failed_index=r.failed_index,message=r.message))