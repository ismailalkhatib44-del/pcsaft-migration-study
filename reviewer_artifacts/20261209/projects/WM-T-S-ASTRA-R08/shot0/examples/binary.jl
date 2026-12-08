include(joinpath(@__DIR__,"..","src","Load.jl"))
using .TitanPCSAFT

# Set N_N2=3000 to reproduce the source grid size.
z = binary_N2CH4_demo((T_K=110.0,N_N2=30))
for (filename,compositions) in (("binary_diag_N2CH4_L.dat",z.x),
                                ("binary_diag_N2CH4_V.dat",z.y))
    open(filename,"w") do io
        println(io,"# PC-SAFT-Titan Julia migration; Daniel Cordier source")
        println(io,"# T = 110 K; N2 mole fraction, pressure / bar")
        println(io,"# converged = ",z.converged,"; completed = ",z.completed)
        for i in eachindex(z.P)
            println(io,compositions[i][1]," ",z.P[i]/1e5)
        end
    end
end
println((converged=z.converged,completed=z.completed,message=z.message))