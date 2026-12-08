using TitanPCSAFT

N = isempty(ARGS) ? 3000 : parse(Int,ARGS[1])
T = length(ARGS) < 2 ? 110.0 : parse(Float64,ARGS[2])
result = binary_N2CH4_demo((T_K=T,N_N2=N))

for (filename,field) in (("binary_diag_N2CH4_L.dat",:x),
                         ("binary_diag_N2CH4_V.dat",:y))
    open(filename,"w") do io
        println(io,"# PC-SAFT-Titan Julia migration; source Daniel Cordier")
        println(io,"# Temperature ",T," K")
        println(io,"# first-component mole fraction    pressure/bar")
        for row in result.points
            println(io,getproperty(row,field)," ",row.P/1e5)
        end
    end
end
result.converged || error("Incomplete diagram at index $(result.failed_index): $(result.message)")
println("Wrote ",length(result.points)," equilibrium points.")