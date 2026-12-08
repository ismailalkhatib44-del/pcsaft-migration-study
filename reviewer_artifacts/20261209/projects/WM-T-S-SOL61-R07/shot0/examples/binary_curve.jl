using TitanPCSAFT

# Optional command-line temperature and grid size. Default matches the source.
T = isempty(ARGS) ? 110.0 : parse(Float64,ARGS[1])
N = length(ARGS) < 2 ? 3000 : parse(Int,ARGS[2])
r = binary_N2CH4_demo((T_K=T,N_points=N))
for (filename,composition,label) in
    (("binary_diag_N2CH4_L.dat",r.xN2,"xN2 (liq)"),
     ("binary_diag_N2CH4_V.dat",r.yN2,"yN2 (vap)"))
    open(filename,"w") do io
        println(io,"# PC-SAFT-Titan Julia migration; source Daniel Cordier")
        println(io,"# Temperature: ",T," K")
        println(io,"# ",label," P (bar)")
        for i in eachindex(composition)
            println(io,composition[i]," ",r.P_bar[i])
        end
        if !r.converged
            println(io,"# incomplete curve: ",r.message)
        end
    end
end
println((converged=r.converged,rows=length(r.P_bar),message=r.message))