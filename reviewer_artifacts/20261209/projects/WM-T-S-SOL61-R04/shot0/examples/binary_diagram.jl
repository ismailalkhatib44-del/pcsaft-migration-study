using TitanPCSAFT
using Printf

# Default source grid is N_N2=3000, yielding 2999 points.
# Use a smaller grid while exploring computational cost.
q = (species=["N2","CH4"],x=[0.0001,0.9999],T_K=110.0,N_N2=100)
s = binary_N2CH4_demo(q)
for (filename,comp,label) in (
    ("binary_diag_N2CH4_L.dat",s.x,"xN2 (liq)"),
    ("binary_diag_N2CH4_V.dat",s.y,"yN2 (vap)"))
    open(filename,"w") do io
        println(io,"# PC-SAFT-Titan Julia migration -- source Daniel Cordier")
        println(io,"# Temperature: ",q.T_K," K")
        println(io,"# ",label,"    P (bar)")
        for i in eachindex(comp)
            @printf(io,"%15.7e %15.7e\n",comp[i],s.P[i])
        end
        println(io,"# converged=",s.converged,"; ",s.status)
    end
end
println((completed_points=s.completed_points,converged=s.converged,status=s.status))