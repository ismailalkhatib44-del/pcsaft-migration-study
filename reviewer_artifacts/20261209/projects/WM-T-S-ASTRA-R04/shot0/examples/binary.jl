using TitanPCSAFT
using Printf

# Original source grid has N_N2=3000 but emits only N_N2-1 rows.
# Optional command-line arguments: temperature and grid size.
T = length(ARGS)>=1 ? parse(Float64,ARGS[1]) : 110.0
N = length(ARGS)>=2 ? parse(Int,ARGS[2]) : 3000
N>=2 || error("grid size must be at least two")
xs = range(0.0001,0.999,length=N)
open("binary_diag_N2CH4_L.dat","w") do liq
    open("binary_diag_N2CH4_V.dat","w") do vap
        println(liq,"# PC-SAFT Titan Julia; T=$T K; xN2 P_bar")
        println(vap,"# PC-SAFT Titan Julia; T=$T K; yN2 P_bar")
        for x in xs[1:end-1]
            s = binary_N2CH4_demo((species=["N2","CH4"],x=[x,1-x],T_K=T))
            s.converged || error("bubble calculation failed at x=$x: $(s.status)")
            @printf(liq,"%15.7e %15.7e\n",x,s.P_bar)
            @printf(vap,"%15.7e %15.7e\n",s.y[1],s.P_bar)
        end
    end
end