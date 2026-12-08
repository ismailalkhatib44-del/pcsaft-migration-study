using TitanPCSAFT

# Source defaults: 110 K, N_N2=3000, 2999 rows, pressure in bar.
# A complete curve can take substantial time because all roots are checked.
T = isempty(ARGS) ? 110.0 : parse(Float64,ARGS[1])
N = length(ARGS) < 2 ? 3000 : parse(Int,ARGS[2])
curve = TitanPCSAFT.binary_curve(T_K=T,N_N2=N)
open("binary_diag_N2CH4_L.dat","w") do l
    open("binary_diag_N2CH4_V.dat","w") do v
        println(l,"# PC-SAFT-Titan Julia migration; T = ",T," K")
        println(v,"# PC-SAFT-Titan Julia migration; T = ",T," K")
        println(l,"# xN2 (liq) P (bar)")
        println(v,"# yN2 (vap) P (bar)")
        for r in curve
            r.converged || error("Bubble calculation failed at x=$(r.x): $(r.message)")
            println(l,r.x[1]," ",r.P/1e5)
            println(v,r.y[1]," ",r.P/1e5)
        end
    end
end