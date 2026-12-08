using TitanPCSAFT

# The original full diagram uses N_N2=3000. A smaller preview is convenient.
N = isempty(ARGS) ? 30 : parse(Int,ARGS[1])
r = binary_N2CH4_demo((T_K=110.0,N_N2=N))
open("binary_diag_N2CH4_L.dat","w") do io
    println(io,"# TitanPCSAFT; T=110 K; xN2(liquid) P(bar)")
    for row in r.rows
        println(io,row.xN2," ",row.P_bar)
    end
end
open("binary_diag_N2CH4_V.dat","w") do io
    println(io,"# TitanPCSAFT; T=110 K; yN2(vapor) P(bar)")
    for row in r.rows
        println(io,row.yN2," ",row.P_bar)
    end
end
r.converged || error("Diagram stopped at point $(r.failed_index): $(r.message)")