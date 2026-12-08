using TitanPCSAFT

result = binary_N2CH4_demo((T_K=110.0,))
open("binary_diag_N2CH4_L.dat", "w") do io
    println(io, "# PC-SAFT-Titan Julia migration; T=110 K")
    println(io, "# xN2(liquid) P(bar)")
    for i in eachindex(result.x)
        println(io, result.x[i], " ", result.P_bar[i])
    end
end
open("binary_diag_N2CH4_V.dat", "w") do io
    println(io, "# PC-SAFT-Titan Julia migration; T=110 K")
    println(io, "# yN2(vapor) P(bar)")
    for i in eachindex(result.y)
        println(io, result.y[i], " ", result.P_bar[i])
    end
end
println(result.converged ? "Completed." :
        "Stopped at xN2=$(result.failed_x): $(result.message)")