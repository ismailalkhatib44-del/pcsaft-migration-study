using TitanPCSAFT

# Optional command-line grid size and temperature; source defaults are 3000,110.
N = isempty(ARGS) ? 3000 : parse(Int, ARGS[1])
T = length(ARGS) < 2 ? 110.0 : parse(Float64, ARGS[2])
r = binary_diagram((T_K=T, N_N2=N))
open("binary_diag_N2CH4_L.dat", "w") do io
    println(io, "# PC-SAFT-Titan Julia migration; Daniel Cordier source")
    println(io, "# Temperature: $T K")
    println(io, "# xN2 (liq)    P (bar)")
    for row in r.rows
        println(io, row.x, " ", row.P_bar)
    end
end
open("binary_diag_N2CH4_V.dat", "w") do io
    println(io, "# PC-SAFT-Titan Julia migration; Daniel Cordier source")
    println(io, "# Temperature: $T K")
    println(io, "# yN2 (vap)    P (bar)")
    for row in r.rows
        println(io, row.y, " ", row.P_bar)
    end
end
r.converged || error("Continuation failed at source grid index $(r.failed_index); files contain only converged rows")
println("Wrote $(length(r.rows)) converged liquid/vapor rows.")