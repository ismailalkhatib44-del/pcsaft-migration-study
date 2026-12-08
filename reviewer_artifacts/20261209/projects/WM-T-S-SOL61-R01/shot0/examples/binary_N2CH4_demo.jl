using TitanPCSAFT

# Same grid and temperatures as the source, including its exclusion of
# the last of 3000 grid nodes. Optional command-line count permits a short run.
T = length(ARGS) >= 1 ? parse(Float64, ARGS[1]) : 110.0
N = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 3000
N >= 2 || error("at least two grid nodes are required")
grid = range(0.0001, 0.999; length=N)

open("binary_diag_N2CH4_L.dat", "w") do liq
    open("binary_diag_N2CH4_V.dat", "w") do vap
        println(liq, "# PC-SAFT Titan migration; T = $T K")
        println(vap, "# PC-SAFT Titan migration; T = $T K")
        println(liq, "# xN2 P_bar")
        println(vap, "# yN2 P_bar")
        for x1 in grid[1:end-1]
            r = binary_N2CH4_demo((species=["N2", "CH4"],
                                  x=[x1, 1-x1], T_K=T))
            if !r.converged
                println(stderr, "VLE failed at xN2=$x1: ", r.status)
                break
            end
            println(liq, x1, " ", r.P / 1e5)
            println(vap, r.y[1], " ", r.P / 1e5)
        end
    end
end