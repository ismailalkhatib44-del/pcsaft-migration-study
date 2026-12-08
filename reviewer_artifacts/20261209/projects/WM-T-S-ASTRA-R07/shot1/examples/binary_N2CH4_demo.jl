using TitanPCSAFT

# Source defaults: 110 K, 3000 grid nodes, final endpoint excluded.
# Pass an integer command-line argument for a shorter demonstration.
n = isempty(ARGS) ? 3000 : parse(Int, ARGS[1])
z = binary_diagram((T_K=110.0, n_points=n))
for (filename, composition) in (("binary_diag_N2CH4_L.dat", z.x),
                                ("binary_diag_N2CH4_V.dat", z.y))
    open(filename, "w") do io
        println(io, "# PC-SAFT-Titan Julia migration; source Daniel Cordier")
        println(io, "# Temperature 110 K; N2 CH4; composition P_bar")
        for i in eachindex(z.P_bar)
            println(io, composition[i], " ", z.P_bar[i])
        end
        println(io, "# converged=", z.converged, "; ", z.message)
    end
end
println((converged=z.converged, rows=length(z.P), failed_x=z.failed_x, message=z.message))