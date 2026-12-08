using TitanPCSAFT

r = pcsaft_demo((;))
println(r.numerical_precision)
for (name,s) in (("binary vapor",r.vapor),("binary liquid",r.liquid),
                 ("ternary liquid",r.ternary))
    if s.converged
        println(name," at ",s.T," K and ",s.P/1e5," bar, density ",s.rho," kg/m^3")
    else
        println(name," failed, ",s.message)
    end
end
println("Recovered ternary temperature in K = ",r.T_Prho)
r.converged || error("one or more demonstration states failed")