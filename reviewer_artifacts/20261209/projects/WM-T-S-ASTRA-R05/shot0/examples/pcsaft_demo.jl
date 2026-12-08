using TitanPCSAFT

result = pcsaft_demo((;))
println("N2/CH4 vapor: ", result.vapor)
println("N2/CH4 liquid: ", result.liquid)
println(result.omitted_example)

if result.liquid.converged
    q = (species=["N2","CH4"], x=[0.2,0.8], phase="liquid",
         P_Pa=150000.0, rho_kg_m3=result.liquid.rho)
    println("P,rho inverse: ", pcsaft_Prho(q))
end