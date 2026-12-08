using TitanPCSAFT

result = pcsaft_demo((;))
for key in (:vapor,:liquid,:ternary,:inverse)
    state = getproperty(result,key)
    if state.converged
        println(key,"  T = ",state.T," K  P = ",state.P/1e5,
                " bar  rho = ",state.rho," kg/m^3")
    else
        println(key,"  ",state.message)
    end
end
result.converged || error("One or more demonstration states did not converge")