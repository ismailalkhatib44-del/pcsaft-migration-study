using TitanPCSAFT

q = (species = ["N2", "CH4"], x = [0.2, 0.8],
     phase = "liquid", T_K = 90.0, P_Pa = 1.5e5)

liquid = pcsaft_PT(q)
vapor = pcsaft_PT(merge(q, (phase = "vapor",)))
println("Liquid: ", liquid)
println("Vapor: ", vapor)

if liquid.converged
    println("rhoT round trip: ",
            pcsaft_rhoT(merge(q, (rho_kg_m3 = liquid.rho,))))
    println("Prho round trip: ",
            pcsaft_Prho(merge(q, (rho_kg_m3 = liquid.rho, T_guess_K = 90.0))))
    println("Thermal expansion: ", alphaV(q))
    println("Heat capacities and sound speed: ", cpcv_ssound(q))
end

println("Independent ethane Cp0 correlation: ",
        cp0_idealgas_joback((species = ["C2H6"], T_K = 100.0)))
println("HCN solid heat capacity: ",
        cp_solid((species = ["HCN"], T_K = 100.0)))
println("Binary bubble point: ",
        binary_equilibrium((species = ["N2", "CH4"], x = [0.2, 0.8], T_K = 110.0)))