using TitanPCSAFT

q = (species=["N2","CH4"], x=[0.2,0.8], phase="liquid",
     T_K=90.0, P_Pa=150000.0)
r = pcsaft_PT(q)
println(r)
r.converged || error(r.message)

println(pcsaft_rhoT(merge(q,(rho_kg_m3=r.rho,))))
println(pcsaft_Prho(merge(q,(rho_kg_m3=r.rho,))))
println(alphaV(q))
println(cpcv_ssound(q))
println(cp_solid((species=["CH3CN"],T_K=90.0)))
println(cp0_idealgas_joback((species=["C2H6"],T_K=100.0)))

# This extension is an explicit choice of the supplied paper's ternary data.
println(pcsaft_demo((dataset="cordier2021",)))