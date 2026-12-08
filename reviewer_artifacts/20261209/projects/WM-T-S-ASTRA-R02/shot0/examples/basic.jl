using TitanPCSAFT

q = (species=["N2","CH4"],x=[0.2,0.8],T_K=90.0,P_Pa=1.5e5,phase="liquid")
r = pcsaft_PT(q)
println(r)

if r.converged
    println(pcsaft_rhoT(merge(q,(rho_kg_m3=r.rho,))))
    println(pcsaft_Prho(merge(q,(rho_kg_m3=r.rho,))))
    println(alphaV(q))
    println(cpcv_ssound(q))
end

println(cp_solid((species=["C6H6"],T_K=100.0)))
println(cp0_idealgas_joback((species=["CH4"],T_K=100.0)))
println(pcsaft_demo((database="cordier2021",)))