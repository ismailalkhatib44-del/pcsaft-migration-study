using TitanPCSAFT

q = (species=["N2","CH4"],x=[0.2,0.8],phase="liquid",
     T_K=90.0,P_Pa=150000.0)
s = pcsaft_PT(q)
println(s)
if s.converged
    println(pcsaft_rhoT(merge(q,(rho_kg_m3=s.rho,))))
    println(pcsaft_Prho(merge(q,(rho_kg_m3=s.rho,))))
    println(alphaV(q))
    println(cpcv_ssound(q))
end
println(cp0_idealgas_joback((species=["C2H6"],T_K=95.0)))
println(cp_solid((species=["HCN"],T_K=100.0)))