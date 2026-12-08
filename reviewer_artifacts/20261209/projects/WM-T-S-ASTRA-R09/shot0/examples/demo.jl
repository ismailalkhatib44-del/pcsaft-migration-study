using TitanPCSAFT

q = (species=["N2","CH4"], x=[0.2,0.8], phase="liquid",
     T_K=90.0, P_Pa=150000.0)
s = pcsaft_PT(q)
println(s)
if s.converged
    println(pcsaft_rhoT(merge(q,(rho_kg_m3=s.rho,))))
    println(pcsaft_Prho((species=q.species,x=q.x,phase=q.phase,
                        P_Pa=q.P_Pa,rho_kg_m3=s.rho)))
    println(alphaV(q))
    println(cpcv_ssound(q))
end
println(cp_solid((species=["C6H6"],T_K=90.0)))
println(cp0_idealgas_joback((species=["C2H6"],T_K=100.0)))
println(binary_N2CH4_demo((species=["N2","CH4"],x=[0.2,0.8],T_K=110.0)))

# Full source-grid diagram, with file writing explicitly requested:
# binary_N2CH4_demo((T_K=110.0, N_N2=3000, output_dir="results"))