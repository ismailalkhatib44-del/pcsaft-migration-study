using TitanPCSAFT

base = (species=["N2", "CH4"], x=[0.20, 0.80], T_K=90.0, P_Pa=1.5e5)
for phase in ("vapor", "liquid")
    r = pcsaft_demo(merge(base, (; phase)))
    println((phase=phase, P_bar=r.P_Pa/1e5, T_K=r.T_K,
             rho_kg_m3=r.rho, ln_phi_k=r.ln_phi_k, converged=r.converged))
end

println("Ternary example explicitly uses Cordier 2021 paper data; the source database slice lacks ethane.")
q = (species=["N2", "CH4", "C2H6"], x=[0.20,0.20,0.60],
     phase="liquid", T_K=90.0, P_Pa=1.5e5, parameter_set="titan2021")
r = pcsaft_PT(q)
back = pcsaft_Prho((species=q.species, x=q.x, phase=q.phase,
                    P_Pa=q.P_Pa, rho_kg_m3=r.rho, parameter_set="titan2021"))
println((rho=r.rho, original_T=q.T_K, recovered_T=back.T,
         converged=back.converged))