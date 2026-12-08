using TitanPCSAFT

q = (species=["N2", "CH4"], x=[0.2, 0.8], T_K=90.0, P_Pa=1.5e5)
for phase in ("vapor", "liquid")
    s = pcsaft_PT(merge(q, (phase=phase,)))
    println((phase=phase, converged=s.converged, rho_kg_m3=s.rho,
             ln_phi_k=s.ln_phi_k, hressRT=s.hressRT))
end

# Explicitly use the parameters provided in the accompanying 2021 paper.
q3 = (species=["N2","CH4","C2H6"], x=[0.2,0.2,0.6],
      T_K=90.0, P_Pa=1.5e5, phase="liquid", dataset="titan2021")
s3 = pcsaft_PT(q3)
println(s3)
if s3.converged
    inv = pcsaft_Prho(merge(q3, (rho_kg_m3=s3.rho,)))
    println((T_original=q3.T_K, T_Prho=inv.T, converged=inv.converged))
end