using TitanPCSAFT

r = pcsaft_demo((;))
for z in r.states
    println((phase=z.phase,converged=z.converged,rho=z.rho,
             ln_phi_k=z.ln_phi_k))
end
println(r.unavailable_example)

q = (species=["N2","CH4"],x=[0.2,0.8],phase="liquid",
     T_K=90.0,P_Pa=1.5e5)
println(alphaV(q))
println(cpcv_ssound(q))
println(cp_solid((species=["HCN"],T_K=100.0)))
println(cp0_idealgas_joback((species=["C2H6"],T_K=95.0)))
println(binary_N2CH4_demo((species=["N2","CH4"],x=[0.2,0.8],T_K=110.0)))