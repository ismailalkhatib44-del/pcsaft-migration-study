using TitanPCSAFT

q = (species=["N2","CH4"],x=[0.2,0.8],T_K=90.0,P_Pa=1.5e5,phase="liquid")
for phase in ("vapor","liquid")
    s = pcsaft_PT(merge(q,(phase=phase,)))
    println((phase=phase,rho=s.rho,Z=s.Z,ln_phi_k=s.ln_phi_k,
             converged=s.converged,message=s.message))
end

# The extra ternary parameters are explicitly from the supplied 2021 paper.
println(pcsaft_demo((dataset="cordier2021",)))

println(cp_solid((species=["HCN"],T_K=90.0)))
println(cp0_idealgas_joback((species=["C2H6"],T_K=100.0)))
println(alphaV(q))
println(cpcv_ssound(q))