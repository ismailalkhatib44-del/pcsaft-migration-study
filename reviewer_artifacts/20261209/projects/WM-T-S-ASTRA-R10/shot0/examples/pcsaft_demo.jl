using TitanPCSAFT

q = (species=["N2","CH4"],x=[0.2,0.8],T_K=90.0,P_Pa=150000.0)
for phase in ("vapor","liquid")
    r = pcsaft_PT(merge(q,(phase=phase,)))
    println((phase=phase,converged=r.converged,rho=r.rho,lnphi=r.lnphi))
end

# Explicit supplementation from the supplied 2021 paper: the source database
# slice by itself lacks ethane and these two interaction rows.
q3 = (species=["N2","CH4","C2H6"],x=[0.2,0.2,0.6],phase="liquid",
      T_K=90.0,P_Pa=150000.0,dataset="cordier2021")
r = pcsaft_PT(q3)
println((ternary_converged=r.converged,rho=r.rho))
if r.converged
    back = pcsaft_Prho(merge(q3,(rho_kg_m3=r.rho,)))
    println((T_original=90.0,T_recovered=back.T,converged=back.converged))
end