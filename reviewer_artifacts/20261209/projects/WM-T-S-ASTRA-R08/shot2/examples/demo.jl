include(joinpath(@__DIR__,"..","src","Load.jl"))
using .TitanPCSAFT

q = (species=["N2","CH4"],x=[0.2,0.8],T_K=90.0,P_Pa=1.5e5)
for phase in ("vapor","liquid")
    s = pcsaft_PT(merge(q,(phase=phase,)))
    println((phase=phase,converged=s.converged,rho_kg_m3=s.rho,ln_phi=s.ln_phi_k))
end

q3 = (species=["N2","CH4","C2H6"],x=[0.2,0.2,0.6],
      T_K=90.0,P_Pa=1.5e5,phase="liquid",dataset="cordier2021")
s = pcsaft_PT(q3)
println((ternary=s,))
if s.converged
    inverse = pcsaft_Prho(merge(q3,(rho_kg_m3=s.rho,)))
    println((T_original=q3.T_K,T_inverse=inverse.T,converged=inverse.converged))
end