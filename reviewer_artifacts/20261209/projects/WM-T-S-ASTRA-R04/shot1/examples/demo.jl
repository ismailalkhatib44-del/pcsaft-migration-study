using TitanPCSAFT

q = (species=["N2","CH4"],x=[0.2,0.8],T_K=90.0,P_Pa=1.5e5,phase="vapor")
for phase in ("vapor","liquid")
    z = pcsaft_PT(merge(q,(phase=phase,)))
    println((phase=phase,rho=z.rho,ln_phi_k=z.ln_phi_k,converged=z.converged))
end

# The source's third example requires ethane, absent from the default slice.
# Select the supplied paper's dataset explicitly, without substituting Gross ethane.
root = joinpath(@__DIR__,"..","data")
db = read_database_pcsaft((
    compound_file=joinpath(root,"cordier2021_compounds.data"),
    interaction_file=joinpath(root,"cordier2021_interactions.data")))
q3 = (species=["N2","CH4","C2H6"],x=[0.2,0.2,0.6],
      T_K=90.0,P_Pa=1.5e5,phase="liquid",database=db)
s = pcsaft_PT(q3)
println(s)
if s.converged
    println(pcsaft_Prho(merge(q3,(rho_kg_m3=s.rho,T_guess_K=90.0))))
end