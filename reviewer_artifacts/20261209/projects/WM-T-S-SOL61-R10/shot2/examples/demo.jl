using TitanPCSAFT

q = (species=["N2","CH4"], x=[0.2,0.8],
     phase="liquid", T_K=90.0, P_Pa=150000.0)

for phase in ("vapor", "liquid")
    r = pcsaft_PT(merge(q, (phase=phase,)))
    println(phase, ": rho = ", r.rho, " kg/m3; Z = ", r.Z)
    println("Sres(T,v) = ", r.Sres_V_J_mol_K,
            "; Sres(T,P) = ", r.Sres_PT_J_mol_K, " J/(mol K)")
end

r = pcsaft_PT(q)
back = pcsaft_Prho(merge(q, (rho_kg_m3=r.rho,)))
println("Inverse temperature = ", back.T, " K")
println("Expansion = ", alphaV(q).alpha_V, " K^-1")
println("Caloric/acoustic source result = ", cpcv_ssound(q))

db = paper_titan_database((;))
println("Explicit paper-augmented source examples = ",
        pcsaft_demo((database=db,)))

bubble = native_bubble_point(merge(q, (T_K=110.0,)))
println("110 K bubble = ", bubble)

println("Solid butane Cp at 100 K = ",
        cp_solid((species=["C4H10"], T_K=100.0)).Cpsolid)