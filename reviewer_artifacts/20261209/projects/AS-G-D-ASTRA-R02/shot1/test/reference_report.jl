using PCSAFT
include("public_reference.jl")

println("Public reference comparison; differences are calculated minus supplied.")
println("Entropy uses the ideal-gas reference at the same temperature and density.")
println("case,converged,delta_rho_mol_m3,delta_Z,delta_A_J_mol,delta_H_J_mol,delta_S_J_mol_K,reference_entropy_identity_gap")

for row in PUBLIC_REFERENCE
    q = reference_inputs(row)
    s = evaluate_state(row.T, row.P, q.x, q.m, q.sigma, q.epsilon,
                       q.mass, q.kij, "stable")
    entropy_from_identity = (row.H - row.A) / row.T -
                            PCSAFT.R * (row.Z - 1.0)
    fields = (row.id, s.converged, s.rho_mol_m3 - row.rho, s.Z - row.Z,
              s.Ares_J_mol - row.A, s.Hres_J_mol - row.H,
              s.Sres_J_mol_K - row.S, row.S - entropy_from_identity)
    println(join(string.(fields), ","))
end