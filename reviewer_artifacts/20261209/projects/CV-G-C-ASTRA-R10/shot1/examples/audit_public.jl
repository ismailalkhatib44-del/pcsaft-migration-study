using GrossPCSAFT
include(joinpath(@__DIR__, "..", "test", "public_cases.jl"))

println("Signed differences: calculated minus supplied rounded reference.")
println("Reference Sres uses the same-density ideal-gas reference.")
println("case,rho_mol_m3,Z,Ares_J_mol,Hres_J_mol,Sres_J_mol_K,reference_identity_error_J_mol")
for c in public_cases()
    s = evaluate_state(c.T, c.P, c.x, c.m, c.sigma, c.epsilon, c.mass, c.kij, "stable")
    # Convert reference entropy by A.47 before testing the TP Gibbs identity.
    g_from_a = c.A + R * c.T * (c.Z - 1.0 - log(c.Z))
    reference_s_tp = c.S + R * log(c.Z)
    reference_error = c.H - c.T * reference_s_tp - g_from_a
    if s.converged
        println(join((c.id, s.rho_mol_m3 - c.rho, s.Z - c.Z,
                      s.Ares_J_mol - c.A, s.Hres_J_mol - c.H,
                      s.Sres_J_mol_K - c.S, reference_error), ','))
    else
        println(c.id, ",calculation failed: ", s.message)
    end
end