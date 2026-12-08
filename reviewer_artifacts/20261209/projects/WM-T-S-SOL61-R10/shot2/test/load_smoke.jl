# Exercise the entry-file inclusion route exposed by submission.toml.
include(joinpath(@__DIR__, "..", "src", "TitanPCSAFT.jl"))
let api = TitanPCSAFT
    s = api.evaluate_state(298.15, 1e6, [1.0], [1.0], [3.7039],
                           [150.030], [16.0425], zeros(1,1), "stable")
    @assert s.converged
    @assert all(isfinite, (s.rho_mol_m3, s.Z, s.rho_kg_m3,
                          s.Ares_J_mol, s.Hres_J_mol, s.Sres_J_mol_K,
                          s.Sres_PT_J_mol_K))
    @assert s.Sres_J_mol_K == s.Sres_V_J_mol_K
    p = api.evaluate_pressure(298.15, s.rho_mol_m3, [1.0], [1.0],
                              [3.7039], [150.030], zeros(1,1))
    @assert p.converged
    @assert isapprox(p.P_Pa, 1e6; rtol=1e-7)
end