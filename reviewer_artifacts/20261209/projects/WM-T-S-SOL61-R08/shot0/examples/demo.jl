using TitanPCSAFT

q = (species=["N2", "CH4"], x=[0.2, 0.8], phase="liquid",
     T_K=90.0, P_Pa=1.5e5)

s = pcsaft_PT(q)
println(s)
s.converged || error(s.reason)

inverse = pcsaft_Prho(merge(q, (rho_kg_m3=s.rho,)))
println("P-rho temperature: ", inverse.T, " K; converged=", inverse.converged)
println(alphaV(q))
println(cpcv_ssound(q))
println(cpcv_ssound_corrected(q))

# Small callable version of the supplied isothermal binary diagram.
# Remove N_N2 to request the source's 2999-point default.
d = binary_N2CH4_demo((T_K=110.0, N_N2=8, x_N2_1=0.02, x_N2_2=0.70))
println("Diagram points: ", length(d.xN2), "; converged=", d.converged)

# Standalone correlations do not require EOS database entries.
println(cp_solid((species=["C4H10"], T_K=100.0)))
println(cp0_idealgas_joback((species=["C2H6"], T_K=95.0)))
println(alkane_parameters((M_g_mol=142.285,)))