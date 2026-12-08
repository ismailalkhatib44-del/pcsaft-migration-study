# TitanPCSAFT

Self-contained Julia migration of the supplied Daniel Cordier PC-SAFT implementation. Uses only Julia Base and the standard-library Test module for optional tests.

Load with `julia --project=.` and `using TitanPCSAFT`, or include `src/TitanPCSAFT.jl` and use `.TitanPCSAFT`.

The common interfaces are discovered through `submission.toml`:

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    z = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(90.0, z.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Check `converged` before consuming a solved state. Failed solves return NaNs and a reason. Invalid inputs throw `ArgumentError` or `DomainError`. Fixed-density pressure can be negative in unstable regions; that is an EOS result. Fugacity at nonpositive Z is undefined and reports failure.

The positional interfaces accept arbitrary nonassociating component parameters, including mixtures beyond two components for homogeneous calculations. External units are K, Pa, mol/m³, kg/m³, J/mol and J/(mol K); `sigma_A` is angstrom and input molecular weights are g/mol. `phase` selects the lowest-density mechanical root, highest-density mechanical root, or minimum homogeneous Gibbs-energy root. `"stable"` does not perform a mixture flash or global phase-split stability analysis.

Named source wrappers each accept exactly one NamedTuple, ignore unrelated fields, and preserve native output names:

    q = (species=["N2","CH4"], x=[0.2,0.8],
         phase="liquid", T_K=90.0, P_Pa=150000.0)
    z = pcsaft_PT(q)
    inv = pcsaft_Prho((species=q.species, x=q.x, phase=q.phase,
                       P_Pa=q.P_Pa, rho_kg_m3=z.rho))
    expansion = alphaV(q)
    caloric = cpcv_ssound(q)
    cp = cp_solid((species=["HCN"], T_K=100.0))
    cp0 = cp0_idealgas_joback((species=["ethylphenol"], T_K=300.0))
    props = extract_species_prop((species=["N2","CH4"],))
    constants = univ_cst((;))

Only N2, CH4 and their interaction pair are in the supplied active database. Correlation-only names such as HCN or C2H6 remain available in their original heat-capacity routines without becoming EOS compounds. Raw database files are retained and reread on each source-wrapper invocation. Adding a nonassociating species requires a complete compound row and every required interaction pair; missing data never default to zero interaction.

`TitanPCSAFT.binary_diagram()` recreates the source default 2999 liquid-composition points at 110 K. This is computationally expensive. `TitanPCSAFT.write_binary_diagram(result, "binary_diag_N2CH4_L.dat", "binary_diag_N2CH4_V.dat")` writes converged liquid and vapor rows in mole fraction and bar. The callable `binary_N2CH4_demo(q)` evaluates one point.

All source scientific routines, source examples, utilities, paper-only models, omissions, units, and corrections are inventoried in `capabilities.toml` and `docs/inventory.md`. Complete solid tables and active ideal heat-capacity coefficients are in `src/Caloric.jl`. Paper parameter tables and public reference values are retained under `data/`; they are not runtime lookup tables.

Scientific corrections are explicit: consistent contract R; thermodynamic fixed-density residual enthalpy; corrected temperature inversion; weighted mixture molar mass for Cp; endpoint interpolation; and complete database association metadata parsing. Active empirical Cp0 overrides and suspicious source coefficient signs are preserved.

`Sres_J_mol_K` is relative to ideal gas at the same T and molar density, consistent with the supplied public reference table. It is also returned as `Sres_rhoT_J_mol_K`. The same-T,P entropy is separately returned as `Sres_PT_J_mol_K`, using Gross–Sadowski A.47–A.48:

    Sres_PT = Sres_rhoT + R*log(Z)
    Sres_rhoT = (Hres-Ares)/T - R*(Z-1)
    Gres = Ares + R*T*(Z-1-log(Z))
    Sres_PT = (Hres-Gres)/T

The bounded repair fixes an out-of-domain derivative during every density-root scan: the previous centered pressure-slope stencil stepped beyond the closest-packing bound at the final grid point. A second-order backward stencil is now used at that boundary. The Helmholtz equations, coefficients, root grid, branch selection and bubble algorithms are retained. Entropy reference conventions are made explicit as described above.

Run optional checks with `julia --project=. test/runtests.jl`. No tools, compilation or numerical execution were available during this repair. Reasoning-based review covered the derivative boundary, density conversion, Helmholtz derivatives, direct chain derivative, ideal-density limit, both entropy conventions, root selection, bubble fugacity equations, correlation branches, table lengths, and singular/invalid-input handling. See `docs/self_review.md`.

Manifest: `submission.toml`; entry: `src/TitanPCSAFT.jl`; additional discovery: `capabilities.toml`.

Original scientific implementation: Daniel Cordier. Cite Gross and Sadowski (2001), DOI 10.1021/ie0003887, and Cordier et al. (2021), *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers*, or Cordier et al. (2017), DOI 10.1038/s41550-017-0102, as requested by the source documentation. FOUL utilities were inventoried but their GPL-licensed Fortran implementation is not included.