TitanPCSAFT is a self-contained Julia migration of Daniel Cordier's supplied nonassociating PC-SAFT implementation. Production code uses Base Julia; self-tests use the standard-library Test module. Discovery manifest: submission.toml. Entry file: src/TitanPCSAFT.jl. Scientific capability inventory: capabilities.toml.

Load with `using TitanPCSAFT` under `julia --project=.`. Run `julia --project=. examples/demo.jl`. Run self-tests with `julia --project=. -e 'using Pkg; Pkg.test()'`. No tools, compilation, or tests were executed during this repair.

The disclosed report lists only entropy failures. Their differences agree, to the rounding of the supplied Z values, with R*ln(Z). This identifies a reference-state mismatch: the public entropy is relative to an ideal gas at the same temperature and density, whereas the preceding artifact returned the same-pressure entropy. The required Sres_J_mol_K now returns the same-density expression `-R*(a_reduced + T*partial_T(a_reduced))`, with the derivative at fixed density and composition. The same-pressure expression from Gross A.47--A.48 remains available as Sres_PT_J_mol_K; Sres_rhoT_J_mol_K explicitly aliases the required entropy. This correction applies to every parameterized and named homogeneous calculation. Failure records include both explicit entropy fields. EOS equations, density roots, fugacity, enthalpy, and equilibrium algorithms remain unchanged. One independently verified transcription correction restores the source CH3CN solid Cp at 140 K from 13.60 to 13.61 cal/(mol K).

Parameterized interfaces:

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Use positive finite parameters, normalized nonnegative compositions, and symmetric kij with zero diagonal. Inputs are arbitrary explicit parameters; no calculation identifies a public case or reads reference-result tables. Homogeneous and pressure calculations support any component count; bubble calculations require two components and also support pure endpoints. phase is "stable", "liquid", or "vapor". All outputs use SI; sigma_A is in angstrom and input molar_mass_g_mol is in g/mol. Homogeneous fields include rho_mol_m3, rho_kg_m3, Z, Ares_J_mol, Hres_J_mol, Sres_J_mol_K, lnphi, phi, and converged. Descriptive density aliases are retained.

Thermodynamic references are explicit. Ares and Sres_J_mol_K compare with an ideal gas at the same T and density. Hres compares with the ideal-gas enthalpy at T; ideal enthalpy is density independent. Sres_PT_J_mol_K compares with an ideal gas at the same P and T. Consequently:

    Sres_PT = Sres + R*ln(Z)
    Hres - T*Sres = Ares + R*T*(Z-1)
    Hres - T*Sres_PT = Ares + R*T*(Z-1-ln(Z))
    sum(x .* lnphi) = Ares/(R*T) + Z-1-ln(Z)

The last expression is the same-pressure residual Gibbs energy divided by RT. "stable" root selection continues to use it. Changing the exposed entropy reference does not change phase selection.

A source-name calculation is:

    q = (species=["N2","CH4"], x=[0.2,0.8],
         phase="liquid", T_K=90.0, P_Pa=150000.0)
    s = pcsaft_PT(q)
    a = alphaV(q)
    c = cpcv_ssound(q)
    p = pcsaft_rhoT(merge(q,(rho_kg_m3=s.rho,)))
    inverse = pcsaft_Prho(merge(q,(rho_kg_m3=s.rho,)))

Each implemented source wrapper accepts one NamedTuple and ignores unused fields. Native rho is kg/m3; P/Psaft is Pa; T is K; ares/a_res is J/mol; Cp/Cv/Cpsolid/Cp0_idealgas is J/(mol K); ssound is m/s; alpha_V is 1/K; muskT_k, ln_phi_k and hressRT are dimensionless. Named phase is "liquid" or "vapor".

The default named database contains the two supplied N2/CH4 rows and kij=0.03. Names are case-sensitive after trimming. Missing species or pairs raise ArgumentError, including pairs involving an absent component of zero mole fraction. Optional data_dir selects a directory containing both source-named data files; fixed-column and whitespace rows, comments, association metadata, and symmetric duplicate detection are supported. Paths are independent of the process working directory. There is no persistent first-call cache, so source re_initialize is unnecessary. Association-enabled EOS records are rejected because the source association routine is unfinished.

The default database slice cannot support the source ternary demo. `pcsaft_demo((dataset="cordier2021",))` explicitly selects the paper's ethane parameters: m=1.6114, sigma=3.5245 A, epsilon/k=190.9926 K, mass=30.0690 g/mol, N2/ethane kij=0.07, methane/ethane kij=0.00. This opt-in works in all named wrappers. It neither modifies the source database nor substitutes the different Gross ethane row.

`bubble_point(q)` accepts source names, x, T_K, optional P_guess_Pa and y_guess. `binary_N2CH4_demo((T_K=110.0,))` retains the source continuation grid: 3000 grid points from 0.0001 to 0.999, 2999 output rows excluding the final point, first guesses P=100 Pa and y=(0.99999,0.00001), and outputs xN2, yN2, P_bar. examples/binary_curve.jl writes the two ASCII curve files; optional command-line arguments are temperature and grid count. Failed continuation returns completed rows and the failed composition.

The scientific implementation follows Gross Appendix A with corrections already present in Titan: the squared contact-function denominator, reciprocal C1, and direct chain-composition derivative omitted from printed A.35. A local first-order scalar differentiates the complete reduced Helmholtz expression at fixed molecular number density with unconstrained composition derivatives. Pressure uses the analytic compressibility expressions. Temperature-dependent interactions use kij=a+b*1e-4*T and participate in temperature derivatives.

R=8.31446261815324 J/(mol K), as required. Navo=6.0221413e23 mol^-1 retains the source value. kB=R/Navo makes pressure and density conversions consistent, replacing the source's slightly inconsistent independent constants. One angstrom is 1e-10 m; one bar is 1e5 Pa.

Retained capabilities and limitations:

- read_database_pcsaft and extract_species_prop retain database reading, native properties, and -99 extraction sentinels. Data can be added or removed without recompiling.
- P_pcsaft_rho, P_pcsaft_eta, pcsaft_rhoT, pcsaft_PT, pcsaft_Prho, and both Zandmu wrappers retain the independent-variable interfaces and residual chemical potentials.
- alphaV retains the constant-pressure density difference at relative temperature step 1e-4.
- cpcv_ssound retains the source relative difference step 1e-3 and arithmetic mean component molar mass in native Cp/ssound. Cp_corrected and ssound_corrected use composition-weighted mass. The parameterized heat_capacity interface accepts scalar mixture ideal Cp or a component vector and uses the weighted mass.
- cp_solid preserves all 181 table points, irregularities, interpolation and 4.184 J/cal conversion: 49 butane, 39 benzene, 44 acetonitrile, 49 HCN. Tabulated intervals are enforced and upper endpoints work.
- cp0_idealgas_joback preserves all active source fits: N2, CH4, C2H6, C3H8, ethylphenol, octane, C4H10, benzene/C6H6, CH3CN and HCN. N2 returns the source override 16.8, not the overwritten 7R/2. CH4 anchors are (90.729 K,43.5) and (100 K,44.0); ethane anchors are (90.36 K,2.6) and (100 K,4.60); propane anchors are (89.49 K,-8.467) and (200 K,20.542187). Extrapolation and negative calibrated values are preserved without clipping or physical validity claims. Active source group-coefficient signs are retained.
- The inactive methane oscillator alternative has n=[4.0016,0.008449,4.6942,3.4865,1.6572,1.4115] and Theta=[648,1957,3895,5705,15080] K. Inactive methane/ethane Joback alternatives use one/two CH3 groups (19.500,-0.00808,1.53e-4,-9.70e-8). These alternatives remain inventoried rather than replacing active fits.
- univ_cst retains all 42 Gross Table 1 coefficients. intext_linear provides values, slopes, zero second derivatives and default endpoint-segment extrapolation; it accepts the upper endpoint and rejects repeated coordinates. resol_sys2x2 retains Cramer's formulas and reports a singular system.
- nalkane_correlation explicitly implements Gross Appendix B B.1--B.3 for M>=16.043 g/mol; it never overwrites database values.
- association_terms is unsupported: it was disconnected and stopped before computing outputs. No association, multipole, polar or electrolyte correction was invented.
- FOUL console formatting, number-string formatting, conditionals and timers, plus utils_dc compiler diagnostics, allocation checks and call-path helpers, are omitted as non-scientific compatibility interfaces. Julia records, exceptions and plain output replace them. Source reset_timer's all-timers behavior is not reproduced. Project.toml replaces the Makefile.
- README-mentioned Dockerfile, plotting notebook, figures, experimental data and saved curves were not supplied.
- Cordier's diffusion, Haase/Soret, hydrostatic alkanofer, ice EOS, viscosity, Wilke-Chang, clathrate, crust, Rayleigh and molecular-dynamics models are literature context without corresponding supplied implementations or complete ancillary inputs. Gross regression, comparison SAFT/PR, general flash and polymer LLE likewise are not claimed migrated capabilities.

Liquid and vapor select the highest and lowest located mechanically stable roots. Stable selects the smallest homogeneous same-pressure residual Gibbs energy among located roots; this is not a multicomponent flash or global composition-stability analysis. Logarithmic and linear packing grids bracket roots, followed by bisection. Very narrow near-critical roots can escape the finite grid. Absence of a root produces converged=false and NaNs. Fixed-density pressure may be negative in a mathematical EOS state; fugacity/property wrappers mark nonpositive Z unsuccessful.

Bubble solving uses log fugacity equality, damped Newton in log pressure and logit vapor composition, bounded iterations and distinct phase densities. Pure endpoints use the present component's fugacity. Identical-phase solutions are rejected. Supercritical or unbracketed coexistence returns converged=false. Prho corrects the source's uninitialized-T interaction construction and incorrectly normalized Newton derivative, rebuilding kij at trial temperatures. Its default initial guess is 273 K and fallback range is 0.1--100000 K.

Corrected hressRT uses the fixed-density derivative of reduced Helmholtz energy, `-T*partial_T(a_reduced)+Z-1`. legacy_enthalpy separately preserves the source fixed-pressure finite difference of dimensional A with frozen kij. The source caloric mixture-mass defect is retained only in its named native outputs and explicitly supplemented with corrected results.

Data files preserve the supplied source database, protocol fixtures, all 20 public cases and rounded reference values, Gross Table 2 and Table 4, and literature metadata. Reference tables are used only by tests. Gross nitrogen differs from Titan N2; protocol propane/hexane masses differ slightly from Gross Table 2. Literature values do not implicitly extend the named source database.

Reasoning-based review checked the entropy offset against the report, fixed-density dimensional-A differentiation, both entropy/Gibbs identities, dilute limits, failure-field consistency, coefficient orientation, unit conversions, composition derivatives, root selection, enthalpy reduction, database symmetry, empirical Cp0 overrides, interpolation endpoints and module inclusion. Delivered tests cover differentiation, invalid inputs, native examples, PT/Prho round trips, coexistence fugacity equality, independent finite-difference thermodynamic identities, both entropy conventions and all rounded public rows. They have not been executed.

Attribution: Daniel Cordier's supplied PC-SAFT-Titan implementation; Gross and Sadowski, Ind. Eng. Chem. Res. 40, 1244--1260 (2001), DOI 10.1021/ie0003887; Cordier et al. (2021), Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers, supplied manuscript and archive DOI 10.5281/zenodo.5085305. The source requests citation of Cordier et al. (2021) or Cordier et al. (2017), DOI 10.1038/s41550-017-0102. FOUL is attributed to Philipp Emanuel Weidmann under GPL version 3; its implementation is not copied. No overall Titan source license was specified in the packet.

Final submission note: manifest submission.toml; entry src/TitanPCSAFT.jl; module TitanPCSAFT. Self-checks were reasoning-based only; no repaired execution or acceptance result is claimed.