# Assigned-material inventory and migration decisions

All supplied source modules, both demos, the Makefile, source README, both database slices, both papers, equation-page images, the contract, and the public protocol/reference tables were reviewed from the packet. No external files or tools were consulted.

## Executable scientific source

| Source routine | Migrated behavior |
|---|---|
| read_database_pcsaft | Reads properties and symmetric interaction coefficients; duplicate detection; module-relative defaults; association metadata preserved. |
| extract_species_prop | Extracts exact-name property rows; preserves the -99 undefined composition and association sentinels. |
| P_pcsaft_rho | Pressure, Z, chemical potentials, residual Helmholtz energy at mass density and T. |
| P_pcsaft_eta | Same properties at packing fraction and T, including mass-density conversion. |
| Zandmu_pcsaft_PT | Resolves density from P,T on requested homogeneous branch. |
| Zandmu_pcsaft_Prho | Resolves T from P,mass density; defective derivative scaling and undefined interaction-temperature handling corrected. |
| pcsaft_PT | Named-species P,T properties, log fugacity coefficients, legacy optional hressRT, and separately corrected residual enthalpy. |
| pcsaft_rhoT | Named-species fixed-density properties and dimensional residual Helmholtz energy. |
| pcsaft_Prho | Named-species inverse-temperature properties and fugacity. |
| alphaV | Source centered fixed-pressure density difference, relative T step 1e-4. |
| cpcv_ssound | Source dimensional Helmholtz second derivative, pressure derivatives, Cp/Cv and sound speed, relative step 1e-3. |
| cp0_idealgas_joback | Every active species branch and all active source coefficients. |
| cp_solid | Every tabulated datum, linear interpolation and 4.184 J/cal conversion. |
| univ_cst | All 42 Gross Table 1 constants. |
| intext_linear | Linear interpolation, slope, zero curvature and optional endpoint extrapolation; endpoint defect corrected. |
| association_terms | Unfinished, disconnected and explicitly unsupported. |
| binary_N2CH4_demo | Bubble equations, continuation, source grid and output units/files. |
| resol_sys2x2 | Cramer solution, exact singularity detection, structured failure. |
| pcsaft_demo | Two binary examples; explicit database augmentation enables ternary and inverse-temperature example. |

The minimum positional contract supports parameterized homogeneous states and pressure for any component count. It also exposes corrected residual H/S and homogeneous Gibbs root selection, and binary bubble equilibrium. The additional NamedTuple interfaces retain source routine names and native units.

### EOS preservation

The source's effective segment diameter, BMCSL hard-sphere energy, chain formation, universal dispersion polynomials, Lorentz segment diameter and geometric-energy mixing rule are retained. In particular, energy mixing is sqrt(epsilon_i*epsilon_j)*(1-kij), not an independently chosen alternative.

The source already corrects two printed-paper defects: the second contact-function denominator is squared, and the chain composition derivative includes -(m_k-1)*ln(g_kk). Differentiating the Helmholtz expression retains both corrections. C2 has the negative derivative sign consistent with the source and Appendix A.31 text.

Chemical potentials use a+Z-1+a_xk-sum(x_j*a_xj). Composition derivatives are unconstrained and at fixed number density, as required by the paper. No erroneous mass-density composition derivative is added.

Common H/(RT)=-T*a_T+Z-1 and S(P,T)/R=-T*a_T-a+ln Z. These imply G/(RT)=a+Z-1-ln Z and G/(RT)=sum(x*lnphi). The residual entropy convention is the pressure/temperature convention of Appendix A.48.

### Intentional numerical and scientific changes

1. Density roots are bracketed over a positive physical packing interval. Negative-to-positive pressure crossings provide mechanical stability. The liquid/vapor labels choose the largest/smallest resolved stable roots; `"stable"` minimizes homogeneous Gibbs energy. This replaces the source unrestricted Newton iteration and process termination.
2. Packing fractions at or above pi/(3sqrt(2)) are rejected, following the supplied paper's physical relevance statement. No algorithm promises resolution arbitrarily close to a critical double root.
3. Input fractions must be finite, nonnegative and sum to one within 1e-10. Fractions inside that tolerance are normalized for roundoff. The original checks inconsistently warned only about sums above unity and allowed invalid fractions.
4. The inverse-temperature source routine divided dP/dT by T while using a normalized pressure residual; its caller also constructed kij with an undefined output T. Both defects are independently identified and corrected. Temperature-dependent interactions are evaluated during the actual temperature inversion.
5. Native `hressRT` is preserved as a compatibility output: the source differentiates dimensional A at fixed P, divides by R and adds Z-1, while freezing kij. This is not Appendix A.46. Correct fixed-density reduced-energy differentiation is separately exposed; the positional contract uses it exclusively.
6. The acoustic source uses an arithmetic mean of component molar masses. That default is retained. An explicit `correct_molar_mass=true` option applies mole-weighted mass, and both Cp variants are returned.
7. Association columns are parsed as metadata, correcting the original reader that consumed them as reference text. The incomplete association theory is not activated. Associative custom database rows require an explicit nonassociating projection flag.
8. Linear interpolation now accepts the highest endpoint. The original incorrectly tested x0==x(Nx) and stopped. Duplicate abscissas now raise a clear error.
9. Bubble solving uses log fugacity equality, positive-pressure and normalized-vapor coordinates, damping and finite density separation. It does not declare a merged single-phase root to be a bubble point. Convergence tolerance is a maximum log-fugacity residual of 1e-8.
10. Stateful initialization, fixed array dimensions, allocation checks, ANSI diagnostics and STOP are replaced by local allocations, immutable parameter structures, exceptions and structured results. Default database files resolve relative to the module.

Root scans and fallback inverse-temperature bounds are numerical search limits, not new fluid correlations. Bubble pure saturation scanning spans 1e-4 to 1e9 Pa and can report failure. Temperature inversion defaults to 1e-4 through 1e7 K and permits caller-selected bounds.

## Correlation inventory and scope

Solid tables are embedded verbatim numerically in `src/Correlations.jl`: C4H10 49 points, C6H6 39, CH3CN 44, HCN 49. Their apparent phase-transition anomalies and entries beyond the commented melting temperatures are retained. The routine is a tabular query, not a phase-stability calculation.

Active Cp0 source branches are:

- N2: constant 16.8 J/(mol K), an acoustic adjustment near 77 K overriding the earlier 7R/2 assignment.
- CH4: line through (90.729 K,43.5) and (100 K,44.0).
- C2H6: line through (90.36 K,2.6) and (100 K,4.60).
- C3H8: line through (89.49 K,-8.46700) and (200 K,20.542187). The nearby prose mentions 85.48 K; the active numeric assignment 89.49 is preserved.
- ethylphenol: five active Joback group contributions with counts 1,1,4,2,1.
- octane and C4H10: CH3/CH2 group counts 2/6 and 2/2.
- benzene and C6H6: six copies of the source's positive aromatic coefficients.
- CH3CN and HCN: source nitrile coefficients, including their positive b and d signs.

The generic polynomial is sumA-37.93+(sumB+0.210)*T+(sumC-3.91e-4)*T^2+(sumD+2.06e-7)*T^3. No signs were repaired from unsupplied Poling tables. Negative results are possible under the source correlations. The source imposes no T validity checks for Cp0; Julia rejects only nonpositive/nonfinite T and preserves mathematical extrapolation.

Inactive source alternatives are not selected: methane's Setzmann-Wagner oscillator formula (n0=4.0016, n=[0.008449,4.6942,3.4865,1.6572,1.4115], theta=[648,1957,3895,5705,15080] K), methane's one-CH3 Joback variant, and ethane's two-CH3 Joback variant. They were commented out in the supplied implementation.

## Data and papers

The exact two source database files are retained. The native default is N2/CH4, using the Titan nitrogen parameters m=1.2414,sigma=3.2992,epsilon/k=89.223. The different Gross Table 2 nitrogen row is not substituted.

All public protocol parameter, pair, test and expected-result CSVs are retained. They are validation observations and explicit input examples; the EOS does not branch on case IDs or recognize particular inputs.

The supplied Gross 2001 paper provides the implemented nonassociating equations and universal constants. Its 78 Table 2 parameter rows and fit-temperature ranges are retained as reference data in `data/gross_2001_table2.csv`. Its PC-SAFT Table 4 pair coefficients and reported temperature bounds are retained separately. They do not auto-populate the Titan database. Numerical entries such as the printed 1-hexene mass and reversed nitrogen/ethylene temperature bounds are retained without editing. Statistical fit deviations and comparison-model coefficients are literature context, not active Titan correlations.

Gross Appendix B's nine constants are exposed explicitly through `alkane_parameters`. The molecular mass unit there is g/mol; this correlation has a distinct n-alkane/polyethylene scope and does not replace specific fitted rows.

Cordier 2021 supplies a distinct ethane parameter set and two additional interaction pairs; `paper_titan_database` is an explicit, provenance-labelled augmentation. This can run the source ternary example. The implementation does not quietly use paper data to fill missing source rows.

The papers' figures, literature summaries and scientific predictions are explanatory reference material, not precomputed output tables for this project. Original PDFs and images are not recreated as artificial files.

## Unsupported paper applications and missing assets

The source module provides thermodynamic primitives used in the alkanofers paper, not the complete reservoir simulator. The packet does not contain executable barodiffusion/thermodiffusion integration, an ice EOS, viscosity or conductivity coefficient tables, Haase kinetic ideal-gas factors, Kihara potentials/Langmuir constants, GROMACS inputs/trajectories, or noble-gas database pairs. Consequently the project does not implement vertical crust integration, Wilke-Chang/BHVW transport correlations, clathrate occupancies, MD simulation, or the full ternary Onsager reservoir model. No new assumptions are supplied for those missing pieces.

The source README references a plotting notebook, experimental-data directory, example result directory, Dockerfile and graphics absent from the packet. These are not reconstructed. The Julia diagram function supplies plain ASCII data for downstream plotting.

## Non-scientific source utilities

`utils_dc` supplies numeric-kind constants, compiler/IEEE console diagnostics, allocation error handling and call-path concatenation. Float64, Julia exceptions and native stack traces replace these functions. `display_compil_numpres`, `alloc_error`, `concapath`, `wf`, `i2s` and `r2s` compatibility symbols are omitted.

FOUL helpers `get_escape_sequence`, `split_string`, `lower_case`, `integer_to_string`, `real_to_string`, `real_to_string_scientific`, and `real_to_string_scientific_short` are omitted. FOUL's `iif_integer`, `iif_real`, `iif_string`, `get_time`, `start_timer`, `stop_timer`, `reset_timer`, `get_timer_count`, `write_formatted`, `start_section`, `end_section`, `set_formatting`, and `clear_formatting` are omitted. Their optional styling, padding, cursor-control and timing behaviors do not influence scientific values. The source reset_timer resets all timer arrays regardless of timer ID; that side effect is not reproduced.

The Fortran Makefile, compiler-specific flags and linked executables are replaced by Project.toml and Julia examples. Demo output timestamp formatting and ANSI presentation are omitted, while scientific settings, units and diagram columns remain available.

## Frozen review note

Manifest: `submission.toml`. Entry: `src/TitanPCSAFT.jl`. Discovery: `capabilities.toml`. Reasoning-only checks included equation differentiation, independent-coordinate choice, dimensional conversions, source correlation preservation, endpoint behavior, inversion corrections, bubble degeneracy, and data provenance. Executable invariant tests and a public-table comparison script are supplied for the runner; no compilation or evaluator feedback was available before artifact freeze.