# Assigned-material inventory

The packet contained six source/build files, two database slices, the original README, Gross–Sadowski (2001), Cordier et al. (2021), the common submission contract, component/binary protocol parameters, twenty public test inputs and twenty frozen reference results. The eight supplied equation-page images resolve the PDF extraction ambiguities. No files, species parameters, experimental directories, notebooks or Docker configurations outside the packet have been assumed.

## Scientific implementation

| Source routine | Migrated behavior |
|---|---|
| `read_database_pcsaft` | Compound and interaction records, references, association metadata, unordered-pair duplicate detection. Editable bundled files; rereading removes saved-state dependence. |
| `extract_species_prop` | All requested species and original undefined-field sentinels. |
| `P_pcsaft_rho` | Pressure, Z, residual chemical potentials and dimensional residual Helmholtz energy at fixed mass density and T. |
| `P_pcsaft_eta` | Same outputs and mass density from reduced density and T. |
| `Zandmu_pcsaft_PT` | Phase-selected pressure inversion and complete state. |
| `Zandmu_pcsaft_Prho` | Temperature inversion with the source 273 K preference. |
| `pcsaft_PT` | Named species, interaction correlation, density, chemical potentials, fugacities, residual enthalpy. |
| `pcsaft_rhoT` | Named fixed-density interface. |
| `pcsaft_Prho` | Named fixed-P/rho interface. |
| `alphaV` | Isobaric centered density derivative. |
| `cp_solid` | All experimental heat-capacity tables: 49 butane, 39 benzene, 44 acetonitrile and 49 hydrogen cyanide points. |
| `cp0_idealgas_joback` | Every active branch: N2, CH4, C2H6, C3H8, ethylphenol, octane, C4H10, benzene/C6H6, CH3CN, HCN. |
| `cpcv_ssound` | Source Cp0 mixture contribution, residual Helmholtz curvature, compressibility, expansivity, Cp, Cv and acoustic speed. |
| `univ_cst` | All 42 universal decimal coefficients. |
| `intext_linear` | Linear interpolation, optional slope/zero curvature, two-point grids and endpoint-segment extrapolation. |
| `association_terms` | Unsupported unfinished source routine; explicit failure stub. |
| `resol_sys2x2` | Direct determinant solution and singularity reporting. |
| `binary_N2CH4_demo` | Isothermal two-component equilibrium; one-point wrapper, grid generator and optional two-file exporter. |
| `pcsaft_demo` | Two available binary examples; explicit unavailable ternary example. |

The common positional parameter interfaces add SI interoperability without requiring database species names. They do not hardcode cases or alter parameter values.

The source module's repeated rho/eta kernels are consolidated into one Helmholtz kernel. Exact first derivatives use locally implemented forward differential arithmetic. This differentiates the direct `-(m_k-1) log(g_kk)` chain term already present in Cordier's code; it does not reproduce the omission in printed Gross–Sadowski A.35. The squared denominator in the contact distribution, reciprocal C1, and negative C2 derivative follow the source and Appendix A rather than misprinted main-text equations.

## Correlations and scope

The database N2 set is m=1.2414, sigma=3.2992 angstrom, epsilon/k=89.223 K. It is intentionally distinct from the Gross paper's nitrogen fit, m=1.2053, sigma=3.3130, epsilon/k=90.96. Methane database mass is 16.04250 g/mol, while the Gross table rounds it to 16.043. Paper tables remain references and do not replace active source data.

For database interactions, `kij(T)=a+b*1e-4*T`; both component orders are equivalent. Pure diagonals are zero. Every distinct requested pair must be supplied, even when one component has zero mole fraction.

Source empirical Cp0 behavior is retained:
- N2 is 16.8 J/(mol K), overriding 7R/2.
- CH4 is the line through (90.729 K,43.5) and (100 K,44).
- C2H6 is the line through (90.36 K,2.6) and (100 K,4.60).
- C3H8 is the line through (89.49 K,-8.46700) and (200 K,20.542187).
- Source Joback coefficients and group counts, including inconsistent aromatic and nitrile signs across branches, are preserved exactly.
- No published validation bounds are supplied for the Joback branches. Positive T is accepted; line extrapolation, including negative Cp0, is observable. Caloric fluid results additionally require physically positive final Cp and Cv.

Commented methane oscillator and methane/ethane alternative Joback branches were not active capabilities. They are intentionally not activated. Their omission does not change active source behavior.

The solid tables retain every irregularity, including acetonitrile's drop at 220 K, HCN's transition near 170 K, and table endpoints extending beyond nominal melting temperatures. No smoothing, extrapolation or phase-transition replacement is imposed on `cp_solid`.

`alkane_parameters` explicitly implements Gross Appendix B, with methane unit mass 16.043 g/mol, coefficients:
- sigma: 3.7039, -0.3226, 0.6907 angstrom;
- m/M: 0.06233, -0.02236, -0.01563 mol/g;
- epsilon/k: 150.03, 80.68, 38.96 K.

High-mass limits are sigma=4.0720, m/M=0.02434 and epsilon/k=269.67. This optional paper correlation is not a new source-database assumption.

## Intentional changes and identified corrections

1. Contract R replaces source R=8.3144621. Navo retains source 6.0221413e23. kB is R/Navo, rather than the independently rounded source 1.3806488e-23, so molar pressure and energies use a consistent R.
2. Density roots are bracketed below closest packing, mechanically screened, and selected by branch. Source unconstrained Newton could leave the domain or terminate the whole process. Numerical roots may differ when its starting guess crossed branches.
3. `stable` compares homogeneous Gibbs energies, not global mixture phase-split stability.
4. Residual H uses the derivative of reduced a at fixed molar density, as Gross A.46 requires. Source optional `hressRT` differentiated dimensional RTa along fixed P; that is neither the required derivative nor the correct reduced quantity.
5. Named temperature-dependent interaction caloric derivatives include the supplied kij(T) dependence. Explicit matrix inputs remain fixed with temperature. The bundled interaction has b=0.
6. Temperature inversion fixes the source uninitialized T used for kij and the Newton scaling `/temp` instead of `/P`. Temperature dependence is reevaluated. Multiple roots retain a stated 273 K preference.
7. Mixture Cp uses the weighted mean molar mass. The source divided an unweighted mass sum by species count. Pure species remain equivalent.
8. Full association metadata is parsed rather than left uninitialized by the source fixed-column reader. Associating calculations remain unsupported.
9. Interpolation accepts the last endpoint and rejects duplicate grid coordinates. Source's `x0 == x(Nx)` guard erroneously stopped.
10. Invalid scalar zero inputs, nonfinite values, negative compositions and nonnormalized compositions are explicitly rejected. Source normalization diagnostics were inconsistent and often warning-only.
11. Returned records/exceptions replace STOP, console warnings, mutable caches and Fortran call counters. Unused fields do not affect wrappers.
12. Bubble iteration uses positive pressure and bounded vapor composition, damped Newton steps and distinct-density checks. It retains both source fugacity equations. No Wilson, Antoine or other vapor-pressure correlation is introduced.
13. Binary output is explicit, without automatic file writes, dates or ANSI decoration. Source default grid has N_N2-1 rows; this convention is retained.

## Examples and paper-only capabilities

The original source's ternary N2/CH4/C2H6 example is unavailable with the assigned database slice. The separate 2021 paper gives ethane m=1.6114, sigma=3.5245, epsilon/k=190.9926 and kij(N2,C2H6)=0.07, kij(CH4,C2H6)=0.00. These values are retained in `data/cordier_2021_reference.csv` with their paper-only scope, not activated.

Gross Table 2's 78 parameter sets and fit ranges are retained in `data/gross_2001_components.csv`. Table 4's binary fits, illustrative additional binary fits, heat-capacity comparison statistics and polymer context are retained separately. They are not a general interaction database.

Cordier's paper describes additional models absent from `mod_pcsaft`:
- nonideal ternary diffusion tensor and Onsager coefficients, Appendix B.1–B.18;
- Haase thermal diffusion, B.19 and main-text 10–14;
- hydrostatic integration and effective ice/liquid density;
- Wilke–Chang diffusion and BHVW viscosity closures;
- geothermal crust, ice thermodynamics and mixing-length convection, Appendix C;
- Darcy seepage and diffusion timescales;
- Rayleigh-number calculations and thermal conductivity closures;
- van der Waals–Platteeuw cage occupancy and clathrate guest fractions;
- GROMACS molecular dynamics, transport and fluctuation calculations;
- noble-gas compositional models.

Those are contextual research capabilities, not runnable source routines supplied here. Their missing constitutive parameters, complete ice EOS, Kihara constants, viscosity closures, ideal-gas thermal diffusion factors and simulation inputs prevent self-contained reproduction without new assumptions. They are explicitly unsupported. The paper's numerical comparison data are retained. No diffusion, clathrate, geophysical or MD simulator is claimed.

## Non-scientific source inventory

`foul_helpers`: get_escape_sequence; split_string; lower_case; integer_to_string; real_to_string; real_to_string_scientific; real_to_string_scientific_short.

`foul_iif`: iif_integer; iif_real; iif_string.

`foul_timing`: get_time; start_timer; stop_timer; reset_timer; get_timer_count. The source reset_timer clears every timer, regardless of its argument.

`foul`: write_formatted; start_section; end_section; set_formatting; clear_formatting; ANSI style selection, output-unit settings and section width.

`utils_dc`: display_compil_numpres; alloc_error; concapath; numeric-kind constants and aliases wf/i2s/r2s.

These non-scientific APIs are omitted; Julia equivalents cover incidental output and failures. Their exact padding, CPU timing, cursor control and compiler diagnostic interfaces are not reproduced. Float64 explicitly replaces selected_real_kind. Julia packaging replaces Makefile compiler options and link steps. The absent plotting notebook, Dockerfile, experimental directories and example-result files mentioned by the original README were not supplied and are not reconstructed.