# Assigned-material inventory

The packet contained six source/build files, two database slices, the original README, Gross–Sadowski (2001), Cordier et al. (2021), the common submission contract, component/binary protocol parameters, twenty public test inputs and twenty frozen reference results. The eight supplied equation-page images resolve PDF extraction ambiguities. No files, species parameters, experimental directories, notebooks or Docker configurations outside the packet have been assumed.

## Scientific implementation

| Source routine | Migrated behavior |
|---|---|
| `read_database_pcsaft` | Compound and interaction records, references, association metadata, unordered-pair duplicate detection. Editable bundled files; rereading removes saved-state dependence. |
| `extract_species_prop` | Requested species and original undefined-field sentinels. |
| `P_pcsaft_rho` | Pressure, Z, residual chemical potentials and dimensional residual Helmholtz energy at fixed mass density and T. |
| `P_pcsaft_eta` | Same outputs and mass density from reduced density and T. |
| `Zandmu_pcsaft_PT` | Phase-selected pressure inversion and complete state. |
| `Zandmu_pcsaft_Prho` | Temperature inversion with source 273 K preference. |
| `pcsaft_PT` | Named species, interaction correlation, density, chemical potentials, fugacities, residual enthalpy. |
| `pcsaft_rhoT` | Named fixed-density interface. |
| `pcsaft_Prho` | Named fixed-P/rho interface. |
| `alphaV` | Isobaric centered density derivative. |
| `cp_solid` | All experimental tables: 49 butane, 39 benzene, 44 acetonitrile and 49 hydrogen cyanide points. |
| `cp0_idealgas_joback` | Every active branch: N2, CH4, C2H6, C3H8, ethylphenol, octane, C4H10, benzene/C6H6, CH3CN, HCN. |
| `cpcv_ssound` | Cp0 mixture contribution, residual Helmholtz curvature, compressibility, expansivity, Cp, Cv and acoustic speed. |
| `univ_cst` | All 42 universal decimal coefficients. |
| `intext_linear` | Linear interpolation, slope/zero curvature, two-point grids and endpoint-segment extrapolation. |
| `association_terms` | Unsupported unfinished source routine; explicit failure stub. |
| `resol_sys2x2` | Determinant solution and singularity reporting. |
| `binary_N2CH4_demo` | Isothermal binary equilibrium, one-point wrapper, grid generator and optional two-file exporter. |
| `pcsaft_demo` | Two available binary examples; explicit unavailable ternary example. |

Common positional parameter interfaces add SI interoperability without requiring species names. They contain no case-specific parameter substitutions.

Repeated rho/eta kernels are consolidated into one Helmholtz kernel. Exact first derivatives use local forward differential arithmetic. This includes the direct `-(m_k-1) log(g_kk)` derivative present in Cordier's code, rather than its omission in printed Gross A.35. The squared contact denominator, reciprocal C1, and negative C2 derivative follow source and Appendix A.

## Correlations and scope

Database N2 uses m=1.2414, sigma=3.2992 angstrom, epsilon/k=89.223 K, distinct from Gross nitrogen's m=1.2053, sigma=3.3130, epsilon/k=90.96. Methane database mass is 16.04250 g/mol; Gross rounds it to 16.043. Paper tables remain reference data.

Named interactions use `kij(T)=a+b*1e-4*T`, independent of pair ordering. Every distinct requested pair must be supplied, including pairs whose component has zero mole fraction.

Source empirical Cp0 behavior is retained:

- N2 is 16.8 J/(mol K), overriding 7R/2.
- CH4 is the line through (90.729 K,43.5) and (100 K,44).
- C2H6 is the line through (90.36 K,2.6) and (100 K,4.60).
- C3H8 is the line through (89.49 K,-8.46700) and (200 K,20.542187).
- Joback group counts and active signs, including differing aromatic and nitrile signs across branches, are unchanged.
- Positive T is accepted; line extrapolation and negative empirical Cp0 values remain observable. Fluid caloric results additionally require positive final Cp and Cv.

Commented oscillator and alternative methane/ethane Joback branches remain inactive.

The solid tables retain irregularities, including acetonitrile's drop at 220 K, HCN's transition near 170 K, and endpoints extending beyond nominal melting temperatures. `cp_solid` neither smooths nor extrapolates the tables.

`alkane_parameters` implements Gross Appendix B with methane unit mass 16.043 g/mol:

- sigma coefficients: 3.7039, -0.3226, 0.6907 angstrom;
- m/M coefficients: 0.06233, -0.02236, -0.01563 mol/g;
- epsilon/k coefficients: 150.03, 80.68, 38.96 K.

High-mass limits are sigma=4.0720, m/M=0.02434 and epsilon/k=269.67. This optional correlation does not replace source database values.

## Intentional changes and identified corrections

1. Contract R replaces source R. Navo retains 6.0221413e23. kB=R/Navo ensures consistent molar pressure and energy.
2. Density roots are bracketed below closest packing, mechanically screened and selected by branch. Source unconstrained Newton could leave the domain or terminate execution.
3. `stable` compares homogeneous Gibbs energies, without mixture phase-split stability.
4. Residual H differentiates reduced a at fixed molar density, as Gross A.46 requires. Source optional hressRT instead differentiated dimensional RTa along fixed P.
5. Named caloric derivatives include kij(T); explicit matrix inputs remain fixed. Bundled b=0.
6. Temperature inversion reevaluates kij(T), removes use of uninitialized T and corrects Newton scaling. Multiple roots retain the 273 K preference.
7. Mixture Cp uses weighted molar mass instead of the source unweighted mean.
8. Complete association metadata is parsed; associating EOS remains unsupported.
9. Interpolation accepts the last endpoint and rejects duplicate grid coordinates.
10. Zero/nonfinite scalar inputs, negative compositions and nonnormalized compositions are explicitly rejected.
11. Returned records/exceptions replace STOP, warnings, caches and call counters.
12. Bubble iteration uses bounded transformed variables, damping and distinct-density checks while retaining both fugacity equations.
13. Binary output is explicit; the source default grid retains N_N2-1 rows.
14. Bounded repair: the pressure-slope stencil uses second-order backward differences where a centered upper sample would exceed closest packing. This prevents every root scan from throwing at its upper endpoint.
15. Required entropy now uses the same-T,density reference demonstrated by the supplied public table. The same-T,P entropy remains available as Sres_PT_J_mol_K. The two differ by R*log(Z), as Gross A.47 states.

## Examples and paper-only capabilities

The ternary N2/CH4/C2H6 source example cannot run with the assigned database slice. The 2021 paper's ethane set and pair interactions are retained in `data/cordier_2021_reference.csv` without becoming source defaults.

Gross Table 2's 78 parameter sets and ranges are retained in `data/gross_2001_components.csv`. Binary fits, additional fits, caloric comparison statistics and polymer context are retained separately. They do not form a general interaction database.

Cordier's paper describes additional models absent from `mod_pcsaft`:

- ternary diffusion tensor and Onsager coefficients, Appendix B.1–B.18;
- Haase thermal diffusion, B.19 and main-text 10–14;
- hydrostatic integration and effective ice/liquid density;
- Wilke–Chang diffusion and BHVW viscosity closures;
- crust thermodynamics and mixing-length convection, Appendix C;
- Darcy seepage and diffusion timescales;
- Rayleigh numbers and thermal conductivity closures;
- van der Waals–Platteeuw cage occupancy and clathrate fractions;
- GROMACS molecular dynamics, transport and fluctuations;
- noble-gas compositional models.

These contextual models lack complete constitutive data, ice EOS, Kihara constants, viscosity closures, ideal-gas thermal diffusion factors and simulation inputs. They are explicitly unsupported. Paper numerical comparison data are preserved.

## Non-scientific source inventory

`foul_helpers`: get_escape_sequence, split_string, lower_case, integer_to_string, real_to_string, real_to_string_scientific, real_to_string_scientific_short.

`foul_iif`: iif_integer, iif_real, iif_string.

`foul_timing`: get_time, start_timer, stop_timer, reset_timer, get_timer_count. The source reset_timer clears every timer.

`foul`: write_formatted, start_section, end_section, set_formatting, clear_formatting; ANSI style selection, output-unit settings and section width.

`utils_dc`: display_compil_numpres, alloc_error, concapath, kind constants and wf/i2s/r2s aliases.

These presentation and diagnostic APIs are omitted; Julia equivalents handle incidental output and failures. Float64 replaces selected_real_kind. Julia packaging replaces Makefile linking. Missing plotting notebook, Dockerfile, experimental directories and example-result files are not reconstructed.