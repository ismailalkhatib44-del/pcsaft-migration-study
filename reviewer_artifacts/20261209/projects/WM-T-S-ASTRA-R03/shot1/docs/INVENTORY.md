# Assigned-material and capability inventory

## Scientific source

`mod_pcsaft.f08` is migrated into three included source files and the main module.

| Source routine or block | Disposition |
|---|---|
| compdata, compdataINTER, compprop | NamedTuple database/property rows and internal Model |
| read_database_pcsaft | Both supplied files read; duplicate species/pairs and reversed pairs checked; association metadata parsed explicitly |
| extract_species_prop | Callable; native undefined-field sentinels retained |
| univ_cst | Callable; all 42 coefficients retained |
| P_pcsaft_rho | Callable pressure, Z, residual chemical potential and Helmholtz energy at mass density |
| P_pcsaft_eta | Callable equivalent evaluation at reduced density |
| Zandmu_pcsaft_PT | Callable density inversion with phase-root selection |
| pcsaft_PT | Callable density, chemical potential, fugacity and legacy optional enthalpy output; corrected caloric outputs separate |
| pcsaft_rhoT | Callable pressure and fugacity at fixed mass density |
| Zandmu_pcsaft_Prho, pcsaft_Prho | Callable corrected temperature inversion |
| alphaV | Callable source finite-difference constant-pressure expansion |
| cpcv_ssound | Callable Cp, Cv and speed of sound with source calibration and optional molar-mass correction |
| cp0_idealgas_joback | All 11 active accepted names retained independently of EOS database |
| cp_solid | All four tables and their 181 pairs retained |
| intext_linear | Callable interpolation/extrapolation with slope and second derivative |
| association_terms | Unsupported, explicitly unfinished in source; no invented completion |
| normized_xi_sum | Replaced by strict public validation; internal composition differentiation is unconstrained |
| re_initialize and SAVE caches | Replaced by immutable default data and optional rereading of a selected database directory |

All implemented scientific adapters take one NamedTuple. The common parameterized interfaces are additional positional functions defined by the submission contract.

`binary_N2CH4_demo.f08`: the equilibrium equations, 110 K default, 0.0001–0.999 liquid-fraction grid, N_N2=3000 and N_N2-1 output-point convention are retained. The 2D solver is safeguarded. The local `resol_sys2x2` is separately callable. Automatic timestamped/colored output is replaced by explicit example export; original liquid/vapor filenames and bar output are preserved there.

`pcsaft_demo.f08`: both N2/CH4 phase examples are retained. The ternary example cannot run on the supplied two-row database. The migrated example demonstrates P-rho inversion on the available binary instead; it never supplies an unannounced ethane parameter set.

## Support code inventory

The following non-scientific FOUL routines were inspected and intentionally not ported as a compatibility library:

- `get_escape_sequence`, `split_string`, `lower_case`.
- `integer_to_string`, `real_to_string`, `real_to_string_scientific`, `real_to_string_scientific_short`.
- `iif_integer`, `iif_real`, `iif_string` and the `iif` interface.
- `get_time`, `start_timer`, `stop_timer`, `reset_timer`, `get_timer_count`, their 256 mutable timer slots.
- `write_formatted`, `start_section`, `end_section`, `set_formatting`, `clear_formatting`.
- Global output unit, section width and escape-code switches.

Julia printing, string functions, conditionals and timing facilities serve these purposes in downstream programs. No attempt is made to reproduce fixed-width truncation or the source `reset_timer` bug that resets all slots.

`utils_dc.f08`: dp becomes Float64, si becomes Julia integer indexing, and pi uses Julia's constant. `display_compil_numpres` is replaced by a simple Julia version/precision report in the example. `alloc_error` is replaced by normal Julia allocation exceptions. `concapath` is replaced by `joinpath`. `wf`, `i2s`, and `r2s` aliases are not exported.

`Makefile`: Fortran compiler flags, executable targets and clean commands are replaced by Project.toml and Julia example scripts. No Makefile emulation is necessary.

## Documentation and supplied papers

The upstream README describes a broader installation than the frozen packet. Dockerfile, plotting notebook, figure images, DATA_EXPERIMENTAL and example-result directories are mentioned but not supplied. They are recorded as unsupported material, not fabricated. The supplied source README's scientific usage and data-extension semantics are retained in this project's documentation.

Gross and Sadowski (2001), DOI 10.1021/ie0003887:

- Theory and Appendix A underpin the nonassociating EOS and thermodynamic derivatives.
- Table 1 is retained in the kernel.
- Table 2's 78 pure-fluid parameter sets and fitting temperature ranges are archived in `data/gross_table2.csv`, separately from the source database.
- Table 4's PC-SAFT fitted binary parameters and stated ranges are archived in `data/gross_table4.csv`; they are not assumed to be Titan interactions.
- Appendix B coefficients and functional forms have an explicit callable interface.
- Paper plots, fit deviations, comparison results for other EOS, parameter-regression experiments, and polymer phase-diagram reproduction are not implemented as new software capabilities. No raw plot data were supplied, and the source has no fitting, polymer-distribution or liquid-liquid flash routine.
- Association and explicit multipolar extensions remain outside scope, consistent with the supplied source.

Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers”:

- EOS parameter provenance, binary equilibrium context, thermal expansion and caloric uses were reviewed.
- Table 1, the stated interactions, diffusion-coefficient comparison and enrichment table are retained in `data/cordier_reference.toml` as contextual data.
- Hydrostatic diffusion-profile integration, Haase thermodiffusion, Onsager transport tensors, crustal ice structure, permeability/viscosity/thermal-conductivity closures, clathrate occupancy and GROMACS simulation are paper applications, not included Fortran routines. They require modules, parameters or external calculations not supplied here and are explicitly unsupported.
- No claim is made to reproduce the paper's alkanofers or its external archived MD dataset from this EOS project.

## Validation data and review

All four protocol component rows and three pair rows are preserved in their own CSVs. The 20 public cases and their rounded expected numeric observables are retained together in `data/public_reference.csv`. Case identifiers are read only by an optional validation script; production code never reads them.

The public-reference capture metadata apply to every row: capture_date_utc=2026-08-21; verification_status=verified_repeatable; source_snapshot is `<case_id>_verified.png`. The displayed source compressibility entry was Z-1. The numeric Z-1 and Z columns are both retained. Snapshot image bytes were not supplied in this packet.

The original source database files are preserved verbatim. The scientific tables embedded in active routines are retained as readable Julia arrays. Bibliographic prose, paper layout and comparison-only graphical content are not reproduced as project assets.

The bounded repair changes the reference convention of `Sres_J_mol_K` to the same-T,density residual and retains the former same-T,P value in `Sres_PT_J_mol_K`. This applies consistently to the common state interface and the additional corrected caloric outputs of source wrappers. Tests and documentation distinguish both definitions. No EOS parameters, pressure, enthalpy, fugacity, correlation data or solver algorithms are changed.

Self-review was analytical only. The tests are proposed executable checks, not evidence of a test run.