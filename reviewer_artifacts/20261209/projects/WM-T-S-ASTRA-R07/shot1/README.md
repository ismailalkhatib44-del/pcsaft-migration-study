# TitanPCSAFT

A self-contained Julia migration of the supplied Daniel Cordier Fortran implementation. It uses Julia Base only at runtime and Test for the optional tests. No foreign code, services, reference-state lookup or nonstandard packages are used.

Load with `julia --project=.` and `using TitanPCSAFT`, or include `src/TitanPCSAFT.jl` and use `.TitanPCSAFT`. The discovery manifests are `submission.toml` and `capabilities.toml`.

Example native call:

    q = (species=["N2","CH4"], x=[0.2,0.8],
         T_K=90.0, P_Pa=1.5e5, phase="liquid")
    s = pcsaft_PT(q)
    s.converged, s.rho, s.ln_phi_k, s.hressRT

All capability wrappers accept one NamedTuple and ignore unused fields. Source names are case sensitive, with surrounding whitespace removed. Invalid dimensions, nonfinite values, negative fractions, unknown species/pairs, and out-of-domain inputs raise an explicit exception. Numerical failure returns `converged=false` and a message. Always inspect that field.

The explicit-parameter contract is:

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

These interfaces are independent of the named database. The homogeneous EOS supports any number of components, arbitrary positive segment parameters, and a supplied symmetric, zero-diagonal interaction matrix. The bubble interface requires two components. Zero mole fractions are supported; zero temperature, pressure in state inversion, and density are rejected. Compositions must sum to one within 1e-8; accepted roundoff is normalized.

External contract units are K, Pa, mol/m3, kg/m3, J/mol and J/(mol K). Parameter molar masses are supplied in g/mol, and sigma_A in angstrom. Native wrappers preserve the Fortran kg/m3 density and J/mol Helmholtz outputs. `muskT_k`, `ln_phi_k`, `Z`, `eta`, and `hressRT` are dimensionless. The Fortran description “activity coefficient” is interpreted as fugacity coefficient, consistently with its actual `mu_res/kT-log(Z)` formula.

## Bounded repair: entropy reference convention

The disclosed failures concern only entropy. Their differences are consistent with the `R*log(Z)` conversion between the two entropy reference conventions in Gross and Sadowski A.47. The supplied public entropy values use the ideal gas at the same temperature and molar density. The previous artifact returned entropy relative to the ideal gas at the same temperature and pressure.

`Sres_J_mol_K` now returns the density-reference quantity `-(d Ares/dT)_rho,x`. The previous pressure-reference quantity remains available as `Sres_PT_J_mol_K`. This is a general thermodynamic reference conversion, with no fitted corrections or case recognition. EOS equations, parameters, density and coexistence solvers, enthalpy, fugacity, and the additional source capabilities are unchanged. Failure results include both entropy fields as NaN.

The tests retain the public comparisons and add a fixed-density derivative check. Their Gibbs identity uses the explicitly named pressure-reference entropy.

## Equations, corrections and numerical behavior

The implementation preserves the source nonassociating hard-chain and dispersion equations, all 42 universal constants, Lorentz diameter mixing and `sqrt(epsilon_i*epsilon_j)*(1-kij)` energy mixing. It uses Gross and Sadowski Appendix A, including the squared denominator in A.7 and reciprocal C1. The source already corrects the missing explicit `-(m_k-1)*log(g_kk)` composition-derivative term in printed A.35; differentiating A.4 here retains that correction.

A single analytic Helmholtz expression supplies temperature and unconstrained-composition derivatives through complex-step differentiation. Composition differentiation holds total molecular density fixed and does not renormalize the perturbed composition. Pressure uses the source analytic compressibility formula independently. This permits useful thermodynamic cross-checks.

Constants are R=8.31446261815324 J/(mol K), NA=6.02214076e23 mol^-1, kB=R/NA, and one angstrom=1e-10 m. These intentionally replace source values R=8.3144621, NA=6.0221413e23 and kB=1.3806488e-23. Pressure is therefore exactly consistent with the contract R.

Residual properties follow:

    Ares = R*T*a
    Hres = R*T*(-T*(da/dT)_rho,x + Z-1)
    Sres_J_mol_K = Sres(T,rho) = R*(-T*(da/dT)_rho,x - a)
    Sres_PT_J_mol_K = Sres(T,P) = Sres(T,rho) + R*log(Z)

Both entropy conventions are thermodynamically meaningful. The first is consistent with differentiating dimensional residual Helmholtz energy at fixed density and with the public reference table. The second is Gross A.48 and must be used with residual Gibbs energy:

    Hres - T*Sres(T,rho) = Ares + R*T*(Z-1)
    Hres - T*Sres(T,P) = Gres(T,P)
    Gres(T,P) = Ares + R*T*(Z-1-log(Z))
    Gres(T,P)/(R*T) = sum(x_i*lnphi_i)

The native optional enthalpy was independently corrected: the Fortran differentiates dimensional Helmholtz energy along constant pressure and divides by RT, whereas the supplied paper requires a reduced-energy derivative at fixed density. Common-contract kij is temperature independent. Native database kij=a+b*1e-4*T is recomputed and differentiated with temperature, including in heat capacities and P-rho inversion.

Density inversion locates stationary points on a logarithmic/linear packing-fraction grid, brackets monotone branches, and uses safeguarded Newton iterations. The packing domain is `0 < eta < pi/(3sqrt(2))`. “vapor” selects the lowest mechanically stable density; “liquid” selects the highest. If only one root exists, both select it. “stable” selects the lowest molar Gibbs energy among those homogeneous roots at the specified composition. It is not a global mixture stability calculation or a multiphase flash.

The root pressure tolerance is normally max(1e-7 Pa, 1e-10*P), with a final relative acceptance of 1e-8. Very low liquid pressures can be limited by cancellation. Extremely narrow critical loops or unusual parameter-induced multiple loops may evade the finite stationary-point grid. No critical-point certification is claimed.

Binary coexistence solves the two log-fugacity equations in log pressure and logit vapor fraction with damping and multiple EOS-based initial guesses. It checks residuals and requires distinct densities, avoiding the trivial identical-phase solution. It does not introduce a vapor-pressure correlation. Pure endpoints use same-component coexistence. Close-critical, absent or numerically inaccessible coexistence returns failure; the method is not guaranteed to find every azeotropic or retrograde branch.

P-rho inversion independently corrects two Fortran problems: use of uninitialized output T when constructing kij, and division of the Newton pressure derivative by temperature instead of the pressure residual scale. It brackets roots in `T_bounds_K`, default (1,5000), and selects the root closest to `T_guess_K`, default 273, on a logarithmic scale.

`alphaV` retains the source central relative temperature step 1e-4. `cpcv_ssound` retains relative step 1e-3 for second Helmholtz derivatives and pressure derivatives. It corrects mixture molar mass to sum(x_i*M_i); `legacy_mass_average=true` restores the source arithmetic average for comparisons. Caloric calculations return failure for nonpositive heat capacities, compressibility or squared sound speed. Convergence does not establish experimental accuracy.

Other intentional changes: stricter composition validation; finite bounded solvers instead of process STOP; no first-call caches or global allocated arrays; actual association metadata is parsed and exposed; `extract_species_prop` keeps x=-99 but no longer replaces available association metadata with -99; interpolation accepts its final endpoint and rejects duplicate nodes. General interpolation still permits end-segment extrapolation and reports it explicitly. Solid-table calls forbid extrapolation.

## Data and correlation scope

The default source database contains exactly N2 and CH4 and kij=0.03. The supplied files are retained under `data/DATABASE_PCSAFT`. Missing pair parameters are errors, even for a zero-fraction listed component; no unknown pair is silently assigned zero.

The optional `dataset="titan2021"` adds only the supplied paper's C2H6 parameters: molar mass 30.0690 g/mol, m=1.6114, sigma=3.5245 A, epsilon/k=190.9926 K, N2 interaction 0.07, and CH4 interaction 0.00. This explicit extension enables the source ternary example. It is not a reconstruction of the missing full Titan database.

`dataset="public_fixture"` adds the supplied protocol's propane and n-hexane rows and its two predictive zero-kij pairs. Their molar masses differ slightly from the rounded Gross paper values; the protocol values are retained. These names do not automatically acquire source Cp0 correlations.

A caller may supply `database_directory` with the two source-named files. Rows use the source numeric column order, separated by whitespace. Names cannot contain whitespace in this format. Blank lines and comments are ignored; duplicate names or unordered pairs are rejected. Association flags/energy/volume can be read but nonzero association data are rejected by EOS wrappers. Database files are read afresh; the old `re_initialize` switch is unnecessary and is ignored as an unused field.

The complete source solid heat-capacity arrays live in `src/caloric.jl`: C4H10 49 knots, C6H6 39, CH3CN 44, HCN 49. Source caloric units are multiplied by exactly 4.184. All irregularities and transition-adjacent values are retained. The allowable source ranges are respectively 12.73–268.14, 13–280, 20–235, and 79.79–266.57 K. These numerical ranges extend past melting temperatures mentioned in source comments for some species; they are preserved as supplied table ranges, not reclassified as physically solid throughout. Provenance in source: benzene Oliver et al. (1948), acetonitrile Putnam et al. (1965), HCN Giauque and Ruehrwein; no butane citation was supplied alongside its array.

`cp0_idealgas_joback` preserves all active formulas, not just Joback:

- N2: 16.8 J/(mol K), an acoustic calibration associated with 77 K; the overwritten 7R/2 expression is not the active model.
- CH4: line through (90.729 K,43.5) and (100 K,44.0).
- C2H6: line through (90.36 K,2.6) and (100 K,4.60).
- C3H8: line through (89.49 K,-8.46700) and (200 K,20.542187). The source comment also mentions 85.48 K, but executable code uses 89.49 K, which is retained.
- ethylphenol, octane, C4H10, benzene/C6H6, CH3CN, HCN: source group-contribution polynomials, including their actual signs.

The linear fits are source empirical adjustments intended for cryogenic acoustic calculations; they are not general ideal-gas reference correlations. The source extrapolates them without a range guard, and this behavior is preserved for positive T. Joback validity limits were not supplied. Negative Cp0 values are returned rather than silently replaced. The disabled methane oscillator and alternative methane/ethane Joback coefficients are archived as constants, but not substituted into active behavior.

The explicit `alkane_parameters((molar_mass_g_mol=...,))` implements Gross Appendix B. This correlation and its high-molecular-mass extrapolation never override named parameters.

`data/gross2001_reference_parameters.csv` transcribes the 78 pure-component parameter rows and regression temperature ranges from Gross Table 2 for reference. It preserves printed values, including the supplied 1-hexene molar mass. It is not loaded by the EOS, and does not supply missing Titan names or pair parameters. Paper AAD statistics, comparison-model tables, literature lists and figures are not duplicated as executable datasets; they are evidence and context, not a lookup-based implementation.

The protocol parameter files, all 20 public inputs and all 20 expected rows are retained under `data`. Expected results are read only by tests. Their snapshot filenames identify evidence not included as project image files. The reported EgiChem “compressibility factor” column is Z-1; this project's Z includes the ideal contribution.

## Source-capability inventory

| Supplied source capability | Migration |
|---|---|
| P_pcsaft_rho, P_pcsaft_eta | Pressure, Z, chemical potentials, Helmholtz energy; native wrappers plus explicit-parameter pressure |
| Zandmu_pcsaft_PT, pcsaft_PT | Branch-specific density and fugacity; corrected residual enthalpy |
| Zandmu_pcsaft_Prho, pcsaft_Prho | Corrected pressure-density temperature inversion |
| pcsaft_rhoT | Fixed mass-density state, fugacity and residual Helmholtz |
| alphaV | Fixed-pressure thermal expansion |
| cpcv_ssound | Cp, Cv, sound speed, source Cp0 calibrations; documented mixture-mass correction |
| cp0_idealgas_joback | Every active species branch and archival disabled coefficients |
| cp_solid | All four tables, 181 knots, source conversion and interpolation |
| read_database_pcsaft, extract_species_prop | Named data, interaction correlations, duplicate checks, explicit extensions |
| univ_cst | All universal coefficients, callable 3x7 matrices |
| intext_linear | Values, slopes, second derivative, endpoint correction and extrapolation flag |
| binary_N2CH4_demo | Callable bubble point, continuation curve and ASCII-file example |
| resol_sys2x2 | Cramer solution and singular-system failure |
| pcsaft_demo | Both binary examples; ternary/inverse with explicit paper-data opt-in |
| association_terms | Unsupported: explicitly unfinished and disabled in source |
| utils_dc | Fortran diagnostics, allocation and call-path helpers omitted; Float64 and Julia exceptions replace required support |
| foul_helpers | ANSI generation, string splitting/case conversion and numeric-formatting compatibility APIs omitted |
| foul_iif | Integer/real/string conditional wrappers omitted; Julia conditionals used |
| foul_timing | CPU/system timing and 256 global timers omitted; not used by thermodynamic routines |
| foul | Styled output, section headers/footers and formatting globals omitted |
| Makefile | Replaced by Julia project and examples |
| README notebook, Dockerfile, experimental/saved-curve assets | Referenced but absent from packet; unavailable |
| Gross 2001 fitting, general flash, polymer/LLE applications | No corresponding source supplied; not implemented |
| Cordier 2021 transport, crust, clathrate, MD and Rayleigh models | Contextual paper applications; complete routines and auxiliary data not supplied |

FOUL helper names omitted are `get_escape_sequence`, `split_string`, `lower_case`, `integer_to_string`, `real_to_string`, `real_to_string_scientific`, and `real_to_string_scientific_short`; conditional functions are `iif_integer`, `iif_real`, `iif_string`; timer functions are `get_time`, `start_timer`, `stop_timer`, `reset_timer`, `get_timer_count`; presentation functions are `write_formatted`, `start_section`, `end_section`, `set_formatting`, `clear_formatting`. Utilities omitted are `display_compil_numpres`, `alloc_error`, `concapath`, their aliases `wf/i2s/r2s`, and Fortran kind/compiler-control globals. No scientific routine depends on these APIs in the Julia implementation. FOUL's reset_timer reset-all behavior is not reproduced.

The source diagram's misspelled internal Phi_C2H6 variables actually represent CH4; the equations retain the component order, without retaining that misleading local name. Curve defaults retain 2999 evaluated points from the 3000-node source grid. Output timestamps, ANSI messages, exact Fortran formatting and closing an unopened unit are intentionally omitted.

## Examples and validation

Run `julia --project=. examples/pcsaft_demo.jl`. Run `julia --project=. examples/binary_N2CH4_demo.jl 30` for a shorter curve, or omit 30 for the source grid. That script writes the two source-named ASCII files in the current directory. The callable library itself does not write output files.

Run `julia --project=. test/runtests.jl` for the supplied self-tests. They exercise all solid knots, calibration anchors, validation, EOS derivative identities, both entropy conventions, weighted fugacity/Gibbs and H-TS identities, component permutation, P-rho inversion, the 20 supplied public rows, and binary coexistence.

No tools, compilation or execution were used during this repair. The supplied report describes the earlier frozen artifact, not a test run of this repaired project. Reasoning-based review identified the entropy-reference difference using A.47 and the disclosed discrepancies, differentiated `Ares=RT*a` at fixed density, and checked both resulting energy identities and the sign of the `R*log(Z)` conversion. The supplied test tolerances and reference values have not been relaxed or altered.

Source attribution: Daniel Cordier's supplied PC-SAFT-Titan implementation, 2013–2021; Gross and Sadowski, Ind. Eng. Chem. Res. 2001, 40, 1244–1260, DOI 10.1021/ie0003887; Cordier et al., “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers,” supplied 2021 manuscript. Source README requests citation of Cordier et al. (2021) or Cordier et al. (2017), DOI 10.1038/s41550-017-0102. The omitted FOUL library was attributed to Philipp Emanuel Weidmann under GPL version 3; no FOUL implementation is included here.

Final delivery note: `submission.toml` discovers `src/TitanPCSAFT.jl`; `capabilities.toml` discovers source-compatible NamedTuple wrappers. Repair validation before freezing was by reasoning only.