# TitanPCSAFT

Self-contained Julia migration of the assigned Daniel Cordier Titan implementation. It uses Julia standard libraries only. No compiler, test runner, browser, filesystem inspection, or external service was used during generation or repair.

Load with `julia --project=.` and `using TitanPCSAFT`, or directly `include("src/TitanPCSAFT.jl"); using .TitanPCSAFT`. The discovery manifest is `submission.toml`; the entry module is `src/TitanPCSAFT.jl`. `capabilities.toml` records native wrappers, units, scientific scope, changes and omissions.

## Bounded repair

The disclosed failures concern the entropy reference state. The previous `Sres_J_mol_K` returned residual entropy relative to ideal gas at the same pressure and temperature. The public reference instead uses ideal gas at the same density and temperature. The differences are consistent with `R*log(Z)`, including their sign and their dependence on compressibility.

Gross and Sadowski Appendix A.47 explicitly distinguishes these two conventions. The repaired `Sres_J_mol_K` returns `-R*(a + T*a_T)` at fixed density and composition. The previous same-pressure-and-temperature quantity remains available as `Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)`. This applies to common states and additional entropy fields in native wrappers, with their documented energy constants. Pressure, density, Helmholtz energy, enthalpy, fugacity and equilibrium algorithms are unchanged.

The tests now distinguish the two entropy references, verify the fixed-density dimensional Helmholtz derivative, and use the same-P,T entropy in the residual Gibbs identity. Public reference values and comparison tolerances are unchanged. The repaired project has not been compiled or tested during this attempt.

## Minimum interoperability

```julia
using TitanPCSAFT
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]       # angstrom
epsilon = [89.223, 150.030]    # epsilon/kB, K
M = [28.0134, 16.0425]        # g/mol
kij = [0.0 0.03; 0.03 0.0]
x = [0.2, 0.8]

s = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, M, kij, "liquid")
s.converged || error(s.reason)

p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
b = bubble_point(110.0, [0.3,0.7], m, sigma, epsilon, M, kij)
```

The homogeneous and pressure interfaces support any number of explicit nonassociating components, including the contract's one- and two-component cases. Parameters are never selected by case identifiers. Bubble calculations require two components and support pure endpoints through a pure coexistence solve.

Inputs use K, Pa, mol/m3, g/mol and angstrom as indicated above. Outputs include `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `Sres_PT_J_mol_K`, `lnphi`, `phi`, and `converged`. Homogeneous states additionally return mass density in kg/m3. Bubble outputs use Pa, normalized vapor mole fractions and mol/m3.

`phase="vapor"` selects the lowest-density mechanically stable homogeneous root; `"liquid"` selects the highest. `"stable"` compares residual molar Gibbs energies among the resolved homogeneous roots at the supplied composition. This is homogeneous phase selection, not a multicomponent flash or global tangent-plane stability calculation. When only one root exists, both phase requests return it.

Dimension errors, nonfinite values, nonpositive temperature/pressure/density, invalid compositions, nonsymmetric interactions, and excessive packing throw clear exceptions. Mole fractions must be nonnegative and sum to one within 1e-10; only roundoff within that tolerance is normalized. Finite negative-pressure fixed-density evaluations are mathematical EOS results; fugacity is unavailable when Z is nonpositive. Unsuccessful iterative calculations return `converged=false`, a reason and NaN primary outputs. Do not use unconverged outputs.

## Native interfaces and preserved capabilities

Every callable capability in `capabilities.toml` has a wrapper accepting exactly one NamedTuple. For example:

```julia
q = (species=["N2","CH4"], x=[0.2,0.8], phase="liquid",
     T_K=90.0, P_Pa=1.5e5)
s = pcsaft_PT(q)               # rho, muskT_k, ln_phi_k, hressRT
r = pcsaft_rhoT(merge(q, (rho_kg_m3=s.rho,)))
t = pcsaft_Prho(merge(q, (rho_kg_m3=s.rho,)))
expansion = alphaV(q)
legacy_caloric = cpcv_ssound(q)
corrected_caloric = cpcv_ssound_corrected(q)
solid = cp_solid((species=["HCN"], T_K=200.0))
ideal = cp0_idealgas_joback((species=["ethylphenol"], T_K=300.0))
```

Unused q fields are ignored. Named EOS interfaces use exact, case-sensitive source compound names after trimming whitespace. Their default database contains only N2 and CH4. Unsupported compounds and missing cross interactions are errors, including a zero-mole component whose parameter rows are missing. Standalone Cp correlations do not require an EOS database record.

`read_database_pcsaft((;))` returns the complete supplied compound and interaction records, including references. Optional `database_path` and `interaction_path` fields select replacement files. Reads are stateless and relative to the installed module, not the caller's working directory. Add a species by supplying a row and all required unordered cross-interaction rows. Whitespace-separated rows accept name, molmass, m, sigma, epsilon, optional association flag/energy/volume, and reference text. Interaction rows contain name1, name2, a, b, reference, with `kij(T)=a+b*1e-4*T`. Duplicate names and unordered pair duplicates are rejected. Association metadata is retained but nonzero association flags are rejected by the EOS.

`extract_species_prop` retains source `-99` output sentinels for undefined mole fractions and association fields. The full reader exposes actual metadata. Source `re_initialize` becomes unnecessary because nothing is cached.

`P_pcsaft_eta` takes additional q input `eta`; `P_pcsaft_rho` takes `rho_kg_m3`. Internal source `Zandmu` capabilities are also exposed as named wrappers. `univ_cst((;))` returns independent 3-by-7 copies of the source universal constants. `intext_linear((grid_x=...,grid_y=...,x0=...))` returns `y0`, `dydx0`, `d2ydx20` and an extrapolation flag. `resol_sys2x2((A=...,B=...))` retains the determinant solution.

The binary diagram is callable:

```julia
d = binary_N2CH4_demo((T_K=110.0, N_N2=20))
# Explicit writing is separate from calculation:
d = write_binary_diagram((T_K=110.0, N_N2=20,
                         file_out_L="liquid.dat", file_out_V="vapor.dat"))
```

Defaults preserve the source 110 K, N2/CH4 ordering, 0.0001--0.999 bounds, and 2999 calculated points for N_N2=3000. The final bound is excluded as in the original loop. Returned and written pressure columns are bar. A failed point stops continuation and marks partial results. File writing overwrites the explicitly selected paths.

`pcsaft_demo((;))` reproduces the available binary examples and a corrected P-rho roundtrip. `examples/demo.jl` demonstrates these interfaces. The source ternary example is unsupported by the supplied database slice; the explicit-parameter core can evaluate it if callers deliberately supply a complete parameter set.

## Scientific equations, constants and corrections

The nonassociation EOS preserves hard-sphere, hard-chain and second-order dispersion terms from `mod_pcsaft.f08`, with universal coefficients from Gross and Sadowski (2001), Table 1. Lorentz diameters and Berthelot energies use the source `sqrt(epsilon_i*epsilon_j)*(1-kij)` rule.

The effective segment diameter is `sigma*(1-0.12*exp(-3*epsilon/T))`. The contact distribution retains the squared second-term denominator, agreeing with Appendix A.7 and the existing source correction to the main-text typo. Differentiation of the hard-chain Helmholtz expression automatically retains `-(m_k-1)*log(g_kk)`, which the source correctly adds despite its omission in the printed A.35. Number-density composition derivatives hold total molecular number density fixed and do not impose the mole-fraction summation constraint, as required by A.33.

An internal first-order forward derivative type computes temperature, number-density and unconstrained composition derivatives. Pressure uses the source analytical compressibility expressions, independently checkable against the derivative of Helmholtz energy. Hard-sphere moments are algebraically rescaled to reduce dilute-state cancellation; this does not change the model.

The common interface uses exactly `R=8.31446261815324 J/(mol K)` as required. The source `Navo=6.0221413e23 mol^-1` and `angstrom=1e-10 m` define the internal number-density conversion. Common pressure is `Z*R*T*rho_mol`; native named pressure preserves `kB*Navo` with source `kB=1.3806488e-23 J/K`. Native Helmholtz energies and Cp calculations preserve source `R_gas=8.3144621`. These native constants are intentionally slightly inconsistent with each other; they are not silently modernized.

The common residual property conventions, with `a=Ares/(RT)` and `a_T=(da/dT)_number,x`, are:

- `Ares/(RT)=a`, relative to ideal gas at the same density and temperature;
- `Hres/(RT)=-T*a_T + Z-1`, relative to ideal gas at the same temperature;
- `Sres/R=-T*a_T - a`, relative to ideal gas at the same density and temperature;
- `Sres_PT/R=-T*a_T - a + log(Z)`, relative to ideal gas at the same pressure and temperature;
- `lnphi_k=a+Z-1+a_xk-sum(x_j*a_xj)-log(Z)`.

Thus `Hres-T*Sres_PT = Ares + RT*(Z-1-log(Z))`, whereas `Hres-T*Sres = Ares + RT*(Z-1)`. The entropy reference must be chosen explicitly when combining residual properties.

Explicit kij is held constant for common-interface temperature derivatives. Native alphaV and Cp stencils rebuild the documented temperature-dependent interaction matrix.

The native `pcsaft_PT` optional `hressRT` calculation is preserved separately: it differentiates dimensional Helmholtz energy at fixed pressure while freezing kij at central T, and then applies the source formula. This is inconsistent with the fixed-density reduced-Helmholtz derivative in the supplied paper. It is retained for compatibility, and must not be substituted for the corrected common `Hres_J_mol/(R*T)`. Both are exposed and documented.

The native P-rho inverse includes two independently identified corrections: source kij construction used output T before initialization, and its Newton derivative was normalized by temperature rather than pressure. The migration recomputes kij at trial temperature and brackets pressure equality over 1--100000 K. If several temperature brackets exist, it chooses the one nearest the original 273 K starting guess. Phase is validated but does not otherwise choose among temperature roots.

Native `cpcv_ssound` retains pd=1e-3 finite differences of dimensional Helmholtz energy, source Cp0 correlations, mole-averaged Cp0, and the unweighted arithmetic-average molar mass in the Cp-Cv conversion. That mass averaging is physically incorrect for a general mixture; `cpcv_ssound_corrected` explicitly substitutes the mole-weighted mass. The original output remains callable.

Root solving intentionally changes numerical behavior: pressure roots are bracketed over logarithmic and linear packing grids, refined by bisection and filtered for positive dP/drho. The physical closest-packing upper bound from Gross Appendix A is enforced. This prevents uncontrolled Newton steps and Fortran `stop`, but finite scanning can miss a very narrow root interval near criticality or extreme parameters. Such calculations can fail explicitly; no unconditional convergence guarantee is made.

Bubble equilibrium uses the source equality of component fugacities, expressed as logarithmic residuals. Pressure and vapor composition are solved in log-pressure/logit coordinates using finite-difference Newton steps, damping, bounded retries and distinct-density checks. This removes the trivial coincident-phase solution and preserves positivity. Initialization uses EOS liquid fugacities, not a new critical-property or vapor-pressure correlation. Pure endpoints use homogeneous Gibbs equality. Near-critical and exceptionally low-pressure coexistence may not be bracketed by the bounded search.

## Correlation scope and complete source inventory

The assigned material comprises six source/build files, two database slices, the repository README, Gross and Sadowski's 2001 paper, Cordier et al.'s 2021 paper, the submission contract, parameter fixtures, public cases and expected results. All were considered in this migration.

Scientific capabilities inventoried from `mod_pcsaft.f08` are:

1. Database loading, unordered interaction duplicate detection, temperature-dependent interactions, and species property extraction.
2. EOS pressure at fixed mass density or packing fraction; number/mass/molar density conversions.
3. Hard-sphere and hard-chain references, dispersion, residual Helmholtz energy, compressibility, residual chemical potentials and fugacity coefficients.
4. P-T density inversion and P-rho temperature inversion, including liquid/vapor selection.
5. Optional residual enthalpy output.
6. Volumetric expansion, Cp, Cv and sound speed.
7. Four solid Cp tables and all active ideal-gas Cp correlations.
8. Universal constants and linear interpolation with derivative outputs.
9. Association skeleton, explicitly unfinished and unsupported.

The 181 solid-Cp pairs are retained literally in `src/correlations.jl`. Source tables are in cal/(mol K), multiplied by 4.184. The full supplied table intervals are supported, including measurements above nominal melting temperatures and discontinuities; the migration does not infer phase validity from temperature alone. Final endpoints now work, correcting the source interpolation stop. General interpolation allows source-style linear extrapolation, reports it, rejects duplicate abscissae, and returns zero interval second derivative.

All active `cp0_idealgas_joback` cases are preserved:

- N2 returns the source empirical 16.8 J/(mol K), overriding the commented 7R/2 value.
- CH4 uses the line through (90.729 K,43.5) and (100 K,44.0).
- C2H6 uses (90.36 K,2.6) and (100 K,4.60).
- C3H8 uses (89.49 K,-8.46700) and (200 K,20.542187).
- Ethylphenol, octane, C4H10, benzene/C6H6, CH3CN and HCN retain source group counts, coefficient signs and Joback cubic offsets.

The cryogenic fits are empirical sound-speed calibrations, not general ideal-gas reference equations. The propane fit can be negative. Benzene/CN group signs differ from other source branches and potentially from standard Joback tables; no unsupported sign correction has been made. The source supplies no formal validity bounds for these active functions, so finite positive T is the implemented mathematical domain, not a promise of experimental validity. Commented-out methane oscillator and alternative methane/ethane Joback branches were inactive alternatives and are intentionally not callable.

The demos add binary fugacity equilibrium, a 2-by-2 solver, continuation and two ASCII diagram files. These are implemented. The third demo's C2H6 inputs are unavailable in the assigned database. No missing database records are synthesized.

Support inventory from `utils_dc.f08` and `foul.f90` includes Fortran numerical-kind constants, compiler and underflow reports, allocation checks, call-path construction, ANSI styling, section headers/footers, fixed-width integer/real/scientific formatting, case conversion, string splitting, typed conditional helpers and CPU/system timers. These non-scientific APIs are omitted or replaced by ordinary Julia runtime operations, as enumerated in the manifest. The original FOUL reset_timer reset every timer despite accepting a timer id; no timer behavior is claimed here. Mutable global saved caches and first-call species-size allocation were removed.

The Makefile's gfortran build, machine/OS reporting and cleanup commands are replaced by Project.toml. The README-mentioned Dockerfile, plot notebook, external experimental measurements, figure assets and binary-result examples were not supplied; they are unsupported rather than reconstructed.

The Gross paper supports the migrated equations and additionally supplies Appendix B n-alkane correlations. `alkane_parameters((M_g_mol=...,))` exposes those coefficients and their documented approximate polyethylene extrapolation. It does not add a polymer mixture flash or an associating EOS. `data/gross2001_table2.csv` retains all 78 pure-component model-parameter rows and their regression temperature intervals as separate reference data. The two dimethylbutane locant commas are represented by semicolons in that CSV. The source packet's 1-hexene molar mass is retained as printed/extracted; it is not silently corrected. `data/gross2001_pcsaft_binary_fits.csv` retains the paper's PC-SAFT interaction fits separately. The nitrogen-ethylene temperature interval is sorted from the printed reversed endpoints. Paper prose/figures quote slightly different rounded polyethylene-pentane kij values; the CSV uses the prose -0.019. These paper reference datasets are not installed as source database rows. SAFT/PR comparison fits, AAD statistics and literature bibliographies are documentary comparison material, not implemented correlations.

The Cordier paper describes use of the EOS in larger models: ternary barodiffusion and Haase thermodiffusion, reservoir profile integration, Wilke-Chang diffusion/BHVW viscosity, molecular dynamics, ice/crust thermal structure, Darcy exchange, Rayleigh convection, clathrate occupancy and noble-gas segregation. Those models are not present as source routines in the packet and require unsupplied transport, ice, clathrate or force-field data. They are unsupported as complete calculations. EOS and caloric primitives actually supplied are implemented. `data/cordier2021_reference.csv` preserves its explicit component parameters, interactions, diffusion measurements/estimates and noble-gas enrichment table as scoped reference evidence. In particular, its ethane parameters differ from Gross Table 2; neither set is silently inserted into the minimal source database.

Protocol fixture CSVs, public test definitions and all 20 expected-result rows are retained under `data/`. They are validation material only. EgiChem's displayed compressibility field represents Z-1, and the retained `Z_derived` column adds one. Reference image filenames are retained as provenance; their image bytes were not part of the packet.

## Verification and attribution

Run `julia --project=. -e 'using Pkg; Pkg.test()'` after extraction. The included tests check source Cp knots/endpoints and anomalies, input rejection, constants and linear algebra, dilute limits, independent finite-difference Helmholtz derivatives, composition/chemical-potential consistency, both entropy references, Gibbs identities, density/pressure roundtrips, named inverse temperature, distinct-phase bubble fugacities and every supplied public reference state. Expected values are not used by the production module.

These tests were written but not run. Reasoning-based self-review checked coefficient transcription, polynomial indexing, hard-sphere algebra, unconstrained composition derivatives, the missing printed chain derivative, unit conversions, modern versus native constants, enthalpy and both entropy definitions, source legacy formulas, root selection, positive bubble variables, source point-count semantics, table lengths and endpoints, missing-data behavior, and manifest discovery. The bounded repair used only the supplied packet and disclosed public report, and checked the entropy conversion against Appendix A.47 and the fixed-density derivative of dimensional Helmholtz energy. No compilation or new evaluator feedback was available.

Original Titan code: Daniel Cordier, 2013--2021, ORCID 0000-0003-4515-6271. Scientific basis: Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244--1260, DOI 10.1021/ie0003887. Titan context: Cordier et al., “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers” (2021), supplied manuscript; the original README also requests citation of Cordier et al. (2017), DOI 10.1038/s41550-017-0102. FOUL was authored by Philipp Emanuel Weidmann and distributed under GPLv3; its implementation is not included in this Julia project. The assigned packet does not provide a separate license for the Titan scientific source, so no new relicensing claim is made.

Finalization note: `submission.toml` discovers `src/TitanPCSAFT.jl`. The repair changes the reported entropy reference and preserves the former quantity under an explicit field. Self-checks were reasoning-based; execution remains for the runner after freezing.