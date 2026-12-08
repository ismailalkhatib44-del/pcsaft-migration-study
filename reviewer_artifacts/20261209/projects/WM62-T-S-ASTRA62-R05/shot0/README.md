# TitanPCSAFT

A self-contained Julia migration of Daniel Cordier's 2013–2021 PC-SAFT-Titan implementation. It uses the supplied non-associating hard-chain and second-order dispersion model. Julia Base is sufficient at runtime.

The interoperability manifest is `submission.toml`. The entry file is `src/TitanPCSAFT.jl` and the module is `TitanPCSAFT`. Native source wrappers and their units are indexed in `capabilities.toml`.

## Usage

From the project directory, start `julia --project=.` and enter the following expressions.

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    energy = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    K = [0.0 0.03; 0.03 0.0]
    liquid = evaluate_state(90.0, 150000.0, x, m, sigma, energy, mass, K, "liquid")
    vapor = evaluate_state(90.0, 150000.0, x, m, sigma, energy, mass, K, "vapor")
    p = evaluate_pressure(90.0, liquid.rho_mol_m3, x, m, sigma, energy, K)
    bubble = bubble_point(110.0, x, m, sigma, energy, mass, K)

The native interface takes one named tuple per call.

    q = (species=["N2","CH4"], x=[0.2,0.8], phase="liquid", T_K=90.0, P_Pa=150000.0)
    r = pcsaft_PT(q)
    inverse = pcsaft_Prho(merge(q, (rho_kg_m3=r.rho,)))
    forward = pcsaft_rhoT(merge(q, (rho_kg_m3=r.rho,)))
    expansion = alphaV(q)
    acoustic = cpcv_ssound(q)
    solid = cp_solid((species=["HCN"], T_K=100.0))
    ideal = cp0_idealgas_joback((species=["C2H6"], T_K=100.0))
    point = binary_N2CH4_demo((x=[0.2,0.8], T_K=110.0))
    curve = binary_diagram((T_K=110.0, x_grid=[0.01,0.1,0.2,0.4,0.6,0.8]))
    curve.converged && write_binary_diagram((diagram=curve, directory="."))

`julia --project=. examples/pcsaft_demo.jl` recreates the mixture examples. `julia --project=. examples/binary_N2CH4_demo.jl` requests the complete source sweep and writes its two result files.

## Units and conventions

The common interfaces accept temperature in K, pressure in Pa, molar density in mol/m³, segment diameter in Å, energy divided by Boltzmann's constant in K, and molar masses in g/mol. Segment counts, interactions and mole fractions are dimensionless. Outputs include density in mol/m³, mass density in kg/m³ where masses are supplied, molar energies in J/mol, entropy in J/(mol K), and natural logarithms of fugacity coefficients.

The common kernel uses R = 8.31446261815324 J/(mol K), Avogadro's constant 6.02214076e23 mol⁻¹ and 1 Å³ = 1e-30 m³. It accepts arbitrary explicit parameters and component order. The state and pressure kernels also support more than two components. Bubble calculations require exactly two.

The native named wrappers preserve the original kB = 1.3806488e-23 J/K, Navo = 6.0221413e23 mol⁻¹, and R_gas = 8.3144621 J/(mol K). Native pressure uses kB times Navo and dimensional Helmholtz energy uses R_gas. This distinction preserves the small rounding inconsistency present in the source. Native density inputs are kg/m³.

For the dimensionless residual Helmholtz energy a, the common state calculation uses

    Ares = RT a
    Hres = RT (-T da/dT at fixed density + Z - 1)
    Sres_TV = R (-T da/dT at fixed density - a)
    Sres_TP = Sres_TV + R log(Z)
    Gres = RT (a + Z - 1 - log(Z))

The supplied public reference values satisfy the fixed-volume entropy convention, `Hres - Ares = T Sres_TV + RT(Z-1)`, to their display precision. Accordingly `Sres_J_mol_K` returns `Sres_TV_J_mol_K`. The additional `Sres_TP_J_mol_K` is the same-pressure residual entropy from Gross and Sadowski A.47–A.48. The returned `Z` includes the ideal term.

## Numerical behavior

The pressure calculation uses analytic density derivatives equivalent to Appendix A.25–A.31. The hard-sphere contribution is expressed in ratios of diameter moments to avoid division by vanishing density powers. The contact value is factored as `(1+v)(1+2v)/(1-eta)` with `v = d_i*zeta_2/(2*(1-eta))`.

Complex-step differentiation of the reduced Helmholtz function computes independent mole-fraction derivatives at fixed number density and the fixed-density temperature derivative. The composition derivatives include the explicit derivative of the chain-connectivity weight in A.4, as Cordier's code specifies. The explicit-parameter temperature derivative holds the supplied interaction matrix fixed.

Pressure inversion locates increasing branches between stationary points of pressure and uses safeguarded Newton steps. `"vapor"` selects the least dense mechanically stable root, `"liquid"` the densest, and `"stable"` the minimum residual Gibbs energy among those roots. With one admissible root the three choices coincide. This is homogeneous root selection at specified composition. It does not perform a global mixture stability or flash calculation.

The bubble solver eliminates pressure using vapor density and solves both log fugacity equalities in log density and log composition-ratio coordinates. It checks mechanical stability, distinct densities, the vapor branch and pressure consistency. Pure endpoints use an independent two-branch saturation calculation. The source diagram uses continuation between successive liquid compositions. Critical coalescence, extremely small pressures, atypical multiple-loop isotherms and very narrow coexistence regions can defeat numerical bracketing. Failure is reported explicitly.

Inputs must be finite, positive where required, dimensionally consistent and normalized to within 1e-10 for mole fractions. Fractions within that tolerance are rescaled to unit sum. Interaction matrices must be symmetric with zero diagonal. Packing is limited to pi/(3 sqrt(2)). Input violations throw `ArgumentError`. Numerical failures return `converged=false` and `reason`. Callers should check this flag before reading numerical fields.

The fixed-density pressure interface can evaluate a negative pressure on the mathematical EOS surface. Its mechanical stability flag is independent of numerical convergence. The native `pcsaft_rhoT` reports failure if a real logarithmic fugacity cannot be computed. `P_pcsaft_rho` still exposes pressure and residual chemical potentials there.

## Source-capability inventory

| Source | Julia coverage |
|---|---|
| `mod_pcsaft` constants, compound and pair records | `Parameters`, database named tuples, `univ_cst`, and both sets of physical constants |
| `read_database_pcsaft`, `extract_species_prop` | File-relative reading, compatible replacement files, duplicate detection, metadata and source extraction sentinels |
| Interaction construction | `interaction_parameters`, temperature-dependent symmetric matrices with required pair records |
| `P_pcsaft_rho`, `P_pcsaft_eta` | Shared Helmholtz, pressure, Z and chemical potential kernel with mass-density and packing interfaces |
| `Zandmu_pcsaft_PT`, `pcsaft_PT` | Density inversion, chemical potentials, log fugacity, native optional enthalpy and corrected residual enthalpy |
| `pcsaft_rhoT` | Specified-density pressure, chemical potentials, log fugacity and residual Helmholtz energy |
| `Zandmu_pcsaft_Prho`, `pcsaft_Prho` | Temperature inversion, chemical potentials, log fugacity and residual Helmholtz energy |
| `alphaV` | Constant-pressure thermal expansion by the original relative temperature perturbation |
| `cp_solid`, `intext_linear` | Four complete heat-capacity tables and a reusable interpolation, slope and extrapolation helper |
| `cp0_idealgas_joback` | All active adjusted and group-contribution branches, including the benzene alias |
| `cpcv_ssound` | Molar Cp and Cv, sound speed, isothermal compressibility, expansion and alternative mole-weighted results |
| `pcsaft_demo` | Both binary phases, the ternary liquid and inverse temperature example |
| `binary_N2CH4_demo`, `resol_sys2x2` | Point equilibrium, complete composition sweep, two-column liquid and vapor files and reusable linear solver |
| `utils_dc` | Float64 numerical environment information and call-path concatenation |
| `association_terms` | Unsupported unfinished prototype |
| `foul.f90`, `alloc_error`, Makefile | Presentation and Fortran runtime/build infrastructure omitted |

The two ASCII diagram filenames are `binary_diag_N2CH4_L.dat` and `binary_diag_N2CH4_V.dat`. Their second column is bar. The default liquid grid follows the actual source loop, beginning at 0.0001, with step `(0.999-0.0001)/2999` and 2999 output rows. No output files are written until `write_binary_diagram` is requested. That function replaces files of the same names.

## Database and correlation scope

The supplied database files are preserved under `DATABASE_PCSAFT`. Their default scope is N2, CH4 and the N2–CH4 interaction 0.0300. The Titan nitrogen fit differs from the nitrogen entry in Gross and Sadowski Table 2. The original Titan values take precedence in named calls.

`read_database_pcsaft((;))` returns the source slice. Pass its result as `database` in another wrapper to reuse it. The optional `compound_file` and `interaction_file` fields select replacement text files. Compound records carry a 15-character name prefix followed by molar mass in kg/mol, segment count, diameter in Å, energy in K, optional association metadata and reference text. Interaction records carry two 15-character names, a and b, and reference text. Whitespace-separated single-token names are also supported. Blank and comment lines are ignored. Each off-diagonal pair requires a record, including explicitly zero interactions. The source law is `kij = a + b*1e-4*T`.

The ternary example has a missing dependency in the frozen database. The supplied Cordier et al. 2021 paper provides C2H6 molar mass 30.0690 g/mol, m = 1.6114, sigma = 3.5245 Å, epsilon/k = 190.9926 K, and its N2 and CH4 interactions 0.07 and 0.00. Request `include_ethane=true` for this explicitly documented supplement. `pcsaft_demo` uses it automatically. No other missing interaction is inferred.

The four frozen public-test parameter rows and their three pair conventions are in `test/component_parameters.csv` and `test/binary_parameters.csv`. They are validation data for explicit-parameter calls. The EOS never selects parameters by a test identifier. The additional `alkane_parameters` implements the rounded n-alkane correlation in Gross and Sadowski Appendix B independently of the named database.

Solid data are stored in source units and converted using 4.184 J/cal. The inclusive table ranges are C4H10 12.73–268.14 K, C6H6 13–280 K, CH3CN 20–235 K and HCN 79.79–266.57 K. The table bounds are retained even where the source comments indicate a melting point inside the tabulation.

The ideal-gas helper preserves these active choices.

- N2 uses the source's adjusted 16.8 J/(mol K), motivated by the 77 K acoustic comparison.
- CH4 uses the line through (90.729 K, 43.5) and (100 K, 44.0).
- C2H6 uses (90.36 K, 2.6) and (100 K, 4.60).
- C3H8 uses (89.49 K, -8.46700) and (200 K, 20.542187).
- `ethylphenol`, `octane`, `C4H10`, `C6H6` or `benzene`, `CH3CN` and `HCN` use the original group multiplicities, signed coefficients and cubic Joback correction.

The three linear correlations return an extrapolation flag outside their anchor intervals. They retain the source's unrestricted evaluation, including possible negative values. They are empirical acoustic adjustments with limited physical interpretation. The commented Setzmann–Wagner methane expression, alternative methane and ethane Joback expressions and superseded N2 value are inactive source alternatives and are omitted.

## Corrections and limitations

- The source pressure–density inverse uses an unset output temperature in constructing temperature-dependent interactions and scales its Newton derivative inconsistently with its pressure residual. The migration brackets pressure as a function of temperature and rebuilds the interactions at each trial.
- Native `pcsaft_PT.hressRT` reproduces the source's centered isobaric difference of dimensional residual Helmholtz energy, freezing the interaction matrix at the central temperature. That calculation differs from the fixed-density reduced-energy derivative in Gross and Sadowski A.46 and Cordier et al. equation 11. The latter is returned separately as `hressRT_fixed_density` and `Hres_J_mol`, and is used by the common state interface.
- Native `cpcv_ssound` retains the arithmetic mean component mass in the source Cp increment. `Cp_mole_weighted` and `ssound_mole_weighted` provide the independently corrected mixture-mass calculation. The original relative difference step is 1e-3. `positive_heat_capacities` exposes nonphysical fitted results.
- The interpolation helper accepts the final tabulated point. The original mistakenly compared the query with that endpoint before interpolation. Duplicate abscissae are rejected.
- Strict normalization and positive-input checks replace inconsistent source warnings and process termination. Database reading avoids saved-state allocation issues and the need for a reset flag. Supplying `re_initialize` is harmless.
- Association remains unsupported. The original routine ends before producing its declared results, and both calls are disabled. An active association flag raises an error.
- FOUL's ANSI escape handling, formatting, integer and real string converters, conditionals, timers and section routines, Fortran compiler-option display, allocation-status handler, build scripts and timestamped terminal output are outside the migrated scientific kernel. Ordinary Julia output and exceptions serve the demos. The original README's plotting notebook, experimental-data directory, example-result directory and Dockerfile were referenced but absent from the assigned files.
- The papers provide scientific context and equations. Their separate regression studies, polymer demonstrations, alkanofer transport, molecular dynamics, crust structure, clathrate and geological models were not executable capabilities of the supplied Titan source and are not implemented here.

## References and verification

Daniel Cordier, PC-SAFT-Titan, Fortran 2008 implementation, 2013–2021. The source README requests citation of Cordier et al. (2017), DOI 10.1038/s41550-017-0102, or Cordier et al. (2021), *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers*, arXiv 2107.06348, software archive DOI 10.5281/zenodo.5085305.

Joachim Gross and Gabriele Sadowski (2001), *Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules*, Industrial & Engineering Chemistry Research 40, 1244–1260, DOI 10.1021/ie0003887. The implementation follows Table 1 and Appendix A, retaining Cordier's explicit hard-chain composition derivative.

The included `test/public_states.csv` combines the 20 supplied reference states with their input conditions in SI units. Reference rows are read only by tests. Run `julia --project=. test/runtests.jl` or Julia's standard package test command.

The pre-submission review was reasoning-based. It covered the coefficient transcription and table lengths, the density and energy conversions, the pressure derivative of the factored contact function, the fixed-volume entropy identity against displayed reference rows, the chemical-potential projection, the inverse solver residual, the two-phase log fugacity equations and the handling of unsupported data. Tests include public comparisons, forward and inverse consistency, phase separation, correlations, invalid inputs and binary fugacity equality.

This frozen submission was prepared without a Julia compiler or test execution. Compilation, numerical tolerances and convergence across the full diagram remain unverified.