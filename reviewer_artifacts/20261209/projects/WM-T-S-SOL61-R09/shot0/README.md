# TitanPCSAFT

Self-contained Julia migration of the supplied Daniel Cordier PC-SAFT Titan implementation. Only Julia standard libraries are used. Entry: `src/TitanPCSAFT.jl`; interoperability manifest: `submission.toml`; source-capability discovery: `capabilities.toml`.

Run `julia --project=. examples/demo.jl`. Run the supplied checks with `julia --project=. test/runtests.jl`. No compilation or tests were run during this frozen, tool-free submission.

## Explicit-parameter interfaces

Load with `using TitanPCSAFT`, or `include("src/TitanPCSAFT.jl"); using .TitanPCSAFT`.

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

These support arbitrary positive component parameters and arbitrary component counts for homogeneous states and pressure; bubble points require exactly two components. Inputs use K, Pa, mol/m³, g/mol and angstrom as named in the contract. Returned energies use J/mol and entropies J/(mol K). Mass density is kg/m³.

`"vapor"` selects the least dense mechanically stable root; `"liquid"` selects the most dense. With only one root both select it. `"stable"` minimizes molar Gibbs energy among homogeneous density roots at the specified composition. It does not perform a global composition stability test or multiphase flash.

The public reference entropy values use the fixed-density residual convention: `Sres_J_mol_K = -R*(a + T*a_T)`. The pressure-reference convention in Gross A.47-A.48 is also returned, as `Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)`. Enthalpy follows A.46. This distinction matters: for PUB-03 the public entropy is approximately -0.2367, while adding R*log(Z) gives approximately -0.394. `Gres_J_mol` uses the pressure-reference convention.

## Source-name interfaces

All functions listed as implemented in `capabilities.toml` accept one NamedTuple, ignoring unrelated fields.

    q = (species=["N2","CH4"], x=[0.2,0.8], phase="liquid",
         T_K=90.0, P_Pa=150000.0)
    s = pcsaft_PT(q)
    alpha = alphaV(q)
    heat = cpcv_ssound(q)
    direct = pcsaft_rhoT(merge(q, (rho_kg_m3=s.rho,)))
    inverse = pcsaft_Prho(merge(q, (rho_kg_m3=s.rho, T_guess_K=90.0)))
    solid = cp_solid((species=["HCN"], T_K=100.0))
    ideal = cp0_idealgas_joback((species=["C2H6"], T_K=100.0))

Native spellings remain available: `rho`, `P`, `Psaft`, `T`, `muskT_k`, `ln_phi_k`, `ares`, `a_res`, `hressRT`, `Cp`, `Cv`, `ssound`, `alpha_V`, `Cpsolid`, and `Cp0_idealgas`.

The supplied source database contains **only N2 and CH4**, with `kij=0.03`. Other active heat-capacity correlations remain independently callable without EOS database rows. No absent EOS species or interactions are inferred. Public-fixture propane/hexane data, Gross paper data and Cordier ternary data are retained separately.

Optional `compound_file` and `interaction_file` fields select extended databases. Rows have single-token names followed by the same numeric fields as the supplied files; whitespace separation and comment lines are supported. An explicit `kij` field overrides database interactions. Without that override every distinct named pair must have a row. Interactions use exactly `kij(T)=a+b*1e-4*T`. Associating species are rejected.

`extract_species_prop` preserves the source's -99 undefined-field sentinels. `read_database_pcsaft` returns actual metadata and references. `re_initialize` has no effect because there is no mutable database cache.

## Binary diagram

    b = binary_equilibrium((species=["N2","CH4"], x=[0.2,0.8], T_K=110.0))
    d = binary_diagram((T_K=110.0, x_grid=[0.05,0.10,0.20]))
    paths = write_binary_diagram(d, "results")

The complete default sweep reproduces the source's 2999 sampled compositions, initial guesses and 110 K temperature. It can be computationally expensive. Returned `P` is Pa and `P_bar` is bar. File output retains two columns, mole fraction and pressure in bar. Sweeps stop and retain partial results on failure; the writer requires a complete result. Bubble calculations enforce equal component fugacities and require distinct density branches, rejecting homogeneous solutions.

## Scientific inventory and preservation

The supplied scientific source implements:

- Hard-sphere, hard-chain and first-/second-order dispersion Helmholtz contributions, temperature-dependent segment diameters, Lorentz-Berthelot combining rules, universal polynomials and temperature-dependent binary interactions.
- Pressure at mass density or packing fraction; density at pressure/temperature; inverse temperature at pressure/density; residual chemical potentials, fugacity coefficients and dimensional residual Helmholtz energy.
- Optional PT enthalpy, volumetric thermal expansion, ideal-gas heat capacity, residual heat-capacity derivatives, Cp, Cv and sound speed.
- Four solid heat-capacity tables: 49 butane, 39 benzene, 44 acetonitrile and 49 HCN points. All values and anomalies are retained in `src/correlations.jl`.
- Active Cp0 branches for N2, CH4, C2H6, C3H8, ethylphenol, octane, C4H10, benzene/C6H6, CH3CN and HCN.
- Database loading/property extraction, universal constants, linear interpolation/extrapolation, a 2×2 linear solver, binary VLE continuation/table output and homogeneous-state demos.
- An unfinished, disabled association routine.

The migration exposes all finished scientific routines. It additionally makes Gross Table 2 accessible through `gross_parameters`, and Appendix B through `alkane_parameters`. These reference routines do not change source-name lookup behavior. The paper-name CSV encodes the commas in two dimethylbutane names as semicolons. Numbered Table 2 references correspond to the bibliography on supplied Gross page 6. Gross PC-SAFT Table 4 is reference-only; its nitrogen/ethylene temperature endpoints preserve the printed descending order.

The source ternary demo is unsupported with the supplied minimal database. The explicit-parameter interfaces can evaluate a ternary when all parameters and interactions are explicitly supplied. Cordier paper parameters are retained in `data/cordier2021_reference.toml`, including the ethane parameter set different from Gross Table 2.

Neither the source module nor the supplied runnable examples implement alkanofer diffusion integrations, ice thermodynamics, viscosity/diffusion closures, Haase ideal-gas factors, clathrate calculations, molecular dynamics, general multicomponent flashes, polymer liquid-liquid solvers or parameter regression. The papers describe those applications, but their executable implementations and necessary ancillary inputs were not supplied. They remain explicitly unsupported. Paper comparison models and plotted numerical curves are not reconstructed.

Fortran allocation/compiler diagnostics, ANSI/string/timing APIs, Makefile and Docker/notebook workflows are omitted. The notebook, Dockerfile, standalone experimental directories and figure assets mentioned in the original README were not included in the packet.

## Corrections and intentional changes

The Helmholtz equations preserve the source's nonassociating model. Pressure, chemical potentials and temperature derivatives now come from one analytic expression using complex-step differentiation. This retains the source correction adding `-(m_k-1)*log(g_kk)` to the composition derivative. Density and composition derivatives hold molar number density fixed, not mass density fixed.

`R=8.31446261815324` is required by the contract. Avogadro's number remains the source value `6.0221413e23`; `kB=R/Navo` replaces the slightly inconsistent original `1.3806488e-23`. Angstrom is exactly `1e-10 m`, bar `1e5 Pa`, calorie `4.184 J`. All EOS energies are consistently converted with the required R.

Identified source issues and treatment:

- The optional source enthalpy differentiates dimensional A at fixed P and omits the reduced-energy conversion term. `hressRT` is corrected to fixed-density Gross A.46. The original result remains callable as `hressRT_legacy`.
- The Prho wrapper uses an uninitialized output temperature for interactions, and its Newton derivative uses an inconsistent divisor. The new bracketed solver recomputes interactions at trial temperature.
- The source mixture Cp uses an arithmetic mean molar mass. Native `Cp` and `ssound` preserve it; `Cp_corrected` and `ssound_corrected` provide the independently identified mole-weighted correction.
- The database reader's format ignores association columns. Metadata is now parsed correctly. EOS association remains unsupported.
- Linear interpolation incorrectly stops at the final knot. The final knot is now supported; repeated knots are rejected.
- Input compositions are now checked on both sides of unity and for nonnegative finite entries. Roundoff-sized normalization and symmetric-matrix averaging are allowed within stated tolerances. Source warning-only invalid mixtures are not treated as valid states.
- Stateful Fortran saved arrays are replaced by local storage, allowing varying mixture sizes safely.
- Source Cp0 empirical fits and surprising coefficient signs are preserved rather than replaced with alternative physical correlations. Their lack of source temperature restrictions is documented.

## Convergence and limits

Invalid dimensions, names, phases, compositions, nonpositive T/P/density and excessive packing throw clear exceptions. Computational failures return `converged=false` and a message. Fixed-density pressure can legitimately be negative; the pressure-only interface reports finite EOS calculations, while state/fugacity interfaces flag nonpositive Z.

PT roots are bracketed on combined logarithmic and dense packing-fraction grids, refined to relative pressure tolerance approximately 1e-10, and filtered by positive pressure slope. Exactly tangent roots, extremely narrow near-critical branches or unusual parameter sets can be missed; failure is reported. Closest packing is excluded with a small numerical margin. Prho searches `T_guess_K*[1e-4,1e4]` and selects the root nearest the guess logarithmically. No root uniqueness is assumed.

Cp/Cv retain the source relative finite-difference increment 1e-3; alphaV uses 1e-4. Finite differences become unreliable close to singularities. Binary equilibrium has bounded iteration counts and may fail near criticality or when no two-phase equilibrium exists. No plotted data or public expected values enter the thermodynamic calculations.

## Review and attribution

Reasoning-based review checked the A.6 algebraic rewrite, units, independent composition derivatives, zero-composition handling, pressure root selection, entropy reference distinction, native output mapping, correlation signs, table lengths, inverse-temperature initialization, endpoint interpolation and trivial VLE rejection. `test/runtests.jl` contains independent thermodynamic identities, finite-difference comparisons, source examples, invalid-input checks, bubble fugacity checks and all 20 public-reference comparisons. These checks have not been executed.

Scientific source: Daniel Cordier, PC-SAFT-Titan, with citations requested in the original README to Cordier et al. (2017), DOI 10.1038/s41550-017-0102, and Cordier et al. (2021), the supplied alkanofer paper. EOS reference: Gross and Sadowski (2001), DOI 10.1021/ie0003887. FOUL was supplied with GPLv3 provenance but its implementation is not copied into this project.