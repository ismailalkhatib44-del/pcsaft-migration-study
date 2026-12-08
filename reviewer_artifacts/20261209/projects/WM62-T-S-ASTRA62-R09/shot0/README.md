# TitanPCSAFT.jl

A self-contained Julia migration of Daniel Cordier's supplied PC-SAFT-Titan scientific implementation. It implements nonassociating hard-chain PC-SAFT with dispersion, density inversion, chemical potentials, fugacities, caloric properties and binary vapor-liquid equilibrium.

The discovery manifest is `submission.toml`. The entry file is `src/TitanPCSAFT.jl`. Additional source-compatible wrappers are listed in `capabilities.toml`.

## Running

Use Julia 1.6 or newer. The implementation needs only Julia Base. Tests use the standard library Test.

From the project directory, run `julia --project=. test/runtests.jl` or start `julia --project=.` and enter the following.

    using TitanPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    energy = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]
    s = evaluate_state(90.0, 1.5e5, x, m, sigma, energy, mass, kij, "liquid")
    s.converged && println(s.rho_kg_m3, " ", s.lnphi)
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, energy, kij)
    b = bubble_point(110.0, x, m, sigma, energy, mass, kij)

The common API uses K, Pa, mol/m³, kg/m³, J/mol and J/(mol K). Its explicit component inputs use segment count, diameter in Å, energy divided by Boltzmann's constant in K and molar mass in g/mol. All component arrays share the same order. The displacement parameter matrix is symmetric, dimensionless and zero on the diagonal.

`evaluate_state` accepts `liquid`, `vapor` and `stable`. It returns density, absolute Z, residual Helmholtz energy, residual enthalpy, residual entropy, natural-log fugacity coefficients and additional diagnostics. `stable` selects the smallest molar Gibbs energy among mechanically stable homogeneous roots at the specified composition. This does not perform a multiphase flash or global composition stability analysis. The liquid and vapor requests select the largest and smallest available stable density roots. They coincide when only one root exists.

`evaluate_pressure` directly evaluates an isotherm. Negative pressure is possible in an unstable or stretched region. Such an EOS evaluation does not establish a physical equilibrium phase.

`bubble_point` requires two components. Its returned pressure is in Pa, vapor fractions are normalized, and both densities are in mol/m³. It solves both component fugacity equalities using separate liquid and vapor density branches. A vanishing liquid mole fraction invokes pure-component saturation. The algorithm rejects coincident phase densities. Very near criticality, at extreme dilution, or without a separated equilibrium, it may return `converged=false`.

## Native source interfaces

Every callable manifest wrapper accepts one NamedTuple. Additional fields are ignored unless documented as options.

    q = (species=["N2","CH4"], x=[0.2,0.8],
         phase="liquid", T_K=90.0, P_Pa=150000.0)
    a = pcsaft_PT(q)
    d = merge(q, (rho_kg_m3=a.rho,))
    forward = pcsaft_rhoT(d)
    inverse = pcsaft_Prho(d)
    expansion = alphaV(q)
    sound = cpcv_ssound(q)
    cp = cp_solid((species=["HCN"], T_K=120.0))
    ideal = cp0_idealgas_joback((species=["CH4"], T_K=100.0))
    demonstration = pcsaft_demo((;))

The native `rho` is kg/m³. `P`, `Psaft` and `T` are Pa and K. `muskT_k` is residual chemical potential divided by kT. `ln_phi_k` is the natural logarithm of the fugacity coefficient. `ares` and `a_res` are dimensional residual Helmholtz energy in J/mol. `hressRT` retains the legacy optional enthalpy calculation described below.

To compute the source binary diagram, use the following.

    curve = binary_N2CH4_demo((T_K=110.0, N_N2=3000))
    curve.converged && write_diagram((result=curve, output_dir="results"))

The source grid contains 2999 points with the default settings. It excludes the last nominal endpoint. `curve.x` and `curve.y` are the nitrogen fractions in the respective phases. `curve.P` is in Pa and `curve.P_bar` in bar. The two ASCII files retain the source filenames and bar pressure columns. File writing replaces existing files of those names only when explicitly requested.

For one named binary point, use `binary_equilibrium(merge(q,(T_K=110.0,)))`.

## Data scope

The two `COMPOUNDS_DATA` files are the supplied minimal database slice. The original N2 and CH4 properties and k12 = 0.0300 are preserved. Nitrogen uses the Titan parameterization, which differs from the general nitrogen fit in Gross and Sadowski Table 2.

`read_database_pcsaft((;))` returns exactly that slice. The separate `Cordier2021` files contain ethane parameters and two pair interactions reported on page 4 of the supplied Titan paper. They provide m = 1.6114, sigma = 3.5245 Å, epsilon/k = 190.9926 K, mass = 0.0300690 kg/mol, k(C2H6,N2) = 0.07 and k(C2H6,CH4) = 0.00. These complete the source ternary example without estimating missing interactions. Bundled named calculations requesting C2H6 automatically select this supplement. Pass `include_ethane=false` to restrict them to the original slice or `include_ethane=true` to request the expanded database directly.

To use other parameter files, supply `data_dir` with the same filenames, or pass the result of `read_database_pcsaft` as `database`. Rows are whitespace-separated, with single-token component names. The component columns are name, kg/mol, m, diameter in Å, epsilon/k in K, optional association flag/energy/volume, then reference text. Pair rows contain two names, a, b and reference text. Leading `#` comments and blank lines are skipped. Duplicate or reversed pairs are rejected. The temperature law is k_ij = a + b × 10⁻⁴ T. Missing unlike interactions are errors. An explicit `k_ij` matrix overrides the pair coefficients for a named calculation. There is no persistent database cache.

The supplied protocol component and binary CSV files are retained under `data`. Their propane and n-hexane parameters and predictive zero interactions belong to the explicit-parameter study. They do not silently expand the original named Titan database. The normalized public validation inputs and numerical results are in `test/reference.csv`. No test data are read by the EOS.

## Scientific inventory

| Source capability | Julia implementation and scope |
|---|---|
| `compdata`, `compdataINTER`, `compprop`, `read_database_pcsaft`, `extract_species_prop` | Typed records, database reading, reference metadata, ordered extraction and original undefined-field sentinels |
| Interaction-matrix construction | `interaction_parameters`, including the temperature-dependent law and symmetric lookup |
| `univ_cst` | All 42 Gross and Sadowski universal coefficients |
| `P_pcsaft_eta`, `P_pcsaft_rho` | Shared hard-sphere, chain connectivity, dispersion, pressure, residual Helmholtz energy and composition derivatives |
| `Zandmu_pcsaft_PT`, `pcsaft_PT` | Phase-specific density, reduced chemical potential, fugacity and optional legacy residual enthalpy |
| `pcsaft_rhoT` | Mass-density and temperature calculation with dimensional free energy |
| `Zandmu_pcsaft_Prho`, `pcsaft_Prho` | Corrected pressure-density temperature inversion |
| `alphaV` | Volumetric expansion at fixed pressure |
| `cp0_idealgas_joback` | Source empirical ideal-gas heat capacities and Joback group contributions |
| `cp_solid`, `intext_linear` | Four experimental heat-capacity tables, linear interpolation and derivatives |
| `cpcv_ssound` | Isochoric and isobaric molar heat capacities, compressibility, expansion and sound speed |
| `resol_sys2x2` | Determinant-based linear solve |
| `pcsaft_demo` | Binary vapor and liquid examples, ternary liquid and inverse temperature |
| `binary_N2CH4_demo` | Isothermal continuation, single-point equilibrium and optional ASCII output |
| `display_compil_numpres` | `numerical_precision` returns Julia Float64 limits and version |
| Gross and Sadowski Appendix B | Optional `alkane_parameters` mass correlation, independent of database selection |

The explicit-parameter API also works with more than two components for homogeneous calculations. The source did not impose a fixed maximum component count. The bubble interface retains its binary scope.

### Caloric correlations

The ideal-gas function preserves the active Fortran assignments, including the final N2 value of 16.8 J/(mol K). Methane is interpolated or extrapolated from (90.729 K, 43.5) and (100 K, 44.0), ethane from (90.36 K, 2.6) and (100 K, 4.60), and propane from (89.49 K, −8.46700) and (200 K, 20.542187). These empirical fits were used for acoustic calculations. Their extrapolation can be unphysical. They are not general reference ideal-gas heat capacities.

The group method is available for `ethylphenol`, `octane`, `C4H10`, `benzene` or `C6H6`, `CH3CN` and `HCN`. Group signs and counts follow the active code, including the distinct aromatic CH coefficients. Commented-out methane and ethane alternatives are not selected.

The four solid tables contain 49 butane, 39 benzene, 44 acetonitrile and 49 HCN points. Their respective inclusive intervals are 12.73–268.14, 13–280, 20–235 and 79.79–266.57 K. The numerical table ranges are retained even where the source comments mention a lower melting temperature. No solid-phase stability check is implied. The source attributes benzene to Oliver et al. (1948), acetonitrile to Putnam et al. (1965) and HCN to Giauque and Ruehrwein. The original calorie values are multiplied by 4.184.

## Conventions and independently identified corrections

The common contract uses R = 8.31446261815324 J/(mol K), Avogadro's constant 6.02214076 × 10²³ mol⁻¹ and 1 Å³ = 10⁻³⁰ m³. The named compatibility routines preserve the supplied source's separate constants kB = 1.3806488 × 10⁻²³ J/K, Navo = 6.0221413 × 10²³ mol⁻¹ and R_gas = 8.3144621 J/(mol K). This can produce small numerical differences between the two APIs.

The EOS follows Gross and Sadowski (2001), DOI 10.1021/ie0003887, Appendix A. The hard-sphere contact uses the squared denominator in A.7. The compressibility correction uses the reciprocal in A.11. Differentiating the entire chain free energy preserves the explicit derivative of the connectivity weight that the source correctly includes despite its absence from printed A.35. Composition differentiation holds number density and all other mole fractions fixed before applying A.33. Complex-step derivatives avoid subtractive cancellation and require no automatic-differentiation package.

The common caloric outputs use reduced residual Helmholtz energy `ar = Ares/(RT)` and its temperature derivative at fixed density and composition. The identities are

    Hres/(RT) = -T * ar_T + Z - 1
    Sres_TV/R = -ar - T * ar_T
    Sres_TP/R = Sres_TV/R + log(Z)

The supplied public reference entropy follows the constant-volume convention. Accordingly `Sres_J_mol_K` and `Sres_TV_J_mol_K` are identical. `Sres_TP_J_mol_K` provides the pressure-reference convention of A.47–A.48. The returned Z is the absolute compressibility factor. The public display column labelled compressibility is Z − 1.

The original `pcsaft_PT` optional `hressRT` differentiates dimensional residual Helmholtz energy at fixed pressure with frozen interaction coefficients. This differs from A.46. The native field preserves that operation with the original relative step 10⁻⁴. The separate `hressRT_A46` and common `Hres_J_mol` use the corrected thermodynamic derivative. `hressRT_converged` reports the availability of the legacy derivative.

The original `cpcv_ssound` uses an unweighted arithmetic mean of component molar masses in the Cp correction. Native `Cp` and `ssound` preserve that choice and the relative 10⁻³ centered differences. `Cp_mole_weighted` and `ssound_mole_weighted` provide the independently corrected mixture conversion. `Cv` is unchanged. Negative empirical capacities are retained. Nonreal sound speeds and unstable compressibility are reported as failures.

The source pressure-density inversion constructs a temperature-dependent interaction from an undefined output temperature and scales its Newton derivative inconsistently with its residual. The replacement brackets positive-temperature pressure crossings outward from 273 K and recomputes interactions at every trial. It prioritizes increasing pressure crossings. Unusual nonmonotone isochors may have additional roots.

The density solver partitions packing fraction by stationary pressure, then uses safeguarded Newton iteration. The physical upper packing limit follows Appendix A.20. The branch grid and local critical refinement are numerical searches and cannot guarantee resolution of arbitrarily close roots. Bubble calculations use logarithmic variables, damped steps and fugacity residuals in place of the demo's unrestricted finite-difference Newton updates. The source's 100 Pa and nearly pure nitrogen initial guess are replaced by estimates from liquid fugacity and branch limits.

The source's linear interpolation routine mistakenly tests whether the requested point equals the final abscissa. The Julia version accepts the final knot, requires a strictly increasing grid and flags extrapolation. The solid-property wrapper rejects extrapolation.

## Errors and omissions

Invalid dimensions, nonfinite inputs, nonpositive temperatures, pressures or densities, invalid phases, negative fractions, unnormalized compositions and missing records raise descriptive exceptions. Normalization tolerance is 10⁻⁹. The named interface also permits `normalize_check=false` for deliberate unconstrained differentiation experiments. The common API always checks normalization. The low-level EOS permits real negative pressure at a specified density. Real logarithmic fugacity requires positive Z.

Iteration failure returns `converged=false` with a reason. The diagram wrapper retains preceding successful rows and reports the failed index. No routine terminates the process through Fortran STOP.

The source association routine is unfinished, disabled, and stops before defining its outputs. Association is unsupported. Association metadata can be read, and flagged components are rejected by the EOS. No hydrogen-bonding or multipole model is added.

The Fortran Makefile, ANSI display library, generic string conversion, timers, conditional-value helpers, allocation diagnostics, call-path construction and compiler-specific reporting are omitted or replaced by Julia facilities. The notebook, experimental comparison directory, broader original component database, Dockerfile and example diagram files mentioned in the source README were not included in the packet. They have not been reconstructed.

The accompanying papers provide equations, scientific context and parameters. Their broader research applications, including molecular dynamics, porous-medium diffusion, clathrate occupancy, planetary crust integration, polymer phase diagrams, parameter regression and alternative EOS comparisons, were not implemented in the supplied Fortran routines. They are outside this migration. The explicit optional Appendix B correlation and the documented ethane supplement are the only paper-derived extensions to the named scientific inventory.

## Verification status

The project was prepared under the frozen tool-free delivery constraint. It has not been compiled or executed during generation.

Reasoning-based review covered density and energy unit conversions, cancellation of packing-fraction powers in the hard-sphere terms, the logarithmic contact derivative, dispersion polynomial derivatives, interaction symmetry, the composition derivative projection, the two entropy conventions, and the distinction between source and corrected caloric outputs. Inspection of the supplied reference values supports the constant-volume entropy convention.

The included tests exercise all 20 public states, pressure closure, Gibbs and chemical-potential identities, named binary inversion, experimental table knots, invalid inputs and binary equilibrium residuals. These are runnable checks, with no claim of execution or numerical pass rate.

## Attribution

The migrated scientific implementation is based on Daniel Cordier's PC-SAFT-Titan Fortran 2008 module and demonstrations. The supplied README requests citation of Cordier et al. (2021), *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers*, or Cordier et al. (2017), DOI 10.1038/s41550-017-0102. The model reference is Gross and Sadowski (2001), *Industrial & Engineering Chemistry Research* 40, 1244–1260. The original implementation archive is identified in the supplied Titan paper by DOI 10.5281/zenodo.5085305.