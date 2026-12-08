# TitanPCSAFT

Self-contained Julia migration of Daniel Cordier's supplied PC-SAFT Fortran implementation. The project uses Julia Base for its calculations and the Test standard library for its tests. No external thermodynamic library, executable, network connection or generated property table is required.

The interoperability manifest is `submission.toml`. The entry file is `src/TitanPCSAFT.jl`. The source capability inventory and callable wrapper mappings are in `capabilities.toml`.

## Quick start

From the project directory, start `julia --project=.` and enter the following expressions.

    using TitanPCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Run the examples with `julia --project=. examples/demo.jl`. Run `julia --project=. examples/binary.jl 110 3000` to write the two original diagram filenames in the working directory. The second argument specifies the number of grid points before the source's final-endpoint omission.

Run the self-tests with `julia --project=. test/runtests.jl`.

## Explicit-parameter calculation

The public functions accept the positional arguments specified in `submission.toml`. Component vectors must use identical ordering. The interaction matrix must be symmetric and have a zero diagonal. Pure components use `zeros(1,1)`. The equations support any positive number of components for homogeneous properties and exactly two for a bubble calculation.

| Quantity | Unit or meaning |
|---|---|
| T_K | K |
| P_Pa | Pa |
| rho_mol_m3 | mol/m³ |
| rho_kg_m3 | kg/m³ |
| x, x_liquid, y_vapor | Mole fractions |
| m | Segments per molecule |
| sigma_A | Å |
| epsilon_K | Segment energy divided by Boltzmann's constant, K |
| molar_mass_g_mol | g/mol |
| kij | Dimensionless interaction parameters |
| Z | Total compressibility factor including the ideal contribution |
| Ares_J_mol | Residual molar Helmholtz energy, J/mol |
| Hres_J_mol | Residual molar enthalpy, J/mol |
| Sres_J_mol_K | Residual molar entropy relative to the ideal gas at equal temperature and density, J/(mol K) |
| Sres_PT_J_mol_K | Entropy departure at equal temperature and pressure, J/(mol K) |
| Gres_J_mol | Residual molar Gibbs energy at equal temperature and pressure, J/mol |
| lnphi | Natural logarithms of fugacity coefficients |
| muskT_k | Residual chemical potentials divided by kT |
| eta | Segment packing fraction |

The explicit API uses R = 8.31446261815324 J/(mol K) and the SI Avogadro constant 6.02214076 × 10²³ mol⁻¹. One ångström equals 10⁻¹⁰ m. The source-compatible wrappers retain R_gas = 8.3144621 J/(mol K), kB = 1.3806488 × 10⁻²³ J/K and Navo = 6.0221413 × 10²³ mol⁻¹. Their pressure uses kB times Navo and their dimensional Helmholtz energy uses R_gas. The two interfaces therefore have small intentional numerical differences.

## Source-compatible calculations

Each manifest wrapper accepts one NamedTuple called `q`. Extra fields are ignored unless they are documented options. The following example uses the two original database rows.

    q = (species=["N2","CH4"], x=[0.2,0.8], phase="liquid",
         T_K=90.0, P_Pa=150000.0)
    t = pcsaft_PT(q)
    q2 = merge(q,(rho_kg_m3=t.rho,))
    pressure = pcsaft_rhoT(q2)
    temperature = pcsaft_Prho(q2)
    expansion = alphaV(q)
    caloric = cpcv_ssound(q)
    props = extract_species_prop((species=q.species,))
    ideal = cp0_idealgas_joback((species=["CH4"],T_K=100.0))
    solid = cp_solid((species=["C6H6"],T_K=90.0))
    point = binary_N2CH4_demo((T_K=110.0,x=[0.2,0.8]))

Native `rho` and `rho_MKSA` are kg/m³. `P` and `Psaft` are Pa. `ares` and `a_res` are J/mol. `ln_phi_k` and `muskT_k` are dimensionless. `Cp`, `Cv`, `Cpsolid` and `Cp0_idealgas` are J/(mol K). `ssound` is m/s and `alpha_V` is K⁻¹.

### Parameter sources and extension

The two files under `DATABASE_PCSAFT` retain the assigned database slice containing N2, CH4 and the nitrogen–methane interaction of 0.0300. In particular the nitrogen parameters are the Titan set. The alternative nitrogen parameters in Gross and Sadowski Table 2 are not substituted.

The original demo also names C2H6. Its database row was absent from the assigned slice. The accompanying Cordier et al. (2021) paper supplies the missing information on page 4. The separately identified supplement under `data` uses 0.0300690 kg/mol, m = 1.6114, sigma = 3.5245 Å, epsilon/kB = 190.9926 K, and interactions 0.07 with N2 and 0.00 with CH4. Enable it with `include_ethane=true`. `pcsaft_demo` explicitly enables this supplement to reproduce its ternary example. Ordinary database calls remain restricted to the original two rows by default.

    db = read_database_pcsaft((include_ethane=true,))
    ternary = (species=["N2","CH4","C2H6"],x=[0.2,0.2,0.6],
               T_K=90.0,P_Pa=150000.0,phase="liquid",database=db)
    result = pcsaft_PT(ternary)

`database_dir` can select another directory containing the two original filenames. Compound lines contain name, kg/mol, segment count, diameter in Å, energy in K, optionally the three association metadata columns, and reference text. Pair lines contain two names, a, b and reference text. Comment lines start with `#`. The parser accepts whitespace-separated source rows and Fortran D exponents. Duplicate compounds and duplicate unordered pairs are rejected. Every unlike pair is required. The applicable interaction is `a + 1e-4*b*T`.

A previously returned `database` can be passed to avoid repeated file reads. Otherwise each call reads the current files, making the original `re_initialize` option redundant. The low-level `P_pcsaft_rho`, `P_pcsaft_eta` and `Zandmu` wrappers accept an explicit `k_ij` override.

The protocol parameter CSVs are retained separately under `data`. Their propane and n-hexane parameters and zero interaction conventions are available for explicit-parameter calculations and validation. These conventions are not fitted Titan database entries.

## Scientific method and corrections

The implementation follows Gross and Sadowski (2001), DOI 10.1021/ie0003887, especially Table 1 and Appendix A, together with the active Fortran expressions.

The shared kernel evaluates temperature-dependent segment diameters, four segment moments, the hard-sphere and hard-chain reference terms, Lorentz–Berthelot mixing, both dispersion integrals and the reciprocal compressibility function. It uses the squared denominator from A.7 and the reciprocal defined by A.11. The explicit density derivative supplies pressure. Analytical complex-step differentiation of the Helmholtz expression supplies composition and temperature derivatives.

The unconstrained composition derivative is taken at fixed temperature and molecular number density. Differentiating the chain expression in A.4 retains the explicit `-(m_k-1)log(g_kk)` contribution present in Cordier's implementation and absent from the printed A.35. The residual chemical potential follows A.33, and the log fugacity coefficient follows A.32.

Writing `a = Ares/(RT)` and `aT = (∂a/∂T)ρ,x`, the implemented identities are

    Hres/(RT) = -T*aT + Z - 1
    Sres(T,rho)/R = -a - T*aT
    Sres(T,P)/R = -a - T*aT + log(Z)
    Gres(T,P)/(RT) = a + Z - 1 - log(Z)

The public reference entropy is consistent with the equal-density identity `Hres = Ares + T*Sres + RT*(Z-1)`. The additional equal-pressure entropy field implements A.48 explicitly.

The following changes are intentional.

- The named `pcsaft_PT` wrapper preserves the original optional `hressRT` calculation. The source differentiates dimensional Helmholtz energy along a constant-pressure path while holding the interaction matrix fixed. This differs from A.46. `hressRT_corrected` and the common `Hres_J_mol` use the reduced Helmholtz derivative at fixed density.
- The original P–density inversion constructs interactions using an undefined output temperature and divides a pressure derivative by temperature in its Newton update. The replacement solves the actual pressure residual and reevaluates temperature-dependent interactions.
- `cpcv_ssound` preserves the arithmetic-average mass used in the original Cp and speed calculation. `Cp_corrected` and `ssound_corrected` use the composition-weighted molar mass. The finite-difference step remains 10⁻³. The saved-array dependency on the first mixture size is removed.
- `alphaV` retains its 10⁻⁴ relative temperature step and constant-pressure density difference.
- The source interpolation helper accidentally stops at the last tabulated point. Both endpoints are accepted here. The standalone helper permits linear extrapolation and reports it. The solid heat-capacity wrapper rejects extrapolation.
- Physical inputs are validated consistently. The original upper-only normalization warnings are replaced by a unit-sum check with tolerance 10⁻¹⁰. Named wrappers permit `normized_xi_sum=false` for the source's unconstrained numerical differentiation use case. This option leaves the supplied positive-sum, nonnegative weights unchanged. Such evaluations are mathematical perturbations.
- The pressure coordinate is restricted to a packing fraction no greater than π/(3√2), following the physical limit stated in the paper.

## Root selection and failure behavior

An isotherm is partitioned at extrema of pressure. The implementation samples the pressure derivative, refines stationary points and checks sampled derivative extrema for narrow spinodal pairs. A safeguarded Newton and bisection calculation searches positive-stiffness intervals.

`"vapor"` selects the lowest-density admissible root and `"liquid"` the highest. If there is only one root both selections return it. `"stable"` selects the lowest homogeneous Gibbs energy among roots at the supplied composition. This is a homogeneous root comparison. It does not perform a multicomponent flash or global tangent-plane stability analysis.

The binary bubble routine solves both component fugacity equalities in log pressure and log vapor composition ratio. The initial estimate uses the same liquid EOS. Damping keeps iterates on admissible branches. Pure endpoints use a single saturation equality. A relative phase-density separation greater than 10⁻⁵ excludes the trivial equal-phase solution. Very near criticality this guard can prevent convergence. The implementation does not trace liquid–liquid equilibria.

The target maximum absolute log fugacity mismatch is 2 × 10⁻¹⁰. A failed bubble calculation returns `converged=false`, a reason and NaN physical outputs. A failed continuation retains completed points and identifies the failing composition. Invalid dimensions, unphysical inputs, unsupported data, singular linear systems and failed state inversions raise descriptive Julia exceptions. Direct pressure evaluation can return negative pressures in the unstable region. Native `pcsaft_rhoT` reports a failed log fugacity calculation when Z is nonpositive.

## Complete source capability inventory

| Source | Disposition |
|---|---|
| `read_database_pcsaft`, `extract_species_prop`, `compdata`, `compdataINTER`, `compprop` | Database loading, interaction checks and named records implemented. Original extraction sentinels retained. |
| Interaction construction in the three state drivers | Shared `interaction_parameters` implementation with the source linear temperature law. |
| `univ_cst` | Both complete 3 × 7 model-constant arrays exposed. |
| `P_pcsaft_rho`, `P_pcsaft_eta` | Direct EOS, Helmholtz energy, chemical potentials, density-unit conversions and packing fraction implemented. |
| `Zandmu_pcsaft_PT`, `Zandmu_pcsaft_Prho` | Density and temperature inversions exposed through named wrappers. |
| `pcsaft_PT`, `pcsaft_rhoT`, `pcsaft_Prho` | All three independent-variable pairs, fugacity coefficients and source optional energy outputs implemented. |
| `alphaV` | Constant-pressure volumetric expansion implemented. |
| `cp0_idealgas_joback` | All active species branches implemented independently of the EOS database. |
| `cp_solid` and `intext_linear` | Four complete experimental grids, interpolation, slopes, second derivative and conversion implemented. |
| `cpcv_ssound` | Ideal and residual contributions, Cp, Cv, compressibility, expansion and sound speed implemented. |
| `binary_N2CH4_demo`, `resol_sys2x2` | Single bubble point, continuation, two-column file output and determinant solver implemented. |
| `pcsaft_demo` | Both binary states and the supplemented ternary state and temperature inversion implemented. |
| `association_terms` | Unsupported. The supplied code is explicitly unfinished, disabled and stops before producing outputs. |
| `display_compil_numpres`, `concapath` | Julia numerical diagnostics and path concatenation implemented. |
| `alloc_error` | Julia allocation exceptions replace Fortran status checks. |
| `foul_helpers` | ANSI escape generation, string splitting, lowercase conversion, integer formatting and the three real formatting functions omitted as standalone APIs. |
| `foul_iif` | Integer, real and string conditional selection replaced by Julia conditionals. |
| `foul_timing` | `get_time`, `start_timer`, `stop_timer`, `reset_timer` and `get_timer_count` omitted. No scientific calculation depends on them. |
| `foul` | `write_formatted`, `start_section`, `end_section`, `set_formatting` and `clear_formatting` omitted. Examples use ordinary Julia output. |
| Makefile and documentation workflows | Julia project and example scripts replace compilation targets. The referenced Dockerfile, plotting notebook, experimental files and historical diagram outputs were absent from the assigned files. |

The separate FOUL library was credited to Philipp Emanuel Weidmann in the source and marked GPLv3. Its implementation has not been incorporated into the Julia package.

### Heat-capacity scope

The active ideal-gas helper uses a calibrated constant 16.8 J/(mol K) for N2. Its fitted lines use CH4 at 90.729 and 100 K, C2H6 at 90.36 and 100 K, and C3H8 at 89.49 and 200 K. The original program extrapolates those lines and permits unusual or negative values. The wrapper preserves that behavior and marks extrapolation. These fits should be interpreted in the original acoustic-calibration context.

The group-contribution expressions cover ethylphenol, octane, C4H10, benzene or C6H6, CH3CN and HCN. Their coefficients and signs follow the executable expressions. Commented methane oscillator and alternate methane and ethane Joback branches are inactive in the supplied implementation and remain inactive.

The solid tables contain 49 C4H10, 39 C6H6, 44 CH3CN and 49 HCN measurements. They are stored in their original calories per mole kelvin and converted with 4.184 J/cal. The original nonmonotonic data and measurements around transitions are preserved.

### Paper scope

Cordier et al. (2021), *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers*, supplies the ternary parameters, the Titan context and the expansion and residual-enthalpy definitions. Its reservoir integration, transport tensors, molecular dynamics, water-ice model and clathrate calculations are separate research applications without corresponding routines in the supplied module. They are outside this migration.

Gross and Sadowski's alternative substance fits, polymer extrapolations, parameter regressions and comparisons with other equations of state are reference material. The explicit API accepts their nonassociating parameters. The migration does not automatically populate the Titan database with paper tables, perform regressions or implement alternative equations of state.

## Verification status

The development review was reasoning-based. No compiler or evaluator was available before submission. The included tests have not been executed.

The review checked the segment-moment reduction against A.6 and A.26, the contact-function factorization against A.7, the dispersion derivative against A.28–A.31, the chemical-potential projection, density conversion, entropy reference convention, derivative constraints, interaction symmetry and caloric data counts.

`test/public_states.csv` transcribes the numerical inputs and expected outputs of all 20 supplied public states. These values are confined to tests. The tests also check pressure round trips, Helmholtz derivatives, Gibbs consistency, independent phase roots, binary fugacity equality, component-order invariance, database scope, temperature inversion, data endpoints and invalid inputs.

The frozen submission consists of the Julia project, the two manifests, the source modules, parameter files, examples and these unexecuted self-checks.