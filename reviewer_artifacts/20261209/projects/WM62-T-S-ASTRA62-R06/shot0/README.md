# TitanPCSAFT

A self-contained Julia migration of Daniel Cordier's PC-SAFT Titan implementation. The project uses Float64 and Julia standard-library facilities. It requires no external thermodynamic solver, compiler, network connection or package installation.

The interoperability manifest is `submission.toml`. The module entry file is `src/TitanPCSAFT.jl`. The source capability inventory and callable native interfaces are specified in `capabilities.toml`.

## Running the project

Start Julia in this directory with `julia --project=.` and enter the following expressions.

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    liquid = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")
    vapor = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "vapor")
    pressure = evaluate_pressure(90.0, liquid.rho_mol_m3, x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

The named interface accepts a single NamedTuple.

    q = (species=["N2","CH4"], x=[0.2,0.8], phase="liquid",
         T_K=90.0, P_Pa=150000.0)
    a = pcsaft_PT(q)
    b = pcsaft_rhoT(merge(q,(rho_kg_m3=a.rho,)))
    c = pcsaft_Prho(merge(q,(rho_kg_m3=a.rho,)))
    expansion = alphaV(q)
    heat = cpcv_ssound(q)
    solid = cp_solid((species=["HCN"],T_K=150.0))
    ideal = cp0_idealgas_joback((species=["C2H6"],T_K=100.0))
    point = binary_bubble(merge(q,(T_K=110.0,)))

Run the example scripts with `julia --project=. examples/pcsaft_demo.jl` and `julia --project=. examples/binary_N2CH4_demo.jl`. The second script writes `binary_diag_N2CH4_L.dat` and `binary_diag_N2CH4_V.dat` in the current directory. The library functions do not write files by default.

Run the self-tests with `julia --project=. test/runtests.jl`.

## Common interfaces

All common inputs are explicit parameters. Component order must agree throughout. The implementation accepts general positive segment numbers, segment diameters, energy parameters and molar masses. The EOS kernel also works for multicomponent mixtures.

| Input | Unit or convention |
|---|---|
| T_K | K |
| P_Pa | Pa |
| rho_mol_m3 | mol/m³ |
| x, x_liquid | mole fractions summing to one |
| m | segments per molecule |
| sigma_A | Å |
| epsilon_K | ε/k in K |
| molar_mass_g_mol | g/mol |
| kij | dimensionless symmetric matrix with zero diagonal |

`evaluate_state` returns molar and mass densities, Z, residual Helmholtz energy, enthalpy, entropy, Gibbs energy, component fugacity coefficients and their natural logarithms. Energies are J/mol and entropy is J/(mol K). `muskT_k` is the residual chemical potential divided by kT. Z includes the ideal-gas contribution.

`evaluate_pressure` returns pressure, Z, residual Helmholtz energy and packing fraction. It permits evaluation of negative-pressure and mechanically unstable portions of the mathematical isotherm. The stability and close-packing flags identify these conditions.

`bubble_point` returns pressure, normalized vapor composition and both molar densities. It also returns mass densities, the two log fugacity coefficient vectors, the maximum log-fugacity residual and iteration count.

Every successful result contains `converged=true`. Invalid dimensions, names, states, nonpositive independent variables, invalid composition or parameter values throw `ArgumentError`. Numerical failures return `converged=false` and a message. Check convergence before accessing numerical fields. A failed continuation returns the completed points and identifies the failure location.

## EOS conventions

The common interfaces use R = 8.31446261815324 J/(mol K), the SI Avogadro constant 6.02214076 × 10²³ mol⁻¹ and 1 Å = 10⁻¹⁰ m. Conversion from molar density to molecular number density in Å⁻³ multiplies by the Avogadro constant and 10⁻³⁰.

The native named interfaces preserve the independently rounded source constants kB = 1.3806488 × 10⁻²³ J/K, Navo = 6.0221413 × 10²³ mol⁻¹ and R_gas = 8.3144621 J/(mol K). Their pressure calculation uses kB times Navo. Their energy calculation uses R_gas. Small differences between common and native results are expected.

The model follows Gross and Sadowski (2001), Appendix A and Table 1, with the hard-chain derivative used in Cordier's source. It retains the squared denominator of Appendix A.7, the inverse compressibility term, the Lorentz–Berthelot combining rules and the explicit derivative of the chain bonding weight omitted from printed A.35.

The reduced residual Helmholtz energy is denoted by a. The formulas used for the common caloric results are

    Ares = RT a
    Hres = RT [ -T (∂a/∂T)ρ,x + Z - 1 ]
    Sres_VT = R [ -T (∂a/∂T)ρ,x - a ]
    Sres_PT = Sres_VT + R ln Z
    Gres = RT [ a + Z - 1 - ln Z ]

`Sres_J_mol_K` and `Sres_VT_J_mol_K` use the equal-density convention inferred from the supplied EgiChem reference rows. For example, the displayed PUB-04 values satisfy Sres ≈ (Hres − Ares)/T − R(Z − 1). `Sres_PT_J_mol_K` provides the equal-pressure reference of Appendix A.48. Gibbs energy uses the equal-pressure convention.

Temperature and independent-composition derivatives are obtained by complex-step differentiation of the reduced energy. The temperature derivative keeps the specified interaction matrix fixed. The core pressure uses the analytical density derivative. No numerical differentiation of a normalization operation is involved.

## Root selection and equilibrium

The pressure solver searches the packing-fraction interval from zero to π/(3√2) for changes in the sign of the isothermal pressure derivative. It refines turning points and inverts each increasing interval using safeguarded Newton steps and bisection.

`vapor` selects the lowest mechanically stable density. `liquid` selects the highest. A single root is returned for both phase requests when only one is found. `stable` minimizes homogeneous residual Gibbs energy across the available roots at the specified composition. It does not perform a multicomponent phase-split stability analysis.

The direct density kernel accepts 0 < η < 1 to preserve access to the mathematical EOS. Results above the close-packing bound are flagged. The PT solver limits its search to the physical packing range.

The binary bubble solver enforces equal component fugacities and equal pressure. Its unknowns are logarithmic vapor partial molar densities. This keeps trial vapor compositions normalized and positive. Dense liquid pressure inversion, centered numerical Jacobians and damped Newton steps replace the original unconstrained pressure/composition iteration. The initial estimates come from the EOS itself. The solver checks that the vapor lies on the dilute branch and that distinct phase densities remain. Pure endpoints use the one active component.

The finite spinodal search grid can miss extremely narrow near-critical intervals. The bubble solver rejects nearly coincident densities and may fail near critical points, for systems with multiple competing equilibria or when a distinct equilibrium is unavailable. It reports failure explicitly. It does not solve liquid-liquid equilibrium or general flash calculations.

## Data and scope

`DATABASE_PCSAFT` retains both supplied database files. The raw source database contains only N2, CH4 and their interaction of 0.0300. `read_database_pcsaft((;))` returns precisely this two-species slice.

The source ternary example also needs ethane. Its parameters and both missing interactions are available in the supplied Cordier et al. (2021) paper, page 4 and Table 1. They are stored in separate supplement files.

| Species | kg/mol | m | σ (Å) | ε/k (K) |
|---|---:|---:|---:|---:|
| N2 | 0.0280134 | 1.2414 | 3.2992 | 89.2230 |
| CH4 | 0.0160425 | 1.0000 | 3.7039 | 150.0300 |
| C2H6 | 0.0300690 | 1.6114 | 3.5245 | 190.9926 |

The paper interactions are 0.07 for C2H6–N2 and 0.00 for C2H6–CH4. Named calculations enable this supplement by default for the bundled database. Pass `include_paper=false` for strict source-file coverage. Pass `include_paper=true` to the database reader to inspect all three species. This supplement preserves the Titan parameterization and avoids substituting the different nitrogen and ethane fits from Gross and Sadowski's Table 2.

The two public protocol parameter files and a combined version of all 20 given input/reference rows live under `test`. They are used exclusively for validation. The common EOS never looks up state results or compound names.

A custom `database_dir` can be included in a native query. It must contain the two source filenames. The component format is whitespace-separated name, mass in kg/mol, m, sigma in Å, epsilon/k in K, optional association flag, energy, volume and reference text. Interaction rows contain two names, a, b and reference text. Blank lines and lines beginning with `#` are ignored. Names are case-sensitive after trimming whitespace. Supply a complete interaction set for every mixture. Missing pairs and duplicate pairs in either order are errors.

For custom directories the paper supplement defaults to disabled. The native low-level routines also accept an explicit `k_ij` matrix. Otherwise the source rule is

    k_ij(T) = a_ij + b_ij × 10⁻⁴ T

The reader preserves association metadata. Associating EOS calculations are unsupported.

## Scientific capability inventory

| Source routine or program | Julia behavior |
|---|---|
| read_database_pcsaft | Reads parameters and interactions, checks duplicates and retains references |
| extract_species_prop | Retrieves ordered properties and original undefined-value sentinels |
| univ_cst | Returns copies of both 3 × 7 universal coefficient tables |
| P_pcsaft_rho | Fixed mass-density pressure, Z, residual chemical potentials and molar Helmholtz energy |
| P_pcsaft_eta | Reduced-density form with conversion back to mass density |
| Zandmu_pcsaft_PT | Phase-selected density inversion and native thermodynamic outputs |
| pcsaft_PT | Density, residual chemical potentials, log fugacity coefficients and optional source enthalpy calculation |
| Zandmu_pcsaft_Prho, pcsaft_Prho | Temperature inversion at specified pressure and mass density |
| pcsaft_rhoT | Pressure and fugacity evaluation at specified mass density and temperature |
| alphaV | Centered fixed-pressure expansion coefficient |
| cpcv_ssound | Molar Cp, Cv, mass density and acoustic velocity |
| cp0_idealgas_joback | All active empirical fits and Joback group calculations |
| cp_solid | Four experimental heat-capacity tables with 181 total samples |
| intext_linear | Linear interpolation, extrapolation and derivatives |
| resol_sys2x2 | Determinant-based two-equation solution |
| pcsaft_demo | Two binary phase examples, ternary liquid and inverse-temperature check |
| binary_N2CH4_demo | Isothermal equilibrium continuation and optional two-file ASCII output |
| association_terms | Unsupported unfinished source calculation |

The named wrappers accept exactly one NamedTuple and ignore unrelated fields. Source diagnostic arguments `sub`, `path` and `ncall` are unnecessary. Named EOS calls default to liquid when phase is absent. The source `L` and `V` codes are also accepted.

`binary_N2CH4_demo((;))` reproduces the default 110 K grid, with 3000 nominal grid points and the original loop's 2999 emitted points. The initial composition is 0.0001 and the nominal final endpoint is 0.999. Other isotherms and custom grids are available, for example `binary_N2CH4_demo((T_K=115.0,x_grid=[0.05,0.2,0.5,0.8],))`. Files contain the N2 mole fraction and pressure in bar. Console decoration, computation dates and exact Fortran formatting are omitted.

## Heat-capacity correlations

`cp0_idealgas_joback` retains the actual active source formulas, including their calibrated and potentially nonphysical values.

| Name | Source prescription |
|---|---|
| N2 | Constant 16.8 J/(mol K), calibrated in the source against acoustic data at 77 K |
| CH4 | Straight line through 43.5 at 90.729 K and 44.0 at 100 K |
| C2H6 | Straight line through 2.6 at 90.36 K and 4.60 at 100 K |
| C3H8 | Straight line through −8.467 at 89.49 K and 20.542187 at 200 K |
| ethylphenol, octane, C4H10, benzene, C6H6, CH3CN, HCN | Source group counts and cubic Joback expressions |

The active linear correlations are evaluated outside their anchor intervals as in the source. Such evaluations are extrapolations. The source supplies no general validity intervals for the Joback polynomials. The inactive alternative methane and ethane formulas in comments were excluded. No replacement ideal-gas correlations or coefficient sign changes were introduced.

`cp_solid` retains the original cal/(mol K) measurements and converts using 4.184 J/cal. It uses linear interpolation only within the following inclusive limits.

| Compound | Points | Range (K) |
|---|---:|---:|
| C4H10 | 49 | 12.73–268.14 |
| C6H6 | 39 | 13–280 |
| CH3CN | 44 | 20–235 |
| HCN | 49 | 79.79–266.57 |

The source identifies Oliver et al. (1948) for benzene, Putnam et al. (1965) for acetonitrile and Giauque and Ruehrwein for HCN. Values around transitions and above the melting temperatures mentioned in the source are retained. The API does not infer a solid-phase stability boundary from those entries.

## Corrections and compatibility decisions

* The Prho source computes interactions with an uninitialized output temperature and divides its pressure derivative by temperature while iterating a pressure-normalized residual. The migration updates interactions at every trial temperature and solves the unscaled pressure equation. It starts at 273 K and uses bracketing if Newton fails.
* `pcsaft_PT.hressRT` preserves the original centered derivative of dimensional molar Helmholtz energy along a constant-pressure path, with the interaction matrix frozen. This differs from Appendix A.46. The additional `hres_RT` and the common interface use the reduced energy derivative at fixed density.
* `cpcv_ssound` preserves the 0.001 relative difference step and the arithmetic mean of species molar masses used by the source in Cp. Its extra `Cp_mole_weighted` and `ssound_mole_weighted` fields use the composition-weighted mean. The local mass vector is rebuilt for every mixture to remove the source's persistent allocation-size problem.
* `alphaV` retains the source relative step of 0.0001 and recomputes interactions at both perturbed temperatures.
* The interpolation routine accepts the last tabulated temperature. The Fortran check inadvertently rejected it. Duplicate grid points are rejected to prevent division by zero.
* Composition validation is two-sided and checks nonnegativity. The source inconsistently warned or stopped only for some sums above one. Inputs within 10⁻⁸ of unity are normalized for roundoff.
* Root and equilibrium iterations are safeguarded. Failure returns a status instead of terminating the Julia process. Named PT queries reload their parameter data on each call, making the original `re_initialize` switch redundant.
* The source's unfinished association routine stops before producing its outputs and is disconnected from the EOS. No association model was invented.
* The Fortran Makefile, compiler-specific diagnostics, allocation-error routines, path concatenation helpers and FOUL console formatting, conversion, conditional-selection and timing library are omitted. Julia provides the corresponding runtime and output facilities. The supplied FOUL library is credited to Philipp Emanuel Weidmann, 2010–2011.
* The experimental plotting notebook, external measurement directory, example diagram files and Dockerfile mentioned in the upstream README were absent from the supplied packet. They have not been reconstructed. The source's references to applications such as alkanofer diffusion, crustal heat transport, clathrates, molecular dynamics, parameter regression and polymer equilibria describe research applications or paper results. They were not executable capabilities of the supplied Titan module.

## Provenance and self-review

The scientific sources are Daniel Cordier's supplied Fortran 2008 implementation and demonstrations, Gross and Sadowski (2001), *Industrial & Engineering Chemistry Research* 40, 1244–1260, DOI 10.1021/ie0003887, and Cordier et al. (2021), *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers*, supplied manuscript arXiv 2107.06348. The upstream documentation requests citation of Cordier et al. (2021) or Cordier et al. (2017), DOI 10.1038/s41550-017-0102.

The reasoning-based review covered the density conversion, hard-sphere moment reduction, contact-function factorization, pressure derivative, composition derivative at fixed number density, temperature derivative, entropy reference conventions, fugacity equality, phase-root selection, temperature inversion and the source heat-capacity tables.

`test/runtests.jl` contains the public-state comparisons, independent finite-difference pressure checks, thermodynamic identities, native round trips, correlation and interpolation checks, invalid-input tests and binary equilibrium residual checks. The public reference rows were supplied as rounded EgiChem captures dated 2026-08-21. Their displayed compressibility field represents Z − 1.

This is a frozen, tool-free submission. Compilation and numerical execution were unavailable during generation. The included tests have not been run, and their successful execution is unverified.