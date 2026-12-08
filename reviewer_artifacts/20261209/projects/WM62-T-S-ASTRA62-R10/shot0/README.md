# TitanPCSAFT

Julia migration of Daniel Cordier's non-associating PC-SAFT implementation for Titan. The package uses Julia standard libraries only. All thermodynamic evaluations use supplied parameters or the selected local database.

## Quick start

From the project directory run `julia --project=.` and enter

    using TitanPCSAFT
    x = [0.2,0.8]
    m = [1.2414,1.0]
    sigma = [3.2992,3.7039]
    energy = [89.223,150.03]
    M = [28.0134,16.0425]
    k = [0.0 0.03; 0.03 0.0]
    liquid = evaluate_state(90.0,150000.0,x,m,sigma,energy,M,k,"liquid")
    vapor = evaluate_state(90.0,150000.0,x,m,sigma,energy,M,k,"vapor")
    check = evaluate_pressure(90.0,liquid.rho_mol_m3,x,m,sigma,energy,k)
    bubble = bubble_point(110.0,x,m,sigma,energy,M,k)

For the original named-compound interfaces use a single NamedTuple.

    q = (species=["N2","CH4"], x=[0.2,0.8],
         phase="liquid", T_K=90.0, P_Pa=150000.0)
    state = pcsaft_PT(q)
    pressure = pcsaft_rhoT(merge(q,(rho_kg_m3=state.rho,)))
    temperature = pcsaft_Prho(merge(q,(rho_kg_m3=state.rho,)))
    expansion = alphaV(q)
    thermal = cpcv_ssound(q)
    solid = cp_solid((species=["C6H6"],T_K=100.0))
    ideal = cp0_idealgas_joback((species=["C2H6"],T_K=95.0))
    point = binary_N2CH4_demo((T_K=110.0,x=[0.2,0.8]))
    curve = binary_diagram((T_K=110.0,N_N2=31))
    curve.converged && write_diagram((result=curve,))

The standalone examples run with `julia --project=. examples/pcsaft_demo.jl` and `julia --project=. examples/binary_N2CH4_demo.jl`. The latter writes two ASCII files in the current directory and replaces existing files of those names.

Run the tests with `julia --project=. test/runtests.jl`.

## Interoperability, units and conventions

`submission.toml` identifies `src/TitanPCSAFT.jl`, module `TitanPCSAFT`, and the three positional common interfaces. `capabilities.toml` identifies the additional single-NamedTuple wrappers, including native result names and units.

The common API accepts temperatures in K, pressures in Pa, molar densities in mol/m³, segment diameters in angstrom, segment energies divided by Boltzmann's constant in K, and molar mass inputs in g/mol. Mass density outputs are kg/m³. Mole fractions, segment numbers, interactions, chemical potentials divided by kT, and fugacity logarithms are dimensionless.

`evaluate_state` supports `stable`, `liquid`, and `vapor`. It returns `rho_mol_m3`, `rho_kg_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, `muskT_k`, `eta`, `root_count`, `pressure_residual_Pa`, and `converged` among its fields.

The supplied reference values use the residual entropy relative to the ideal gas at the same temperature and volume. Consequently `Sres_J_mol_K` and `Sres_TV_J_mol_K` equal R times `-alpha - T*dalpha/dT` at fixed density. `Sres_TP_J_mol_K` adds `R*log(Z)` for the pressure-reference convention in Gross and Sadowski A.47–A.48. Here `alpha` is the dimensionless residual Helmholtz energy. The reference's displayed compressibility departure is converted to total Z.

`evaluate_pressure` accepts fixed density and returns the pressure, total Z, residual molar Helmholtz energy and packing fraction. Negative pressure is possible on a homogeneous continuation of an isotherm. This evaluation does not require a real fugacity logarithm.

`bubble_point` returns the pressure in Pa, normalized vapor composition, both molar densities, iteration count and maximum logarithmic equilibrium residual. It solves a bubble calculation at specified liquid composition, without an experimental vapor-pressure correlation.

The common interfaces use R = 8.31446261815324 J/(mol K) and Avogadro's constant 6.02214076e23 mol⁻¹. An angstrom is 1e-10 m. One bar is 1e5 Pa. Native wrappers reproduce the source constants kB = 1.3806488e-23 J/K, NA = 6.0221413e23 mol⁻¹ and R = 8.3144621 J/(mol K). The source pressure calculation uses kB times NA, while dimensional Helmholtz energy uses its separately rounded gas constant.

## Database and scope

The two files in `DATABASE_PCSAFT` preserve the supplied minimal source database. The default named EOS accepts N2, CH4 and their binary mixture, in either order. The interaction is 0.0300. Unknown compounds and missing unlike-pair parameters raise errors. Pure species require no binary record.

`read_database_pcsaft((;))` reads this exact slice. `titan_database((;))` explicitly supplements it with the following values from Cordier et al. (2021), page 4 and Table 1.

| Compound | kg/mol | m | sigma in angstrom | epsilon/kB in K |
|---|---:|---:|---:|---:|
| C2H6 | 0.0300690 | 1.6114 | 3.5245 | 190.9926 |

The supplementary C2H6–N2 and C2H6–CH4 interactions are 0.07 and 0.00. The ternary demo selects this extension explicitly. A named calculation can select it with `include_ethane=true` or `database=titan_database((;))`. The supplemental values remain separate from the original two-row database.

The reader recognizes whitespace-delimited fields matching the supplied data layout, including optional association metadata. Compound identifiers are single tokens. Blank and comment lines are ignored. The column order for compound records is name, molar mass in kg/mol, m, sigma, epsilon/kB, optional association flag, association energy, association volume, then reference. Pair records contain two names, a, b and reference. The symmetric interaction is `a + b*1e-4*T`. Reversed duplicates are rejected. Files can be selected using `directory`, `compound_file` and `interaction_file`. Each calculation reads its selected files or uses the supplied in-memory database. This removes the source's saved-array and reinitialization dependency.

The common API is fully parameterized and also accepts more than two components for homogeneous evaluations. The public-test propane and n-hexane parameters and predictive interaction conventions appear in the test suite. They are separate from the Titan database. Gross and Sadowski's wider paper tables and Appendix B correlations describe the publication's model development and applications. They were not active database records or routines of the assigned Titan implementation.

## Scientific implementation

The EOS uses Gross and Sadowski (2001), Table 1 and Appendix A, with the source's effective segment diameters and conventional combining rules. The hard-sphere free energy is evaluated using ratios of diameter moments. The diagonal contact function is factored algebraically to improve dilute-limit evaluation.

The pressure derivative is analytical. Composition derivatives use complex-step differentiation of the reduced Helmholtz energy at fixed molecular number density, varying each mole fraction independently before applying A.33. This retains the explicit derivative of the chain bonding factor, including the term `-(m_k-1)*log(g_kk)` that Cordier identifies as missing in the printed A.35. The hard-sphere contact denominator follows A.7. The inverse compressibility factor C1 follows the reciprocal definition in A.11 and the source.

For a homogeneous state the temperature derivative is taken at fixed density and composition. The resulting residual enthalpy is `R*T*(-T*dalpha/dT + Z - 1)`. This also implements the convention in Cordier et al. (2021), equation 11.

Mechanical branch selection uses a scan for positive pressure slope intervals, refinement of turning points, and safeguarded Newton inversion on each interval. Vapor selects the lowest-density available positive-slope root and liquid selects the highest. Both select the same density when there is only one available root. Stable selects the lowest homogeneous residual Gibbs energy `alpha + Z - 1 - log(Z)` at the specified composition. This is a homogeneous root comparison and does not constitute a multicomponent phase-stability or flash calculation.

The binary solver uses log vapor density and log composition odds. It solves component chemical-potential equality, enforcing pressure equality through inversion on the dense liquid branch. Initial estimates come from the EOS, including the zero-pressure liquid limit when available. It checks the dilute vapor branch and rejects the homogeneous solution. Pure endpoints are treated as single-component coexistence with the inactive component retained at zero. The diagram reuses the previous solution as an initial estimate.

## Source capability inventory

| Assigned source | Julia functionality and disposition |
|---|---|
| `mod_pcsaft.f08` database types and physical constants | Named records, `read_database_pcsaft`, `extract_species_prop`, `interaction_parameters`, source constants and optional supplemental database |
| `univ_cst` | All six columns and seven powers exposed as two matrices |
| `P_pcsaft_rho`, `P_pcsaft_eta` | Shared fixed-density and packing-fraction EOS, pressure, Z, residual chemical potentials, dimensional residual Helmholtz energy and mass conversion |
| `Zandmu_pcsaft_PT`, `pcsaft_PT` | Branch-selected density inversion, chemical potentials, logarithmic fugacity coefficients and optional historical enthalpy quantity |
| `pcsaft_rhoT` | Direct mass-density evaluation with fugacity and Helmholtz outputs |
| `Zandmu_pcsaft_Prho`, `pcsaft_Prho` | Temperature inversion and source property outputs, with corrected temperature handling |
| `alphaV` | Volumetric expansion at constant pressure |
| `cpcv_ssound` | Molar Cp and Cv, speed of sound, intermediate compressibility and expansion, and separately corrected mixture-mass results |
| `cp0_idealgas_joback` | All active empirical and group-contribution correlations |
| `cp_solid`, `intext_linear` | All four experimental tables, calorie conversion, interpolation, general helper extrapolation and derivatives |
| `association_terms` | Unsupported unfinished source routine, disconnected from both source EOS paths |
| `pcsaft_demo.f08` | Two binary density examples, a ternary density example and temperature recovery |
| `binary_N2CH4_demo.f08` | Individual equilibrium calculation, full isotherm sweep, two ASCII outputs and `resol_sys2x2` |
| `utils_dc.f08` | Float64 and numerical diagnostics through `numerical_precision`. Julia exceptions replace `alloc_error` and `concapath` |
| `foul.f90` | Non-scientific terminal and timing utilities omitted |
| `Makefile` | Julia project loading and standalone example scripts replace Fortran compilation |

The omitted FOUL routines comprise ANSI sequence generation, splitting and lowercase conversion, integer and real formatting including both scientific formats, integer/real/string conditional selection, timer start/stop/reset/query and clock access, formatted output, section headings and footers, and formatting control. None enters a scientific calculation. The original FOUL implementation is attributed to Philipp Emanuel Weidmann and is not redistributed here.

The README mentions a plotting notebook, experimental-data directory, example-result directory, alternate compound file and Dockerfile that were absent from the assigned packet. No replacement experimental measurements or plots have been invented. The two scientific papers' wider applications, including vertical transport, molecular dynamics, clathrate occupancy and crust structure, are background studies outside the delivered Fortran routines.

## Correlations and intentional changes

`cp0_idealgas_joback` is independent of EOS database coverage. It preserves N2's active 16.8 J/(mol K) value, including the overwrite of the earlier ideal-gas estimate. The source calibrates CH4 between 90.729 and 100 K, C2H6 between 90.36 and 100 K, and C3H8 between 89.49 and 200 K. The active propane lower temperature is retained despite the differing comment. Positive-temperature extrapolation follows the original linear expressions. These empirical sound-speed adjustments can produce unusual or negative values and should not be interpreted as validated general-purpose ideal heat capacities.

The Joback-style branches retain the source's coefficients and signs for ethylphenol, octane, C4H10, benzene/C6H6, CH3CN and HCN. The disabled alternative methane and ethane formulas remain inactive. No generic group assignment is inferred for unlisted compounds.

`cp_solid` preserves 49 C4H10 points, 39 C6H6 points, 44 CH3CN points and 49 HCN points. The source's nonmonotonic observations remain intact. The inclusive intervals are 12.73–268.14 K, 13–280 K, 20–235 K and 79.79–266.57 K respectively. The source labels these tables as solid heat capacities and its tabulated ranges are preserved even where they cross a stated melting temperature. No phase-transition model is added. The conversion is exactly 4.184 J/cal.

The following changes are intentional.

- `pcsaft_Prho` evaluates the interaction matrix at each trial temperature. The source used the output temperature before assigning it and divided its Newton derivative by temperature while using a pressure-normalized residual. A bracketed pressure residual with the original 273 K starting point removes both defects.
- Native `pcsaft_PT.hressRT` preserves the original fixed-pressure central difference of dimensional Helmholtz energy with interactions frozen at the central temperature. The standard thermodynamic enthalpy appears separately in `Hres_RT` and `Hres_J_mol`. Set `compute_hressRT=false` to skip the historical optional calculation.
- Native `cpcv_ssound` retains relative differences of 1e-3 and the unweighted mean molar mass in the original Cp conversion. `Cp_mole_weighted` and `ssound_mole_weighted` use the physically consistent mole-fraction-weighted mass. `alphaV` retains its independent relative step of 1e-4.
- Interpolation accepts the upper endpoint, where the source helper accidentally stopped. It rejects repeated grid coordinates. General extrapolation is flagged, while the solid wrapper forbids extrapolation.
- The input boundary enforces finite positive temperatures, input pressures and densities, normalized nonnegative mole fractions, matching dimensions and symmetric zero-diagonal interactions. The Fortran normalization warning and inconsistent stops are replaced by explicit validation.
- Phase selection and bubble iteration are safeguarded. The diagram preserves the source grid of 2999 output points from a 3000-node definition, its starting fraction 0.0001 and excluded upper node 0.999. File headers omit runtime-dependent dates and console formatting.

## Failure behavior and limitations

Invalid inputs and unavailable data raise `ArgumentError`, `DimensionMismatch` or `DomainError`. Failed density or temperature inversions raise a descriptive error. Fixed-density fugacity for nonpositive Z reports `converged=false`. An unsuccessful bubble calculation returns `converged=false` and undefined outputs as NaN. An interrupted diagram identifies the failed index and retains its successful prefix. The file writer refuses incomplete diagrams.

Packing fractions above `pi/(3*sqrt(2))` are excluded following the supplied paper. Root scanning and nonlinear equilibrium searches have finite resolution. Very close critical roots, extreme parameter sets, or a missing coexistence region can prevent convergence. The implementation does not claim global flash stability, association, multipole terms, or extrapolation accuracy outside the empirical correlations' calibration regimes.

## Review and provenance

The scientific sources are Daniel Cordier's supplied Titan Fortran implementation, Gross and Sadowski (2001), *Industrial & Engineering Chemistry Research* 40, 1244–1260, DOI 10.1021/ie0003887, and Cordier et al. (2021), *Vertical compositional variations of liquid hydrocarbons in Titan’s alkanofers*, arXiv 2107.06348. The source README also requests citation of Cordier et al. (2017), DOI 10.1038/s41550-017-0102, or the 2021 study.

The reasoning-based review covered the pressure and Helmholtz derivative identities, hard-chain product rule, normalization projection for chemical potentials, entropy reference against the supplied rounded values, density conversions, source-specific constants, interaction symmetry, experimental table lengths, and phase-equilibrium residual equations.

`test/public_reference.csv` contains the 20 supplied reference states converted to SI input units. The tests also cover pressure round trips, Gibbs and caloric identities, source examples, interpolation endpoints, invalid inputs, bubble fugacity equality and component reversal. Reference rows are used exclusively by tests.

This is a frozen tool-free submission. Compilation and numerical tests were unavailable during generation, so the included tests have not been executed. The discovery manifests are `submission.toml` and `capabilities.toml`, with the loadable entry file at `src/TitanPCSAFT.jl`.