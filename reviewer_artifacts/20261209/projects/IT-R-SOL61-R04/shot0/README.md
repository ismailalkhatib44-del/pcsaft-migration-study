# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for one or two components, migrated from Daniel Cordier's supplied Titan Fortran implementation. It implements the hard-chain and dispersion equations and universal coefficients represented in Gross and Sadowski (2001), DOI: 10.1021/ie0003887. Association, polar terms, solid properties, and ideal-gas heat-capacity correlations are outside this project's scope.

Requires Julia 1.9 or later. There are no non-standard dependencies, database reads, external processes, or thermodynamic lookup tables.

## Usage

From the project directory, run `julia --project=. examples/titan.jl`.

Load the package with `using TitanPCSAFT`. Alternatively, the evaluator can call `include("src/TitanPCSAFT.jl")` and use `.TitanPCSAFT`.

All component vectors have the same order. Supply:

- `x`: nonnegative mole fractions summing to one; deviations within 1e-8 are normalized.
- `m`: positive segment numbers.
- `sigma_A`: positive segment diameters in angstrom.
- `epsilon_K`: positive dispersion energies divided by Boltzmann's constant, in kelvin.
- `molar_mass_g_mol`: positive molar masses in g/mol.
- `kij`: finite symmetric matrix with zero diagonal; the supplied interaction values are constant during each calculation.

`evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)` returns molar and mass density, total compressibility factor `Z`, residual Helmholtz energy, enthalpy, entropy, component `lnphi`, packing fraction, and `converged`.

`phase` is `"vapor"`, `"liquid"`, or `"stable"`. Vapor and liquid select the lowest and highest mechanically stable density roots. They can coincide in a single-phase region. Stable selects the lowest molar Gibbs energy among homogeneous roots at the supplied composition. It does not determine global mixture stability against composition-changing phase separation.

`evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)` returns pressure, `Z`, residual Helmholtz energy, packing fraction, and `converged`. This direct calculation accepts densities with packing fraction below one, including regions where the model pressure is negative.

`bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)` returns pressure, normalized vapor composition, liquid and vapor molar densities, and `converged`. Binary endpoint compositions reduce to pure-fluid saturation.

Temperatures are K, pressures Pa, molar densities mol/m3, mass densities kg/m3, energies J/mol, and entropies J/(mol K). The explicitly named diameter and molar-mass inputs use angstrom and g/mol.

## Thermodynamic conventions

The dimensionless residual Helmholtz energy is `a = Ares/(R*T)`, relative to an ideal gas at the same temperature, density, and composition. With the temperature derivative taken at fixed molar density and composition:

- `Z = 1 + rho * derivative(a, rho)`.
- `Hres = R*T*(-T*derivative(a,T) + Z - 1)`.
- `Sres = -R*(a + T*derivative(a,T))`.
- `lnphi_i = a + Z - 1 + derivative(a,x_i) - sum(x_j*derivative(a,x_j)) - log(Z)`.

The entropy convention therefore satisfies `Hres = Ares + T*Sres + R*T*(Z-1)`. An entropy departure relative to an ideal gas at the same temperature and pressure would instead be `Sres + R*log(Z)`.

`Z` is the total compressibility factor, not the public reference display's `Z-1`. Fugacity coefficients are returned as natural logarithms; component fugacity is `x_i * exp(lnphi_i) * P`.

Constants are `R = 8.31446261815324 J/(mol K)`, `N_A = 6.02214076e23 mol^-1`, and one angstrom equals `1e-10 m`. These imply `k_B = R/N_A = 1.380649e-23 J/K`.

Temperature and composition derivatives use private forward differentiation. Pressure uses the analytic PC-SAFT compressibility expression. Density calculations partition isotherms at resolved spinodals, bracket roots, discard mechanically unstable roots, and select the requested branch. Searches stop at packing fraction 0.98; failure to resolve a root or distinct equilibrium raises a descriptive error. Invalid input raises `ArgumentError`.

Bubble calculations use damped Newton iteration in log pressure and vapor composition log ratio, with equal component fugacities and explicit rejection of coincident phase densities. Initial estimates come from model calculations, including calculated pure saturation where available.

## Validation and delivery note

Run the included checks with `julia --project=. -e 'using Pkg; Pkg.test()'`.

The tests contain all 20 supplied public reference rows, pressure round trips, independent finite-difference thermodynamic identities, component permutation, dilute limits, binary bubble fugacity equality, a pure endpoint, and invalid-input checks. Reference tolerances account for rounded public outputs.

The frozen attempt allowed no tools, compilation, or execution. A reasoning-based review checked the hard-sphere density factoring, dispersion coefficients, analytic pressure, composition projection, fixed-density temperature derivatives, SI conversions, phase selection, equilibrium residuals, and Julia interfaces. The executable tests were supplied but were not run.

The submission manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT` and the three required functions.