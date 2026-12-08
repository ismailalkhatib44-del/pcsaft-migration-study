# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components. Runtime calculations use Julia Base only. Tests use the standard-library `Test` module. No network access, external executable, parameter database, or thermodynamic package is required.

The interoperability manifest is `submission.toml`. Its entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

## Loading and use

From the project directory, run `julia --project=.` and enter:

    using TitanPCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        298.15, 2.0e6, x, m, sigma, epsilon, masses, kij, "stable")

    pressure = evaluate_pressure(
        298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij)

    bubble = bubble_point(
        110.0, x, m, sigma, epsilon, masses, kij)

The manifest entry also supports direct inclusion:

    include("src/TitanPCSAFT.jl")
    using .TitanPCSAFT

Run the standalone example with `julia --project=. examples/demo.jl`.

## Inputs

All component vectors share the same order. Homogeneous calculations accept one or two components; bubble calculations accept two components, including pure-composition endpoints.

- `T_K`: positive temperature in K.
- `P_Pa`: positive pressure in Pa.
- `rho_mol_m3`: nonnegative molar density in mol/m3.
- `x` or `x_liquid`: nonnegative mole fractions summing to one.
- `m`: positive, possibly noninteger segment numbers; values below one are permitted.
- `sigma_A`: positive segment diameters in angstrom.
- `epsilon_K`: positive segment energies divided by Boltzmann's constant, in K.
- `molar_mass_g_mol`: positive molar masses in g/mol, as required by the frozen interface.
- `kij`: finite symmetric matrix with zero diagonal.
- `phase`: `"stable"`, `"vapor"`, or `"liquid"`.

The supplied `kij` is held constant during temperature differentiation. No compound names or public case identifiers enter EOS calculations. Small composition normalization roundoff, at most 1e-10 in the sum, is removed at the public boundary. Internal composition derivatives are unconstrained.

## Outputs and conventions

All interfaces return named tuples.

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, `eta`, and `converged`. It supports the exact zero-density limit. A fixed-density calculation can return negative pressure in a tensile or unstable part of the EOS; this does not constitute a positive-pressure phase solution.

`evaluate_state` returns:

- `rho_mol_m3`, `rho_mass_kg_m3`, and total compressibility factor `Z`.
- `Ares_J_mol`, `Hres_J_mol`, and `Sres_J_mol_K`.
- `lnphi`, in component order, and `mu_res_over_RT`.
- `Sres_TP_J_mol_K` and `Gres_J_mol`.
- `eta`, `P_calculated_Pa`, `pressure_residual_Pa`, requested `phase`, `homogeneous_root_count`, and `converged`.

Let `a = Ares/(R*T)` and let `a_T` denote its temperature derivative at fixed molar density and composition. The implementation uses:

    Hres/(R*T) = -T*a_T + Z - 1
    Sres(T,rho)/R = -a - T*a_T
    Sres(T,P)/R = -a - T*a_T + log(Z)
    Gres(T,P)/(R*T) = a + Z - 1 - log(Z)

The required `Sres_J_mol_K` field uses the same-temperature, same-density ideal-gas reference. This convention is supported by the supplied public numerical rows. The additional `Sres_TP_J_mol_K` field uses the same-temperature, same-pressure reference of Gross and Sadowski Eq. A.48.

The public reference field described as a compressibility factor displays `Z-1`; this package returns `Z`.

Residual chemical potentials follow Eq. A.33, using composition derivatives at fixed molecular number density. Log fugacity coefficients subtract `log(Z)` from those residual chemical potentials.

`bubble_point` returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, `log_fugacity_residual` on success, and `converged`. Both densities are molar densities. Molar masses are validated but do not influence molar EOS or phase-equilibrium results.

## Solvers and failure behavior

Density inversion searches below the close-packing bound `pi/(3*sqrt(2))`. Pressure extrema partition mechanically stable branches. Logarithmic and linear sampling are supplemented by local slope-extremum refinement, and bracketed Newton iterations solve the pressure equation.

`"vapor"` selects the lowest-density mechanically stable root and `"liquid"` the highest. They return the same root when only one is found. `"stable"` chooses minimum Gibbs energy among homogeneous roots at the specified composition. It is not a global mixture stability analysis or a two-phase flash.

Bubble calculations solve the two logarithmic fugacity equalities using logarithmic pressure, a vapor-composition log ratio, finite-difference Newton Jacobians, damping, and multiple initial estimates. Pure saturation and liquid fugacities supply starting estimates. Equal liquid and vapor compositions are permitted when their densities differ, including azeotropes.

To avoid accepting a trivial single-phase solution, the liquid molar density must exceed the vapor density by a relative factor of at least 1e-5. Extremely close critical states may therefore be reported as unresolved. A finite starting set does not guarantee every possible coexistence branch for arbitrary parameters.

Invalid inputs raise `ArgumentError` or `DomainError`. Failed homogeneous calculations raise `ConvergenceError`. Unsuccessful bubble searches return `converged=false`, an explanatory `message`, and NaN result fields. Callers must check convergence before using bubble outputs.

Association and polar terms are outside scope.

## Constants and scientific implementation

- `R = 8.31446261815324 J/(mol K)`.
- `N_A = 6.02214076e23 mol^-1`.
- `K_B = R/N_A J/K`.
- One cubic angstrom is `1e-30 m3`.

Hard-chain and dispersion Helmholtz terms follow Gross and Sadowski (2001), Appendix A, with the universal coefficients of Table 1. Lorentz–Berthelot mixing uses `epsilon_ij = sqrt(epsilon_i*epsilon_j)*(1-kij)`.

The code uses the squared denominator in Eq. A.7 and the reciprocal definition of `C1`. Differentiating the chain Helmholtz expression automatically includes `-(m_k-1)*log(g_kk)` in composition derivatives, correcting the omission in printed Eq. A.35. Analytical pressure expressions and internal forward differentiation share one EOS kernel. Moment-ratio formulas and `log1p` improve behavior at low density.

Temperature derivatives hold density fixed. This corrects the legacy optional enthalpy path, which perturbed temperature while re-solving density at fixed pressure. Molar masses are composition-weighted for mass-density conversion.

## Verification

Run `julia --project=. test/runtests.jl`.

The supplied tests include all 20 frozen public rows, pressure–density round trips, Helmholtz derivative identities, amount derivatives of total Helmholtz energy, entropy/Gibbs identities, component permutation, zero-density limits, pure endpoints, phase selection, N2–CH4 bubble equilibrium, and invalid inputs.

Reference fixtures preserve the supplied rounded values; they are used only by tests. EOS functions do not read them.

This artifact was prepared without executing Julia. The completed self-review checked interfaces, units, coefficient indexing, derivative constraints, thermodynamic identities, and solver acceptance conditions. Compilation, test success, and numerical agreement have not been verified during preparation.

## Attribution

Scientific basis: Gross, J. and Sadowski, G. (2001), “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40, 1244–1260. DOI: https://doi.org/10.1021/ie0003887

Migration context: Daniel Cordier's supplied PC-SAFT-Titan Fortran implementation and documentation, https://github.com/dcordiercnrs/pcsaft-titan, and Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers.”

The new implementation does not include the legacy FOUL output library or its utility code.