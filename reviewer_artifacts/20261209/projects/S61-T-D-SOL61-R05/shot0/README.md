# PCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components. All calculations use explicit parameters. The thermodynamic implementation has no package dependencies, external executables, database access, or reference-result lookup.

The evaluator entry is declared in `submission.toml`: `src/PCSAFT.jl`, module `PCSAFT`, with `evaluate_state`, `evaluate_pressure`, and `bubble_point`.

## Load and use

From the project directory, run `julia --project=.`. Load with `using PCSAFT`, or use `include("src/PCSAFT.jl"); using .PCSAFT`.

For the supplied nitrogen-methane parameters, define:

- `x = [0.2, 0.8]`
- `m = [1.2414, 1.0]`
- `sigma = [3.2992, 3.7039]`
- `epsilon = [89.223, 150.030]`
- `mass = [28.0134, 16.0425]`
- `kij = [0.0 0.03; 0.03 0.0]`

A liquid state at 90 K and 1.5 bar is obtained with `s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")`.

A fixed-density calculation uses `p = evaluate_pressure(90.0, 25000.0, x, m, sigma, epsilon, kij)`.

A binary bubble calculation uses `b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)`.

Always inspect `converged` before using a numerical result. Failed calculations include a diagnostic `message`. Invalid inputs raise `ArgumentError`, `DimensionMismatch`, or `DomainError`.

## Inputs and outputs

All vectors and matrix indices use the same component order. Input mole fractions must be finite, nonnegative, and sum to one within 1e-10; accepted rounding errors are normalized on a copied vector. Segment number, diameter, energy parameter, and molar mass must be finite and positive. Noninteger segment numbers below one are supported.

| Quantity | Unit |
| --- | --- |
| Temperature | K |
| Pressure | Pa |
| Molar density | mol/m3 |
| Mass density | kg/m3 |
| Segment diameter `sigma_A` | angstrom |
| Segment energy `epsilon_K` | epsilon/k_B in K |
| Input molar mass | g/mol |
| Residual molar energies | J/mol |
| Residual molar entropy | J/(mol K) |

`kij` must be a finite symmetric matrix with zero diagonal. It is held constant during temperature differentiation. Combining rules are sigma_ij = (sigma_i + sigma_j)/2 and epsilon_ij/k_B = sqrt(epsilon_i/k_B * epsilon_j/k_B) * (1-kij).

`evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, phase)` returns `rho_mol_m3`, `rho_kg_m3`, `Z`, `eta`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`.

`evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)` returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`. Zero density gives the ideal-gas limit. The pressure kernel can also represent negative-pressure or mechanically unstable mathematical states; the state solver excludes unstable roots.

`bubble_point(T, x_liquid, m, sigma, epsilon, mass, kij)` requires two components and returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. Exact pure endpoints use saturation equilibrium. `fugacity_log_residual` reports the two logarithmic component-equilibrium residuals for interior compositions.

## Thermodynamic conventions

`Z` includes the ideal contribution: Z = 1 + Z_hc + Z_disp. The supplied public display reports Z-1, while this package returns Z.

Let a = Ares/(RT). Temperature differentiation holds molar density and composition fixed. Composition differentiation holds molecular density fixed and treats fractions independently before applying the chemical-potential projection.

The implemented identities are:

- Ares = RT a.
- Hres/(RT) = -T a_T + Z-1.
- lnphi_k = a + Z-1 + a_xk - sum(x_j a_xj) - ln(Z).
- Sres(V,T)/R = -a - T a_T.
- Sres(P,T)/R = -a - T a_T + ln(Z).

The supplied public entropy values follow the fixed-volume residual convention. Therefore the required `Sres_J_mol_K` field and the explicit `Sres_VT_J_mol_K` field report Sres(V,T). The additional `Sres_PT_J_mol_K` field reports the pressure-reference residual entropy from Gross-Sadowski Appendix A.48. Ares is referenced to an ideal gas at the same temperature, density, and composition.

The gas constant is R = 8.31446261815324 J/(mol K). Avogadro's constant is N_A = 6.02214076e23 mol^-1. Boltzmann's constant is derived as R/N_A. One angstrom is 1e-10 m.

## Solvers and scope

Pressure roots are bracketed between refined isotherm turning points. Vapor selects the lowest-density mechanically admissible root; liquid selects the highest. Stable selects the minimum molar Gibbs energy among homogeneous roots at the specified composition. A single admissible root is used by all selectors. This selection does not perform a general mixture flash.

The physical packing-fraction limit is pi/(3 sqrt(2)). Bubble calculations use damped Newton iteration in logarithmic pressure and vapor log-ratio, multiple initial estimates, final fugacity closure, and distinct phase densities. Failure to find coexistence is explicitly unconverged.

Association, polar terms, heat-capacity correlations, and the full Titan alkanofer transport model are outside the submission scope.

## Validation and provenance

Run the included checks with `julia --project=. test/runtests.jl`, or `julia --project=. -e 'using Pkg; Pkg.test()'`.

The checks cover all 20 supplied public rows, pressure round trips, analytical derivative identities, component permutation, dilute limits, invalid inputs, phase selection, and bubble fugacity closure. Displayed-reference tolerances account for finite tabulation precision. Reference data are used only by tests.

Equations and universal coefficients come from Gross and Sadowski, Ind. Eng. Chem. Res. 2001, 40, 1244-1260, DOI: https://doi.org/10.1021/ie0003887. The migration also draws on the supplied Daniel Cordier PC-SAFT-Titan Fortran source and the supplied 2021 Titan alkanofer paper. The kernel retains the chain composition derivative obtained by differentiating A.4, the squared contact-function denominator in A.7, and the reciprocal C1 definition.

Finalization note: manifest `submission.toml`; entry `src/PCSAFT.jl`. A reasoning-based consistency review was performed against the supplied packet. Compilation and runtime self-checks were not executed in the tool-free delivery environment.