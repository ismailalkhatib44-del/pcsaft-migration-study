# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for pure fluids
and binary mixtures. Only Julia Base is needed by the implementation. Parameters
are explicit; no component database, external executable, or lookup service is
used.

Run `julia --project=. examples/demo.jl`. Run the supplied checks with
`julia --project=. test/runtests.jl`.

The interoperability manifest is `submission.toml`; its entry file is
`src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

## Interfaces and units

- `evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

Temperatures are K, pressures Pa, molar densities mol/m³, energies J/mol, and
entropies J/(mol K). Segment diameters are Å. Segment energies are epsilon/k in
K. The contract's molar-mass input is g/mol; returned mass density is kg/m³.

All component arrays share their ordering. Compositions must be nonnegative and
sum to one within 1e-8; accepted rounding errors are normalized. Interaction
matrices must be symmetric with zero diagonal. Inputs are copied.

`phase` accepts `"vapor"`, `"liquid"`, and `"stable"`. The first two select the
lowest and highest mechanically stable density roots. If only one root exists,
both return it. Stable selects the smallest homogeneous Gibbs energy at the
specified composition; this is not a mixture flash or a global phase-stability
test.

Every successful result has `converged=true`. Invalid inputs and unsuccessful
solves raise descriptive errors. Bubble results require distinct positive phase
densities, pressure agreement, and equality of component fugacities. Binary
composition endpoints use a pure-fluid saturation calculation.

## Thermodynamic conventions

`Z` is the total compressibility factor, not Z minus one.

With `a = Ares/(RT)` and its temperature derivative at fixed molar density and
composition:

- `Ares_J_mol = RT a`
- `Hres_J_mol = RT[-T a_T + Z - 1]`
- `Sres_J_mol_K = R[-a - T a_T]`
- `lnphi_i = a + Z - 1 + a_xi - sum(x_j a_xj) - ln(Z)`

The supplied public entropy values use an ideal gas at the same temperature and
density. Consequently, the required `Sres_J_mol_K` follows that convention.
`Sres_PT_J_mol_K` additionally returns the same-temperature, same-pressure
residual entropy from Gross–Sadowski A.48: `Sres_J_mol_K + R ln(Z)`.
`Gres_J_mol` uses the same-pressure convention.

Constants are `R = 8.31446261815324 J/(mol K)`,
`N_A = 6.02214076e23 mol^-1`, and `1 Å³ = 1e-30 m³`.
The corresponding Boltzmann constant is R/N_A. Interaction parameters are
constant with temperature within each call.

## Numerical and scientific implementation

The Helmholtz and analytic pressure equations follow Gross and Sadowski (2001),
Table 1 and Appendix A, informed by Daniel Cordier's supplied Titan Fortran
implementation. The contact-function denominator is squared as in A.7; C1 is
the inverse compressibility expression. Composition differentiation includes
the explicit chain-weight derivative omitted from printed A.35.

Temperature and composition derivatives use complex-step differentiation of
the same Helmholtz function. Compositions remain unconstrained inside these
derivatives. Temperature differentiation holds molar density fixed, correcting
the legacy enthalpy routine's constant-pressure differentiation and dimensional
Helmholtz-energy handling.

Density searches partition the pressure curve at numerically located spinodals
and refine roots by bisection. Bubble calculations use those phase roots and a
damped Newton solve in log pressure and vapor log-odds, with parameter-derived
starting guesses. Root and equilibrium residuals are checked before success.

Packing fractions are restricted below pi/(3 sqrt(2)). Extremely close critical
points, unresolved narrow branches, or extreme parameters may prevent
convergence. Association, polar contributions, ideal-gas heat-capacity fits,
solid properties, and general flash calculations are outside this project.

## Provenance and checks

Scientific basis: Gross and Sadowski, *Industrial & Engineering Chemistry
Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887. Migration source:
Daniel Cordier's supplied PC-SAFT-Titan Fortran implementation and accompanying
2021 Titan alkanofers paper. The unrelated Fortran output library is not used.

The test suite includes all 20 supplied density/caloric references, six
fugacity references, nine binary bubble references, thermodynamic identities,
component-order invariance, zero-density behavior, and invalid-input checks.
Reference numbers occur only in tests.

Finalization was tool-free. Reasoning-based self-review covered units, table
coefficients, density and composition derivatives, entropy reference states,
phase selection, equilibrium residuals, Julia interfaces, and manifest paths.
Compilation and tests were not executed during preparation.