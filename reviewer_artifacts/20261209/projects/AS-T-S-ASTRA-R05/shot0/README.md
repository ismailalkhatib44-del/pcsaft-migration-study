# TitanPCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation for one or two components. Only Julia standard libraries
are used. Parameters are explicit; component names and reference cases do
not participate in calculations.

Run `julia --project=. examples/demo.jl` from the project directory.
Run the supplied checks with `julia --project=. test/runtests.jl`.

Load with `using TitanPCSAFT`, or include the manifest entry file and use
`.TitanPCSAFT`. The evaluator manifest is `submission.toml`; the entry file
is `src/TitanPCSAFT.jl`.

## Interfaces

All component vectors have the same order.

- `evaluate_state(T, P, x, m, sigma_A, epsilon_K, mass_g_mol, kij, phase)`
- `evaluate_pressure(T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T, x_liquid, m, sigma_A, epsilon_K, mass_g_mol, kij)`
- `evaluate_density_state(T, rho_mol_m3, x, m, sigma_A, epsilon_K, mass_g_mol, kij)`

For example, methane at 298.15 K and 10 bar is:

    using TitanPCSAFT
    s = evaluate_state(298.15, 1e6, [1.0], [1.0], [3.7039],
                       [150.03], [16.0425], zeros(1, 1), "stable")
    println(s.rho_mol_m3)
    println(s.lnphi)

Temperature is K, pressure Pa, molar density mol/m³, mass density kg/m³,
energies J/mol, and entropy J/(mol K). The explicitly named parameter inputs
use angstrom for `sigma_A`, K for `epsilon_K = epsilon/kB`, and g/mol for
molar mass, as required by the contract. `m` need not be an integer.
`kij` is a finite symmetric matrix with zero diagonal and is held constant
when differentiating temperature.

Mole fractions must be nonnegative and sum to one within 1e-10. Only
roundoff-sized normalization is performed. Zero mole fractions are
supported, including binary bubble-point endpoints.

Results are named tuples. State results include density, Z, residual A,
H and S, `lnphi`, reduced residual chemical potentials, pressure, packing
fraction, mass density, and `converged`. Fixed-density pressure results
contain `P_Pa`, `Z`, `Ares_J_mol`, and `converged`. Bubble results contain
pressure, normalized vapor composition, both molar densities, and
`converged`.

## Residual-property conventions

`Ares_J_mol` is the residual molar Helmholtz energy relative to the ideal
gas at the same temperature, density, and composition. Enthalpy uses

    Hres / (R*T) = -T * (partial ares / partial T)_rho,x + Z - 1

where `ares = Ares/(R*T)`.

The supplied public entropy values use the ideal gas at the same T and
density. Accordingly, the required `Sres_J_mol_K` is

    Sres_TV / R = -ares - T * (partial ares / partial T)_rho,x

The additional `Sres_TP_J_mol_K` uses the same-T,P ideal reference of
Gross–Sadowski equation A.48:

    Sres_TP = Sres_TV + R*log(Z)

`Sres_TV_J_mol_K` aliases the required entropy output. Thus
`Hres - T*Sres_TP = R*T*sum(x .* lnphi)`. The public field displayed as
“Compressibility factor” is Z−1; this implementation returns actual Z.

Constants are `R = 8.31446261815324 J/(mol K)`,
`NA = 6.02214076e23 mol^-1`, and one cubic angstrom equals `1e-30 m³`.
The corresponding Boltzmann constant is R/NA.

## Numerical behavior

The implementation evaluates hard-chain and dispersion contributions
from one shared kernel. Directional automatic differentiation supplies
temperature and unconstrained composition derivatives. Analytic pressure
expressions are differentiated for density-root searches. Density factors
in the hard-sphere Helmholtz expression are cancelled algebraically, and
`log1p` preserves dilute-limit accuracy. Zero fixed density returns exactly
P = 0, Z = 1, and Ares = 0.

Density searches locate pressure extrema, partition the isotherm into
monotonic intervals, and refine roots with safeguarded Newton iterations.
Only roots with positive isothermal pressure slope are selected:

- `"vapor"` selects the lowest density.
- `"liquid"` selects the highest density.
- `"stable"` selects the smallest homogeneous molar Gibbs energy.

If only one stable root exists, all three selectors use it. “Stable” does
not perform a composition-dependent flash or global mixture stability
analysis.

The binary bubble solver enforces equal pressures and both component
chemical potentials. It uses logarithmic densities, a logistic vapor
composition, damped Newton iterations, and several parameterized starting
states. Accepted solutions must have positive pressures, positive pressure
slopes, distinct densities, and the outer liquid/vapor density roots.
Endpoints use pure-fluid saturation. Near-critical solutions with density
ratios at or below 1.001 are deliberately rejected as unresolved.

Invalid inputs produce `ArgumentError` or `DomainError`; unsuccessful
solves produce `ConvergenceError`. No failed calculation is returned with
`converged=true`. Fixed-density pressure can describe a negative-pressure
homogeneous continuation; full fugacity calculations require positive Z.
Packing fractions at or above the close-packing limit are rejected.
Finite root searches and multistart bubble searches are not guarantees of
finding every exotic or nearly critical solution.

## Scientific migration notes

The EOS follows Gross and Sadowski, *Industrial & Engineering Chemistry
Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887, particularly Appendix
A and Table 1. The supplied Daniel Cordier Titan Fortran implementation and
the supplied Cordier et al. (2021) alkanofers paper informed the migration
and examples.

The implementation retains the reciprocal C1 expression, negative C2
derivative, squared middle denominator in the contact distribution, and
the explicit chain-composition derivative identified in the Fortran
comments. Enthalpy differentiates reduced Helmholtz energy at fixed
density. Mass density uses the mole-fraction-weighted molar mass.

Association, polar terms, solid heat-capacity tables, empirical ideal-gas
heat-capacity fits, and Titan transport/crust models are outside this
project's contract. The unfinished legacy association routine and
console-output libraries are not included.

## Submission self-review

Reasoning-based review covered equation transcription, coefficient order,
SI conversions, the entropy reference used by the public table,
composition differentiation, density-branch selection, bubble
equalities, input validation, and Julia module/dependency structure.

The test file includes all 20 supplied public states, independent
finite-difference thermodynamic identities, component permutation,
dilute limits, density branches, binary bubble equilibrium, pure
endpoints, and invalid inputs. No tools, compiler, or tests were executed
during this frozen tool-free attempt; these checks are supplied for the
runner and are not reported as passed.