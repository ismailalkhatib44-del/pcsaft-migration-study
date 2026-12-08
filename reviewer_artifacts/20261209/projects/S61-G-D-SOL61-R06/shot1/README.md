# PCSAFT

A self-contained Julia implementation of non-associating PC-SAFT using the
supplied Gross and Sadowski 2001 paper and Gross Fortran source. It supports
explicit parameters for one or two components, homogeneous properties,
fixed-density pressure, and isothermal binary bubble points.

Requires Julia 1.9 or later. The only runtime dependency is the standard-library
module `LinearAlgebra`. Association and polar terms are outside scope.

## Usage

Start Julia from the project directory with `julia --project=.`.

```julia
using PCSAFT

x = [0.4, 0.6]
m = [1.0000, 2.0020]
sigma_A = [3.7039, 3.6184]
epsilon_K = [150.030, 208.110]
molar_mass_g_mol = [16.0425, 44.0956]
kij = zeros(2, 2)

state = evaluate_state(
    423.15, 8.0e6, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, "stable"
)
state.converged || error(state.message)

pressure = evaluate_pressure(
    423.15, state.rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
pressure.converged || error(pressure.message)

bubble = bubble_point(
    300.0, [0.5, 0.5],
    [2.0020, 3.0576], [3.6184, 3.7983], [208.110, 236.770],
    [44.0956, 86.1754], zeros(2, 2)
)
bubble.converged || error(bubble.message)
```

`evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
molar_mass_g_mol, kij, phase)` returns `rho_mol_m3`, `Z`, `Ares_J_mol`,
`Hres_J_mol`, `Sres_J_mol_K`, `phi`, `lnphi`, and `converged`.
Additional fields include `Sres_PT_J_mol_K`, mass density, residual Gibbs
energy, calculated pressure, packing fraction, and mechanical stiffness.
The entropy reference conventions are specified below.

`evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`, plus a pressure derivative
and mechanical-stability flag. Zero density returns the ideal dilute limit.
This function evaluates the EOS at the supplied density; its pressure can
be negative in an unstable region.

`bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
molar_mass_g_mol, kij)` requires two components. It returns `P_Pa`,
normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and
`converged`. Pure-composition endpoints use pure-fluid saturation.

## Units and validation

Inputs and outputs use K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K).
The named inputs `sigma_A` and `molar_mass_g_mol` use angstrom and g/mol.
`epsilon_K` means epsilon divided by Boltzmann's constant, in K.
Segment number `m`, composition, and `kij` are dimensionless.

Constants are `R = 8.31446261815324 J/(mol K)`,
`N_A = 6.02214076e23 mol^-1`, and `k_B = R/N_A`.
One angstrom is `1e-10 m`. Internal molecular number density is
`rho_number = rho_mol_m3 * N_A * 1e-30`, in angstrom^-3.
Pi uses Julia's Float64 value. The physical packing limit is
`pi/(3*sqrt(2))`; density searches stay slightly below it.

All component vectors must have matching length, one or two.
Mole fractions must be finite, nonnegative, at most one, and sum to one
within `1e-8`; only that small normalization error is corrected.
Pure-component parameters and molar masses must be finite and positive.
Temperature and pressure must be positive. Fixed density may be zero.
The interaction matrix must be finite, symmetric within relative tolerance
`1e-12`, and zero on its diagonal within absolute tolerance `1e-12`.
Invalid inputs raise `ArgumentError`.

## Thermodynamic conventions and entropy repair

`Z` is the total compressibility factor. The supplied public reference
displays `Z-1`; comparisons use its derived total `Z`.

The disclosed entropy discrepancies match the ideal-gas reference conversion
`R*log(Z)`, within the public table's rounding. The public entropy column
uses the same temperature and density (or molar volume) reference.
Accordingly, `Sres_J_mol_K` returns that entropy departure, obtained directly
from the temperature derivative of residual Helmholtz energy at fixed density.

The paper distinguishes this reference from the same temperature and pressure
reference in equations A.47–A.48. The latter is also returned, explicitly
named `Sres_PT_J_mol_K`. Writing `a = Ares/(RT)`:

- `Z = 1 + rho * da/drho`;
- `Hres/(RT) = -T * da/dT + Z - 1`;
- `Sres_J_mol_K/R = -T * da/dT - a`;
- `Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)`;
- `Gres/(RT) = a + Z - 1 - log(Z)`;
- `lnphi_i = a + Z - 1 + da/dx_i - sum(x_j*da/dx_j) - log(Z)`.

Temperature derivatives hold molecular density and composition fixed.
Composition derivatives are independent before the chemical-potential
correction; their seeds are not normalized.

Residual Helmholtz energy and `Sres_J_mol_K` refer to the same temperature
and density ideal gas. Residual enthalpy, Gibbs energy, fugacity, and
`Sres_PT_J_mol_K` use the same temperature and pressure ideal-gas reference.
Thus `Gres = Hres - T*Sres_PT_J_mol_K`.
Equivalently, `Hres - T*Sres_J_mol_K = Ares + RT*(Z-1)`.

The repair changes the required entropy output's reference convention and
adds its explicitly named pressure-reference counterpart. The shared EOS,
temperature derivatives, density solver, and equilibrium calculations retain
the prior implementation.

## Numerical behavior

The Helmholtz kernel retains the source's full-precision dispersion
coefficients, including the second-order coefficient multipliers.
The complete expression in equation A.11 is inverted, as corrected in the
supplied Fortran comments. Factoring density out of mixture moments avoids
zero-density divisions. An internal derivative type supplies first
thermodynamic derivatives and the second density derivative.

Density calculations isolate monotonic pressure intervals using mechanical
derivatives and refine roots with safeguarded iterations.
`"vapor"` chooses the lowest available mechanically stable density,
`"liquid"` the highest, and `"stable"` the root with minimum homogeneous
residual Gibbs energy. A single available root serves all three selectors.
`"stable"` does not perform a mixture stability analysis or multiphase flash.

Bubble calculations solve pressure and component fugacity equality using
bounded composition, logarithmic packing fractions, damping, and parameter-based
initial guesses. Final checks require the appropriate density branches,
distinct phases, and small equilibrium residuals. Equal compositions are
allowed when phase densities differ. Critical coalescence and unsuccessful
searches return `converged=false`.

Numerical failures return required fields as NaN, `converged=false`,
and a diagnostic `message`. Always check `converged`. `lnphi` is preferred;
`phi = exp.(lnphi)` can overflow for extreme parameters even when logarithmic
results remain finite. Float64 limits and finite multistart searches can
prevent convergence for difficult inputs.

## Self-checks and delivery

Run `julia --project=. test/runtests.jl`, or use `Pkg.test()`.

The included tests retain all 20 public comparisons, pressure round trips,
thermodynamic derivative checks, permutation checks, dilute limits, input
validation, and bubble fugacity equality including a pure endpoint.
Entropy tests check both the fixed-density Helmholtz derivative and the
equation A.47 reference conversion. Gibbs/caloric consistency uses the
pressure-reference entropy. Public reference values occur only in tests.

`submission.toml` identifies entry file `src/PCSAFT.jl`, module `PCSAFT`,
and the three entry functions. The repair was reviewed algebraically against
the supplied entropy discrepancies and equations A.47–A.50.
No tools, compilation, or numerical tests were executed during this frozen
repair attempt.