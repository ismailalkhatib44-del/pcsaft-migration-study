# PCSAFT

A self-contained Julia implementation of the non-associating PC-SAFT model
in the supplied Gross and Sadowski 2001 paper and Gross Fortran source.
It supports explicit parameters for one or two components, homogeneous
properties, fixed-density pressure, and isothermal binary bubble points.
Association and polar terms are outside scope.

Requires Julia 1.9 or later. The only runtime dependency is the standard-library
module `LinearAlgebra`. No external thermodynamic package, executable, service,
compound database, or reference-result lookup is used.

## Usage

Start Julia from the project directory with `julia --project=.`.

```julia
using PCSAFT

# Methane / propane, explicit parameters in component order.
x = [0.4, 0.6]
m = [1.0000, 2.0020]
sigma_A = [3.7039, 3.6184]
epsilon_K = [150.030, 208.110]
molar_mass_g_mol = [16.0425, 44.0956]
kij = [0.0 0.0; 0.0 0.0]

state = evaluate_state(
    423.15, 8.0e6, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, "stable"
)
state.converged || error(state.message)

pressure = evaluate_pressure(
    423.15, state.rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
pressure.converged || error(pressure.message)

# Propane / n-hexane bubble point.
bubble = bubble_point(
    300.0, [0.5, 0.5],
    [2.0020, 3.0576], [3.6184, 3.7983], [208.110, 236.770],
    [44.0956, 86.1754], zeros(2, 2)
)
bubble.converged || error(bubble.message)
```

`evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
molar_mass_g_mol, kij, phase)` returns a named tuple containing
`rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `phi`,
`lnphi`, and `converged`. Additional results include mass density, residual
Gibbs energy, calculated pressure, packing fraction, and mechanical stiffness.

`evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`, plus a pressure derivative
and mechanical-stability flag. Zero density returns the ideal dilute limit.
This function evaluates the EOS at the supplied density; it does not select
a stable phase, and its pressure can be negative in an unstable region.

`bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
molar_mass_g_mol, kij)` requires two components. It returns `P_Pa`,
normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and
`converged`. Pure-composition endpoints use pure-fluid saturation.

## Units and conventions

Inputs and outputs use K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K).
The explicitly named inputs `sigma_A` and `molar_mass_g_mol` use angstrom
and g/mol, respectively. `epsilon_K` means epsilon divided by Boltzmann's
constant, in K. Segment number `m`, composition, and `kij` are dimensionless.

Constants are `R = 8.31446261815324 J/(mol K)`,
`N_A = 6.02214076e23 mol^-1`, and `k_B = R/N_A`.
One angstrom is `1e-10 m`. Molecular number density is internal in
angstrom^-3, with `rho_number = rho_mol_m3 * N_A * 1e-30`.
Pi uses Julia's Float64 value. The physical packing limit is
`pi/(3*sqrt(2))`; density searches stay slightly below it.

All vectors must have matching length, one or two. Mole fractions must
be finite, nonnegative, at most one, and sum to one within `1e-8`.
Only that small normalization error is corrected. Pure-component
parameters and molar masses must be finite and positive. The interaction
matrix must be finite, symmetric, and zero on its diagonal within the
documented source checks. Invalid inputs raise `ArgumentError`.

`Z` is the total compressibility factor. The supplied public reference
displays `Z-1` in its compressibility field; tests use its derived total `Z`.
Residual Helmholtz energy refers to the same temperature and density.
Residual enthalpy, entropy, Gibbs energy, and fugacity refer to the same
temperature and pressure ideal-gas reference.

Writing `a = Ares/(RT)`, the implementation uses:

- `Z = 1 + rho * da/drho`;
- `Hres/(RT) = -T * da/dT + Z - 1`;
- `Sres/R = -T * da/dT - a + log(Z)`;
- `Gres/(RT) = a + Z - 1 - log(Z)`;
- `lnphi_i = a + Z - 1 + da/dx_i - sum(x_j*da/dx_j) - log(Z)`.

Temperature derivatives hold molecular density and composition fixed.
Composition derivatives are independent derivatives before the
chemical-potential correction; the kernel does not normalize their seeds.

## Numerical behavior

The shared Helmholtz kernel retains the source's full-precision dispersion
coefficients, including its second-order coefficient multipliers.
The complete expression in paper equation A.11 is inverted, as explicitly
corrected in the supplied Fortran comments. Factoring density out of the
mixture moments avoids zero-density divisions. A small internal derivative
type supplies first thermodynamic derivatives and the second density
derivative without third-party automatic differentiation.

Density calculations isolate monotonic pressure intervals using mechanical
derivatives, including local-extremum refinement near critical conditions.
Safeguarded iterations refine acceptable roots. `"vapor"` chooses the lowest
available mechanically stable density, `"liquid"` the highest, and `"stable"`
the root with minimum homogeneous residual Gibbs energy. A single available
root serves all three selectors. `"stable"` does not perform a mixture
stability analysis or a multiphase flash.

Bubble calculations solve pressure and component fugacity equality with
bounded composition, logarithmic packing fractions, damping, and parameter-based
initial guesses. Final checks require the appropriate density branches,
distinct phases, and small equilibrium residuals. Equal compositions are
allowed when phase densities differ. Critical coalescence and unsuccessful
searches return `converged=false`.

Numerical failures return the required fields as NaN, `converged=false`,
and a diagnostic `message`. Always check `converged`. `lnphi` is the preferred
fugacity representation; `phi = exp.(lnphi)` can overflow for extreme parameters
even when logarithmic results remain finite. Float64 numerical limits and
finite multistart searches can prevent convergence for difficult inputs.

## Self-checks

Run:

```text
julia --project=. test/runtests.jl
```

Alternatively run `using Pkg; Pkg.test()` in the project environment.

The tests include all 20 frozen public states with tolerances for displayed
rounding and the required constants, pressure round trips, finite-difference
thermodynamic derivative checks, Gibbs/fugacity consistency, component
permutation, dilute limits, invalid inputs, and bubble fugacity equality
including a pure endpoint. Public values occur only in the test file.

Delivery note: `submission.toml` identifies `src/PCSAFT.jl`, module `PCSAFT`,
and the three entry functions. Final review was reasoning-based and checked
the equations, independent composition derivatives, fixed-density temperature
derivatives, units, branch selection, and returned fields. Compilation and
numerical tests were not executed in the frozen tool-free environment.