# PCSAFT

A self-contained Julia implementation of the non-associating
Gross–Sadowski PC-SAFT equation of state for pure fluids and binary
mixtures. It uses only Julia Base and accepts explicit component
parameters; it contains no compound-name database or case-specific
lookup logic.

## Files and discovery

`submission.toml` identifies `src/PCSAFT.jl`, module `PCSAFT`, and the
three evaluator entry points:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

## Units and conventions

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K).
`sigma_A` is supplied in angstrom, `epsilon_K` is epsilon/k in K, and
molar masses are supplied in g/mol. The implementation uses

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 angstrom = 1e-10 m`

Association and polar contributions are outside the project scope.
The binary interaction matrix is applied through
`epsilon_ij = sqrt(epsilon_i*epsilon_j)*(1-kij)`.

Residual entropy is the Helmholtz-natural-variable residual entropy,
`Sres = -(d Ares/dT)_rho`, consistent with the supplied public
reference results. Temperature and composition derivatives use
symmetric five-point formulas. Density solutions are bracketed before
bisection; `"stable"` selects the pressure root with minimum residual
Gibbs energy, while `"vapor"` and `"liquid"` select the lowest- and
highest-density roots.

## Usage

```julia
include("src/PCSAFT.jl")
using .PCSAFT

T = 298.15
P = 2.0e6
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
molar_mass = [28.0134, 16.0425]
kij = [0.0 0.030; 0.030 0.0]

state = evaluate_state(
    T, P, x, m, sigma, epsilon, molar_mass, kij, "stable"
)

fixed_density = evaluate_pressure(
    T, 800.0, x, m, sigma, epsilon, kij
)

bubble = bubble_point(
    110.0, [0.2, 0.8], m, sigma, epsilon, molar_mass, kij
)
```

`evaluate_state` returns molar and mass density, `Z`, residual
Helmholtz energy, residual enthalpy, residual entropy, `lnphi`, `phi`,
and `converged`.

`evaluate_pressure` returns pressure, `Z`, residual Helmholtz energy,
and `converged`.

`bubble_point` returns pressure, normalized vapor composition, liquid
and vapor molar densities, and `converged`.

Invalid dimensions, states, compositions, and parameters raise clear
argument errors. Numerically unavailable roots or phase-equilibrium
solutions return `converged = false` with `NaN` scalar results.

## Reasoning-based self-checks

The implementation was reviewed against equations A.3–A.45 of the
supplied Gross–Sadowski paper, including all universal constants,
mixing rules, SI conversion, phase-root selection, fugacity
conventions, and the residual-property conventions represented by the
20 supplied public states. The frozen tool-free environment did not
permit executing Julia before submission.