# PCSAFT.jl

A self-contained Julia implementation of the Gross–Sadowski (2001)
non-associating PC-SAFT equation of state for pure fluids and mixtures.
Only Julia Base functionality is used.

## Conventions

Inputs and outputs use K, Pa, mol/m³, J/mol, and J/(mol K).
`molar_mass_g_mol` and the explicitly named `sigma_A` use g/mol and
angstrom, respectively. The constants are:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- maximum accepted packing fraction `0.7405`

The implementation includes the temperature-dependent Barker–Henderson
diameter, BMCSL hard-sphere reference, hard-chain contribution, and both
PC-SAFT dispersion perturbation terms. Association and polar terms are
not included.

`Sres_J_mol_K` is the residual entropy at the same temperature and
density as the ideal-gas reference, matching the supplied public
reference convention. Fugacity coefficients include the required
`-log(Z)` pressure transformation.

## Loading and use

```julia
include("src/PCSAFT.jl")
using .PCSAFT

m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mass = [16.043]
x = [1.0]
kij = zeros(1, 1)

state = evaluate_state(
    298.15, 1.0e6, x, m, sigma, epsilon, mass, kij, "stable"
)

fixed_density = evaluate_pressure(
    298.15, 411.0, x, m, sigma, epsilon, kij
)
```

For a binary bubble point:

```julia
bubble = bubble_point(
    275.0,
    [0.5, 0.5],
    [2.0020, 3.0576],
    [3.6184, 3.7983],
    [208.11, 236.77],
    [44.0956, 86.1754],
    zeros(2, 2)
)
```

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"` root
selection. Failure to locate a valid root or phase equilibrium is
reported with `converged=false` and non-finite result fields. Invalid
dimensions, compositions, temperatures, pressures, or parameter values
raise clear argument errors.

The implementation was self-reviewed against the supplied Appendix A
equations, including dilute and dense limits, SI/angstrom conversion,
mixture combining rules, pressure consistency, Helmholtz temperature
derivatives, fugacity derivatives, and vapor/liquid root selection.