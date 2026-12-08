# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski.

Only Julia standard-library functionality is used.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). `sigma_A` is supplied in angstrom, and `epsilon_K` is epsilon divided by Boltzmann's constant in kelvin.

Constants:

```text
R = 8.31446261815324 J/(mol K)
N_A = 6.02214076e23 mol^-1
```

The public interfaces are `evaluate_state`, `evaluate_pressure`, and `bubble_point`.

Invalid dimensions, compositions, and component parameters raise `ArgumentError`. Numerical failures return `converged = false` with nonfinite result fields.