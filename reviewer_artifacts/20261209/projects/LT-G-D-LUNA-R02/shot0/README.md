# PCSAFT

This project provides a standard-library-only Julia implementation of the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski.

The public interfaces are:

```julia
include("src/PCSAFT.jl")
using .PCSAFT

x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mw = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    298.15, 2.0e6, x, m, sigma, epsilon, mw, kij, "stable"
)

pressure = evaluate_pressure(
    298.15, 822.09, x, m, sigma, epsilon, kij
)

bubble = bubble_point(
    298.15, x, m, sigma, epsilon, mw, kij
)
```

Inputs use:

- temperature: K;
- pressure: Pa;
- molar density: mol/m³;
- segment diameter: Å;
- segment energy: ε/k in K;
- molar mass: g/mol;
- composition: normalized mole fractions;
- `kij`: symmetric dimensionless matrix with zero diagonal.

Outputs use SI units. State results include molar density, `Z`, residual Helmholtz energy, residual enthalpy, residual entropy, `lnphi`, `phi`, and `converged`. Pressure results include pressure, `Z`, residual Helmholtz energy, and `converged`. Bubble results include pressure, normalized vapor composition, both phase densities, and `converged`.

The implementation uses

```text
R  = 8.31446261815324 J/(mol K)
NA = 6.02214076e23 mol^-1
kB = R/NA
```

Segment geometry is evaluated internally in Å-based units, then converted to SI molar density and pressure. The implementation supports one- and two-component non-associating systems only. Association, polar, and lookup-table terms are not included.