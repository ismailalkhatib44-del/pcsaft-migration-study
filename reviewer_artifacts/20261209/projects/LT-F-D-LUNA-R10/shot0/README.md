# PCSAFT

This project implements the non-associating perturbed-chain SAFT equation of
state of Gross and Sadowski using only Julia standard-library functionality.

The implementation accepts explicit component parameters and supports one- and
two-component systems. Association and polar contributions are intentionally
not included.

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m^3
- mass density: kg/m^3
- residual energies: J/mol
- residual entropy: J/(mol K)
- segment diameter `sigma_A`: angstrom
- `epsilon_K`: epsilon/k in K
- molar mass: g/mol

The model uses

```text
R  = 8.31446261815324 J/(mol K)
N_A = 6.02214076e23 mol^-1
```

The public entry points are listed in `submission.toml`.

Example:

```julia
include("src/PCSAFT.jl")
using .PCSAFT

m = [1.0]
sigma = [3.7039]
epsilon_K = [150.03]
MW = [16.0425]
kij = [0.0]

s = evaluate_state(
    298.15, 1.0e6, [1.0], m, sigma, epsilon_K, MW, kij, "stable"
)

p = evaluate_pressure(
    298.15, 100.0, [1.0], m, sigma, epsilon_K, kij
)
```

For a binary bubble point, provide two-component vectors and a symmetric
2-by-2 `kij` matrix with zero diagonal:

```julia
kij = [0.0 0.03; 0.03 0.0]

b = bubble_point(
    298.15, [0.5, 0.5],
    [1.2414, 1.0],
    [3.2992, 3.7039],
    [89.223, 150.030],
    [28.0134, 16.0425],
    kij
)
```

All EOS calculations are parameterized by the supplied inputs. No compound-name
dispatch or precomputed property lookup table is used. Numerical failures are
reported with `converged = false`; invalid dimensions, compositions, and
component parameters raise `ArgumentError`.