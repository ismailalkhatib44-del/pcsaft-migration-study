# PCSAFT.jl

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for pure fluids and binary mixtures.

The implementation uses only Julia Base. External units are K, Pa, mol/m³,
J/mol, and J/(mol K). Segment diameters are supplied in Å. The gas constant is
`8.31446261815324 J/(mol K)` and the Avogadro constant is
`6.02214076e23 mol^-1`.

## Loading

```julia
using PCSAFT
```

Each component is described explicitly by vectors containing segment number
`m`, segment diameter `sigma_A`, segment energy `epsilon_K = epsilon/k`, and
molar mass in g/mol. `kij` is a symmetric matrix with a zero diagonal.

## Fixed-pressure state

```julia
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mw = [16.0425]
kij = zeros(1, 1)

state = evaluate_state(
    298.15, 1.0e6, [1.0], m, sigma, epsilon, mw, kij, "stable"
)
```

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`. Results include
molar density, compressibility factor, residual Helmholtz energy, residual
enthalpy, residual entropy, fugacity coefficients, and a convergence flag.

## Fixed-density pressure

```julia
result = evaluate_pressure(
    298.15, 411.0, [1.0], m, sigma, epsilon, kij
)
```

## Binary bubble point

```julia
m = [1.0, 2.0020]
sigma = [3.7039, 3.6184]
epsilon = [150.03, 208.11]
mw = [16.0425, 44.0956]
kij = zeros(2, 2)

bubble = bubble_point(
    250.0, [0.4, 0.6], m, sigma, epsilon, mw, kij
)
```

The bubble calculation returns pressure, normalized vapor composition, and
liquid and vapor molar densities. A false `converged` flag indicates that a
distinct two-phase solution could not be established.

The equations follow Gross and Sadowski, *Ind. Eng. Chem. Res.* **40** (2001)
1244–1260. Association and polar contributions are intentionally outside the
project scope.