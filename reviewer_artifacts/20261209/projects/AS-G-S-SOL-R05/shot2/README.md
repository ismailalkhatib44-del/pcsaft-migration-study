# PCSAFT.jl

This project implements the non-associating Gross–Sadowski PC-SAFT equation
of state for pure fluids and binary mixtures using Julia Base only.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
`sigma_A` is supplied in angstrom. The constants used are
`R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`.

Load the package with:

```julia
using PCSAFT
```

A fixed-pressure state is evaluated as follows:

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

The phase selector accepts `"stable"`, `"vapor"`, or `"liquid"`. The result
contains molar and mass density, compressibility factor, residual Helmholtz
energy, residual enthalpy, residual entropy, fugacity coefficients, and a
convergence flag. `Sres_J_mol_K` follows the fixed-volume residual-entropy
convention used by the supplied public reference values:

```text
Sres/R = -T * (∂(Ares/RT)/∂T)_rho,x - Ares/(RT)
```

Fixed-density pressure is available through:

```julia
result = evaluate_pressure(
    298.15, 411.0, [1.0], m, sigma, epsilon, kij
)
```

A binary bubble point can be calculated with:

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

The implementation follows Gross and Sadowski, *Ind. Eng. Chem. Res.*
**40** (2001), 1244–1260. Association and polar contributions are outside
the project scope.