# PCSAFT.jl

A self-contained Julia implementation of the original non-associating
Gross-Sadowski perturbed-chain SAFT equation of state. It supports pure
fluids and binary mixtures using explicit component parameters.

The package uses only Julia standard functionality. External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)
- segment diameter `sigma_A`: angstrom
- energy parameter `epsilon_K`: epsilon/k in K
- molar mass: g/mol

The constants are `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Homogeneous state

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

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`.
The result includes density, compressibility, residual Helmholtz energy,
residual enthalpy, residual entropy, fugacity coefficients, and a
`converged` flag.

`Sres_J_mol_K` is the constant-density residual entropy obtained directly
from the residual Helmholtz energy. `Sres_TP_J_mol_K` additionally applies
the `R*log(Z)` pressure-reference transformation given by equation A.48
of Gross and Sadowski.

## Fixed-density pressure

```julia
result = evaluate_pressure(
    298.15, 4000.0, [1.0], m, sigma, epsilon, kij
)
```

## Binary bubble point

```julia
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
mw = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

bubble = bubble_point(
    110.0, [0.5, 0.5], m, sigma, epsilon, mw, kij
)
```

The bubble calculation returns pressure, normalized vapor composition,
liquid and vapor molar densities, fugacity residuals, and convergence
status.

Inputs are checked for dimensions, positivity, finite values, valid
compositions, and a symmetric zero-diagonal interaction matrix.
The implementation follows the equations and universal dispersion
coefficients in Gross and Sadowski, *Ind. Eng. Chem. Res.* 2001,
40, 1244-1260, including the inverse exponent correction to equation
A.11 noted in the supplied reference implementation.