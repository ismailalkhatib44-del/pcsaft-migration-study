# PCSAFT

A self-contained Julia implementation of the nonassociating
Gross–Sadowski PC-SAFT equation of state for one- and two-component
systems. It uses no external packages, compound database, lookup table,
association term, or polar correction.

## Units and constants

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol
- `sigma_A`: Å

The implementation uses
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`N_A = 6.02214076e23 mol⁻¹`.

Vectors use one consistent component order. `kij` must be symmetric
with a zero diagonal, and mole fractions must be nonnegative and sum
to one.

`Sres_J_mol_K` uses the residual-entropy convention in the natural
Helmholtz variables `(rho,T)`: `Sres/R = -T*(∂ares/∂T)_rho,x - ares`.
The pressure-based convention differs by `R*ln(Z)`.

## Loading

From the project root:

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

The evaluator-facing names and entry file are declared in
`submission.toml`.

## Homogeneous state

```julia
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
molar_mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    298.15, 8.0e6, x, m, sigma, epsilon,
    molar_mass, kij, "stable"
)
```

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`.
The stable selector compares the residual Gibbs energy of mechanically
stable density roots. The result contains `rho_mol_m3`, optional
`rho_kg_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`,
`Sres_J_mol_K`, `lnphi`, and `converged`.

## Fixed-density pressure

```julia
result = evaluate_pressure(
    298.15, 3400.0, x, m, sigma, epsilon, kij
)
```

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Binary bubble point

```julia
bubble = bubble_point(
    110.0, [0.2, 0.8], m, sigma, epsilon,
    molar_mass, kij
)
```

The result contains `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.
A converged result also reports the final logarithmic fugacity
residual.

The bubble solver searches for distinct liquid and vapor roots and
returns `converged = false` when no two-phase solution is found, such
as an above-critical state. Invalid input dimensions, compositions,
parameters, or phase names raise a clear exception; numerical
nonconvergence is reported in the returned object.