# TitanPCSAFT

`TitanPCSAFT` is a self-contained Julia implementation of the
non-associating Perturbed-Chain SAFT equation of state described by
Gross and Sadowski (2001). It supports pure fluids and binary mixtures
using explicit component parameters.

Association and polar terms are intentionally outside its scope. No
compound database, external executable, web service, or non-standard
Julia package is used.

## Units and constants

Inputs and outputs use SI units except for `sigma_A`, which is supplied
in ångström:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- `1 Å = 1e-10 m`

`epsilon_K` means the PC-SAFT energy parameter `epsilon/k` in kelvin.
`kij` is a symmetric matrix with a zero diagonal.

## Loading

From the project directory:

```julia
using Pkg
Pkg.activate(".")
using TitanPCSAFT
```

The evaluator can also load the entry file declared in
`submission.toml`: `src/TitanPCSAFT.jl`.

## Fixed-density pressure

```julia
T = 298.15
rho = 404.64
x = [1.0]
m = [1.2414]
sigma_A = [3.2992]
epsilon_K = [89.223]
kij = zeros(1, 1)

result = evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)
```

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

```julia
result = evaluate_state(
    298.15, 1.0e6,
    [1.0],
    [1.2414],
    [3.2992],
    [89.223],
    [28.0134],
    zeros(1, 1),
    "stable",
)
```

The phase selector is `"stable"`, `"vapor"`, or `"liquid"`. Results
include molar and mass density, `Z`, residual Helmholtz energy,
residual enthalpy, residual entropy, `lnphi`, `phi`, and `converged`.

Residual entropy follows the constant-density convention represented
by the supplied reference data:

`Sres/R = -T*(∂ares/∂T)_rho,x - ares`.

## Binary bubble point

```julia
result = bubble_point(
    110.0,
    [0.20, 0.80],
    [1.2414, 1.0],
    [3.2992, 3.7039],
    [89.223, 150.03],
    [28.0134, 16.0425],
    [0.0 0.03; 0.03 0.0],
)
```

The result contains `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.

Invalid dimensions, compositions, phases, or nonpositive state
variables raise `ArgumentError` or `DimensionMismatch`. Numerical
phase or equilibrium failures return `converged=false` with a short
`reason`.