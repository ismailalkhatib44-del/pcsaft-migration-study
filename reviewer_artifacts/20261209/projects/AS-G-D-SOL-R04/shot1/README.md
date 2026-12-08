# GrossPCSAFT

`GrossPCSAFT` is a self-contained Julia implementation of the
non-associating perturbed-chain SAFT equation of state described by
Gross and Sadowski (2001). It supports one- and two-component systems
without association or polar contributions.

Only Julia standard-library facilities are used.

## Units and constants

External inputs and outputs use:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- molar-mass parameters: g/mol
- energies: J/mol
- entropy: J/(mol K)
- `sigma_A`: Å

The implementation uses
`R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol⁻¹`. Internally, `N_A × 10⁻³⁰` converts molar
density in mol/m³ to molecular number density in Å⁻³.

The pure-component inputs are segment number `m`, segment diameter
`sigma_A`, and segment energy divided by Boltzmann's constant
`epsilon_K`. `kij` is a symmetric matrix with zero diagonal.

`Sres_J_mol_K` is the residual entropy at the evaluated temperature,
density, and composition, calculated from the residual Helmholtz
energy as `-R*(T*∂a_res/∂T + a_res)`. This is the constant-volume
residual-entropy convention. The additional `R*log(Z)` transformation
used for a pressure-referenced residual entropy is not included.

## Loading

```julia
using GrossPCSAFT
```

The interoperability manifest is `submission.toml`, and its entry file
is `src/GrossPCSAFT.jl`.

## Homogeneous state

```julia
T = 298.15
P = 1.0e6
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
molar_mass = [16.0425]
kij = zeros(1, 1)

state = evaluate_state(
    T, P, x, m, sigma, epsilon, molar_mass, kij, "stable"
)
```

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`.
The result contains:

- `rho_mol_m3`
- `Z`
- `Ares_J_mol`
- `Hres_J_mol`
- `Sres_J_mol_K`
- `lnphi` and `phi`
- `converged`

Vapor and liquid select the lowest- and highest-density roots,
respectively. Stable selection compares the molar Gibbs energy of all
pressure roots.

## Fixed-density pressure

```julia
result = evaluate_pressure(
    298.15, 400.0, x, m, sigma, epsilon, kij
)
```

This returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Binary bubble point

```julia
x_liquid = [0.5, 0.5]
m = [1.0, 2.0020]
sigma = [3.7039, 3.6184]
epsilon = [150.03, 208.11]
molar_mass = [16.0425, 44.0956]
kij = zeros(2, 2)

bubble = bubble_point(
    300.0, x_liquid, m, sigma, epsilon, molar_mass, kij
)
```

The result contains `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.

A calculation that has no bracketed physical density or bubble-point
solution returns `converged=false` and `NaN` values. Invalid dimensions,
nonpositive thermodynamic inputs, invalid compositions, and malformed
interaction matrices raise `ArgumentError`.

The implementation is parameterized entirely by its numerical inputs.
No compound identifiers, fitted case dispatch, external executables,
or reference-result lookup tables are used.