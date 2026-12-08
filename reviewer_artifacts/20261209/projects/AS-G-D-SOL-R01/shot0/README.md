# PCSAFT.jl

A self-contained Julia implementation of the original non-associating
Gross–Sadowski PC-SAFT equation of state for one- and two-component
systems.

The implementation uses only Julia Base. It includes the hard-sphere,
hard-chain, and dispersion contributions. Association and polar terms are
outside its scope.

## Units and constants

External quantities use:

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
`N_A = 6.02214076e23 mol^-1`. Internal segment number density is expressed
in Å⁻³.

## Usage

```julia
using PCSAFT

T = 298.15
P = 1.0e6
x = [1.0]
m = [1.0]
sigma_A = [3.7039]
epsilon_K = [150.03]
molar_mass_g_mol = [16.0425]
kij = zeros(1, 1)

state = evaluate_state(
    T, P, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, "stable"
)

fixed_density = evaluate_pressure(
    T, 1000.0, x, m, sigma_A, epsilon_K, kij
)
```

A binary bubble point uses the same explicit parameter arrays:

```julia
x_liquid = [0.5, 0.5]
m = [1.0, 2.0020]
sigma_A = [3.7039, 3.6184]
epsilon_K = [150.03, 208.11]
molar_mass_g_mol = [16.0425, 44.0956]
kij = [0.0 0.0; 0.0 0.0]

bubble = bubble_point(
    300.0, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
```

## Interfaces

`evaluate_state` accepts phase `"vapor"`, `"liquid"`, or `"stable"`.
Vapor and liquid select the lowest- and highest-density roots,
respectively. Stable selection minimizes molar Gibbs energy among the
available roots. It returns molar density, compressibility factor,
residual Helmholtz energy, residual enthalpy, residual entropy, fugacity
coefficients, their logarithms, and `converged`.

`evaluate_pressure` evaluates pressure, compressibility, and residual
Helmholtz energy directly at a specified molar density.

`bubble_point` is restricted to binary input. It returns bubble pressure,
normalized vapor composition, liquid and vapor molar densities, and
`converged`.

Compositions are normalized internally. Invalid dimensions, nonpositive
thermodynamic inputs, negative composition entries, nonsymmetric `kij`,
and nonzero `kij` diagonals raise clear errors. A well-formed calculation
that cannot establish the requested physical root returns all required
fields with `converged = false`.

The code uses the corrected inverse form of equation A.11 noted in the
supplied Gross reference implementation. Fugacity coefficients are
obtained from constant-volume composition derivatives of the residual
Helmholtz energy, and caloric properties use its constant-density
temperature derivative.