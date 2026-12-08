# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state described by Gross and Sadowski (2001).

Only Julia standard-library functionality is used. The implementation supports
one- and two-component systems with explicit segment parameters.

## Interfaces

The submission manifest exposes:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

External units are SI:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- residual Helmholtz energy: J/mol
- residual enthalpy: J/mol
- residual entropy: J/(mol K)
- `sigma_A`: angstrom
- `epsilon_K`: epsilon/k in K
- molar mass: g/mol

The gas constant is

```text
R = 8.31446261815324 J/(mol K)
```

The implementation uses `N_A = 6.02214076e23 mol^-1` internally.

## Example

```julia
using PCSAFT

m = [1.0]
sigma_A = [3.7039]
epsilon_K = [150.03]
M = [16.0425]
kij = zeros(1, 1)
x = [1.0]

state = evaluate_state(
    298.15, 1.0e6, x, m, sigma_A, epsilon_K, M, kij, "stable"
)

pressure = evaluate_pressure(
    298.15, state.rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
```

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"` and returns
`rho_mol_m3`, `Z`, residual caloric properties, `lnphi`, `phi`, and
`converged`. It also returns mass density as `mass_density_kg_m3`.

`evaluate_pressure` evaluates the EOS at a supplied molar density and returns
pressure, compressibility, residual Helmholtz energy, and `converged`.

For a binary liquid composition, `bubble_point` returns the equilibrium
pressure, normalized vapor composition, both phase densities, and `converged`.

Invalid dimensions, nonpositive temperatures or pressures, invalid parameters,
negative compositions, and nonsymmetric or nonzero-diagonal `kij` values raise
`ArgumentError`. Numerical failures are reported with `converged = false`.

The public reference cases are validation targets only; no compound names,
case identifiers, or precomputed lookup values are used by the implementation.