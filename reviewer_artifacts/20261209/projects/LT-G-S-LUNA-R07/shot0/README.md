# PCSAFT

Self-contained Julia implementation of the non-associating Perturbed-Chain SAFT equation of state of Gross and Sadowski (2001).

The implementation supports one- and two-component systems with explicit component parameters:

- `m`: segment number
- `sigma_A`: segment diameter in angstrom
- `epsilon_K`: segment energy parameter divided by Boltzmann's constant, in kelvin
- `molar_mass_g_mol`: molar mass
- `kij`: symmetric binary-interaction matrix

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K), except `sigma_A`, which is in angstrom.

The module uses `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol^-1`. Only Julia standard-library functionality is used.

## Usage

```julia
using PCSAFT

m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mass = [16.0425]
kij = zeros(1, 1)
x = [1.0]

state = evaluate_state(298.15, 1.0e6, x, m, sigma, epsilon, mass, kij, "stable")
pressure = evaluate_pressure(298.15, 400.0, x, m, sigma, epsilon, kij)

m2 = [1.0, 2.002]
sigma2 = [3.7039, 3.6184]
epsilon2 = [150.03, 208.11]
mass2 = [16.0425, 44.0956]
kij2 = zeros(2, 2)
xliq = [0.5, 0.5]

bubble = bubble_point(423.15, xliq, m2, sigma2, epsilon2, mass2, kij2)
```

Required public interfaces are defined in `submission.toml`:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

The `state` result includes density, compressibility factor, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and a `converged` flag. Invalid dimensions, compositions, temperatures, pressures, and component parameters raise `ArgumentError`; numerical failures return `converged = false`.