# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

The implementation supports one- and two-component systems with explicit segment number `m`, segment diameter `sigma_A` in Å, segment energy `epsilon_K` in K, molar mass in g/mol, and symmetric binary-interaction parameters `kij`.

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- Helmholtz energy and enthalpy: J/mol
- entropy: J/(mol K)

The gas constant is `R = 8.31446261815324 J/(mol K)` and Avogadro's constant is `6.02214076e23 mol⁻¹`.

Example:

```julia
using PCSAFT

m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mass = [16.0425]
kij = zeros(1, 1)

s = evaluate_state(298.15, 1.0e6, [1.0], m, sigma, epsilon, mass, kij, "stable")
p = evaluate_pressure(298.15, s.rho_mol_m3, [1.0], m, sigma, epsilon, kij)
```

`evaluate_state` returns density, compressibility, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and a convergence flag. The entropy follows the supplied implementation's fixed-density `(rho,T)` residual convention.

For binary isothermal vapor-liquid equilibrium:

```julia
x = [0.5, 0.5]
m = [1.0, 2.002]
sigma = [3.7039, 3.6184]
epsilon = [150.03, 208.11]
mass = [16.0425, 44.0956]
kij = [0.0 0.0; 0.0 0.0]

b = bubble_point(423.15, x, m, sigma, epsilon, mass, kij)
```