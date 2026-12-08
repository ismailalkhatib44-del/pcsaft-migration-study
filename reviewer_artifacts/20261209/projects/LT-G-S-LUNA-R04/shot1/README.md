# PCSAFT

Self-contained Julia implementation of the non-associating Perturbed-Chain
SAFT equation of state of Gross and Sadowski.

The implementation supports one- and two-component systems with explicit
component parameters:

- `m`: segment number
- `sigma_A`: temperature-independent segment diameter in angstrom
- `epsilon_K`: segment energy parameter divided by Boltzmann's constant
- `molar_mass_g_mol`: molar mass
- `kij`: symmetric binary interaction matrix

External units are SI: K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
Segment diameters are supplied in angstrom. Internally, number density is
converted using `NA = 6.02214076e23 mol⁻¹` and `1 Å³ = 1e-30 m³`.

Residual entropy is reported for fixed molar volume (equivalently fixed
density), using `Sres/R = -T*(∂a_res/∂T)_rho,x - a_res`.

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

For a binary isothermal bubble point:

```julia
m = [1.0, 2.002]
sigma = [3.7039, 3.6184]
epsilon = [150.03, 208.11]
mass = [16.0425, 44.0956]
kij = [0.0 0.0; 0.0 0.0]

b = bubble_point(423.15, [0.5, 0.5], m, sigma, epsilon, mass, kij)
```

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"` phase selection.
Unsuccessful density or bubble-point calculations return `converged = false`.