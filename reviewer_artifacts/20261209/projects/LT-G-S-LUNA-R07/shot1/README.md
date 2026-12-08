# PCSAFT

Self-contained Julia implementation of the non-associating Perturbed-Chain SAFT equation of state of Gross and Sadowski (2001).

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Segment diameters are supplied in angstrom and energy parameters as epsilon/k in kelvin.

The implementation supports one- and two-component systems with explicit segment number, diameter, energy, molar mass, composition, and symmetric binary-interaction parameters. It uses only Julia standard-library functionality.

The manifest is in `submission.toml`; the entry file is `src/PCSAFT.jl`.

The homogeneous-state result includes molar density, mass density, compressibility factor, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and a convergence flag.

Example:

```julia
using PCSAFT

m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mass = [16.0425]
kij = zeros(1, 1)
x = [1.0]

state = evaluate_state(298.15, 1.0e6, x, m, sigma, epsilon, mass, kij)
pressure = evaluate_pressure(298.15, 400.0, x, m, sigma, epsilon, kij)
```