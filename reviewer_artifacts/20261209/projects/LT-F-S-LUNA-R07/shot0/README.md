# PC-SAFT

Self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski.

The model uses SI units externally:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- molar mass: g/mol on input
- energy parameter `epsilon_K`: ε/k in K
- segment diameter `sigma_A`: Å

The gas constant is `R = 8.31446261815324 J/(mol K)` and Avogadro's constant is `6.02214076e23 mol⁻¹`.

Example:

```julia
using PCSAFT

m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mass = [16.0425]
kij = zeros(1, 1)

s = evaluate_state(298.15, 1.0e6, [1.0], m, sigma, epsilon, mass, kij;
                   phase="stable")

p = evaluate_pressure(298.15, 400.0, [1.0], m, sigma, epsilon, kij)
```

For a binary bubble point, provide two-component arrays and a symmetric 2×2 `kij` matrix:

```julia
bubble_point(298.15, [0.5, 0.5],
             [1.0, 2.0020],
             [3.7039, 3.6184],
             [150.03, 208.11],
             [16.0425, 44.0956],
             [0.0 0.0; 0.0 0.0])
```

The implementation includes the Gross–Sadowski hard-chain reference term, the fitted sixth-order dispersion-series coefficients, Lorentz–Berthelot segment combining rules, binary interaction parameters, density-root selection, fugacity coefficients, residual enthalpy, residual entropy, and binary bubble-point calculations.