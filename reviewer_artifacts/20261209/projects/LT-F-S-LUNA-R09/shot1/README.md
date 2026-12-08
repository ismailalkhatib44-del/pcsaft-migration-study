# PC-SAFT

Self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski (2001).

The public interface uses SI units except that `sigma_A` is supplied in angstroms:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)
- segment diameter: angstrom
- segment energy parameter: epsilon/k in K

The implementation uses `R = 8.31446261815324 J/(mol K)` and the paper's `N_A = 6.022e23 mol⁻¹` for conversion between SI density and inverse cubic angstroms.

The temperature-dependent collision diameter is used for the hard-chain reference contribution. Dispersion interactions use the paper's temperature-independent Lorentz diameter, `sigma_ij = (sigma_i + sigma_j)/2`, together with the Berthelot energy rule.

Example:

```julia
include("src/PCSAFT.jl")
using .PCSAFT

T = 298.15
P = 1.0e6
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon_K = [150.03]
M = [16.0425]
kij = [0.0;;]

s = evaluate_state(T, P, x, m, sigma, epsilon_K, M, kij, "stable")
p = evaluate_pressure(T, 1000.0, x, m, sigma, epsilon_K, kij)
```

For a binary isothermal bubble point:

```julia
xliq = [0.5, 0.5]
result = bubble_point(T, xliq, m, sigma, epsilon_K, M, kij)
```

The model includes ideal, hard-chain, and dispersive contributions. Association, polar, and electrolyte terms are intentionally outside scope. Invalid dimensions, compositions, temperatures, pressures, and parameter values raise `ArgumentError`; numerical phase calculations return a `converged` flag.