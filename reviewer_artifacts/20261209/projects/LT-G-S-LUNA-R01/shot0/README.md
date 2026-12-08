# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski.

The implementation supports one- and two-component mixtures with explicit segment number `m`, segment diameter `sigma_A` in angstrom, segment energy `epsilon_K = epsilon/k` in kelvin, molar mass, composition, and symmetric binary interaction parameters.

External units are SI:

- temperature: K
- pressure: Pa
- molar density: mol/m^3
- mass density: kg/m^3
- residual enthalpy and Helmholtz energy: J/mol
- residual entropy: J/(mol K)

The only non-SI input is `sigma_A`, supplied in angstrom.

Example:

```julia
using PCSAFT

m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mass = [16.0425]
kij = zeros(1, 1)

s = evaluate_state(298.15, 1.0e6, [1.0], m, sigma, epsilon, mass, kij, "stable")
println(s.Z, "  ", s.rho_mol_m3)

p = evaluate_pressure(298.15, 1000.0, [1.0], m, sigma, epsilon, kij)
println(p.P_Pa)

m2 = [1.0, 2.002]
sigma2 = [3.7039, 3.6184]
epsilon2 = [150.03, 208.11]
mass2 = [16.0425, 44.0956]
kij2 = zeros(2, 2)

b = bubble_point(423.15, [0.5, 0.5], m2, sigma2, epsilon2, mass2, kij2)
println(b.P_Pa, "  ", b.y_vapor)
```

`evaluate_state` returns `Z`, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, density, and a `converged` flag. The `"vapor"` and `"liquid"` phase selectors choose the smallest and largest physical density roots, respectively; `"stable"` selects the root with the lowest residual Gibbs criterion.

The implementation uses `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol^-1`.