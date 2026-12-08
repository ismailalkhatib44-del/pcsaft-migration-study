# PCSAFT.jl

A self-contained Julia implementation of the non-associating Perturbed-Chain SAFT equation of state described by Gross and Sadowski (2001). It supports pure fluids and binary mixtures with explicit component parameters.

The implementation uses only Julia Base. External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). The sole non-SI input is `sigma_A`, expressed in angstrom. `epsilon_K` means ε/kB in kelvin. The gas constant is `R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant `6.02214076e23 mol⁻¹` is used for density conversion.

## Usage

```julia
using PCSAFT

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
M = [28.0134, 16.0425]
x = [0.5, 0.5]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    298.15, 8.0e6, x, m, sigma, epsilon, M, kij, "stable"
)

fixed_density = evaluate_pressure(
    298.15, 3400.0, x, m, sigma, epsilon, kij
)

bubble = bubble_point(
    110.0, [0.2, 0.8], m, sigma, epsilon, M, kij
)
```

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"` and returns molar density, compressibility factor, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and a convergence flag.

`evaluate_pressure` evaluates pressure, compressibility, and residual Helmholtz energy at fixed molar density.

`bubble_point` solves a binary isothermal bubble point using liquid/vapor density roots and equality of component fugacities.

Density roots are bracketed over the physical packing-fraction interval. The stable root minimizes residual Gibbs energy at the requested pressure. Residual caloric properties use centered temperature derivatives at fixed density and composition. Fugacity coefficients are obtained by differentiating the extensive residual Helmholtz energy at fixed temperature and volume.

Inputs are checked for dimensions, normalization, positivity, finite values, symmetric `kij`, and zero interaction-matrix diagonal. Calculations that cannot establish a physical root return `converged = false`.