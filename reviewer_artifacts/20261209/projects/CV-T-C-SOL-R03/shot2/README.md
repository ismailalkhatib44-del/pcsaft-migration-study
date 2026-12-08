# PCSAFT.jl

A self-contained Julia implementation of the non-associating Perturbed-Chain SAFT equation of state described by Gross and Sadowski (2001). It supports pure fluids and binary mixtures using explicit component parameters.

Only Julia Base is used. External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). `sigma_A` is expressed in angstrom, and `epsilon_K` is ε/kB in kelvin. The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`

## Usage

```julia
using PCSAFT

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
molar_mass = [28.0134, 16.0425]
x = [0.5, 0.5]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    298.15, 8.0e6, x, m, sigma, epsilon,
    molar_mass, kij, "stable"
)

fixed_density = evaluate_pressure(
    298.15, 3400.0, x, m, sigma, epsilon, kij
)

bubble = bubble_point(
    110.0, [0.2, 0.8], m, sigma, epsilon,
    molar_mass, kij
)
```

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"` and returns molar and mass density, compressibility factor, residual Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients, and a convergence flag.

`Sres_J_mol_K` uses the residual-entropy convention relative to the ideal gas at the same temperature and molar density:

`Sres/R = -T(∂a_res/∂T)ρ,x - a_res`.

`evaluate_pressure` evaluates pressure, compressibility, and residual Helmholtz energy at fixed molar density.

`bubble_point` solves a binary isothermal bubble point from equality of component fugacities.

Density roots are bracketed over the physical packing-fraction interval. The stable root minimizes residual Gibbs energy at the requested pressure. Residual caloric properties use centered temperature derivatives at fixed density and composition. Fugacity coefficients are obtained by differentiating the extensive residual Helmholtz energy at fixed temperature and volume.

Inputs are checked for dimensions, normalization, positivity, finite values, symmetric `kij`, and a zero interaction-matrix diagonal. Calculations that cannot establish a physical root return `converged = false`.

The submission manifest is `submission.toml`, and the entry file is `src/PCSAFT.jl`.