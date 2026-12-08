# PCSAFT

Self-contained Julia implementation of the non-associating perturbed-chain SAFT
equation of state described by Gross and Sadowski (2001).

Only Julia standard-library functionality is used. Association, polar, and
specific-interaction terms are outside the scope of this project.

## Units

External inputs use:

- temperature: K;
- pressure: Pa;
- molar density: mol/m^3;
- molar mass: g/mol;
- segment diameter `sigma_A`: angstrom;
- segment energy `epsilon_K`: epsilon/k in K;
- returned energy: J/mol;
- returned entropy: J/(mol K).

The gas constant is `R = 8.31446261815324 J/(mol K)`. Internally, number
densities are converted using `N_A = 6.02214076e23 mol^-1`.

## API

```julia
include("src/PCSAFT.jl")
using .PCSAFT

T = 298.15
x = [1.0]
m = [1.0]
sigma_A = [3.7039]
epsilon_K = [150.03]
M = [16.0425]
kij = reshape([0.0], 1, 1)

p = evaluate_pressure(T, 1.0e3, x, m, sigma_A, epsilon_K, kij)

s = evaluate_state(T, 1.0e6, x, m, sigma_A, epsilon_K, M, kij, "stable")

b = bubble_point(
    298.15,
    [0.5, 0.5],
    [1.0, 2.0],
    [3.70, 3.60],
    [150.0, 210.0],
    [16.04, 44.10],
    [0.0 0.0; 0.0 0.0]
)
```

`evaluate_pressure` computes a fixed-density state. `evaluate_state` solves
for the density at the requested pressure and accepts `"stable"`, `"vapor"`,
or `"liquid"` phase selection. `bubble_point` solves an isothermal binary
liquid bubble point using fugacity equality.

Compositions are normalized internally after validation. Segment numbers,
diameters, energies, molar masses, temperature, pressure, and density must be
positive and finite. `kij` must be finite, symmetric, and have a zero
diagonal.

Residual entropy is returned at fixed molar volume and temperature:

`Sres/R = -a_res - T*(da_res/dT)_(rho,x)`.

The returned `lnphi` and `phi` values are residual fugacity-coefficient
quantities for the specified composition and density. All numerical routines
report unsuccessful root or phase-equilibrium calculations with
`converged = false`.