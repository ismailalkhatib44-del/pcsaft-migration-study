# PCSAFT

Self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state.

No packages beyond the Julia standard library are required.

## Interfaces

```julia
include("src/PCSAFT.jl")
using .PCSAFT

m = [1.0, 2.0020]
sigma = [3.7039, 3.6184]
epsilon = [150.030, 208.110]
mw = [16.0425, 44.0956]
x = [0.5, 0.5]
kij = [0.0 0.0; 0.0 0.0]

state = evaluate_state(
    423.15, 8.0e6, x, m, sigma, epsilon, mw, kij, "stable")

pressure = evaluate_pressure(
    423.15, state.rho_mol_m3, x, m, sigma, epsilon, kij)

bubble = bubble_point(
    423.15, x, m, sigma, epsilon, mw, kij)
```

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameter is supplied as `sigma_A` in Å. Energy parameters are supplied as `epsilon_K = epsilon/k` in K.

The implementation uses `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol⁻¹`. Internal reduced-density expressions retain the Å-based conventions of the published equations.

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"` phase selection and returns density, `Z`, residual Helmholtz energy, residual enthalpy, residual entropy, `lnphi`, `phi`, and `converged`.

`evaluate_pressure` evaluates a fixed-density homogeneous state and returns pressure, `Z`, residual Helmholtz energy, and `converged`.

`bubble_point` is for an interior binary liquid composition and returns pressure, normalized vapor composition, both phase densities, and `converged`.

Association and polar interaction terms are outside the scope of this implementation.