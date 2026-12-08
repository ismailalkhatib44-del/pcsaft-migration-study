# PCSAFT.jl

A self-contained Julia implementation of the original Gross–Sadowski
non-associating PC-SAFT equation of state for pure fluids and binary
mixtures.

The implementation uses only Julia Base and supports:

- fixed-density pressure and residual Helmholtz energy;
- vapor, liquid, and minimum-Gibbs homogeneous density roots;
- residual enthalpy and fixed-volume residual entropy;
- component fugacity coefficients;
- isothermal binary bubble points.

## Conventions

External units are K, Pa, mol/m³, J/mol, and J/(mol K).
`molar_mass_g_mol` is supplied in g/mol for interface compatibility.
The sole non-SI model input is `sigma_A`, in angstrom.

`epsilon_K` means epsilon divided by Boltzmann's constant, in kelvin.
The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 angstrom = 1e-10 m`

`Sres_J_mol_K` is the residual entropy at the evaluated `(T,V,x)`
state, `-R*(a_res + T*(partial a_res/partial T)_rho,x)`. This is the
convention represented by the supplied public reference rows.

Association and polar contributions are intentionally outside scope.

## Loading

The frozen manifest is `submission.toml`; its entry file is
`src/PCSAFT.jl`, and its module is `PCSAFT`.

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Example

```julia
T = 298.15
P = 1.0e6
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mass = [16.0425]
kij = zeros(1, 1)

state = evaluate_state(
    T, P, x, m, sigma, epsilon, mass, kij, "stable"
)

fixed = evaluate_pressure(
    T, state.rho_mol_m3, x, m, sigma, epsilon, kij
)
```

A binary bubble point uses the same explicit parameter vectors:

```julia
bubble = bubble_point(
    T, [0.5, 0.5], m2, sigma2, epsilon2, mass2, kij2
)
```

All compositions must be nonnegative and sum to one. `kij` must be
symmetric with a zero diagonal. Invalid inputs throw clear argument or
dimension errors. Numerical failures return `converged = false`.

## Self-review checks

The source includes independent pressure and state paths. A solved
state is internally consistent with `P = rho*R*T*Z`; all density roots
are restricted below the hard-sphere close-packing limit; stable-root
selection minimizes the residual Gibbs criterion; bubble calculations
check fugacity equality, normalized vapor composition, and distinct
liquid and vapor densities. Formula coefficients reproduce Table 1 and
Appendix A of Gross and Sadowski (2001).