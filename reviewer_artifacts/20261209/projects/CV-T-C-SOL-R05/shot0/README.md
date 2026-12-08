# PCSAFTModern

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for pure fluids and binary mixtures.

The package uses only Julia Base and accepts explicit component parameters.
Association and polar contributions are intentionally outside its scope.

## Conventions

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- residual energies: J/mol
- residual entropy: J/(mol K)
- `sigma_A`: angstrom
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K
- molar mass: g/mol

The gas constant is `8.31446261815324 J/(mol K)` and the Avogadro constant is
`6.02214076e23 mol^-1`. Binary interaction parameters are applied through
`epsilon_ij = sqrt(epsilon_i*epsilon_j)*(1-kij)`.

`Sres_J_mol_K` is the residual entropy at the reported temperature and molar
volume, consistent with the Helmholtz-energy convention:
`Sres = -(∂Ares/∂T)_V,n`.

## Usage

```julia
include("src/PCSAFTModern.jl")
using .PCSAFTModern

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
molar_mass = [28.0134, 16.0425]
x = [0.5, 0.5]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    298.15, 8.0e6, x, m, sigma, epsilon, molar_mass, kij, "stable"
)

fixed_density = evaluate_pressure(
    298.15, 3400.0, x, m, sigma, epsilon, kij
)

bubble = bubble_point(
    110.0, [0.2, 0.8], m, sigma, epsilon, molar_mass, kij
)
```

For `evaluate_state`, phase may be `"vapor"`, `"liquid"`, or `"stable"`.
The stable selector compares the residual Gibbs departure among all detected
positive-density roots. Failed root or phase-equilibrium calculations return
`converged = false` and non-finite result fields.

The implementation follows the equations and universal constants in Gross and
Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260.
Density roots are bracketed before refinement, fugacity coefficients are
obtained from residual Helmholtz-energy partial derivatives, and caloric
properties use centered temperature derivatives. The implementation was
reasoning-checked against dilute limits (`Z -> 1`, residual properties -> 0),
pure-component reduction, composition normalization, symmetric mixing rules,
and thermodynamic identities connecting residual Helmholtz energy, enthalpy,
and entropy.