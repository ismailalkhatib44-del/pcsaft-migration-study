# TitanPCSAFT

TitanPCSAFT is a self-contained Julia implementation of the non-associating
Perturbed-Chain SAFT equation of state of Gross and Sadowski (2001). It
supports pure fluids and mixtures with explicit component parameters. No
compound database or non-standard Julia dependency is used.

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Segment
diameters are supplied in angstrom, energy parameters as epsilon/k in K, and
molar masses in g/mol. The implementation uses
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`N_A = 6.02214076e23 mol^-1`.

Association and polar contributions are intentionally outside scope.

## Example

```julia
include("src/TitanPCSAFT.jl")
using .TitanPCSAFT

T = 298.15
P = 2.0e6
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
molar_mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

state = evaluate_state(
    T, P, x, m, sigma, epsilon, molar_mass, kij, "stable"
)

fixed_density = evaluate_pressure(
    T, state.rho_mol_m3, x, m, sigma, epsilon, kij
)
```

For a binary bubble point:

```julia
bubble = bubble_point(
    110.0, [0.2, 0.8], m, sigma, epsilon, molar_mass, kij
)
```

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"` as its phase
selector. It reports molar and mass densities, compressibility, residual
Helmholtz energy, residual enthalpy, fixed-volume residual entropy, fugacity
coefficients, and convergence status. Density roots are bracketed over the
physical packing-fraction interval; the stable root minimizes residual Gibbs
energy at fixed temperature, pressure, and composition.

The implementation was self-reviewed against the supplied Gross-Sadowski
equations, including the temperature-dependent hard-sphere diameter,
BMCSL hard-chain reference, one-fluid dispersion mixing rules, analytic
pressure expression, numerical residual chemical potentials, and
fixed-density temperature derivatives for caloric residuals.