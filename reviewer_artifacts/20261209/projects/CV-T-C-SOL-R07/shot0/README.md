# PCSAFTTitan

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for pure fluids and binary mixtures. It uses only
Julia Base and accepts explicit component parameters rather than compound
names.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment
diameters (`sigma_A`) are supplied in angstrom and energy parameters
(`epsilon_K`) as ε/kB in kelvin. The implementation uses
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`N_A = 6.02214076e23 mol^-1`.

## Load and evaluate a state

```julia
include("src/PCSAFTTitan.jl")
using .PCSAFTTitan

m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.03]
molar_mass = [28.0134, 16.0425]
x = [0.5, 0.5]
kij = [0.0 0.03; 0.03 0.0]

s = evaluate_state(
    298.15, 8.0e6, x, m, sigma, epsilon, molar_mass, kij, "stable"
)
```

The state result contains molar and mass density, `Z`, residual Helmholtz
energy, residual enthalpy, residual entropy, fugacity coefficients, and a
`converged` flag. Use `"vapor"` or `"liquid"` to select a metastable phase
root explicitly.

At fixed density:

```julia
p = evaluate_pressure(298.15, 3400.0, x, m, sigma, epsilon, kij)
```

For an isothermal binary bubble point:

```julia
b = bubble_point(110.0, x, m, sigma, epsilon, molar_mass, kij)
```

Inputs with inconsistent dimensions, invalid compositions, nonpositive
thermodynamic variables, nonsymmetric interaction matrices, or nonzero
interaction-matrix diagonals raise `ArgumentError` or `DimensionMismatch`.
Numerical failures return `converged=false` and non-finite result fields.

The implementation follows the supplied Gross–Sadowski equations for the
temperature-dependent segment diameter, BMCSL hard-sphere reference,
hard-chain contribution, one-fluid dispersion mixing rules, pressure, and
residual chemical potential. Density roots are bracketed over the physical
packing-fraction interval; caloric properties use centered temperature
derivatives at fixed molar density.