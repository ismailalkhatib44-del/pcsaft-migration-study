# PCSAFT.jl

A self-contained Julia implementation of the original non-associating
Gross–Sadowski PC-SAFT equation of state for one- and two-component
systems.

The implementation uses only Julia Base. It includes hard-sphere,
hard-chain, and dispersion contributions. Association and polar terms are
outside its scope.

## Units and constants

External quantities use:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol
- `sigma_A`: Å

The implementation uses `R = 8.31446261815324 J/(mol K)` and the exact SI
Avogadro constant `N_A = 6.02214076e23 mol⁻¹`. Internal segment number
density is expressed in Å⁻³.

`Sres_J_mol_K` follows the fixed-volume residual-entropy convention used
by the supplied public reference data:

`Sres/R = -T*(∂a_res/∂T)_rho,x - a_res`.

The pressure-coordinate entropy described by equations A.47–A.48 is
obtained by adding `R*log(Z)`.

## Usage

```julia
using PCSAFT

T = 298.15
P = 1.0e6
x = [1.0]
m = [1.0]
sigma_A = [3.7039]
epsilon_K = [150.03]
molar_mass_g_mol = [16.0425]
kij = zeros(1, 1)

state = evaluate_state(
    T, P, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, "stable"
)

fixed_density = evaluate_pressure(
    T, 1000.0, x, m, sigma_A, epsilon_K, kij
)
```

A binary bubble point uses the same explicit parameter arrays:

```julia
bubble = bubble_point(
    300.0,
    [0.5, 0.5],
    [1.0, 2.0020],
    [3.7039, 3.6184],
    [150.03, 208.11],
    [16.0425, 44.0956],
    [0.0 0.0; 0.0 0.0]
)
```

`evaluate_state` accepts `"vapor"`, `"liquid"`, or `"stable"`. Vapor and
liquid select the lowest- and highest-density roots, respectively.
Stable selection minimizes residual molar Gibbs energy among available
roots.

The state result contains molar and mass density, compressibility factor,
residual Helmholtz energy, residual enthalpy, residual entropy, fugacity
coefficients, logarithmic fugacity coefficients, and a convergence flag.

Inputs are composition-normalized. Invalid dimensions, nonpositive
thermodynamic inputs, negative compositions, nonsymmetric `kij`, and
nonzero `kij` diagonal entries raise clear errors. Calculations that
cannot establish a valid physical root return `converged = false`.

The implementation uses the corrected inverse form of equation A.11
identified in the supplied Gross reference implementation. Fugacity
coefficients are obtained from constant-volume composition derivatives
of the residual Helmholtz energy, and caloric properties use its
constant-density temperature derivative.