# PC-SAFT

Self-contained Julia implementation of the non-associating Perturbed-Chain
Statistical Associating Fluid Theory equation of state.

Only Julia standard-library functionality is used. Association and polar terms
are intentionally outside the supported scope.

## Functions

```julia
using PCSAFT

evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)

evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)

bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
```

`phase` is `"stable"`, `"vapor"`, or `"liquid"`.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
Segment diameters are supplied in angstroms. Segment energies are supplied as
epsilon/k in kelvin. Molar masses are supplied in g/mol.

The implementation uses `R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`; the internal Boltzmann constant is `R/N_A`.

The residual entropy returned by `evaluate_state` is the fixed-density
Helmholtz convention:

`Sres = (Hres - Ares) / T`.

Every result includes `converged`. If a physical density or bubble-point root
cannot be found, the result contains `converged = false` and `NaN` values.

Example:

```julia
using PCSAFT

T = 298.15
P = 1.0e6
x = [0.5, 0.5]
m = [1.2414, 1.0]
sigma = [3.2992, 3.7039]
epsilon = [89.223, 150.030]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]

result = evaluate_state(
    T, P, x, m, sigma, epsilon, mass, kij, "stable"
)

println(result.Z)
println(result.rho_mol_m3)
println(result.lnphi)
```