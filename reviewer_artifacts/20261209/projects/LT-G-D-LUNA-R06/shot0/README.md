# PC-SAFT Julia implementation

This project implements the non-associating perturbed-chain SAFT equation of state of Gross and Sadowski (2001) for one- and two-component systems.

Only Julia standard-library functionality is used. Components are supplied explicitly; no compound-name database is included.

## Units

- `T_K`: K
- `P_Pa`: Pa
- `rho_mol_m3`: mol/m³
- `sigma_A`: Å
- `epsilon_K`: ε/k in K
- `molar_mass_g_mol`: g/mol
- energies: J/mol
- entropies: J/(mol K)

The implementation uses

```text
R = 8.31446261815324 J/(mol K)
N_A = 6.02214076e23 mol^-1
```

## Homogeneous state

```julia
include("src/PCSAFT.jl")
using .PCSAFT

m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
mass = [16.0425]
kij = reshape([0.0], 1, 1)

s = evaluate_state(
    298.15, 1.0e6, [1.0], m, sigma, epsilon, mass, kij, "stable"
)

println(s.rho_mol_m3)
println(s.Z)
println(s.lnphi)
```

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`. The result includes:

- `rho_mol_m3`
- `mass_density_kg_m3`
- `Z`
- `Ares_J_mol`
- `Hres_J_mol`
- `Sres_J_mol_K`
- `phi`
- `lnphi`
- `converged`

A numerical failure is reported with `converged = false` and `NaN` numerical fields.

## Fixed-density pressure

```julia
rho = 400.0
p = evaluate_pressure(
    298.15, rho, [1.0], m, sigma, epsilon, kij
)

println(p.P_Pa)
println(p.Z)
println(p.Ares_J_mol)
```

## Binary bubble point

```julia
m = [1.0, 2.0020]
sigma = [3.7039, 3.6184]
epsilon = [150.03, 208.11]
mass = [16.0425, 44.0956]
kij = [0.0 0.0; 0.0 0.0]

b = bubble_point(
    423.15, [0.5, 0.5], m, sigma, epsilon, mass, kij
)

println(b.P_Pa)
println(b.y_vapor)
println(b.rho_liquid_mol_m3)
println(b.rho_vapor_mol_m3)
println(b.converged)
```

The bubble calculation iterates vapor composition from fugacity equality and solves the scalar bubble-pressure condition with a safeguarded logarithmic pressure search.

The code follows the supplied Gross–Sadowski PC-SAFT equations, including temperature-dependent collision diameters, hard-chain reference terms, dispersion power-series coefficients, conventional segment mixing rules, and residual thermodynamic properties. Association and polar contributions are intentionally outside scope.