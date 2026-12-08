# PCSAFT.jl

This project is a self-contained Julia implementation of the non-associating
Gross-Sadowski perturbed-chain SAFT equation of state for one- and
two-component systems. It uses only Julia standard language facilities.

The implementation includes the hard-sphere, hard-chain, and dispersion
contributions described in Gross and Sadowski, *Ind. Eng. Chem. Res.* **40**
(2001), 1244-1260. Association and polar contributions are not included.

## Conventions

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)
- `sigma_A`: angstrom
- `epsilon_K`: epsilon/k in K
- molar mass input: g/mol

The implementation uses
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`N_A = 6.02214076e23 mol^-1`. Molecular number density is evaluated internally
in inverse cubic angstroms.

Inputs are explicit component parameters. No compound-name database or
case-specific lookup is used.

## Loading

```julia
include("src/PCSAFT.jl")
using .PCSAFT
```

## Fixed-density pressure

```julia
T = 298.15
rho = 411.0
x = [1.0]
m = [1.0]
sigma = [3.7039]
epsilon = [150.03]
kij = zeros(1, 1)

result = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
```

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

```julia
state = evaluate_state(
    298.15,                 # K
    1.0e6,                  # Pa
    [1.0],                  # composition
    [1.0],                  # segment number
    [3.7039],               # angstrom
    [150.03],               # K
    [16.0425],              # g/mol
    zeros(1, 1),
    "stable"
)
```

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`. The returned fields are
`rho_mol_m3`, `rho_mass_kg_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`,
`Sres_J_mol_K`, `phi`, `lnphi`, and `converged`.

When several density roots exist, vapor and liquid select the lowest- and
highest-density roots. Stable selection uses the minimum residual Gibbs
criterion at fixed temperature, pressure, and composition.

## Binary bubble point

```julia
kij = [0.0 0.0; 0.0 0.0]
bubble = bubble_point(
    423.15,
    [0.5, 0.5],
    [1.0, 2.0020],
    [3.7039, 3.6184],
    [150.03, 208.11],
    [16.0425, 44.0956],
    kij
)
```

The result contains `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.

## Validation and failure behavior

Compositions must be finite, nonnegative, and sum to one. Component arrays
must have matching lengths, molecular parameters must be positive, and `kij`
must be finite, symmetric, and have a zero diagonal. Nonpositive
temperatures, pressures, and fixed densities are rejected with clear
exceptions.

A valid but unsolved density or phase-equilibrium calculation returns
`converged = false` with `NaN` numerical results. Bubble calculations above
the mixture critical region may therefore return a clean nonconvergence
result rather than a spurious single-phase solution.