# PCSAFT.jl

A self-contained Julia implementation of the non-associating
Perturbed-Chain Statistical Associating Fluid Theory equation of state
described by Gross and Sadowski (2001).

The implementation supports parameterized one- and two-component
systems. Association and polar contributions are intentionally outside
its scope. It uses no external packages or compound-name lookup tables.

## Units and conventions

Inputs and outputs use SI units except for `sigma_A`, which is supplied
in angstrom:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 angstrom = 1e-10 m`

`Ares_J_mol` and `Hres_J_mol` follow the Gross-Sadowski residual
Helmholtz and enthalpy definitions. `Sres_J_mol_K` is the residual
Helmholtz entropy, `-(d Ares/dT)` at fixed molar density and
composition, matching the supplied reference convention.

## Loading

From the project root:

    include("src/PCSAFT.jl")
    using .PCSAFT

The evaluator-facing function names are also declared in
`submission.toml`.

## Fixed-density pressure

    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    kij = [0.0 0.03; 0.03 0.0]

    p = evaluate_pressure(
        298.15,       # K
        3431.49,      # mol/m3
        x, m, sigma, epsilon, kij,
    )

The returned fields are `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

    state = evaluate_state(
        298.15,                   # K
        8.0e6,                    # Pa
        x,
        m,
        sigma,
        epsilon,
        [28.0134, 16.0425],       # g/mol
        kij,
        "stable",
    )

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`. The result contains
`rho_mol_m3`, `rho_kg_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`,
`Sres_J_mol_K`, `lnphi`, `phi`, and `converged`.

When several density roots exist, `"vapor"` selects the lowest-density
root and `"liquid"` selects the highest-density root. `"stable"` selects
the root with the lowest residual Gibbs energy at the requested
temperature, pressure, and composition.

## Binary bubble point

    bubble = bubble_point(
        110.0,
        [0.20, 0.80],
        m,
        sigma,
        epsilon,
        [28.0134, 16.0425],
        kij,
    )

The result contains `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.

Bubble-point calculations require distinct liquid and vapor density
solutions. Supercritical or otherwise unbracketed calculations return
`converged = false` with non-finite result fields.

Invalid dimensions, nonpositive thermodynamic inputs, invalid
compositions, and nonsymmetric or nonzero-diagonal `kij` matrices raise
clear argument errors. Numerical failures are reported through
`converged = false`.