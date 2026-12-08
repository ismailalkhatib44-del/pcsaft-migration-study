# PCSAFT.jl

A self-contained Julia implementation of the non-associating Gross–Sadowski
(2001) perturbed-chain SAFT equation of state. It supports pure fluids and
binary mixtures with explicit component parameters.

The implementation uses only Julia Base. Externally it uses K, Pa, mol/m³,
kg/m³, J/mol, and J/(mol K). Segment diameters are the sole exception and are
provided in angstrom. Constants are:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- `1 Å = 1e-10 m`

Association and polar contributions are intentionally outside scope.

## Loading

From the project root:

    include("src/PCSAFT.jl")
    using .PCSAFT

The callable names are recorded in `submission.toml`.

## Fixed-density pressure

    result = evaluate_pressure(
        300.0,                 # T, K
        1000.0,                # molar density, mol/m^3
        [1.0],                 # mole fractions
        [1.0],                 # segment numbers
        [3.7039],              # sigma, Å
        [150.03],              # epsilon/k, K
        zeros(1, 1)
    )

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

    state = evaluate_state(
        300.0, 1.0e6,
        [0.5, 0.5],
        [1.2414, 1.0],
        [3.2992, 3.7039],
        [89.223, 150.03],
        [28.0134, 16.0425],
        [0.0 0.03; 0.03 0.0],
        "stable"
    )

Use `"vapor"` or `"liquid"` to select the lowest- or highest-density root.
`"stable"` selects the root with minimum residual Gibbs energy. Returned
properties include molar and mass density, `Z`, residual Helmholtz energy,
enthalpy, entropy, `lnphi`, `phi`, and `converged`.

## Binary bubble point

    bubble = bubble_point(
        250.0, [0.4, 0.6],
        [1.0, 2.0020],
        [3.7039, 3.6184],
        [150.03, 208.11],
        [16.0425, 44.0956],
        zeros(2, 2)
    )

This returns pressure, normalized vapor composition, both phase densities,
and a convergence flag.

Inputs are checked for dimensions, finite positive thermodynamic parameters,
valid composition, and a symmetric zero-diagonal `kij`. Density solutions
are bracketed over the physical packing-fraction interval. Fugacity
coefficients and caloric properties are evaluated as thermodynamically
consistent derivatives of the residual Helmholtz energy.