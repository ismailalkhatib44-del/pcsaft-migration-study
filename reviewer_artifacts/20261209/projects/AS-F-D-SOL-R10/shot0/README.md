# PCSAFT

A self-contained Julia implementation of the non-associating
Gross–Sadowski PC-SAFT equation of state for one- and two-component
systems. It uses only Julia standard-library functionality.

## Conventions

Inputs use K, Pa, mol/m³, g/mol, and angstrom for `sigma_A`. Energies
returned by the state interface use J/mol and entropy uses J/(mol K).

The constants are:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 m = 1e10 angstrom`

`epsilon_K` means epsilon divided by Boltzmann's constant, in K.
`kij` must be a symmetric matrix with a zero diagonal. Compositions are
normalized internally after validation.

`Sres_J_mol_K` is the residual entropy relative to an ideal gas at the
same temperature and molar density. This convention matches the supplied
reference results.

## Loading

From the project root:

    include("src/PCSAFT.jl")
    using .PCSAFT

The submission manifest identifies `src/PCSAFT.jl`, module `PCSAFT`,
and the three public functions.

## Fixed-density pressure

    result = evaluate_pressure(
        298.15,
        400.0,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        zeros(1, 1),
    )

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

    result = evaluate_state(
        298.15,
        1.0e6,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        [16.0425],
        zeros(1, 1),
        "stable",
    )

The phase argument is `"stable"`, `"vapor"`, or `"liquid"`. Stable-root
selection minimizes residual Gibbs energy among pressure roots. The
result contains molar density, compressibility factor, residual
Helmholtz energy, residual enthalpy, residual entropy, fugacity
coefficients, their logarithms, and `converged`.

## Binary bubble point

    result = bubble_point(
        423.15,
        [0.5, 0.5],
        [1.0, 2.0020],
        [3.7039, 3.6184],
        [150.03, 208.11],
        [16.0425, 44.0956],
        [0.0 0.0; 0.0 0.0],
    )

The result contains bubble pressure, normalized vapor composition,
liquid and vapor molar densities, and `converged`.

Invalid dimensions or physical inputs raise `ArgumentError`.
Unresolved density or phase-equilibrium calculations return
`converged = false` with non-finite numerical fields.