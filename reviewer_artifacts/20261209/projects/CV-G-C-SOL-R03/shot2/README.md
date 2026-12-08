# PCSAFT.jl

This project implements the non-associating perturbed-chain SAFT equation
of state described by Gross and Sadowski, *Ind. Eng. Chem. Res.* 40
(2001), 1244–1260.

The implementation supports pure fluids and binary mixtures using explicit
component parameters. Association and polar contributions are outside its
scope.

## Interface

The manifest `submission.toml` exposes:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

Load the module with:

    include("src/PCSAFT.jl")
    using .PCSAFT

## Units

External quantities use SI units except for `sigma_A`, which is supplied
in angstrom:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K
- molar-mass input: g/mol

The implementation uses
`R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`.

Compositions are validated and normalized. The interaction matrix must be
symmetric with a zero diagonal.

`Sres_J_mol_K` follows the residual Helmholtz-energy convention at the
evaluated density:

    Sres/R = -T*(partial ares/partial T)_rho,x - ares

This is consistent with the supplied public-property convention. The
pressure-coordinate entropy transformation would add `R*log(Z)` and is
not applied to the returned field.

## State example

    result = evaluate_state(
        298.15,
        1.0e6,
        [0.5, 0.5],
        [1.2414, 1.0],
        [3.2992, 3.7039],
        [89.223, 150.03],
        [28.0134, 16.0425],
        [0.0 0.03; 0.03 0.0],
        "stable",
    )

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`.
The state result includes both contract density names and descriptive
density aliases, compressibility, residual properties, fugacity
coefficients, and a convergence flag.

## Fixed-density pressure example

    result = evaluate_pressure(
        298.15,
        400.0,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        zeros(1, 1),
    )

## Binary bubble-point example

    result = bubble_point(
        300.0,
        [0.4, 0.6],
        [1.0, 2.0020],
        [3.7039, 3.6184],
        [150.03, 208.11],
        [16.0425, 44.0956],
        zeros(2, 2),
    )

Density roots are bracketed over the physical packing-fraction interval.
The stable selector compares homogeneous Gibbs-energy criteria. Fugacity
and caloric derivatives are calculated from the residual Helmholtz
energy. Invalid inputs raise clear exceptions, while unsuccessful
numerical calculations return `converged=false`.