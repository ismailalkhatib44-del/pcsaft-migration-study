# PCSAFTTitan.jl

A self-contained Julia implementation of the non-associating perturbed-chain
SAFT equation of state of Gross and Sadowski (2001). It supports explicit
one- and two-component parameters, homogeneous pressure/density calculations,
fugacity coefficients, residual properties, and binary bubble points.

The implementation uses only Julia Base. Association and polar contributions
are outside its scope.

## Units and constants

Inputs and outputs use SI units except for `sigma_A`, which is in angstrom:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)
- `epsilon_K`: epsilon/k_B in K
- molar mass input: g/mol

The constants are:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`

`Ares_J_mol` is residual Helmholtz energy. `Hres_J_mol` follows
Gross and Sadowski's Helmholtz derivative relation. `Sres_J_mol_K` is the
isochoric residual entropy, `-(partial Ares/partial T)_V,x`.

## Loading

    julia --project=. -e 'using PCSAFTTitan'

The evaluator entry points are declared in `submission.toml`; the entry file is
`src/PCSAFTTitan.jl`.

## Fixed-density pressure

    using PCSAFTTitan

    result = evaluate_pressure(
        298.15,
        411.0,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        zeros(1, 1),
    )

## Homogeneous state

    state = evaluate_state(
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

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`. The result
contains molar and mass density, compressibility factor, residual properties,
fugacity coefficients, packing fraction, and a convergence flag.

## Binary bubble point

    bubble = bubble_point(
        110.0,
        [0.2, 0.8],
        [1.2414, 1.0],
        [3.2992, 3.7039],
        [89.223, 150.03],
        [28.0134, 16.0425],
        [0.0 0.03; 0.03 0.0],
    )

Inputs are validated for dimensions, normalization, positivity, symmetry, and
a zero interaction-parameter diagonal. Unsuccessful phase or bubble-point
searches return `converged = false` and nonphysical scalar outputs as `NaN`.

The repair removes reliance on an undeclared linear-algebra function and keeps
the density-root scan strictly below the model's maximum packing fraction.
Runtime compilation and numerical self-checks were not available inside the
frozen delivery environment.