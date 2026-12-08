# PCSAFT.jl

A self-contained Julia implementation of the non-associating Gross–Sadowski
(2001) PC-SAFT equation of state for pure fluids and binary mixtures.

The public entry points are:

- `evaluate_state`
- `evaluate_pressure`
- `bubble_point`

Only Julia standard functionality is used.

## Units and constants

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
`sigma_A` is supplied in angstrom, `epsilon_K` is epsilon/k in kelvin, and
molar masses are supplied in g/mol.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 Å³ = 1e-30 m³`

`Ares_J_mol` is residual Helmholtz energy. The caloric properties use the
Gross–Sadowski constant-density temperature derivative:

`Hres/(RT) = -T(∂a_res/∂T)_rho + Z - 1`

`Sres/R = -(a_res + T(∂a_res/∂T)_rho)`

## Loading

    include("src/PCSAFT.jl")
    using .PCSAFT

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
        "stable"
    )

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`.

## Fixed-density pressure

    result = evaluate_pressure(
        298.15,
        state.rho_mol_m3,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        zeros(1, 1)
    )

## Binary bubble point

    result = bubble_point(
        423.15,
        [0.5, 0.5],
        [1.0, 2.0020],
        [3.7039, 3.6184],
        [150.03, 208.11],
        [16.0425, 44.0956],
        zeros(2, 2)
    )

Density roots are bracketed over the physically admissible packing-fraction
interval. The numerical scan remains strictly below the close-packing bound,
so the bound itself is never passed to the equation evaluator. Mechanically
unstable roots are discarded, and the stable selector chooses the remaining
root with the lowest residual Gibbs energy.

Unsuccessful phase and bubble-point calculations return `converged = false`.
Invalid dimensions, nonpositive thermodynamic inputs, invalid compositions,
and nonsymmetric interaction matrices raise `ArgumentError`.