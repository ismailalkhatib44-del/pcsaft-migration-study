# PCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state for pure fluids and binary mixtures.

The implementation accepts explicit component parameters and uses only Julia standard libraries. Association and polar terms are outside scope.

## Discovery

`submission.toml` identifies:

- entry file: `src/PCSAFT.jl`
- module: `PCSAFT`
- homogeneous-state function: `evaluate_state`
- fixed-density function: `evaluate_pressure`
- binary bubble-point function: `bubble_point`

## Units

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Segment diameters are supplied in angstrom, epsilon values as epsilon/k in K, and molar masses in g/mol.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 angstrom = 1e-10 m`

The unlike-segment energy is calculated using:

`epsilon_ij = sqrt(epsilon_i * epsilon_j) * (1 - kij)`

## Example

    include("src/PCSAFT.jl")
    using .PCSAFT

    T = 298.15
    P = 2.0e6
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    molar_mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]

    state = evaluate_state(
        T, P, x, m, sigma, epsilon, molar_mass, kij, "stable"
    )

    fixed_density = evaluate_pressure(
        T, 800.0, x, m, sigma, epsilon, kij
    )

    bubble = bubble_point(
        110.0, [0.2, 0.8], m, sigma, epsilon, molar_mass, kij
    )

`"stable"` selects the pressure root with the lowest residual Gibbs energy. `"vapor"` and `"liquid"` select the lowest- and highest-density roots.

The repaired project explicitly declares and imports the `LinearAlgebra` standard library used for `diag` and `dot`. This prevents state evaluations from failing before returning their required fields.