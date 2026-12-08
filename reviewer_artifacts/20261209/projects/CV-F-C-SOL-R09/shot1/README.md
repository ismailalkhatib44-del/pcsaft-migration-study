# PCSAFT.jl

A self-contained Julia implementation of the non-associating Gross–Sadowski PC-SAFT equation of state for pure fluids and mixtures. It uses only Julia Base and accepts explicit component parameters.

## Conventions

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). `sigma_A` is supplied in angstrom and `epsilon_K` is ε/kB in kelvin.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- `epsilon_ij = sqrt(epsilon_i*epsilon_j)*(1-kij)`

Association and polar contributions are outside scope. Residual entropy follows the fixed-volume convention:

`Sres = -R*(a_res + T*(∂a_res/∂T)_rho,x)`.

## Loading

    include("src/PCSAFT.jl")
    using .PCSAFT

The manifest is `submission.toml`, and the entry file is `src/PCSAFT.jl`.

## Interfaces

Fixed-density pressure:

    result = evaluate_pressure(
        298.15, 411.0, [1.0], [1.0], [3.7039], [150.03], zeros(1, 1)
    )

Homogeneous state:

    state = evaluate_state(
        298.15, 1.0e6,
        [1.0], [1.0], [3.7039], [150.03], [16.0425],
        zeros(1, 1), "stable"
    )

Binary bubble point:

    bubble = bubble_point(
        423.15,
        [0.5, 0.5],
        [1.0, 2.0020],
        [3.7039, 3.6184],
        [150.03, 208.11],
        [16.0425, 44.0956],
        zeros(2, 2)
    )

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"`. It returns both contract density names and compatibility aliases: `rho_mol_m3`, `molar_density_mol_m3`, `rho_mass_kg_m3`, and `mass_density_kg_m3`.

Inputs are checked for valid dimensions, positive thermodynamic quantities and component parameters, normalized nonnegative compositions, symmetric interaction matrices, and zero interaction-matrix diagonals. Unsuccessful physical solves return `converged=false`.