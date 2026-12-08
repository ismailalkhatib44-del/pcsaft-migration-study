# PCSAFT.jl

This project implements the non-associating Gross–Sadowski (2001)
perturbed-chain SAFT equation of state for one- and two-component systems.
It uses only the Julia standard runtime and accepts explicit component
parameters.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
`sigma_A` is supplied in ångström and `epsilon_K` is epsilon/k in K.
The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- the Table 1 universal dispersion constants from Gross and Sadowski
- Lorentz–Berthelot combining rules with
  `epsilon_ij = sqrt(epsilon_i*epsilon_j)*(1-kij)`

Load the module directly:

    include("src/PCSAFT.jl")
    using .PCSAFT

## Fixed-density pressure

    result = evaluate_pressure(
        298.15,
        400.0,
        [1.0],
        [1.2414],
        [3.2992],
        [89.223],
        zeros(1, 1)
    )

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

    state = evaluate_state(
        298.15,
        1.0e6,
        [1.0],
        [1.2414],
        [3.2992],
        [89.223],
        [28.0134],
        zeros(1, 1),
        "stable"
    )

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`. The
returned object contains `rho_mol_m3`, `rho_mass_kg_m3`, `Z`,
`Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, `phi`, and
`converged`. `Sres_J_mol_K` is the constant-volume residual entropy
obtained directly from the residual Helmholtz energy,
`-R*(a_res + T*(da_res/dT)_rho,x)`.

Vapor and liquid selectors choose the lowest- and highest-density
pressure roots. Stable selection uses the lowest molar Gibbs-energy
root at the specified composition.

## Binary bubble point

    bubble = bubble_point(
        298.15,
        [0.5, 0.5],
        [1.2414, 1.0],
        [3.2992, 3.7039],
        [89.223, 150.03],
        [28.0134, 16.0425],
        [0.0 0.03; 0.03 0.0]
    )

The result contains `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. Bubble
calculations enforce equality of component fugacities and reject
iterations that do not contain distinct liquid and vapor roots.

Invalid dimensions, nonpositive thermodynamic inputs, invalid
compositions, nonsymmetric interaction matrices, and nonzero `kij`
diagonals raise `ArgumentError`. Numerical failures are reported with
`converged = false`.