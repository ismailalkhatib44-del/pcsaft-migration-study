# PCSAFTTitan

Self-contained Julia implementation of the non-associating
Gross–Sadowski PC-SAFT equation of state for one- and two-component
systems. It uses only Julia Base and contains no compound database,
case-specific behavior, or external thermodynamic dependency.

## Units

Inputs and outputs use SI units: K, Pa, mol/m³, kg/m³, J/mol, and
J/(mol K). `sigma_A` is supplied in ångström, and `epsilon_K` is
`epsilon/k_B` in kelvin. Molar masses are supplied in g/mol.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- `1 Å = 1e-10 m`

Association and polar terms are outside scope.

## Loading

    include("src/PCSAFTTitan.jl")
    using .PCSAFTTitan

The callable entry points are declared in `submission.toml`.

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

The result provides `rho_mol_m3`, its alias
`molar_density_mol_m3`, `mass_density_kg_m3`, `Z`,
`Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, `phi`,
and `converged`. The phase selector may be `"stable"`, `"vapor"`,
or `"liquid"`.

## Fixed-density pressure

    result = evaluate_pressure(
        298.15,
        411.0,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        zeros(1, 1),
    )

The result provides `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Binary bubble point

    result = bubble_point(
        110.0,
        [0.20, 0.80],
        [1.2414, 1.0],
        [3.2992, 3.7039],
        [89.223, 150.03],
        [28.0134, 16.0425],
        [0.0 0.03; 0.03 0.0],
    )

The result provides `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.

Invalid dimensions, nonpositive thermodynamic inputs, invalid
compositions, and nonsymmetric interaction matrices raise
`ArgumentError`. Well-formed calculations that do not obtain a
physical solution return `converged=false` with nonfinite result
fields.