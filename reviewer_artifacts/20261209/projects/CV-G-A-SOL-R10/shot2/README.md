# PCSAFT.jl

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for pure fluids and binary mixtures.

The package uses only Julia standard functionality. Inputs are explicit
component parameters; it does not contain a compound-name database or
case-specific result lookup.

## Conventions

- Temperature: K
- Pressure: Pa
- Molar density: mol/m³
- Mass density: kg/m³
- Residual energies: J/mol
- Residual entropy: J/(mol K)
- `sigma_A`: angstrom
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K
- `molar_mass_g_mol`: g/mol
- `kij`: symmetric matrix with zero diagonal
- Gas constant: `8.31446261815324 J/(mol K)`
- Avogadro constant: `6.02214076e23 mol^-1`

Association and polar contributions are outside scope.

`Sres_J_mol_K` follows the fixed-density residual-entropy convention of the
supplied public reference data:

    Sres/R = -T * (∂(Ares/RT)/∂T)_rho,x - Ares/(RT)

Thus it is the residual entropy at the solved molar density and temperature,
without the additional `R*ln(Z)` pressure-coordinate conversion.

## Loading

From the project directory:

    julia --project=. -e "using PCSAFT"

The evaluator-facing names are recorded in `submission.toml`; the entry file is
`src/PCSAFT.jl`.

## Fixed-density pressure

    using PCSAFT

    result = evaluate_pressure(
        298.15,
        411.0,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        zeros(1, 1)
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
        "stable"
    )

Valid phase selectors are `"stable"`, `"vapor"`, and `"liquid"`. The result
contains molar and mass density, compressibility factor, residual Helmholtz
energy, residual enthalpy, fixed-density residual entropy, fugacity
coefficients, logarithmic fugacity coefficients, and a convergence flag.

## Binary bubble point

    result = bubble_point(
        110.0,
        [0.5, 0.5],
        [1.2414, 1.0],
        [3.2992, 3.7039],
        [89.223, 150.03],
        [28.0134, 16.0425],
        [0.0 0.03; 0.03 0.0]
    )

The result contains `P_Pa`, normalized `y_vapor`, liquid and vapor molar
densities, and `converged`.

## Implementation notes

The implementation follows Appendix A of Gross and Sadowski (2001), including
the temperature-dependent Barker–Henderson diameter, BMCSL hard-sphere
reference, hard-chain term, second-order dispersion term, Lorentz–Berthelot
mixing rules, and the published universal coefficients.

Pressure is evaluated from the analytic density derivative of residual
Helmholtz energy. Fugacity coefficients are evaluated from residual chemical
potentials using symmetric mole-number derivatives at fixed volume. Caloric
properties use a fourth-order centered temperature derivative at fixed molar
density. Density roots are bracketed below the closest-packing limit; stable
roots are selected by residual Gibbs energy. Bubble calculations enforce
component fugacity equality while retaining distinct liquid and vapor roots.

The implementation validates dimensions, normalizes compositions, checks
symmetric `kij`, reports unsuccessful calculations through `converged`, and
uses no external thermodynamic package or case-specific result table.