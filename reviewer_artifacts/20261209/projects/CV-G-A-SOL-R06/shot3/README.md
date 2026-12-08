# PCSAFT.jl

A self-contained Julia implementation of the non-associating
Gross–Sadowski PC-SAFT equation of state for pure fluids and binary
mixtures. It uses only Julia Base.

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K).
Segment diameters are the sole exception and are supplied in angstrom.
Energy parameters are epsilon/k in kelvin.

Constants:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- Maximum accepted packing fraction: `0.7404`

Load the project with:

    include("src/PCSAFT.jl")
    using .PCSAFT

Fixed-density pressure:

    result = evaluate_pressure(
        298.15,
        411.07,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        zeros(1, 1)
    )

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

Homogeneous state:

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
The returned residual entropy is the fixed-density residual entropy,
`-dAres/dT` at constant density and composition. The result also
contains molar and mass density, compressibility factor, residual
Helmholtz energy, residual enthalpy, fugacity coefficients, their
logarithms, and a convergence flag.

Binary bubble point:

    result = bubble_point(
        110.0,
        [0.5, 0.5],
        [1.2414, 1.0],
        [3.2992, 3.7039],
        [89.223, 150.03],
        [28.0134, 16.0425],
        [0.0 0.03; 0.03 0.0]
    )

The result contains pressure, normalized vapor composition, liquid and
vapor molar densities, and `converged`. Bubble calculations use
phase-root fugacity iteration with a simultaneous liquid-density,
vapor-density, and vapor-composition fallback for narrow coexistence
intervals.

Inputs are checked for consistent dimensions, finite positive physical
parameters, valid compositions, and symmetric zero-diagonal interaction
matrices. Association and polar contributions are outside scope.