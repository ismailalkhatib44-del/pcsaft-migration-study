# PCSAFT.jl

A self-contained implementation of the original Gross–Sadowski (2001) non-associating PC-SAFT equation of state. It supports pure fluids and binary mixtures using explicit component parameters and has no third-party dependencies.

## Units and constants

- Temperature: K
- Pressure: Pa
- Molar density: mol/m³
- Mass density: kg/m³
- Segment diameter `sigma_A`: Å
- `epsilon_K`: ε/k in K
- Molar mass: g/mol
- Residual Helmholtz energy and enthalpy: J/mol
- Residual entropy: J/(mol K)

The implementation uses `R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant `N_A = 6.02214076e23 mol⁻¹`.

`Sres_J_mol_K` follows the constant-density residual convention represented by the supplied reference results. Fugacity coefficients use the constant-pressure departure convention.

## Usage

Load the module:

    include("src/PCSAFT.jl")
    using .PCSAFT

Evaluate methane at 298.15 K and 1 MPa:

    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mass = [16.0425]
    kij = zeros(1, 1)

    state = evaluate_state(
        298.15, 1.0e6, [1.0], m, sigma, epsilon, mass, kij, "stable"
    )

Evaluate pressure at a specified molar density:

    fixed_density = evaluate_pressure(
        298.15, 411.0, [1.0], m, sigma, epsilon, kij
    )

Calculate a binary bubble point:

    result = bubble_point(
        T, x_liquid, m, sigma, epsilon, molar_mass, kij
    )

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"`. It returns molar density, mass density, compressibility factor, residual properties, fugacity coefficients, and a `converged` flag.

Density roots are bracketed over the physical packing-fraction interval. Mechanically unstable roots are rejected. Bubble calculations require distinct liquid and vapor densities. Invalid dimensions, nonpositive inputs, invalid compositions, nonsymmetric interaction matrices, and nonzero interaction-matrix diagonals raise clear errors.