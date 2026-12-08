# TitanPCSAFT

TitanPCSAFT is a self-contained Julia implementation of the non-associating PC-SAFT equation of state described by Gross and Sadowski (2001). It supports explicit one- and two-component parameters, homogeneous phase calculations, fixed-density pressure calculations, fugacity coefficients, and binary bubble points.

The implementation uses Julia Base only. External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are supplied in angstrom. Constants used are:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- maximum accepted packing fraction `η = 0.7405`

Load and evaluate a state:

    include("src/TitanPCSAFT.jl")
    using .TitanPCSAFT

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    molar_mass = [28.0134, 16.0425]
    x = [0.5, 0.5]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        298.15, 8.0e6, x, m, sigma, epsilon, molar_mass, kij, "stable"
    )

Fixed-density calculation:

    pressure = evaluate_pressure(
        298.15, 3431.49, x, m, sigma, epsilon, kij
    )

Binary bubble point:

    bubble = bubble_point(
        110.0, [0.5, 0.5], m, sigma, epsilon, molar_mass, kij
    )

`evaluate_state` returns molar density, mass density, `Z`, residual Helmholtz energy, residual enthalpy, residual entropy, `lnphi`, `phi`, and `converged`. Both contract density keys and descriptive aliases are included.

Inputs are checked for valid dimensions, positive thermodynamic parameters, normalized nonnegative compositions, and symmetric zero-diagonal `kij` matrices. Density roots are bracketed over physical packing fractions. Vapor and liquid requests select the lowest and highest density roots; stable-state selection compares molar Gibbs criteria. Bubble calculations require distinct positive liquid and vapor roots and report unsuccessful calculations using `converged=false`.

The repaired implementation uses an internal Base-only dot product for mixture averages and bubble-point summations, avoiding the undeclared `LinearAlgebra.dot` dependency that prevented state and bubble evaluations in the prior artifact.