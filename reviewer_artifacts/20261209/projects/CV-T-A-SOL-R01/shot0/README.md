# PCSAFT.jl

A self-contained Julia implementation of the non-associating
Perturbed-Chain SAFT equation of state described by Gross and Sadowski
(2001). It supports arbitrary explicit parameters for pure fluids and
binary mixtures. Association and polar contributions are intentionally
outside scope.

The implementation uses only Julia Base. External units are kelvin,
pascal, mol/m³, kg/m³, joule/mol, and joule/(mol K). Segment diameters
are the sole exception and are supplied in angstrom. Constants are
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`N_A = 6.02214076e23 mol⁻¹`.

Load the project with:

    using PCSAFT

Example methane state:

    T = 298.15
    P = 1.0e6
    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mw = [16.0425]
    kij = zeros(1, 1)
    state = evaluate_state(T, P, x, m, sigma, epsilon, mw, kij, "stable")

Fixed-density evaluation:

    result = evaluate_pressure(T, 411.0, x, m, sigma, epsilon, kij)

Binary N2/methane bubble point:

    xb = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    bubble = bubble_point(110.0, xb, m, sigma, epsilon, mw, kij)

`evaluate_state` returns molar density, compressibility, residual
Helmholtz energy, residual enthalpy, fixed-volume residual entropy,
fugacity coefficients, and convergence information. The `"vapor"` and
`"liquid"` phase selectors choose the lowest- and highest-density roots;
`"stable"` compares residual Gibbs energies among the roots.

Inputs are checked for dimensions, positivity, normalized composition,
and symmetric zero-diagonal interaction matrices. Density roots are
bracketed over the physical packing-fraction domain. Bubble calculations
combine fugacity-coefficient iteration with a damped two-variable
Newton refinement and report failure through `converged = false`.