# GrossPCSAFT

A self-contained Julia implementation of the non-associating
Gross–Sadowski (2001) PC-SAFT equation of state for pure fluids and binary
mixtures. It requires only Julia's base and standard-library environment.

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Segment
diameters are supplied in angstrom, and energy parameters are
`epsilon/k` in kelvin. The implementation uses
`R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`.

Load the module:

    include("src/GrossPCSAFT.jl")
    using .GrossPCSAFT

Evaluate a methane state:

    T = 298.15
    P = 1.0e6
    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mw = [16.0425]
    kij = zeros(1, 1)

    state = evaluate_state(T, P, x, m, sigma, epsilon, mw, kij, "stable")
    fixed = evaluate_pressure(T, state.rho_mol_m3,
                              x, m, sigma, epsilon, kij)

Evaluate a binary bubble point:

    xliq = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    bubble = bubble_point(110.0, xliq, m, sigma, epsilon, mw, kij)

`evaluate_state` returns molar and mass density, compressibility factor,
residual Helmholtz energy, residual enthalpy, residual entropy, fugacity
coefficients, logarithmic fugacity coefficients, and a convergence flag.
Phase choices are `"stable"`, `"vapor"`, and `"liquid"`.

The returned residual entropy follows the supplied public-reference
convention at specified density and temperature:

    Sres/R = -T * (partial ares / partial T)_rho,x - ares

Thus it does not include the additional `R*ln(Z)` transformation used when
expressing residual entropy on the pressure-temperature convention.

`evaluate_pressure` evaluates pressure, compressibility, and residual
Helmholtz energy at a specified molar density.

`bubble_point` solves the component-fugacity equalities using the
highest-density liquid root and lowest-density vapor root and returns the
pressure, normalized vapor composition, both phase densities, and a
convergence flag.

The implementation follows Appendix A of Gross and Sadowski, including the
temperature-dependent Barker–Henderson diameter, Lorentz–Berthelot combining
rules with symmetric `kij`, and the published universal dispersion
coefficients. Density roots are bracketed below the hard-sphere
closest-packing limit. Thermodynamic temperature and unrestricted
composition derivatives are evaluated from the residual Helmholtz energy.
Input dimensions, positivity, composition normalization, zero `kij`
diagonals, and `kij` symmetry are checked explicitly.