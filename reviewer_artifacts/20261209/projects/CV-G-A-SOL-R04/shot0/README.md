# GrossPCSAFT

A self-contained Julia implementation of the non-associating Gross–Sadowski
(2001) PC-SAFT equation of state. It supports pure fluids and binary mixtures
with explicit component parameters and symmetric binary interaction
parameters. Only the Julia standard library is required.

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Segment
diameters are the sole exception and are supplied in angstrom. Energy
parameters are `epsilon/k` in kelvin. The implementation uses
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`6.02214076e23 mol^-1`.

Load the module:

    include("src/GrossPCSAFT.jl")
    using .GrossPCSAFT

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
    fixed = evaluate_pressure(T, state.rho_mol_m3, x, m, sigma, epsilon, kij)

Binary bubble point:

    xliq = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mw = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    bubble = bubble_point(110.0, xliq, m, sigma, epsilon, mw, kij)

`evaluate_state` returns molar density, compressibility factor, residual
Helmholtz energy, residual enthalpy, residual entropy, fugacity coefficients,
their logarithms, and a convergence flag. Phase choices are `"stable"`,
`"vapor"`, and `"liquid"`. `evaluate_pressure` evaluates the EOS at a fixed
molar density. `bubble_point` solves equality of component fugacities using
the lowest-density vapor and highest-density liquid roots.

The implementation follows Appendix A of Gross and Sadowski, including the
temperature-dependent Barker–Henderson diameter and the published universal
dispersion coefficients. Density roots are bracketed below the hard-sphere
closest-packing limit. Thermodynamic temperature and composition derivatives
are evaluated from the residual Helmholtz energy. Input dimensions,
composition, positivity, and `kij` symmetry are checked explicitly.

Reasoning-based self-checks covered module/API consistency, ideal-gas limits,
pressure reconstruction, normalized compositions, pure and binary parameter
paths, phase-root ordering, and fugacity-based bubble convergence.