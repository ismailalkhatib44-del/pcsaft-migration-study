# GrossPCSAFT

GrossPCSAFT is a self-contained Julia implementation of the original
non-associating Gross-Sadowski PC-SAFT equation of state. It supports pure
fluids and binary mixtures with explicit component parameters and symmetric
binary interaction parameters.

The public API is declared in `submission.toml`:

- `evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)`
- `evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K).
Segment diameters are the explicit exception and are supplied in angstrom.
`epsilon_K` means epsilon/k in kelvin. Molar masses are supplied in g/mol.

The implementation uses `R = 8.31446261815324 J/(mol K)` and the exact SI
Avogadro constant `N_A = 6.02214076e23 mol^-1`. It has no non-standard
dependencies.

`Sres_J_mol_K` follows the constant-volume residual-entropy convention used
by the supplied public reference:
`Sres/R = -T*(partial ares/partial T)_rho,x - ares`.
The pressure-based residual entropy from Appendix A.48 is obtained by adding
`R*log(Z)`.

Example:

    include("src/GrossPCSAFT.jl")
    using .GrossPCSAFT

    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    mass = [16.0425]
    x = [1.0]
    kij = zeros(1, 1)

    state = evaluate_state(
        298.15, 1.0e6, x, m, sigma, epsilon, mass, kij, "stable"
    )

    fixed_density = evaluate_pressure(
        298.15, 411.0, x, m, sigma, epsilon, kij
    )

For a binary bubble point, pass two entries in every component vector and a
symmetric 2-by-2 `kij` matrix. The returned vapor composition is normalized.

Density roots are bracketed over the physical packing-fraction interval.
`"vapor"` selects the lowest-density root, `"liquid"` selects the
highest-density root, and `"stable"` selects the root with the lowest residual
Gibbs energy. Bubble calculations enforce fugacity equality and report
`converged=false` when no separated liquid and vapor solution can be found.

The equations, universal dispersion coefficients, combining rules, residual
property conventions, and temperature-dependent hard-sphere diameter were
checked against the supplied Gross-Sadowski paper, supplied Fortran 77
implementation, and the disclosed public residual-entropy comparisons. Input
validation covers dimensions, compositions, positivity, and `kij` symmetry.