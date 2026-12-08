# PCSAFTModern

`PCSAFTModern` is a standard-library-only Julia implementation of the
non-associating Gross–Sadowski PC-SAFT equation of state for pure fluids and
binary mixtures.

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K).
`sigma_A` is supplied in angstrom and `epsilon_K` is epsilon/k in kelvin.
The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 angstrom = 1e-10 m`

Load the module with:

    using PCSAFTModern

A homogeneous state can be evaluated with:

    result = evaluate_state(
        298.15, 1.0e6, [1.0],
        [1.0], [3.7039], [150.03], [16.0425],
        zeros(1, 1), "stable"
    )

The phase selector accepts `"stable"`, `"vapor"`, or `"liquid"`. The result
contains molar and mass density, compressibility factor, residual Helmholtz
energy, residual enthalpy, residual entropy, fugacity coefficients, and a
convergence flag. Residual entropy uses the same-temperature,
same-molar-density ideal-gas reference represented by the supplied public
reference values.

Fixed-density pressure is evaluated with:

    result = evaluate_pressure(
        298.15, 411.0, [1.0],
        [1.0], [3.7039], [150.03], zeros(1, 1)
    )

A binary bubble point is evaluated with:

    result = bubble_point(
        300.0, [0.5, 0.5],
        [1.0, 2.0020],
        [3.7039, 3.6184],
        [150.03, 208.11],
        [16.0425, 44.0956],
        zeros(2, 2)
    )

The bubble solver returns `converged = false` when no distinct liquid and
vapor roots can be bracketed. Inputs are checked for compatible dimensions,
positive physical parameters, valid compositions, and symmetric zero-diagonal
binary-interaction matrices.