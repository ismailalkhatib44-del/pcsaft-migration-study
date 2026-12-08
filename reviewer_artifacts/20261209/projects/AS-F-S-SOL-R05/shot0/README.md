# PCSAFT.jl

A self-contained implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state for pure fluids and mixtures. It uses only the
Julia standard library.

External units are K, Pa, mol/m³, J/mol, and J/(mol K). Segment diameters
are supplied in Å and `epsilon_K` means epsilon/k in K. The implementation
uses `R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`N_A = 6.02214076e23 mol^-1`.

Load without package installation:

    include("src/PCSAFT.jl")
    using .PCSAFT

Example methane calculation:

    T = 298.15
    P = 1.0e6
    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    molar_mass = [16.0425]
    kij = zeros(1, 1)

    state = evaluate_state(
        T, P, x, m, sigma, epsilon, molar_mass, kij, "stable"
    )

Fixed-density pressure:

    result = evaluate_pressure(
        T, 411.0, x, m, sigma, epsilon, kij
    )

Binary bubble point:

    xb = [0.5, 0.5]
    mb = [1.0, 2.0020]
    sigmab = [3.7039, 3.6184]
    epsilonb = [150.03, 208.11]
    massb = [16.0425, 44.0956]
    kijb = zeros(2, 2)

    bubble = bubble_point(
        250.0, xb, mb, sigmab, epsilonb, massb, kijb
    )

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"`. It returns
molar density, compressibility factor, residual Helmholtz energy, residual
enthalpy, residual entropy at the evaluated temperature and molar volume,
fugacity coefficients, and a convergence flag. `bubble_point` reports
failure with `converged=false` when distinct liquid and vapor solutions
cannot be established.

Inputs are dimension-checked; compositions are normalized; temperatures,
pressures, densities, molecular parameters, and molar masses must be
positive; and `kij` must be symmetric with a zero diagonal.

The implementation was reasoning-checked against the paper equations,
including the zero-density limit, SI/Å number-density conversion, pure to
mixture reduction, pressure identity, Helmholtz-derived caloric identities,
root ordering, composition normalization, and fugacity consistency.