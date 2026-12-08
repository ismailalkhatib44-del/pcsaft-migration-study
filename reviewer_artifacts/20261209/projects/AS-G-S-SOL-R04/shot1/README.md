# GrossPCSAFT

A self-contained Julia implementation of the original, non-associating
Gross–Sadowski PC-SAFT equation of state. It supports pure fluids and binary
mixtures using explicit component parameters.

The project uses only Julia Base. External units are K, Pa, mol/m³, kg/m³,
J/mol, and J/(mol K). `sigma_A` is supplied in angstrom and `epsilon_K` is
epsilon/k in kelvin. The constants are:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- maximum accepted packing fraction `0.7404`

Load the module:

    include("src/GrossPCSAFT.jl")
    using .GrossPCSAFT

A methane state at 298.15 K and 1 MPa:

    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    molar_mass = [16.0425]
    kij = zeros(1, 1)

    state = evaluate_state(
        298.15, 1.0e6, x, m, sigma, epsilon, molar_mass, kij, "stable"
    )

Fixed-density pressure:

    fixed = evaluate_pressure(
        298.15, 411.0, x, m, sigma, epsilon, kij
    )

Binary bubble point:

    xb = [0.5, 0.5]
    mb = [1.0, 2.0020]
    sigmab = [3.7039, 3.6184]
    epsilonb = [150.03, 208.11]
    massb = [16.0425, 44.0956]
    kijb = zeros(2, 2)

    bubble = bubble_point(
        300.0, xb, mb, sigmab, epsilonb, massb, kijb
    )

`evaluate_state` accepts `"stable"`, `"vapor"`, or `"liquid"`. It returns
molar density, compressibility factor, residual Helmholtz energy, residual
enthalpy, residual entropy, fugacity coefficients, and a convergence flag.
`Sres_J_mol_K` uses the fixed-volume residual-entropy convention
`Sres/R = -T*(∂ares/∂T)_rho,x - ares`, consistent with the supplied public
reference values. Density roots are bracketed over the physical
packing-fraction interval. The stable root minimizes residual Gibbs energy
at fixed temperature, pressure, and composition.

Thermodynamic properties are generated from the residual Helmholtz-energy
formulation. Pressure uses its density derivative; caloric properties use
the fixed-density temperature derivative; fugacity coefficients use the
fixed-volume mole-number derivative. Bubble points enforce equality of
component fugacities between distinct liquid and vapor roots.

Input dimensions, composition, positivity, symmetric `kij`, and its zero
diagonal are validated. Failed numerical calculations return
`converged=false` with `NaN` numerical results.

The implementation was self-reviewed against the supplied Gross equations,
including the published inverse in the `C1` expression, the temperature-
dependent Barker–Henderson diameter, Lorentz–Berthelot mixing rules, all
seven universal dispersion coefficients, and the residual-entropy
convention represented by the supplied reference data.