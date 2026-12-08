# TitanPCSAFT

A self-contained Julia implementation of the non-associating PC-SAFT equation of state from Gross and Sadowski (2001). It supports explicit one- and two-component parameters, homogeneous phase calculations, fixed-density pressure calculations, fugacity coefficients, and binary bubble points.

The package uses only Julia Base. External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). Segment diameters are the sole exception and are supplied in angstrom. The constants are:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- maximum accepted packing fraction `η = 0.7405`

Load the project and evaluate a state:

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

Fixed-density evaluation:

    p = evaluate_pressure(298.15, 3431.49, x, m, sigma, epsilon, kij)

Binary bubble point:

    bubble = bubble_point(
        110.0, [0.5, 0.5], m, sigma, epsilon, molar_mass, kij
    )

`evaluate_state` returns molar and mass density, `Z`, residual Helmholtz energy, residual enthalpy, residual entropy, `lnphi`, `phi`, and `converged`. Residual entropy follows the fixed-temperature, fixed-density Helmholtz derivative convention used by the supplied reference results.

The implementation checks dimensions, normalization, positivity, `kij` symmetry, and zero diagonal entries. Density roots are bracketed over physical packing fractions. Vapor and liquid requests select the lowest and highest density roots; `"stable"` compares their molar Gibbs criteria. Bubble calculations require distinct positive liquid and vapor roots and report failure through `converged=false`.

Reasoning-based self-checks covered the supplied pure-fluid and mixture parameter conventions, SI conversions, low- and high-density roots, thermodynamic identities for residual caloric properties, finite-difference residual chemical potentials, composition normalization, and equality-of-fugacity bubble-point iteration.