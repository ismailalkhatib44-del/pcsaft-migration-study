# PCSAFTModern

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state. It supports pure fluids and binary mixtures using
explicit component parameters.

The external units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K).
`sigma_A` is supplied in ångström and `epsilon_K` is ε/k in kelvin.
The implementation uses `R = 8.31446261815324 J/(mol K)` and the exact SI
Avogadro constant `N_A = 6.02214076e23 mol⁻¹`.

## Loading

    using PCSAFTModern

or, when loading the entry file directly:

    include("src/PCSAFTModern.jl")
    using .PCSAFTModern

## Homogeneous state

    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    molar_mass = [16.0425]
    kij = zeros(1, 1)

    state = evaluate_state(
        298.15, 1.0e6, [1.0],
        m, sigma, epsilon, molar_mass, kij, "stable"
    )

`phase` may be `"stable"`, `"vapor"`, or `"liquid"`. The result contains
molar density, mass density, compressibility factor, residual Helmholtz
energy, residual enthalpy, residual entropy, fugacity coefficients, their
logarithms, and a convergence flag.

`Sres_J_mol_K` is the residual entropy relative to the ideal gas at the same
temperature and molar density, consistent with the Helmholtz residual
convention used by the supplied reference results.

## Fixed-density pressure

    result = evaluate_pressure(
        298.15, 411.0, [1.0],
        m, sigma, epsilon, kij
    )

## Binary bubble point

    m = [1.0, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    molar_mass = [16.0425, 44.0956]
    kij = zeros(2, 2)

    bubble = bubble_point(
        300.0, [0.5, 0.5],
        m, sigma, epsilon, molar_mass, kij
    )

The bubble-point solver reports `converged = false` when no distinct liquid
and vapor roots can be bracketed, such as above the mixture critical region.

Inputs are checked for compatible dimensions, finite positive component
parameters, valid nonnegative compositions, symmetric `kij`, and positive
temperature, pressure, or density as applicable.