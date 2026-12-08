# PCSAFT.jl

A self-contained Julia implementation of the non-associating perturbed-chain SAFT equation of state described by Gross and Sadowski, Ind. Eng. Chem. Res. 40 (2001), 1244–1260.

The implementation supports pure fluids and binary mixtures with explicit component parameters. It includes fixed-density pressure, pressure-specified homogeneous states, fugacity coefficients, residual caloric properties, and binary isothermal bubble points. Association and polar terms are outside scope.

## Units and conventions

External quantities use:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- residual energies and enthalpies: J/mol
- residual entropy: J/(mol K)
- molar mass input: g/mol
- `sigma_A`: angstrom

`epsilon_K` is epsilon divided by Boltzmann's constant, in K. The implementation uses `R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant `6.02214076e23 mol^-1`.

The returned residual entropy follows the Helmholtz `(T, rho, x)` reference convention represented by the supplied public results:

    Sres / R = -T * (partial ares / partial T)_rho,x - ares

where `ares = Ares/(RT)`. Conversion to the pressure-reference residual entropy of Appendix A.48 adds `R*log(Z)`.

The binary interaction matrix must be symmetric with a zero diagonal. Inputs are supplied directly; no compound-name lookup or state-specific table is used.

## Loading

From the project directory:

    include("src/PCSAFT.jl")
    using .PCSAFT

## Homogeneous state

Example for methane at 298.15 K and 1 MPa:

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

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`. The result contains molar and mass densities, `Z`, residual Helmholtz energy, enthalpy, entropy, fugacity coefficients, their logarithms, and `converged`.

## Fixed-density pressure

    result = evaluate_pressure(
        298.15, 400.0, x, m, sigma, epsilon, kij
    )

This returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Binary bubble point

    x_liquid = [0.5, 0.5]
    m = [1.0, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.03, 208.11]
    molar_mass = [16.0425, 44.0956]
    kij = zeros(2, 2)

    bubble = bubble_point(
        250.0, x_liquid, m, sigma, epsilon, molar_mass, kij
    )

A successful result contains bubble pressure, normalized vapor composition, and liquid and vapor molar densities. Supercritical states or unsuccessful two-phase searches return `converged=false` with NaN scalar outputs.

## Numerical and scientific checks

The implementation follows the paper's Appendix A Helmholtz formulation, including the inverse compressibility expression correction noted in the supplied Gross source. Pressure and caloric properties are obtained from Helmholtz derivatives. Fugacity coefficients use composition derivatives at constant temperature and molecular density.

Input validation checks dimensions, positivity, finite values, composition normalization, interaction-matrix symmetry, and supported component count. Density roots are bracketed over the physical packing-fraction interval; stable-root selection uses the residual Gibbs departure. The implementation contains no fitted state lookup or compound identification.