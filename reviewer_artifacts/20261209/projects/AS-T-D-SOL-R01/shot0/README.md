# TitanPCSAFT

TitanPCSAFT is a self-contained Julia implementation of the non-associating
Perturbed-Chain SAFT equation of state described by Gross and Sadowski (2001).
It supports pure fluids and binary mixtures using explicit component
parameters. Association and polar contributions are not included.

## Units and constants

Public inputs and outputs use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)

The sole non-SI input is `sigma_A`, which is expressed in angstrom. Segment
energies are supplied as `epsilon_K = epsilon/k_B` in kelvin. Molar masses are
supplied in g/mol.

The implementation uses:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol⁻¹`
- `1 Å = 1e-10 m`

Residual entropy is the constant-density residual entropy obtained from the
Helmholtz-energy temperature derivative, matching the supplied reference
results.

## Loading

From the project directory:

    include("src/TitanPCSAFT.jl")
    using .TitanPCSAFT

No non-standard Julia dependencies are required.

## Homogeneous state

    result = evaluate_state(
        298.15,                 # T, K
        1.0e6,                  # P, Pa
        [1.0],                  # mole fractions
        [1.2414],               # segment numbers
        [3.2992],               # segment diameters, Å
        [89.223],               # epsilon/k_B, K
        [28.0134],              # molar masses, g/mol
        zeros(1, 1),            # symmetric kij
        "stable",
    )

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`. The result
contains molar and mass density, `Z`, residual Helmholtz energy, residual
enthalpy, residual entropy, `lnphi`, `phi`, the selected phase, and a
`converged` flag.

## Fixed-density pressure

    result = evaluate_pressure(
        298.15,
        404.64,
        [1.0],
        [1.2414],
        [3.2992],
        [89.223],
        zeros(1, 1),
    )

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Binary bubble point

    result = bubble_point(
        110.0,
        [0.2, 0.8],
        [1.2414, 1.0],
        [3.2992, 3.7039],
        [89.223, 150.03],
        [28.0134, 16.0425],
        [0.0 0.03; 0.03 0.0],
    )

The result contains bubble pressure, normalized vapor composition, liquid and
vapor molar densities, and a convergence flag.

Invalid dimensions, nonpositive thermodynamic variables, invalid
compositions, and nonsymmetric interaction matrices raise clear errors.
Numerical phase-equilibrium failures are returned with `converged = false`.