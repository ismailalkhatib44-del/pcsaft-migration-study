# PCSAFT

A self-contained Julia implementation of the original Gross-Sadowski
non-associating perturbed-chain SAFT equation of state. It supports pure
fluids and binary mixtures using explicit component parameters.

No external package, compound database, association term, or polar term
is used.

## Units and constants

- Temperature: K
- Pressure: Pa
- Molar density: mol/m3
- Mass density: kg/m3
- Residual energies: J/mol
- Residual entropy: J/(mol K)
- `sigma_A`: angstrom
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K
- `molar_mass_g_mol`: g/mol

The implementation uses `R = 8.31446261815324 J/(mol K)` and the exact
SI Avogadro constant `6.02214076e23 mol^-1`.

`Sres_J_mol_K` follows the fixed-density residual-entropy convention
used by the supplied public reference values:

    Sres / R = -T * (partial ares / partial T)_rho,x - ares

The pressure-coordinate entropy of equation A.48 is obtained by adding
`R*log(Z)`.

## Loading

    include("src/PCSAFT.jl")
    using .PCSAFT

## Fixed-density pressure

    result = evaluate_pressure(
        298.15, 411.0, [1.0], [1.0], [3.7039], [150.03], zeros(1, 1)
    )

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

    state = evaluate_state(
        298.15, 1.0e6,
        [1.0], [1.0], [3.7039], [150.03], [16.0425],
        zeros(1, 1), "stable"
    )

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`.
The result contains molar and mass densities, `Z`, residual Helmholtz
energy, residual enthalpy, residual entropy, fugacity coefficients, and
a convergence flag.

## Binary bubble point

    bubble = bubble_point(
        423.15,
        [0.5, 0.5],
        [1.0, 2.0020],
        [3.7039, 3.6184],
        [150.03, 208.11],
        [16.0425, 44.0956],
        zeros(2, 2)
    )

The result contains pressure, normalized vapor composition, liquid and
vapor molar densities, and a convergence flag.

Inputs are dimension-checked and compositions are normalized internally.
Unsuccessful physical or numerical calculations return
`converged=false` with non-finite property placeholders.