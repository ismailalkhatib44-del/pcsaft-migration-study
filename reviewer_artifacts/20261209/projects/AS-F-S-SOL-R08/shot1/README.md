# PCSAFT.jl

A self-contained Julia implementation of the non-associating Gross–Sadowski
PC-SAFT equation of state. It supports pure fluids and mixtures with explicit
component parameters and symmetric binary interaction parameters.

The implementation uses only Julia Base. External units are K, Pa, mol/m3,
kg/m3, J/mol, and J/(mol K). Segment diameters are the sole exception and are
supplied in angstrom. The constants are:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`

Association and polar contributions are not included. `Sres_J_mol_K` uses the
constant-volume residual-entropy convention consistent with the residual
Helmholtz and enthalpy outputs:

    Sres = (Hres - Ares - (Z - 1)RT) / T

## Loading

From the project root:

    include("src/PCSAFT.jl")
    using .PCSAFT

## Fixed-density pressure

    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    kij = zeros(1, 1)

    result = evaluate_pressure(
        298.15, 411.0, x, m, sigma, epsilon, kij
    )

The returned fields are `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

    state = evaluate_state(
        298.15, 1.0e6,
        x, m, sigma, epsilon, [16.043],
        kij, "stable"
    )

Use `"vapor"` or `"liquid"` to select the lowest- or highest-density root.
`"stable"` compares the residual Gibbs energy of all located roots. Returned
properties include molar density, compressibility factor, residual Helmholtz
energy, residual enthalpy, residual entropy, fugacity coefficients, mass
density, and convergence status.

## Binary bubble point

    xb = [0.5, 0.5]
    mb = [1.0, 2.0020]
    sb = [3.7039, 3.6184]
    eb = [150.03, 208.11]
    MM = [16.043, 44.096]
    kb = zeros(2, 2)

    bubble = bubble_point(250.0, xb, mb, sb, eb, MM, kb)

The result contains pressure, normalized vapor composition, liquid and vapor
molar densities, and `converged`.

Inputs are checked for dimensions, finiteness, positivity, composition
validity, and symmetry and diagonal conventions of `kij`. Failed root or
phase-equilibrium calculations return `converged=false` with `NaN` properties.