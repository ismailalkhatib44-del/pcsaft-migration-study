# PCSAFT

A self-contained Julia implementation of the original Gross–Sadowski
non-associating PC-SAFT equation of state for one- and two-component
systems. Only Julia Base functionality is used.

## Units and conventions

External quantities use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- energy: J/mol
- entropy: J/(mol K)

`epsilon_K` is epsilon/k in kelvin. `sigma_A` is supplied in angstrom.
Molar masses are supplied in g/mol.

The constants are:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`
- `1 angstrom = 1e-10 m`

`Sres_J_mol_K` follows the fixed-volume residual Helmholtz convention
used by the supplied reference results:

`Sres/R = -T*(∂ares/∂T)_rho,x - ares`.

The implementation contains hard-sphere, hard-chain, and dispersion
terms. Association and polar terms are not included. Inputs are fully
parameterized; there is no compound-name or test-case dispatch.

## Loading

    include("src/PCSAFT.jl")
    using .PCSAFT

The evaluator entry points are listed in `submission.toml`.

## Fixed-density pressure

    result = evaluate_pressure(
        298.15,
        400.0,
        [1.0],
        [1.2414],
        [3.2992],
        [89.223],
        zeros(1, 1),
    )

Returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

    state = evaluate_state(
        298.15,
        1.0e6,
        [1.0],
        [1.2414],
        [3.2992],
        [89.223],
        [28.0134],
        zeros(1, 1),
        "stable",
    )

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`.
Results include density, compressibility, residual Helmholtz energy,
residual enthalpy, residual entropy, fugacity coefficients, and a
convergence flag.

## Binary bubble point

    bubble = bubble_point(
        300.0,
        [0.5, 0.5],
        [1.0, 2.0020],
        [3.7039, 3.6184],
        [150.03, 208.11],
        [16.0425, 44.0956],
        zeros(2, 2),
    )

Returns pressure, normalized vapor composition, liquid and vapor molar
densities, and a convergence flag.

Invalid dimensions, nonpositive temperatures or pressures, invalid
compositions, nonsymmetric interaction matrices, and nonzero `kij`
diagonals are rejected with `ArgumentError`.