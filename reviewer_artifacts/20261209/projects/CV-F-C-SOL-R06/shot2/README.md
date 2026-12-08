# PCSAFT.jl

A self-contained Julia implementation of the Gross–Sadowski (2001)
non-associating PC-SAFT equation of state for pure fluids and binary
mixtures.

The submission manifest is `submission.toml`, and the entry file is
`src/PCSAFT.jl`. Only Julia Base functionality is used.

## Units

External quantities use SI units except `sigma_A`, which is supplied in
angstrom:

- temperature: K
- pressure: Pa
- molar density: mol/m3
- mass density: kg/m3
- energy: J/mol
- entropy: J/(mol K)
- molar mass input: g/mol
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K

Constants used by the implementation:

- `R = 8.31446261815324 J/(mol K)`
- `N_A = 6.02214076e23 mol^-1`

Association and polar contributions are outside scope.

## Loading

    include("src/PCSAFT.jl")
    using .PCSAFT

## Fixed-density pressure

    result = evaluate_pressure(
        298.15,
        411.0,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        zeros(1, 1),
    )

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

    state = evaluate_state(
        298.15,
        1.0e6,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        [16.0425],
        zeros(1, 1),
        "stable",
    )

The phase argument may be `"stable"`, `"vapor"`, or `"liquid"`. The result
contains molar and mass density, compressibility factor, residual Helmholtz
energy, residual enthalpy, residual entropy, fugacity coefficients, and a
convergence flag.

## Binary bubble point

    result = bubble_point(
        300.0,
        [0.5, 0.5],
        [1.0, 2.0020],
        [3.7039, 3.6184],
        [150.03, 208.11],
        [16.0425, 44.0956],
        [0.0 0.0; 0.0 0.0],
    )

The result contains pressure, normalized vapor composition, liquid and vapor
molar densities, and a convergence flag.

Compositions are normalized internally. Invalid dimensions, nonpositive
primary inputs, nonsymmetric interaction matrices, and nonzero `kij`
diagonals are rejected clearly. Numerical failures are reported with
`converged=false`.