# PCSAFT.jl

This project is a self-contained Julia implementation of the original
non-associating Gross–Sadowski PC-SAFT equation of state for pure fluids
and binary mixtures.

It uses only Julia Base and accepts explicit component parameters.

External units are:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- residual energies: J/mol
- residual entropy: J/(mol K)
- `sigma_A`: angstrom
- `epsilon_K`: epsilon/k in K
- molar mass: g/mol

The implementation uses
`R = 8.31446261815324 J/(mol K)` and
`N_A = 6.02214076e23 mol^-1`.

Load the module with:

    include("src/PCSAFT.jl")
    using .PCSAFT

A homogeneous state is evaluated with:

    state = evaluate_state(
        298.15,
        1.0e6,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        [16.0425],
        zeros(1, 1),
        "stable"
    )

The phase selector is `"stable"`, `"vapor"`, or `"liquid"`.

Fixed-density pressure is evaluated with:

    result = evaluate_pressure(
        298.15,
        400.0,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        zeros(1, 1)
    )

A binary bubble point is evaluated with:

    bubble = bubble_point(
        250.0,
        [0.5, 0.5],
        [1.0, 2.0020],
        [3.7039, 3.6184],
        [150.03, 208.11],
        [16.0425, 44.0956],
        zeros(2, 2)
    )

Compositions are sum-normalized. Invalid dimensions, nonpositive state
variables, negative compositions, nonsymmetric interaction matrices, and
nonzero `kij` diagonals raise clear errors. Numerical failures are reported
with `converged=false`.

The implementation follows equations A.3–A.31 and A.46–A.50 of Gross and
Sadowski, Ind. Eng. Chem. Res. 40 (2001), 1244–1260. Density roots are
bracketed over the physical packing-fraction interval, and stable-root
selection uses residual Gibbs energy. Fugacity coefficients are obtained
from fixed-volume derivatives of residual Helmholtz energy.

`Sres_J_mol_K` follows the residual-entropy convention used by the supplied
public reference data, evaluated from the fixed-density temperature
derivative of the residual Helmholtz energy.

The interoperability manifest is `submission.toml`, and the entry file is
`src/PCSAFT.jl`.