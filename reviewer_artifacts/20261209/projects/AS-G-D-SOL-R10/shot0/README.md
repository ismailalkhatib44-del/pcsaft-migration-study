# PCSAFT

A self-contained Julia implementation of the original Gross-Sadowski
non-associating perturbed-chain SAFT equation of state. It supports pure
fluids and binary mixtures using explicit component parameters.

No external packages, compound database, association term, or polar term
is used.

## Units and parameters

External quantities use:

- Temperature: K
- Pressure: Pa
- Molar density: mol/m3
- Mass density: kg/m3
- Residual energies: J/mol
- Residual entropy: J/(mol K)
- `sigma_A`: angstrom
- `epsilon_K`: epsilon divided by Boltzmann's constant, in K
- `molar_mass_g_mol`: g/mol

The gas constant is `8.31446261815324 J/(mol K)`. The implementation uses
the exact SI Avogadro constant, `6.02214076e23 mol^-1`, when converting
between molar density and molecular number density.

Compositions are checked for nonnegative finite entries and normalized
internally. `kij` must be a finite symmetric matrix with a zero diagonal.

## Loading

From the project directory:

    include("src/PCSAFT.jl")
    using .PCSAFT

## Fixed-density pressure

    T = 298.15
    rho = 411.0
    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    kij = zeros(1, 1)

    result = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state

    state = evaluate_state(
        298.15, 1.0e6,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        [16.0425],
        zeros(1, 1),
        "stable"
    )

The phase selector may be `"stable"`, `"vapor"`, or `"liquid"`.
The stable selector compares the Gibbs energy of every detected density
root. Vapor and liquid select the lowest- and highest-density roots,
respectively.

The result contains `rho_mol_m3`, `rho_mass_kg_m3`, `Z`,
`Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, `phi`, and
`converged`.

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

The result contains `P_Pa`, normalized `y_vapor`,
`rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`.

## Numerical behavior

Density roots are bracketed below the physical close-packing limit.
Bubble calculations enforce component fugacity equality and reject
single-phase roots that do not provide distinct liquid and vapor
densities. Invalid input dimensions or values raise `ArgumentError`.
A well-formed calculation that cannot find a physical or converged
solution returns `converged=false` with non-finite property placeholders.