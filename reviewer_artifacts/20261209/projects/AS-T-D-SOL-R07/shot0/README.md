# TitanPCSAFT

`TitanPCSAFT` is a self-contained Julia implementation of the non-associating
Gross–Sadowski PC-SAFT equation of state. It supports pure fluids and binary
mixtures using explicit component parameters. It has no non-standard
dependencies and contains no compound database or case-specific lookup logic.

## Conventions

External quantities use SI units:

- temperature: K
- pressure: Pa
- molar density: mol/m³
- mass density: kg/m³
- residual energies: J/mol
- residual entropy: J/(mol K)
- molar mass input: g/mol

The sole non-SI model input is `sigma_A`, in ångström. `epsilon_K` denotes
epsilon divided by Boltzmann's constant, in kelvin. The implementation uses
`R = 8.31446261815324 J/(mol K)` and the exact SI Avogadro constant
`6.02214076e23 mol^-1`.

`Sres_J_mol_K` is the constant-density residual entropy obtained from the
temperature derivative of residual Helmholtz energy. This is the convention
used by the supplied reference states.

Association and polar contributions are outside the implemented scope.

## Loading

From the project directory:

    julia --project=. -e 'using TitanPCSAFT'

## Fixed-density pressure

    using TitanPCSAFT

    T = 298.15
    rho = 411.0
    x = [1.0]
    m = [1.0]
    sigma = [3.7039]
    epsilon = [150.03]
    kij = zeros(1, 1)

    result = evaluate_pressure(T, rho, x, m, sigma, epsilon, kij)
    println(result.P_Pa, " Pa")

The result contains `P_Pa`, `Z`, `Ares_J_mol`, and `converged`.

## Homogeneous state at fixed pressure

    mass = [16.0425]
    state = evaluate_state(
        T, 1.0e6, x, m, sigma, epsilon, mass, kij, "stable"
    )

Valid phase selectors are `"stable"`, `"vapor"`, and `"liquid"`. The result
contains molar and mass densities, `Z`, residual Helmholtz energy, residual
enthalpy, residual entropy, `lnphi`, `phi`, and `converged`.

When several density roots exist, `"vapor"` chooses the lowest-density root,
`"liquid"` the highest-density root, and `"stable"` the root with the lowest
residual Gibbs criterion for the fixed composition.

## Binary bubble point

    xL = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    bubble = bubble_point(110.0, xL, m, sigma, epsilon, mass, kij)

The result contains `P_Pa`, normalized `y_vapor`, liquid and vapor molar
densities, an iteration count, and `converged`. Callers must check
`converged` before using a numerical result.

Invalid dimensions, parameters, compositions, temperatures, pressures, or
phase selectors raise `ArgumentError` or `DimensionMismatch`. A valid input
whose nonlinear calculation cannot be completed returns `converged=false`
and does not present finite thermodynamic values as a valid solution.

Run the supplied reference checks with:

    julia --project=. -e 'using Pkg; Pkg.test()'