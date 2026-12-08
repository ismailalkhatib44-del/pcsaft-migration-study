# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. Runtime code uses Julia Base only. Parameters are explicit; component names and reference identifiers never enter the calculation.

From this directory, start Julia with `julia --project=.` and run:

    using TitanPCSAFT
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(298.15, 2.0e6, x, m, sigma, epsilon, mass, kij, "stable")
    p = evaluate_pressure(298.15, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, [0.2, 0.8], m, sigma, epsilon, mass, kij)

Check `converged` before using numerical results. Unsuccessful solves return required fields containing NaN and an explanatory `message`. Invalid inputs raise an argument, dimension, or domain error. Calculations do not print or terminate Julia.

All external quantities use SI, except segment diameters in angstrom and the explicitly named molar-mass input in g/mol. Segment energies are epsilon/k in K. Composition must be nonnegative and sum to one; only rounding discrepancies up to 1e-10 are normalized. Interaction matrices must be symmetric with zero diagonal. They are constant during a calculation. Temperature-dependent interactions can be supplied separately at each temperature, but their temperature derivative is not included in residual properties.

`evaluate_pressure` accepts nonnegative molar density and rejects packing fractions at or above one. It evaluates the homogeneous EOS even in a negative-pressure or mechanically unstable region; `converged` there indicates a finite direct evaluation, not stability.

`evaluate_state` requires positive temperature and pressure. `"vapor"` and `"liquid"` select the lowest and highest mechanically stable density roots. When only one root exists, both select that root. `"stable"` selects the minimum Gibbs energy among homogeneous roots at the prescribed composition. It does not perform a mixture flash or test stability against phases of different composition.

`bubble_point` requires two components. It solves both component fugacity equalities with normalized vapor composition and distinct liquid/vapor densities. Zero-composition endpoints use pure-fluid saturation. Above-critical conditions and unresolved coexistence states return `converged=false`. The finite density and pressure searches are numerical procedures, not guarantees of finding every possible equilibrium for extreme parameters.

## Thermodynamic conventions

Let `a = Ares/(R*T)` and let rho denote molar density. Derivatives hold composition and the supplied interaction matrix fixed:

- `Z = 1 + rho*(da/drho)_T`.
- `P = rho*R*T*Z`.
- `Ares = R*T*a`.
- `Sres = -R*(a + T*(da/dT)_rho)`.
- `Hres = R*T*(Z - 1 - T*(da/dT)_rho)`.
- `lnphi_i = a + Z - 1 + da/dx_i - sum(x_j*da/dx_j) - log(Z)`.

Composition derivatives use independent mole fractions at fixed total molar density, before the thermodynamic projection shown above.

Ares and Sres compare with an ideal gas at the same temperature, density, and composition. This matches the supplied public entropy rows. Entropy relative to an ideal gas at the same temperature and pressure is `Sres + R*log(Z)`. Hres compares with ideal-gas enthalpy at the same temperature and composition. The returned Z is the full compressibility factor; the public reference field displayed Z minus one.

The constants are `R = 8.31446261815324 J/(mol K)`, `N_A = 6.02214076e23 mol^-1`, and `1 angstrom^3 = 1e-30 m^3`. Mass density uses the mole-fraction-weighted molar mass.

## Implementation and provenance

The hard-chain, BMCSL contact, dispersion, mixing-rule, and universal-coefficient equations follow the supplied Daniel Cordier Titan implementation and its Gross and Sadowski (2001), Ind. Eng. Chem. Res. 40, 1244–1260 references. Association and polar terms are excluded. The incomplete association routine, database readers, console library, solid heat-capacity tables, and empirical sound-speed adjustments are not required by this contract.

Pressure and Z use analytic density expressions. Temperature and composition derivatives use complex-step differentiation through the Helmholtz kernel. Temperature differentiation is performed at fixed density on dimensionless a; it corrects the legacy optional enthalpy calculation's differentiation along a fixed-pressure path. Density roots are bracketed between pressure-curve stationary points, with safeguarded Newton iteration. Bubble calculations use log fugacities and reject homogeneous collapse.

## Checks and delivery note

Run `julia --project=. -e 'using Pkg; Pkg.test()'` for the included tests, or `julia --project=. examples/demo.jl` for explicit-parameter examples.

The tests cover all 20 supplied public states, pressure/state consistency, dilute behavior, the residual thermodynamic identity, the weighted fugacity identity, invalid inputs, binary bubble fugacity equality, and a pure saturation endpoint. Reference checks allow for rounded displayed values.

The manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`. This frozen delivery was reviewed by reasoning for equations, units, derivative constraints, root selection, input validation, and Julia syntax. Compilation and tests were not executed in the tool-free attempt.