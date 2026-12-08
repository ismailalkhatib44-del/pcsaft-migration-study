# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components. The implementation uses the hard-chain and dispersion equations and universal coefficients in the supplied Daniel Cordier Titan source, following Gross and Sadowski (2001). Association, polar contributions, ideal-gas heat-capacity correlations, and solid properties are outside the submission scope.

There are no external dependencies, database reads, executable calls, or thermodynamic lookup tables. Component names are unnecessary.

## Usage

From this directory, run `julia --project=.` and enter:

    using TitanPCSAFT

    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(
        298.15, 2.0e6, x, m, sigma, epsilon, masses, kij, "stable")

    pressure = evaluate_pressure(
        298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij)

    bubble = bubble_point(
        110.0, [0.2, 0.8], m, sigma, epsilon, masses, kij)

All results are named tuples. Check `bubble.converged` before using its pressure or densities. State and pressure calculations raise `ConvergenceError` when they cannot verify a numerical solution.

## Inputs and units

- Temperature: K; pressure: Pa; molar density: mol/m³.
- `sigma_A`: angstrom; `epsilon_K`: segment energy divided by Boltzmann's constant, in K.
- Molar mass input: g/mol; returned mass density: kg/m³.
- Energies: J/mol; entropy: J/(mol K).
- `m` and `sigma_A` must be positive; `epsilon_K` may be zero for the non-attractive limit.
- Mole fractions must be finite, nonnegative, and sum to one within `1e-8`. Rounding differences within this tolerance are normalized.
- `kij` must be finite, symmetric, and have a zero diagonal. It is held constant when temperature derivatives are evaluated.
- All component vectors and matrix indices must use the same order.

The constants are `R = 8.31446261815324 J/(mol K)`, `N_A = 6.02214076e23 mol⁻¹`, and `1 angstrom³ = 1e-30 m³`. Internally, effective diameters are in angstrom and packing fraction is dimensionless.

## Thermodynamic conventions

Writing `a = Ares/(RT)`, the implementation calculates:

    Z = 1 + rho * (∂a/∂rho) at fixed T and composition
    Ares = R*T*a
    Hres = R*T*(Z - 1 - T*(∂a/∂T) at fixed rho and composition)
    Sres = -R*(a + T*(∂a/∂T) at fixed rho and composition)

`Ares` and `Sres` reference an ideal gas at the same temperature, molar density, and composition. This entropy convention matches the supplied public table. Same-pressure residual entropy would instead be `Sres + R*log(Z)`.

Fugacity coefficients follow:

    mu_res_i/(RT) = a + Z - 1 + ∂a/∂x_i - sum(x_j*∂a/∂x_j)
    lnphi_i = mu_res_i/(RT) - log(Z)

Composition derivatives hold molar density fixed and use an unconstrained analytic extension of composition. Temperature and composition derivatives use complex-step differentiation of the Helmholtz expression. Pressure uses its analytic density derivative.

`Z` includes the ideal-gas contribution. The supplied EgiChem display labelled compressibility reports `Z - 1`.

## Phase selection and bubble points

Density searches locate spinodals and bracket roots on the resulting pressure intervals. Mechanically unstable roots are excluded. `"vapor"` selects the lowest density root; `"liquid"` selects the highest. When only one root exists, both selections return that root.

`"stable"` minimizes molar Gibbs energy among the homogeneous roots at the prescribed composition. It does not perform a mixture flash or minimize over alternative compositions.

Binary bubble points solve both component fugacity equalities in logarithmic pressure and vapor-composition coordinates, with damping and multiple EOS-derived initial estimates. Pure-composition endpoints use a pure-fluid coexistence calculation. A successful result requires distinct phase densities and a verified fugacity residual. Critical or otherwise unresolved coexistence returns `converged=false` with a reason and NaN pressure/densities.

The pressure solver uses `0 < eta <= 1 - 1e-8`, avoiding the hard-core singularity. Fixed-density pressure evaluation permits `0 <= eta < 1`; at zero density it returns `P=0`, `Z=1`, and `Ares=0`. Negative fixed-density pressure can occur in a homogeneous unstable region and is returned as the EOS value.

## Validation and delivery note

The manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`.

Run the included checks with:

    julia --project=. test/runtests.jl

They cover all 20 supplied public states, pressure inversion, Helmholtz-pressure consistency, fugacity and entropy identities, pure-fluid limits, binary bubble-point equilibrium, and invalid inputs. Reference values occur only in the tests.

Reasoning-based self-review checked coefficient transcription, angstrom and mass conversions, the analytic pressure derivative, fixed-density temperature derivatives, mixture chemical-potential differentiation, phase-root selection, bubble-point residuals, and Julia module/manifest consistency. Compilation and tests were not executed in the frozen tool-free delivery environment.