# FrozenPCSAFT

A self-contained Julia implementation of nonassociating PC-SAFT for one or two components, based on the supplied Gross and Sadowski (2001) paper. Only Julia standard libraries are used. Julia 1.9 or later is supported.

The interoperability manifest is `submission.toml`. It identifies `src/FrozenPCSAFT.jl`, module `FrozenPCSAFT`, and functions `evaluate_state`, `evaluate_pressure`, and `bubble_point`. The entry file can also be loaded directly with `include`.

## Usage

From the project directory, start Julia with `julia --project=.`.

    using FrozenPCSAFT

    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    x = [0.5, 0.5]
    kij = [0.0 0.030; 0.030 0.0]

    state = evaluate_state(
        298.15, 8e6, x, m, sigma, epsilon, mass, kij, "stable")

    pressure = evaluate_pressure(
        298.15, 3000.0, x, m, sigma, epsilon, kij)

An isothermal propane/hexane bubble-point example:

    bubble = bubble_point(
        300.0,
        [0.4, 0.6],
        [2.0020, 3.0576],
        [3.6184, 3.7983],
        [208.110, 236.770],
        [44.0956, 86.1754],
        zeros(2, 2))

Inspect `converged` before using calculated properties. Invalid inputs raise an `ArgumentError` or `DomainError`. Unsuccessful numerical calculations return `converged=false`, a diagnostic `message`, and NaN required outputs.

## Inputs and outputs

Inputs are explicit parameters in consistent component order. There is no runtime compound database or identification of reference cases.

- Temperature: K; state pressure: Pa.
- Molar density: mol/m3.
- Segment count `m`: positive, not restricted to integers or values above one.
- `sigma_A`: positive segment diameter in angstrom.
- `epsilon_K`: segment energy divided by Boltzmann's constant, in K. Nonnegative values are supported, including the zero-attraction limit.
- `molar_mass_g_mol`: positive molar masses in g/mol, as required by the interface.
- Composition: finite nonnegative mole fractions summing to one within 1e-8. Small normalization roundoff is removed at the public interface.
- `kij`: finite symmetric matrix with zero diagonal. Symmetry and diagonal roundoff are tolerated as documented in the source.
- State phase: `"vapor"`, `"liquid"`, or `"stable"`.

`evaluate_state` returns `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Additional fields include mass density in kg/m3, calculated pressure, fixed-pressure residual entropy, number of detected stable roots, and a message.

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, and `converged`. Zero density is accepted. This function evaluates the homogeneous EOS, including mechanically unstable states, so a negative calculated pressure is possible.

`bubble_point` returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, and `converged`. It additionally reports equilibrium residuals and the accepted local solve's iteration count. Pure-composition endpoints are supported; a one-component input also requests saturation.

## Thermodynamic conventions

The gas constant is exactly the requested `R = 8.31446261815324 J/(mol K)`. Avogadro's constant is `6.02214076e23 mol^-1`. Molecular number density in angstrom^-3 is molar density multiplied by `Avogadro * 1e-30`. Equivalently, the implied Boltzmann constant is `R / Avogadro`.

The reduced residual Helmholtz energy is `a = Ares/(R*T)`. Derivatives below hold composition fixed; the temperature derivative also holds molar density fixed:

- `Z = 1 + rho * da/drho`
- `Ares = R*T*a`
- `Hres = R*T*(-T*da/dT + Z - 1)`
- `Sres_J_mol_K = R*(-a - T*da/dT)`
- `Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z)`

The supplied public entropy rows follow the fixed-density residual convention. The required `Sres_J_mol_K` field follows those rows. The additional `Sres_TP_J_mol_K` field supplies the fixed-pressure residual convention in paper Eq. A.48. Residual Helmholtz energy is relative to an ideal gas at the same temperature and density. Residual enthalpy uses the ideal-gas enthalpy at the same temperature.

The returned `Z` includes the ideal-gas contribution. The public calculator's displayed compressibility field was `Z-1`.

Fugacity coefficients follow A.32-A.33. Independent mole-fraction derivatives are taken before applying the composition-weighted subtraction. In particular, differentiation of A.4 includes the explicit derivative of its chain-weight factor, which is absent from the printed A.35 expression.

## Implementation and phase selection

The core implements Appendix A's hard-chain and dispersion Helmholtz expressions using the universal coefficients in Table 1. Unconstrained composition, temperature, and density derivatives are propagated by a small internal differentiation type; its additional density curvature gives the mechanical-stability derivative.

Moment-ratio rearrangement removes the hard-sphere expression's apparent zero-density singularities. `log1p` is used for dilute-state logarithms. The contact expression uses the squared denominator in A.7. Association and explicit polar contributions are outside scope.

Density searches combine logarithmic and linear packing-fraction nodes, refine extrema of the pressure slope and spinodals, and refine bracketed pressure roots with safeguarded Newton iteration. Packing fractions stay below `pi/(3*sqrt(2))`.

Vapor and liquid select the lowest and highest mechanically stable density roots, respectively. If only one root exists, both selectors return that root. Stable selects the lowest Gibbs energy among detected mechanically stable homogeneous roots at the supplied composition. It does not perform a mixture flash or a global compositional stability analysis.

Bubble calculations solve common pressure and component chemical potentials in logarithmic packing fractions and transformed vapor composition. The nonlinear Jacobian uses finite differences of thermodynamic properties computed by the differentiated EOS. Multiple parameter-based initial guesses, damping, and regularized fallback steps are used. Pure endpoints solve the corresponding two-variable saturation problem.

Accepted bubble results must have distinct mechanically stable phases, match the outer homogeneous density branches, and satisfy pressure and fugacity closure after independent density refinement. Identical-phase solutions are rejected. Supercritical inputs, unresolved near-critical phase separation, or unsuccessful searches return failure. Finite numerical searches do not guarantee discovery of every coexistence branch for arbitrary parameters.

## Self-checks

Run the included checks with:

    julia --project=. test/runtests.jl

The tests contain all 20 supplied public rows, with tolerances allowing their displayed precision and modest reference numerical differences. These fixtures are used only by tests and are never read by the implementation.

Other checks cover the zero-density and hard-sphere limits, pressure round trips, numerical differentiation of Helmholtz energy, Gibbs/fugacity and entropy identities, component permutation, zero mole fractions, bubble equilibrium and pure endpoints, and invalid inputs.

Finalization record: the manifest is `submission.toml`, and the entry file is `src/FrozenPCSAFT.jl`. A reasoning-based review checked equations, units, derivative conventions, interfaces, root selection, equilibrium acceptance, and failure paths. No compilation or tests were executed in the tool-free preparation environment; the included executable checks and numerical results remain unverified until run.