# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures, based on Daniel Cordier's Titan Fortran implementation and Gross and Sadowski (2001), DOI `10.1021/ie0003887`.

The package requires Julia 1.6 or later and has no external dependencies.

## Loading and usage

Start Julia from the project directory with `julia --project=.` and enter the following example.

    using TitanPCSAFT

    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    M = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, M, kij, "liquid")
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, M, kij, "vapor")

    println(liquid.rho_mol_m3)
    println(liquid.rho_kg_m3)
    println(exp.(liquid.lnphi))

    check = evaluate_pressure(90.0, liquid.rho_mol_m3, x, m, sigma, epsilon, kij)
    println(check.P_Pa)

    bubble = bubble_point(110.0, x, m, sigma, epsilon, M, kij)
    println(bubble.P_Pa)
    println(bubble.y_vapor)

A pure methane example uses a one-element composition and a 1 by 1 interaction matrix.

    methane = evaluate_state(298.15, 1.0e6, [1.0], [1.0],
                             [3.7039], [150.03], [16.0425],
                             zeros(1, 1), "stable")

The example parameters follow the supplied Titan fixtures and Cordier et al. (2021), *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers*.

## Inputs and units

| Input | Meaning | Unit |
|---|---|---|
| `T_K` | Absolute temperature | K |
| `P_Pa` | Absolute pressure | Pa |
| `rho_mol_m3` | Molar density | mol/m³ |
| `x`, `x_liquid` | Normalized mole fractions | dimensionless |
| `m` | Segment numbers | dimensionless |
| `sigma_A` | Segment diameters | Å |
| `epsilon_K` | Segment energies divided by Boltzmann's constant | K |
| `molar_mass_g_mol` | Component molar masses | g/mol |
| `kij` | Symmetric interaction matrix with zero diagonal | dimensionless |

Every component vector follows the same order. The interaction matrix is fixed during a calculation, including temperature differentiation.

The implementation uses `R = 8.31446261815324 J/(mol K)`, `N_A = 6.02214076e23 mol⁻¹` and `1 Å = 1e-10 m`. Molecular number density in Å⁻³ equals molar density in mol/m³ multiplied by `N_A × 1e-30`.

## Outputs and conventions

All three functions return named tuples with `converged=true` following a successful calculation. Invalid inputs and unsuccessful solves raise descriptive exceptions.

`evaluate_pressure` returns `P_Pa`, `Z`, and `Ares_J_mol`. It evaluates the specified homogeneous density directly, including mechanically unstable portions of an isotherm where pressure can be negative.

`evaluate_state` returns molar and mass density, total `Z`, residual Helmholtz energy, enthalpy, entropy, natural logarithms of fugacity coefficients, reduced residual chemical potentials, packing fraction, and residual Gibbs energy.

With `a = Ares/(RT)` and `a_T` evaluated at fixed density and composition, the conventions are

- `Z = 1 + η ∂a/∂η`
- `Ares_J_mol = RT a`
- `Hres_J_mol = RT (-T a_T + Z - 1)`
- `Sres_J_mol_K = R (-T a_T - a)`
- `Sres_TP_J_mol_K = Sres_J_mol_K + R ln(Z)`
- `Gres_J_mol = RT (a + Z - 1 - ln(Z))`
- `lnphi[i] = mu_res_over_RT[i] - ln(Z)`

The principal entropy output uses the equal-temperature, equal-density ideal-gas reference inferred from the supplied numerical results. The additional `Sres_TP_J_mol_K` field gives the equal-temperature, equal-pressure reference of Gross and Sadowski equations A.47–A.48.

The `"vapor"` and `"liquid"` selectors choose the lowest and highest mechanically stable density roots. A single available root serves either selector. `"stable"` minimizes Gibbs energy among the available homogeneous roots at the specified composition. This selection does not perform a multiphase flash.

`bubble_point` returns `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, and `rho_vapor_mol_m3`. It requires exactly two component parameter sets and accepts pure-composition endpoints.

## Numerical implementation

The shared Helmholtz kernel implements the hard-chain and dispersion contributions in Appendix A of Gross and Sadowski. It uses the coefficients in Table 1, the reciprocal compressibility correction, and the squared denominator in the middle contact-value term of equation A.7.

The pressure expression uses analytical density differentiation. Complex-step differentiation supplies temperature and composition derivatives of the same Helmholtz energy. The composition derivative includes the explicit mole-fraction dependence of the hard-chain bonding term.

Density inversion locates pressure extrema and applies bracketed Newton iteration on increasing branches, bounded by the close-packing fraction `π/(3√2)`. Binary equilibrium uses damped Newton iteration in logarithmic partial densities with a bracketed liquid density solve and component fugacity matching.

The model excludes association, explicit polar interactions, solids, and transport properties. Very near a critical point the distinct-phase calculation can become ill-conditioned. The bubble solver rejects coincident densities and reports failure if it cannot resolve distinct phases.

## Submission and verification

The discovery manifest is `submission.toml`. Its entry file is `src/TitanPCSAFT.jl`. The exported functions are `evaluate_state`, `evaluate_pressure`, and `bubble_point`.

Run the included checks with `julia --project=. test/runtests.jl`.

The test suite contains the 20 supplied reference states, pressure round trips, density and temperature derivative checks, Gibbs and fugacity identities, component-order invariance, Titan phase branches, binary equilibrium checks, and input validation. Reference values occur only in the test suite.

The submission received a reasoning-based review of the equations, units, derivative conventions, root selection, equilibrium residuals, and interfaces. Compilation and numerical execution were unavailable during the frozen one-shot submission, so the included tests remain unexecuted.