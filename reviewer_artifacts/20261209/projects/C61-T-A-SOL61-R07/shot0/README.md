# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components, using explicit parameters and Julia standard libraries only.

The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

## Usage

Start Julia with `julia --project=.` and load the package:

    using TitanPCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    liquid = evaluate_state(110.0, 5e5, x, m, sigma, epsilon,
                            mass, kij, "liquid")
    pressure = evaluate_pressure(110.0, liquid.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

    if bubble.converged
        println((bubble.P_Pa, bubble.y_vapor))
    end

Component vectors share the same order. Temperature is K, pressure Pa, density mol/m³, energies J/mol, entropy J/(mol K), and molar masses g/mol. Segment diameters are Å; segment energies are epsilon/k in K. Composition must be finite, nonnegative, and sum to one within 1e-8; accepted rounding differences are normalized. Segment numbers, diameters, and masses must be positive. Segment energies may be zero for the hard-chain limit. The interaction matrix must be symmetric with zero diagonal.

`evaluate_state` accepts `"vapor"`, `"liquid"`, or `"stable"`. These select the lowest mechanically stable density, highest mechanically stable density, or lowest molar Gibbs energy among homogeneous density roots. With a single root, all selectors give that root. `"stable"` compares homogeneous roots at the supplied composition; it does not perform a mixture flash or global composition stability analysis.

Results are named tuples. State results include the required density, Z, residual properties, `lnphi`, and `converged`; mass density and residual chemical potentials are also supplied. Fugacity is `x[i] * P * exp(lnphi[i])`.

## Residual conventions

`Ares_J_mol` compares the fluid with an ideal gas at the same temperature and density. `Hres_J_mol` compares with ideal-gas enthalpy at the same temperature.

The supplied public entropy values use the ideal gas at the same temperature and density. Accordingly, the required `Sres_J_mol_K` is this density-referenced residual entropy:

    Sres = -R * (a + T * derivative_of_a_at_fixed_density)

The additional `Sres_PT_J_mol_K` compares with the ideal gas at the same temperature and pressure, adding `R * log(Z)` as in Gross and Sadowski equations A.47–A.48. `Gres_J_mol` uses this pressure-referenced entropy. Both conventions are explicit to avoid mixing residual reference states.

Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol^-1`. Å-to-m conversion is exactly 1e-10. Pressure uses `rho_mol_m3 * R * T * Z`; equivalently, Boltzmann's constant is R/N_A.

## Scientific implementation

The equations follow Gross and Sadowski (2001), DOI 10.1021/ie0003887, particularly Table 1 and Appendix A. The implementation preserves the Titan segment and interaction parameter conventions without depending on a species database.

Hard-chain and dispersion contributions share one EOS kernel. Temperature derivatives are taken at fixed molecular density. Composition derivatives are unconstrained partial derivatives at fixed temperature and molecular density, followed by the chemical-potential projection in A.33. Differentiation includes the explicit chain logarithm term missing from the printed A.35. The squared contact-function denominator in A.7 and inverse compressibility in A.11 are used.

Internal forward differentiation avoids finite-difference caloric and fugacity calculations. The hard-sphere energy is rearranged using moment ratios and `log1p`, retaining a regular dilute limit.

Density calculations locate pressure spinodals on a combined logarithmic and uniform packing grid, then solve each monotonic pressure bracket using safeguarded Newton steps. Mechanically unstable roots are excluded. Packing is restricted below pi/(3 sqrt(2)). Extremely narrow critical-region extrema can exceed the grid resolution; exact critical states are not claimed.

Binary bubble points solve both logarithmic fugacity equalities in log pressure and vapor composition log ratio. Each trial recomputes both density branches. Step limits, line search, and parameter-derived alternative initializations are used. Coincident liquid/vapor density solutions are rejected. Exact pure endpoints use a saturation-pressure bracket.

Invalid inputs raise `ArgumentError`. Unsuccessful homogeneous calculations raise `ConvergenceError`. An unsuccessful bubble search returns `converged=false`, NaN pressure/densities, and a message. Always check convergence before using bubble outputs. Fixed-density evaluation may produce negative pressure in an EOS continuation; that does not imply a stable observable phase.

Association, polar contributions, fitted ideal-gas heat capacities, solid heat capacities, and sound speed are outside this submission's scope. The legacy empirical heat-capacity adjustments are therefore not imported into residual thermodynamics.

## Validation and delivery note

Run the included checks with:

    julia --project=. test/runtests.jl

The test file contains all 20 disclosed density/caloric states, six fugacity references, and nine binary bubble references. It also checks pressure round trips, independent finite-difference thermodynamic identities, component permutation, dilute behavior, and input rejection. Reference values appear only in tests.

This delivery was prepared without tools or execution, as required by the frozen envelope. Reasoning-based self-review covered equation transcription, units, entropy reference conventions, fixed-density differentiation, composition projection, phase selection, bubble residuals, Julia method definitions, and manifest/package consistency. The tests are supplied for the runner and are not represented as executed.

Scientific provenance: Daniel Cordier's supplied PC-SAFT-Titan Fortran implementation and documentation; Gross and Sadowski (2001); Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers.”