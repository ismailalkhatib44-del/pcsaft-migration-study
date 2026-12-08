# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one or two components. It uses explicit parameters and has no runtime dependencies beyond Julia Base. Julia 1.9 or newer is supported.

From the project directory, run `julia --project=.` and enter:

```julia
using TitanPCSAFT

m = [1.2414, 1.0000]
sigma = [3.2992, 3.7039]
epsilon = [89.2230, 150.0300]
mass = [28.0134, 16.0425]
kij = [0.0 0.03; 0.03 0.0]
x = [0.20, 0.80]

liquid = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                        mass, kij, "liquid")
@assert liquid.converged

pressure = evaluate_pressure(90.0, liquid.rho_mol_m3,
                             x, m, sigma, epsilon, kij)
@assert pressure.converged

bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)
@assert bubble.converged
println((bubble.P_Pa, bubble.y_vapor))
```

A pure calculation uses length-one vectors and `zeros(1,1)` for `kij`. Names and database files are unnecessary. The supplied N2 parameters are the Titan fixture parameters, which differ from the nitrogen parameters in Gross's Table 2.

Inputs use K, Pa, mol/m3, angstrom for `sigma_A`, K for `epsilon_K = epsilon/kB`, and g/mol for molar mass. Returned density uses mol/m3; `rho_kg_m3` is also returned for homogeneous states. Energies use J/mol and entropy uses J/(mol K). `Z` is the full compressibility factor. `lnphi` contains natural logarithms of fugacity coefficients, with component fugacity `x[i]*P*exp(lnphi[i])`.

Mole fractions must be finite, nonnegative, and sum to one within 1e-8. Roundoff within that tolerance is normalized. Segment parameters and molar masses must be finite and positive. Interaction matrices must be finite, symmetric, and have zero diagonal. Fixed-density pressure accepts zero density and returns the ideal-gas limit. Densities at or above the segment packing limit are rejected.

Check `converged` before using results. State or bubble failure returns `converged=false`, NaN scalar outputs, and an explanatory message. Invalid inputs raise an exception. Bubble composition endpoints use pure saturation; temperatures without a distinct-phase solution return failure.

`"vapor"` and `"liquid"` select the lowest and highest mechanically stable density roots. `"stable"` minimizes homogeneous molar Gibbs energy among the mechanical roots at the specified composition. These choices also retain metastable phase branches when applicable. A stable homogeneous calculation does not perform a mixture flash or prove stability against composition changes.

## Thermodynamic conventions

The implementation follows Gross and Sadowski (2001), Table 1 and Appendix A, with Lorentz–Berthelot mixing and fixed input `kij`. Define reduced residual Helmholtz energy `a = Ares/(RT)` and its temperature derivative `a_T` at fixed molar density and composition:

- `Ares_J_mol = RT*a`.
- `Hres_J_mol = RT*(-T*a_T + Z - 1)`.
- `Sres_J_mol_K = -R*(a + T*a_T)`, relative to an ideal gas at the same volume and temperature.
- `Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)`, relative to an ideal gas at the same pressure and temperature.
- `Gres_J_mol = RT*(a + Z - 1 - log(Z))`, with the same-pressure ideal-gas reference.

The required entropy field uses the fixed-volume convention because that is the convention exhibited by the frozen public expected-results table. Both entropy references are returned explicitly.

Constants are `R = 8.31446261815324 J/(mol K)`, `NA = 6.02214076e23 mol^-1`, and `1 angstrom^3 = 1e-30 m^3`. Thus `kB = R/NA`. The packing limit is `pi/(3sqrt(2))`.

Temperature and unrestricted composition derivatives use an internal scalar forward derivative implementation. Composition derivatives hold molecular number density fixed before applying Appendix A's chemical-potential relation. Density roots are bracketed using stationary points of the isotherm, with safeguarded Newton refinement. Bubble points solve two logarithmic fugacity equations with damping and multiple initial guesses. A finite search cannot guarantee discovery of every exotic coexistence solution; unsuccessful searches are reported.

## Validation and provenance

Run the supplied checks with `julia --project=. -e 'using Pkg; Pkg.test()'`. They cover the 20 public reference states, pressure roundtrips, Helmholtz derivative identities, entropy references, the chemical-potential identity, dilute behavior, binary fugacity balance, pure saturation endpoints, and invalid inputs. Reference rows are used only in tests.

Scientific sources supplied with the assignment:

- Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887.
- Daniel Cordier's PC-SAFT-Titan Fortran implementation and examples.
- Cordier et al., *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers* (2021).

The modernization consolidates the duplicated density kernels, removes database and saved-state dependence, and replaces process termination with returned failures or exceptions. It preserves the hard-sphere contact denominator squared and the explicit chain composition derivative identified in the source comments. Caloric derivatives hold density fixed and differentiate reduced Helmholtz energy consistently. Association, polar terms, solid heat capacities, and empirical ideal-gas heat capacities are outside this project's scope.

Finalization: `submission.toml` identifies `src/TitanPCSAFT.jl` and its three required interfaces. Reasoning-based self-review checked coefficient transcription, dimensions, SI conversion, derivative constraints, entropy references, phase selection, and exclusion of trivial bubble solutions. Compilation and numerical tests were not executed in this tool-free attempt; the test suite is supplied for the runner.