# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for explicit one- and two-component parameter sets. Only Julia standard libraries are required.

Start Julia with `julia --project=.` and load the package with `using TitanPCSAFT`. Alternatively, include `src/TitanPCSAFT.jl` and use `.TitanPCSAFT`. Run the example with `julia --project=. examples/demo.jl`; run the supplied checks with `julia --project=. -e 'using Pkg; Pkg.test()'`.

## Inputs and calls

All component vectors use the same order. Supply normalized, nonnegative mole fractions; positive segment numbers, segment diameters, segment energies, and molar masses; and a finite symmetric interaction matrix with zero diagonal.

External units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). The two parameter exceptions are `sigma_A`, in angstrom, and `molar_mass_g_mol`, in g/mol. `epsilon_K` means epsilon divided by Boltzmann's constant, in K.

For the supplied nitrogen/methane parameters:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    state = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon,
                           mass, kij, "liquid")
    pressure = evaluate_pressure(90.0, state.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Results are named tuples. Check `converged` before using them. State results include molar and mass density, full compressibility factor `Z`, residual energies, entropy, and natural logarithms of fugacity coefficients. Pressure evaluation also supports zero density, returning the ideal-gas limit. Negative calculated pressure at a prescribed positive density is retained as part of the homogeneous EOS.

The phase strings are `"vapor"`, `"liquid"`, and `"stable"`. Vapor selects the lowest-density increasing-pressure root; liquid selects the highest. Stable selects the lowest homogeneous molar Gibbs energy among those roots. This selection is not a mixture flash or a global composition-stability analysis.

The bubble solver enforces equal pressure and both component chemical potentials, normalized vapor composition, positive mechanical slopes, distinct phase densities, and the liquid/vapor root conventions. Binary endpoint compositions use pure-fluid saturation. A failed bubble search returns `converged=false`, a diagnostic message, and NaN scalar outputs. Failure can mean absent coexistence or unsuccessful numerical search; it is not proof that coexistence is impossible. Near-critical solutions and exceptionally narrow spinodal intervals can require finer numerical resolution than the internal scan.

## Thermodynamic conventions

The Helmholtz expression follows Gross and Sadowski (2001), Appendix A. Define `a = Ares/(R*T)` and differentiate at fixed molar density and composition:

    Ures = -R*T^2 * da/dT
    Hres = Ures + R*T*(Z - 1)
    Sres(T,rho) = (Ures - Ares)/T
    Sres(T,P) = Sres(T,rho) + R*log(Z)
    Gres(T,P) = Ares + R*T*(Z - 1 - log(Z))

`Sres_J_mol_K` uses the fixed-density ideal reference, matching the supplied EgiChem public rows. `Sres_PT_J_mol_K` supplies the same-pressure reference in paper equations A.47–A.48. These entropy references differ by `R*log(Z)`. `Hres_J_mol` uses the usual enthalpy departure; `Ares_J_mol` uses the same-temperature, same-density ideal Helmholtz reference.

`lnphi` follows A.32–A.33. Composition derivatives hold molar density fixed and vary each mole fraction independently inside the derivative calculation. The public API validates normalization separately. The implemented derivative includes the explicit chain-weight term omitted in printed A.35.

The returned `Z` includes the ideal contribution of one. The supplied public display column described as “compressibility factor” instead reports `Z-1`.

Constants are `R = 8.31446261815324 J/(mol K)`, `NA = 6.02214076e23 mol^-1`, and `1 angstrom = 1e-10 m`. Internally, molecular number density is `rho_mol_m3 * NA * 1e-30` in angstrom⁻³. These constants imply `kB = R/NA = 1.380649e-23 J/K`.

## Scientific and migration notes

The model retains the temperature-dependent hard diameter, hard-chain reference, universal dispersion coefficients, and Lorentz–Berthelot mixing rules. Parameters are supplied directly; no database, compound-name dispatch, external implementation, or reference-result lookup participates in calculations.

Temperature and composition derivatives use an internal directional differentiation type. Pressure uses the explicit analytical PC-SAFT expression. Density searches bracket increasing-pressure branches instead of relying on an unconstrained Newton iteration. Binary coexistence uses damped Newton iteration in logarithmic densities and vapor-composition logit coordinates.

Association, explicit polar contributions, solid heat-capacity tables, and empirical ideal-gas heat-capacity fits are outside the submission contract. The unfinished legacy association routine is not activated. Molar masses affect mass-density conversion, not the molar EOS.

Scientific sources supplied with the task:

- Gross and Sadowski, *Ind. Eng. Chem. Res.* 2001, 40, 1244–1260, DOI 10.1021/ie0003887.
- Cordier et al., *Vertical compositional variations of liquid hydrocarbons in Titan’s alkanofers*, supplied 2021 manuscript.
- Daniel Cordier's supplied Titan Fortran implementation and examples.
- The supplied frozen component, interaction, and EgiChem reference tables.

## Submission and checks

The manifest is `submission.toml`; the entry file is `src/TitanPCSAFT.jl`; the module is `TitanPCSAFT`.

Reasoning-based review covered coefficient transcription, density and unit conversions, the sign of the C1 derivative, full versus residual Z, unconstrained composition differentiation, the explicit hard-chain composition term, fixed-density temperature derivatives, entropy reference conversion, and exclusion of trivial bubble solutions.

Executable checks are included for all 20 supplied public states, pressure/Helmholtz derivative consistency, thermal departure consistency, component permutation, invalid inputs, binary coexistence, and pure endpoint coexistence. They were not executed during this frozen tool-free attempt.