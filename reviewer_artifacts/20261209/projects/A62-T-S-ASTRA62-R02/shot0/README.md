# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures, based on Daniel Cordier's Titan Fortran implementation and Gross and Sadowski (2001).

The submission manifest is `submission.toml`. The module entry file is `src/TitanPCSAFT.jl`. The implementation uses Julia Base and has no external runtime dependencies.

## Quick start

Start Julia in the project directory with `julia --project=.` and enter the following commands.

    using TitanPCSAFT

    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "liquid")
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, mass, kij, "vapor")

    pressure = evaluate_pressure(90.0, liquid.rho_mol_m3, x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

    methane = evaluate_state(298.15, 1e6, [1.0], [1.0], [3.7039],
                             [150.030], [16.0425], zeros(1, 1), "stable")

Each function returns a named tuple. For example, use `liquid.rho_mol_m3`, `liquid.lnphi`, `exp.(liquid.lnphi)` or `bubble.y_vapor`.

## Inputs and units

- Temperature is in K and pressure in Pa.
- Molar density is in mol/m³. The optional mass-density output is in kg/m³.
- `x` contains normalized mole fractions in component order.
- `m` is the positive real segment number.
- `sigma_A` is the segment diameter in angstrom.
- `epsilon_K` is the segment energy divided by Boltzmann's constant, in K.
- `molar_mass_g_mol` is supplied in g/mol and converted internally to kg/mol.
- `kij` is a symmetric, dimensionless matrix with zero diagonal. Its entries are held fixed during temperature differentiation.

The gas constant is 8.31446261815324 J/(mol K). The Avogadro constant is 6.02214076 × 10²³ mol⁻¹. One angstrom equals 10⁻¹⁰ m.

## Thermodynamic conventions

`Z` is the full compressibility factor. `Ares_J_mol` is the residual molar Helmholtz energy relative to the ideal gas at equal temperature and density.

With `a = Ares/(RT)`, the implementation evaluates

    Z = 1 + rho * (da/drho)_T,x
    Hres = RT * (Z - 1 - T * (da/dT)_rho,x)
    Sres = -R * (a + T * (da/dT)_rho,x)

`Sres_J_mol_K` follows the equal-density entropy convention represented by the supplied public values. The additional `Sres_TP_J_mol_K` includes the `R log(Z)` correction for the equal-pressure ideal-gas reference in Gross and Sadowski equation A.48.

`lnphi` contains natural logarithms of fugacity coefficients in component order. Component fugacity is `x[i] * P * exp(lnphi[i])`.

## Numerical method

The Helmholtz energy combines the hard-chain reference and both dispersion contributions. The pressure uses the analytic density derivative. Temperature and binary composition derivatives use complex-step differentiation of the same Helmholtz kernel, including changes in effective segment diameters and packing fraction.

The density solver locates pressure turning points and brackets increasing portions of the isotherm up to the close-packing limit. Vapor and liquid requests select the lowest and highest mechanically stable density roots. When only one root exists, both requests return it. The stable homogeneous state minimizes molar Gibbs energy among the available roots at fixed composition. This selection does not perform a two-phase flash.

The bubble solver uses logarithmic vapor-density and composition coordinates, pressure inversion on the liquid branch, and damped Newton iterations for chemical-potential equality. It checks pressure closure, branch membership, mechanical stability and separation of the phase densities. Critical or nearly coincident phases can cause the solver to report failure.

Invalid inputs and unsuccessful calculations raise descriptive Julia exceptions. Successful calculations return `converged = true`. Direct fixed-density evaluations can yield negative EOS pressures in unstable regions.

Association, polar contributions, solids and empirical ideal-gas heat-capacity models are outside the implemented scope.

## Verification

Run `julia --project=. test/runtests.jl` from the project directory.

The supplied tests cover all 20 public reference states, pressure inversion, Helmholtz derivatives, component permutation, dilute behavior, Titan vapor and liquid roots, binary fugacity equality and input rejection. The reference values are confined to the tests.

The pre-submission review checked the coefficient transcription, density conversions, reciprocal compressibility term, explicit hard-chain composition derivative, fixed-density temperature derivative, entropy convention and phase-selection logic. Compilation and numerical tests were not executed during the tool-free submission.

## References

- Gross, J. and Sadowski, G. (2001). Perturbed-Chain SAFT. Industrial & Engineering Chemistry Research 40, 1244–1260. DOI 10.1021/ie0003887.
- Cordier, D. et al. (2021). Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers. arXiv 2107.06348.
- Cordier, D. PC-SAFT-Titan Fortran implementation. Archived under DOI 10.5281/zenodo.5085305.