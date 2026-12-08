# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. Inputs are explicit component parameters. Only Julia standard libraries are used.

The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`. Load the package with `using TitanPCSAFT` while Julia is started with `--project=.`. Alternatively, include the entry file and use `.TitanPCSAFT`.

Run the example with:

    julia --project=. examples/titan.jl

Run the supplied tests with:

    julia --project=. -e 'using Pkg; Pkg.test()'

## Usage

The following example specifies nitrogen and methane using the supplied Titan parameters:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    q = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                       masses, kij, "liquid")
    p = evaluate_pressure(90.0, q.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)

Results are named tuples. Check `b.converged` before using a bubble result. Homogeneous-state failures raise `ConvergenceError`; invalid inputs raise clear argument, dimension, or domain errors.

## Units and references

Temperature is in K, pressure in Pa, and molar density in mol/m³. `sigma_A` is in angstrom, `epsilon_K` means epsilon divided by Boltzmann's constant in K, and the explicitly named `molar_mass_g_mol` argument is in g/mol. Returned mass density is in kg/m³. Energies and entropies are in J/mol and J/(mol K).

Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol⁻¹, and 1 Å³ = 1e-30 m³. Pressure uses R consistently with molar density; the equivalent Boltzmann constant is R divided by Avogadro's constant.

`Z` is the full compressibility factor. The supplied public website's displayed value is Z−1.

Let alpha = Ares/(RT). Temperature derivatives below hold molar density, composition, component parameters, and the supplied kij matrix fixed:

- Ares = RT alpha.
- Ures = −RT² alpha_T.
- Hres = Ures + RT(Z−1).
- `Sres_J_mol_K` = −R(alpha + T alpha_T).
- `Sres_TP_J_mol_K` = `Sres_J_mol_K` + R ln(Z).
- ln(phi_i) = mu_i^res/(RT) − ln(Z).

The required entropy field uses the same-temperature, same-density ideal-gas reference, matching the supplied public numerical table. Equation A.48 of Gross and Sadowski instead uses a same-temperature, same-pressure reference; that quantity is also returned explicitly as `Sres_TP_J_mol_K`. This distinction is necessary to reproduce the supplied entropy values without changing the thermodynamics.

The molar mass only converts molar density to mass density. Mixture molar mass is mole-fraction weighted.

## Scientific implementation

The model follows Gross and Sadowski, “Perturbed-Chain SAFT,” Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, particularly Table 1 and Appendix A. The supplied Daniel Cordier Titan Fortran implementation and Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan’s alkanofers,” provide migration context and examples.

The implementation retains the hard-chain and dispersion contributions, temperature-dependent effective diameters, and Lorentz–Berthelot mixing rules with explicit symmetric kij. It uses the squared denominator in A.7, reciprocal C1 in A.11, and negative derivative sign in A.31.

Pressure is evaluated analytically. Temperature and unconstrained composition derivatives use complex-step differentiation of the same residual Helmholtz function. Composition perturbations hold molar density fixed and are not renormalized. This includes the explicit chain derivative omitted from the printed A.35 and already corrected in the supplied Fortran.

Temperature derivatives do not differentiate along a constant-pressure density solution. This corrects the legacy optional enthalpy calculation. The unfinished association routine, terminal-formatting library, database dependence, and empirical ideal-gas heat-capacity adjustments are outside this project's non-associating contract.

## Root selection and equilibrium

Density calculations locate pressure extrema and bracket roots on increasing-pressure intervals below the closest-packing limit. `"vapor"` selects the lowest-density mechanically stable root; `"liquid"` selects the highest. When only one such root exists, both select it. `"stable"` minimizes Gibbs energy among the homogeneous roots at the specified composition. It does not perform a mixture stability analysis or a flash calculation.

The binary bubble solver simultaneously enforces equal pressure and both chemical potentials in logarithmic density and vapor-composition coordinates. It uses damped Newton iterations with multiple thermodynamic starting estimates. Returned phases must have positive pressure, positive isothermal pressure slopes, and verified pressure and fugacity residuals. Pure-composition endpoints use a bracketed pure-fluid saturation calculation.

Identical-phase solutions are rejected. Density ratios within 0.1% of unity are treated as unresolved near-critical coexistence and return failure. Finite spinodal scanning and local equilibrium iteration do not guarantee discovery of every root for extreme parameters, complicated phase topology, or arbitrarily close critical states. Failure is reported rather than replaced with an ideal-gas or fabricated equilibrium answer.

No external database, runtime executable, thermodynamic package, network access, or reference-result lookup is used. Input arrays are copied; calculations do not retain mutable global state.

## Review and validation status

This submission was prepared under the tool-free envelope. No Julia compilation or tests were executed, and no runtime success is claimed.

The reasoning-based review checked coefficient transcription, dimensions, density conversion, the dilute limit, pressure–Helmholtz consistency, unconstrained composition differentiation, entropy reference conventions, root selection, and rejection of trivial bubble solutions.

The included runnable tests cover all 20 supplied public rows with rounding-aware tolerances, pressure round trips, energy identities, chemical potentials from extensive-energy derivatives, component permutation, invalid inputs, the dilute limit, and a nitrogen–methane bubble equilibrium. Reference values occur only in tests.