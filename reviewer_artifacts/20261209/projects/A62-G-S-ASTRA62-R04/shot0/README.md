# GrossPCSAFT

Self-contained Julia implementation of the non-associating PC-SAFT equation of state for pure fluids and binary mixtures. The model follows Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, and the supplied Gross `PC_SAFT_PROP.f` routines.

The submission manifest is `submission.toml`. Its entry file is `src/GrossPCSAFT.jl`. The runtime uses Julia Base only. Julia 1.6 or newer is supported.

## Usage

Start Julia in the project directory with `julia --project=.` and enter

    using GrossPCSAFT

    T = 298.15
    P = 8.0e6
    x = [0.5, 0.5]
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]

    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    @show s.converged s.rho_mol_m3 s.Z s.lnphi

    p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    @show p.P_Pa p.Ares_J_mol

For a pure fluid, supply one-element vectors and `zeros(1,1)` for the interaction matrix.

A binary bubble-point example is

    b = bubble_point(320.0, [0.4, 0.6],
                     [2.0020, 3.0576],
                     [3.6184, 3.7983],
                     [208.110, 236.770],
                     [44.0956, 86.1754],
                     zeros(2,2))
    @show b.converged b.P_Pa b.y_vapor

## Units and conventions

- Temperature is in K and pressure in Pa.
- Molar and mass densities are in mol/m³ and kg/m³.
- Segment number is dimensionless, segment diameter is in Å, and epsilon divided by Boltzmann's constant is in K.
- Input molar masses are in g/mol. They enter only the mass-density conversion.
- Energy and entropy outputs are in J/mol and J/(mol K).
- `Z` includes the ideal-gas contribution. `lnphi` contains natural logarithms of fugacity coefficients.
- Mole fractions must be nonnegative and sum to unity within 1e-8. Small normalization roundoff is removed. The interaction matrix must be symmetric with a zero diagonal.
- Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076 × 10²³ mol⁻¹ and 1 Å³ = 10⁻³⁰ m³. Packing fractions are limited to π/(3√2).

`Ares_J_mol` uses the ideal gas at the same temperature and molar density. `Hres_J_mol` uses the ideal-gas enthalpy at the same temperature.

The supplied public entropy values satisfy the equal-density identity `Sres = (Hres - RT(Z-1) - Ares)/T`. Accordingly, `Sres_J_mol_K` reports that entropy. The original Fortran caloric routine and Appendix A.48 additionally include `R log(Z)` for the equal-temperature, equal-pressure reference. This second convention is available as `Sres_TP_J_mol_K`. `Gres_J_mol` uses the equal-pressure convention and equals `RT sum(x .* lnphi)`.

## Numerical method

The original dispersion coefficients retain their Fortran precision. The compressibility correction uses the reciprocal specified by Gross's correction to equation A.11.

A single residual Helmholtz expression supplies pressure, chemical potentials, caloric properties and second derivatives through internal second-order forward differentiation. The binary composition derivative follows the normalized composition direction. Temperature derivatives hold molar density fixed, including the temperature dependence of effective diameters and packing fraction.

Density inversion locates pressure extrema and uses bracketed Newton iteration on mechanically increasing intervals. `"vapor"` selects the lowest-density root, `"liquid"` the highest-density root and `"stable"` the minimum residual Gibbs energy among the available roots. A single available root serves all three selectors. Stable-root selection compares homogeneous phases at the specified composition and does not perform a composition-changing flash.

The bubble solver enforces pressure and component fugacity equality with a damped Newton method in logarithmic vapor density and composition ratio. It checks density separation, mechanical stability, local compositional stability and pressure closure. Pure endpoints use a separate saturation-pressure bracket. The solver can return `converged=false` near critical points, outside the vapor-liquid region or when a distinct equilibrium cannot be established. It does not perform a global multiphase stability search.

Input errors raise descriptive exceptions. Unsuccessful state and bubble calculations return `converged=false` with NaN properties. Fixed-density evaluation permits the mathematical pressure continuation through mechanically unstable regions and returns a separate `mechanically_stable` flag.

## Verification

Run the included tests using

    julia --project=. -e "using Pkg; Pkg.test()"

The test suite covers public methane and nitrogen–methane values, density-pressure inversion, thermodynamic derivative identities, permutation symmetry, dilute behavior, input validation, binary fugacity equality and pure saturation.

The one-shot self-review checked dimensional conversions, coefficient multipliers, the corrected reciprocal, density and composition derivatives, entropy conventions, equilibrium residuals and the manifest interfaces. The frozen delivery environment did not permit compilation or execution. The included tests therefore remain unexecuted at submission time.