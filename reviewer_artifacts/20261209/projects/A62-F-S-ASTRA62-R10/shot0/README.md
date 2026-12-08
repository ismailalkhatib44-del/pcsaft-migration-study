# PCSAFT.jl

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. All component parameters are supplied by the caller. The runtime uses Julia Base only.

## Loading and use

Start Julia in the project directory with `julia --project=.` and enter the following commands.

    using PCSAFT

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]
    x = [0.5, 0.5]

    s = evaluate_state(298.15, 8e6, x, m, sigma, epsilon,
                       mass, kij, "stable")
    s.rho_mol_m3
    s.lnphi
    s.Hres_J_mol

    f = evaluate_pressure(298.15, s.rho_mol_m3, x,
                          m, sigma, epsilon, kij)
    f.P_Pa

A binary bubble-point example uses propane and n-hexane.

    b = bubble_point(320.0, [0.4, 0.6],
                     [2.0020, 3.0576], [3.6184, 3.7983],
                     [208.110, 236.770], [44.0956, 86.1754],
                     zeros(2, 2))
    b.converged && println((b.P_Pa, b.y_vapor))

For a pure fluid, supply one-element vectors and `zeros(1, 1)` as the interaction matrix.

## Units and conventions

- Temperature is in K, pressure in Pa and molar density in mol/m³.
- Segment numbers and mole fractions are dimensionless. Segment diameters are in Å and segment energies are expressed as epsilon/k in K.
- Molar masses are in g/mol. The additional mass-density output is in kg/m³.
- The binary interaction matrix must be symmetric with zero diagonal. The cross energy uses the geometric mean multiplied by `1-kij`.
- The gas constant is 8.31446261815324 J/(mol K). The Avogadro constant is 6.02214076 × 10²³ mol⁻¹. Multiplying molar density by the latter and by 10⁻³⁰ gives molecular number density in Å⁻³.
- `Z` includes the ideal-gas contribution of one. `lnphi` contains natural logarithms of fugacity coefficients in component order.
- `Ares_J_mol` and `Hres_J_mol` are residual molar Helmholtz energy and enthalpy in J/mol.

The supplied public entropy observations satisfy the constant-volume residual identity

    Sres = (Hres - Ares)/T - R*(Z-1).

Accordingly, `Sres_J_mol_K` uses the ideal-gas reference at equal temperature and density. The additional `Sres_TP_J_mol_K` uses the ideal-gas reference at equal temperature and pressure and equals `Sres_J_mol_K + R*log(Z)`. Both are in J/(mol K).

## Scientific and numerical implementation

The model follows Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887, especially Table 1 and Appendix A.

`helmholtz.jl` evaluates the hard-chain and first- and second-order dispersion terms. It factors the density dependence out of the hard-sphere moments to retain the zero-density limit. Pressure uses the analytic packing-fraction derivative. Complex-step differentiation of the full Helmholtz expression supplies temperature and binary composition derivatives at fixed molar density.

`density.jl` searches for isothermal pressure extrema and inverts mechanically stable intervals with safeguarded Newton iteration. `"vapor"` selects the lowest-density root and `"liquid"` selects the highest-density root. Both select the same root when only one exists. `"stable"` minimizes homogeneous Gibbs energy over the available roots at the specified composition.

`equilibrium.jl` solves pressure and component fugacity equality using vapor log density and log mole ratio. It checks density separation, pressure closure, vapor-root selection and local stability. Pure-composition endpoints are supported. A failed equilibrium calculation returns `converged=false` and NaN numerical fields.

Invalid inputs raise descriptive exceptions. Fixed-density evaluation permits the zero-density limit and signed EOS pressures within the physical packing range. The homogeneous solver requires positive specified pressure.

The implementation excludes association and explicit polar contributions. Homogeneous root selection does not perform a general multiphase flash or global tangent-plane stability search. Very close to criticality, phase separation may be numerically unresolved, in which case the equilibrium calculation can report failure.

## Submission and self-checks

The discovery manifest is `submission.toml` and its entry file is `src/PCSAFT.jl`.

Run `julia --project=. test/runtests.jl` for the included regression and consistency checks. They cover the 20 supplied public observations, pressure inversion, the Helmholtz pressure derivative, entropy and Gibbs identities, component permutation, bubble-point fugacity equality, a pure endpoint and invalid inputs.

The one-shot review was reasoning-based. It covered coefficient transcription, density conversion, hard-chain algebra, pressure differentiation, entropy reference selection, chemical-potential derivatives and equilibrium residuals. Compilation and numerical tests were not executed in the tool-free submission environment.