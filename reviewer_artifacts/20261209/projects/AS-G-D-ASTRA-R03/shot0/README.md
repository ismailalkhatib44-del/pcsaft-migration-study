# PCSAFT

Self-contained Julia implementation of the non-associating PC-SAFT equation of state for one or two components. Only Julia standard libraries are used. Component parameters are explicit inputs; the implementation contains no compound database or case recognition.

The discovery manifest is `submission.toml`. It identifies `src/PCSAFT.jl`, module `PCSAFT`, and the three public functions.

## Loading and usage

From the project directory:

    julia --project=.

Then:

    using PCSAFT
    T = 298.15
    P = 8.0e6
    x = [0.5, 0.5]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.030; 0.030 0.0]

    s = evaluate_state(T, P, x, m, sigma, epsilon, mass, kij, "stable")
    s.converged
    s.rho_mol_m3
    s.lnphi

    p = evaluate_pressure(T, s.rho_mol_m3, x, m, sigma, epsilon, kij)

An alternative that requires no package loading is:

    include("src/PCSAFT.jl")
    using .PCSAFT

A binary bubble-point example:

    b = bubble_point(
        330.0, [0.5, 0.5],
        [2.0020, 3.0576], [3.6184, 3.7983], [208.110, 236.770],
        [44.0956, 86.1754], zeros(2, 2)
    )

Always inspect `converged` before using numerical results.

## Interfaces and units

`evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`

Required outputs are `rho_mol_m3`, `Z`, `Ares_J_mol`, `Hres_J_mol`, `Sres_J_mol_K`, `lnphi`, and `converged`. Additional outputs are `rho_kg_m3`, `Sres_PT_J_mol_K`, `Gres_J_mol`, and `message`.

`evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`

Outputs are `P_Pa`, `Z`, `Ares_J_mol`, `converged`, and `message`. Zero density is supported. Negative pressure or compressibility at a supplied nonzero density is retained as an EOS evaluation; this function does not select an equilibrium phase.

`bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

Outputs are `P_Pa`, normalized `y_vapor`, `rho_liquid_mol_m3`, `rho_vapor_mol_m3`, `converged`, and `message`. Exact pure endpoints reduce to a pure-fluid saturation calculation. One-component input is also accepted for saturation.

All thermodynamic outputs use SI. Segment diameters are supplied in angstrom, energy parameters as epsilon/k in kelvin, and molar masses in g/mol, as specified by the contract. Segment numbers may be noninteger and less than one, but must be positive. Molar mass affects mass-density conversion only.

Constants:

- R = 8.31446261815324 J/(mol K).
- Avogadro constant = 6.02214076e23 mol^-1.
- Boltzmann constant = R divided by the Avogadro constant.
- One cubic angstrom = 1e-30 cubic metres.

Mole fractions must be nonnegative and sum to one within 1e-8; accepted roundoff is normalized. Parameter lengths must agree, and `kij` must be finite, symmetric, and have a zero diagonal. Temperature, requested pressure, segment parameters, and molar masses must be positive. Fixed density must be nonnegative and below the close-packing bound.

## Residual-property conventions

The common potential is dimensionless residual molar Helmholtz energy:

    a = Ares / (R*T)
    Z = 1 + rho * derivative(a, rho)

Temperature derivatives hold molecular density and composition fixed. Composition derivatives are taken independently before applying the chemical-potential correction. Log fugacity coefficients are natural logarithms.

The supplied public entropy rows use the ideal-gas reference at the same temperature and density. Accordingly:

    Sres_J_mol_K = R * (-T*a_T - a)

Appendix A.48 of the paper and the supplied Fortran caloric routine use the ideal-gas reference at the same temperature and pressure. That result is returned separately:

    Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)

The remaining relationships are:

    Ares_J_mol = R*T*a
    Hres_J_mol = R*T*(-T*a_T + Z - 1)
    Gres_J_mol = R*T*(a + Z - 1 - log(Z))
    Gres_J_mol = Hres_J_mol - T*Sres_PT_J_mol_K

The public table's displayed compressibility field is Z-1; this implementation returns Z.

## Numerical method and scientific scope

The Helmholtz energy comprises the hard-sphere, chain, and dispersion contributions of Gross and Sadowski. It uses the supplied Fortran's full-precision universal coefficients, including its integer multipliers in the second-order coefficient table. The reciprocal missing from printed equation A.11 is included.

An internal scalar differentiation type propagates first and second derivatives through the same Helmholtz expression. This supplies pressure derivatives, temperature derivatives, and composition derivatives without external differentiation packages. Differentiating the complete chain term includes its explicit composition derivative, which is missing from printed equation A.35. The hard-sphere expression is rearranged to remove zero-density divisions.

Density calculations search for mechanical spinodals, partition the isotherm, and refine pressure roots with safeguarded Newton steps and bisection. `"vapor"` selects the lowest mechanically stable density root; `"liquid"` selects the highest. Either selects the sole stable root when only one exists. `"stable"` selects the root with the lowest Gibbs energy at the specified composition. This is homogeneous-root selection, not a composition-stability analysis or a multiphase flash.

The binary bubble solver enforces pressure equality and both component chemical-potential equalities. It uses logarithmic molecular densities, a vapor-composition logit, a numerical Newton Jacobian, damping, and multiple starting states derived from the EOS. Final acceptance independently checks the density branches, pressure closure, fugacity equality, and mechanical stability. Phase separation is measured using packing fractions; the solver does not assume that the liquid has higher molecular density across different compositions.

Pure saturation brackets fugacity equality between separate liquid and vapor roots. Critical or supercritical states without distinct coexistence phases are reported as unsuccessful saturation calculations.

Association, explicit polar contributions, parameter fitting, heat capacities, global mixture stability analysis, and general flash calculations are outside this implementation's scope. Root searches and multistart iterations are bounded; extreme or nearly critical inputs may return `converged=false` rather than a verified coexistence solution. Invalid inputs raise `ArgumentError`. Failed solves return NaN properties with `converged=false` and a diagnostic message.

## Self-checks

Run the included tests with:

    julia --project=. -e 'using Pkg; Pkg.test()'

The tests contain all 20 supplied public reference rows, with tolerances allowing displayed rounding and small constant differences. They also check pressure round trips, zero-density and dilute limits, finite-difference thermodynamic derivatives, residual chemical potentials, component permutation, pure endpoints, invalid inputs, pure saturation, and binary bubble closure. Public reference data appear only in the tests.

Scientific source: Gross and Sadowski, “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, together with the supplied Gross Fortran source.

Delivery review: the manifest, entry points, units, derivative constraints, entropy conventions, and failure paths were reviewed by reasoning against the supplied packet. No compilation or numerical self-checks were executed in the frozen tool-free environment.