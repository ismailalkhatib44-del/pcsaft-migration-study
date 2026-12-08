FrozenPCSAFT implements the non-associating, nonpolar PC-SAFT model of Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887. It supports one or two components with explicit parameters and uses only Julia standard libraries.

The interoperability manifest is `submission.toml`; the entry file is `src/FrozenPCSAFT.jl`, defining module `FrozenPCSAFT`. Julia 1.9 or later is supported.

Run Julia with this directory as its project:

    julia --project=.

Example homogeneous methane state:

    using FrozenPCSAFT
    q = evaluate_state(
        298.15, 1e7, [1.0], [1.0], [3.7039], [150.03],
        [16.0425], zeros(1, 1), "stable")
    q.converged
    q.rho_mol_m3
    q.lnphi

Example binary bubble point:

    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.11, 236.77]
    mass = [44.0956, 86.1754]
    kij = zeros(2, 2)
    b = bubble_point(320.0, [0.5, 0.5], m, sigma, epsilon, mass, kij)

Fixed-density pressure:

    p = evaluate_pressure(
        320.0, 2000.0, [0.5, 0.5], m, sigma, epsilon, kij)

Inputs use K, Pa, mol/m³, and molecular masses in g/mol. Segment diameters `sigma_A` are in angstrom, and `epsilon_K` denotes epsilon divided by Boltzmann's constant. Outputs use SI: mol/m³, kg/m³, J/mol, and J/(mol K). Mole fractions must be finite, nonnegative, and sum to one within 1e-8; small normalization roundoff is removed. The interaction matrix must be finite, symmetric, and have zero diagonal. Positive segment numbers below one are permitted.

Constants are R = 8.31446261815324 J/(mol K) and Avogadro's constant = 6.02214076e23 mol⁻¹. The conversion from molar density to number density in angstrom⁻³ is Avogadro's constant times 1e-30. These constants imply k_B = 1.380649e-23 J/K.

Returned `Z` includes the ideal contribution. It is one plus the quantity displayed as compressibility in the supplied public table. `Ares_J_mol` is residual molar Helmholtz energy relative to the ideal gas at the same temperature and density.

The public table's entropy convention differs from the pressure-reference entropy in paper Eq. A.48. Accordingly:

- `Sres_J_mol_K` is the residual entropy at the same temperature and density: -R(a + T da/dT).
- `Sres_TP_J_mol_K` adds R ln(Z), giving the residual entropy at the same temperature and pressure.
- `Hres_J_mol` is RT[-T da/dT + Z - 1].
- `Gres_TP_J_mol` equals Hres - T Sres_TP and also RT times the composition-weighted sum of `lnphi`.

Here a = Ares/(RT), and temperature derivatives hold molar density and composition fixed.

The Helmholtz energy uses Appendix A's hard-chain and dispersion terms and Table 1's universal coefficients. Moment ratios remove the zero-density singularities of the printed hard-sphere expression. Temperature and unconstrained composition derivatives use an internal forward derivative type. Differentiating the complete hard-chain expression includes the direct derivative of x_i(m_i-1)ln(g_ii), which is absent from the printed A.35. Pressure is evaluated from A.25–A.31 and its density derivative is propagated through the same arithmetic.

Density calculations locate spinodals, partition the isotherm, and solve the increasing-pressure branches with safeguarded Newton iterations. `"vapor"` selects the lowest mechanically stable density, `"liquid"` the highest, and `"stable"` the minimum molar Gibbs energy among these roots at the specified composition. When only one such root exists, all three selections return it. `"stable"` does not perform a global mixture phase-split or liquid-liquid stability calculation.

Bubble calculations solve equality of pressure and both component chemical potentials, with logarithmic densities and a vapor composition ratio as unknowns. Multiple initial values are tried. Pure-fluid saturation and corresponding-states estimates supply initial values only; reported results must satisfy the PC-SAFT equations. Final checks require positive pressure, positive mechanical slopes, distinct phase densities, the highest liquid root, and the lowest vapor root. Exact endpoint liquid compositions use pure-fluid saturation.

The searched packing-fraction domain is 0 to 0.74048. Fixed-density calculations may return negative pressure or an unstable homogeneous state; this is a valid EOS evaluation rather than a claim of phase stability. State and bubble solvers return `converged=false` with NaN required outputs when no verified solution is found. Invalid inputs raise clear errors. Bubble calculations can fail near critical endpoints, outside coexistence, or when the finite multistart search does not reach a solution. A density contrast below approximately 1e-4 is intentionally not certified as distinct coexistence.

Run the supplied checks with:

    julia --project=. test/runtests.jl

Tests cover all 20 supplied public rows with tolerances reflecting their rounded values, Helmholtz-pressure consistency, Gibbs/fugacity identities, the ideal-density limit, component permutation, pure-component limits, invalid inputs, and binary coexistence consistency. Public observations occur only in the tests, never in the EOS or solvers.

Finalization note: the manifest and entry file are identified above. Reasoning-based self-review checked coefficient transcription, SI conversions, the ideal-gas contribution, the public entropy convention, full composition differentiation, root selection, and rejection of trivial bubble solutions. Compilation and tests were not executed because this submission was prepared under the frozen tool-free envelope.