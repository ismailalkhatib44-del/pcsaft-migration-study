TitanPCSAFT is a self-contained Julia implementation of non-associating PC-SAFT for one or two components. It uses explicit parameters and Julia standard libraries; it does not read a component database or invoke another thermodynamic implementation.

Load with Julia 1.9 or newer:

    julia --project=. examples/demo.jl

In Julia:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Check `converged` before using a result. Invalid inputs raise descriptive exceptions. Failure to resolve a homogeneous pressure root raises an error; an unsuccessful bubble search returns `converged=false` with a message and NaN result fields.

Inputs follow the frozen interface: temperature in K, pressure in Pa, molar density in mol/m3, segment diameter in angstrom, segment energy divided by Boltzmann's constant in K, and molar mass in g/mol. Returned energies are J/mol and entropies J/(mol K). Mass density, when returned, is kg/m3. Segment numbers and diameters must be positive; nonnegative energies permit the hard-sphere limit. Compositions must be nonnegative and sum to one within 1e-10. Only this roundoff discrepancy is normalized. Interaction matrices must be finite, symmetric, and have zero diagonal.

`Z` is the total compressibility factor. The public reference display called “Compressibility factor” instead reports `Z-1`.

`Sres_J_mol_K` follows the supplied public reference table: residual entropy relative to ideal gas at the same temperature and density. With a = Ares/(RT), its definition is -R(a + T da/dT), holding density and composition fixed. `Sres_PT_J_mol_K` supplies the alternative residual relative to ideal gas at the same temperature and pressure, obtained by adding R log(Z). The public rows distinguish these conventions; for example their entropy is consistent with (Hres-Ares)/T - R(Z-1).

The calculation uses R = 8.31446261815324 J/(mol K), Avogadro's constant 6.02214076e23 mol^-1, and 1 angstrom^3 = 1e-30 m^3. Binary interaction parameters are constant during temperature differentiation.

For homogeneous states, `"vapor"` selects the lowest-density mechanically stable root, `"liquid"` the highest-density root, and `"stable"` the root of lowest molar Gibbs energy at the specified composition. When only one root exists, all three choices select it. This homogeneous-root comparison is not a global mixture flash or a test against separation into different compositions.

The bubble solver enforces equal pressure and both component fugacities. It verifies positive mechanical slopes and the liquid/vapor pressure branches before accepting a solution. Pure endpoints use pure-fluid saturation. The search is bounded; critical coalescence, extremely narrow branches, and difficult or absent equilibria can return failure. It does not calculate association, polar contributions, solids, caloric ideal-gas models, or a general liquid-liquid flash.

Equations and universal coefficients follow Gross and Sadowski (2001), DOI 10.1021/ie0003887, especially Table 1 and Appendix A. The migration also draws on Daniel Cordier's supplied Titan Fortran implementation and Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers.” The implementation retains the squared denominator in the contact function and includes the direct chain-composition derivative missing from the printed A.35. Fugacity and temperature derivatives are computed from the implemented Helmholtz expression with complex-step differentiation. Pressure uses its analytical density derivative.

Run the supplied checks with:

    julia --project=. -e 'using Pkg; Pkg.test()'

Tests cover all 20 public reference states, the hard-sphere and zero-density limits, pressure and temperature derivative identities, chemical potentials, component permutation, input rejection, liquid/vapor branches, and binary bubble fugacity equality. Public reference values appear only in tests.

Delivery manifest: `submission.toml`. Entry file: `src/TitanPCSAFT.jl`. Reasoning-based self-review checked units, coefficients, derivative constraints, entropy conventions, root selection, and rejection of collapsed bubble solutions. No compilation or numerical tests were executed during this tool-free delivery.