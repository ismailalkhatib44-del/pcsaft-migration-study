# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT using explicit component parameters. It implements the three interfaces in `submission.toml`; the entry file is `src/TitanPCSAFT.jl` and the module is `TitanPCSAFT`. Only Julia Base is needed for calculations. The tests use the standard-library `Test` module.

Run the example from the project directory with `julia --project=. examples/demo.jl`. Run the included checks with `julia --project=. test/runtests.jl`.

After `using TitanPCSAFT`, call:

    state = evaluate_state(
        298.15, 1e6, [1.0], [1.0], [3.7039], [150.03],
        [16.0425], zeros(1, 1), "stable"
    )
    pressure = evaluate_pressure(
        298.15, state.rho_mol_m3, [1.0], [1.0], [3.7039],
        [150.03], zeros(1, 1)
    )

For binary equilibrium:

    bubble = bubble_point(
        110.0, [0.2, 0.8], [1.2414, 1.0], [3.2992, 3.7039],
        [89.223, 150.03], [28.0134, 16.0425], [0.0 0.03; 0.03 0.0]
    )

Inspect `bubble.converged` before using its values.

Inputs follow the frozen interface: temperature in K, pressure in Pa, density in mol/m³, segment diameter in angstrom, segment energy divided by Boltzmann's constant in K, and molar mass in g/mol. Molar mass is converted internally to kg/mol; the additional mass-density output is kg/m³. Energies are J/mol and entropies J/(mol K). The gas constant is exactly the requested `8.31446261815324`; Avogadro's constant is `6.02214076e23 mol⁻¹`, and the consistent Boltzmann constant is `R/NA`. One angstrom is `1e-10 m`.

Composition entries must be finite and nonnegative and sum to one within `1e-10`. Only rounding-sized normalization errors are corrected. Parameters must be finite and positive. The interaction matrix must be symmetric with a zero diagonal, within `1e-12`. Inputs are copied; calculations do not mutate caller arrays or maintain global state. Supplied interaction parameters are held constant with temperature.

The required `Sres_J_mol_K` output uses the entropy departure relative to ideal gas at the same T and density. This matches the supplied EgiChem reference rows. The paper's same-T, same-P entropy departure is also returned as `Sres_PT_J_mol_K`. Specifically, with reduced Helmholtz energy a:

    Ares = R*T*a
    Hres = R*T*(-T*da/dT_at_density + Z - 1)
    Sres = R*(-T*da/dT_at_density - a)
    Sres_PT = Sres + R*log(Z)
    Gres = Ares + R*T*(Z - 1 - log(Z))

`Z` includes the ideal contribution of one; the public table's displayed compressibility field is Z−1. `lnphi` contains natural logarithms of fugacity coefficients, with component fugacity `x[i]*P*exp(lnphi[i])`.

Pressure and Helmholtz energy follow Gross and Sadowski (2001), Table 1 and Appendix A. The hard-sphere contact expression uses the squared denominator in A.7. The C1 expression includes its reciprocal. Composition differentiation includes the explicit chain-weight derivative missing from printed A.35, consistent with differentiating A.4 and with Cordier's source correction. Analytical pressure, complex-step composition derivatives, and complex-step temperature derivatives all use the same Helmholtz model. Temperature derivatives are taken at fixed density, correcting the legacy enthalpy calculation's differentiation path.

Density inversion locates spinodals and solves within mechanically stable intervals using safeguarded Newton iterations. `"vapor"` selects the lowest-density stable root and `"liquid"` the highest; when only one root exists both select it. `"stable"` minimizes homogeneous Gibbs energy among these roots at the specified composition. This does not perform a mixture flash or prove global stability against composition changes. Packing fractions must remain below `pi/(3sqrt(2))`.

The binary bubble solver solves both logarithmic fugacity equalities in log pressure and vapor-composition logit. It uses parameter-derived initialization, damping, multiple starts, and separate liquid/vapor density solves. It rejects identical-phase solutions and verifies the final pressures. Pure composition endpoints use pure-fluid equal-Gibbs saturation. A critical point with indistinguishable densities is not reported as a distinct bubble point.

Invalid inputs raise `ArgumentError`. Unsuccessful homogeneous calculations raise `CalculationError`. Unsuccessful bubble calculations return `converged=false`, NaN properties, and an explanatory message. A failed search is not proof that equilibrium does not exist. Finite density searches and multistart equilibrium searches cannot guarantee every root for pathological parameters or arbitrarily close to criticality.

This migration retains the non-associating hard-chain and dispersion model from Daniel Cordier's Titan implementation. It replaces database/name coupling, repeated EOS implementations, saved mutable state, process termination, and unconstrained density Newton iterations. The unrelated console library, solid heat-capacity tables, empirically adjusted ideal-gas heat capacities, and unfinished association code are outside the frozen interface and are not included.

Scientific sources supplied with the task are Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887; Cordier et al., “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers” (2021); and Cordier's supplied PC-SAFT-Titan Fortran source. Reference values in the tests reproduce the supplied frozen public table and are never used by the implementation.

The one-shot reasoning review checked unit conversions, coefficient transcription, the zero-density limit, pressure/Helmholtz differentiation, unconstrained composition derivatives, entropy reference conventions, phase selection, and rejection of trivial equilibrium solutions. Executable checks cover all 20 public states, thermodynamic identities, component permutation, input validation, Titan liquid/vapor branches, binary fugacity equality, and a pure endpoint. No compilation or tests were executed in the tool-free delivery environment.