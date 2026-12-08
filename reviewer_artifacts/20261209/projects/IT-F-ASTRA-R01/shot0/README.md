# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for explicit pure-fluid and binary parameters. Julia 1.9 or later is required. The computational module has no package dependencies and performs no file, database, network, or external-program access.

The submission manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

Start Julia with `julia --project=.` and use:

    using TitanPCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    liquid = evaluate_state(110.0, 150000.0, x, m, sigma,
                            epsilon, masses, kij, "liquid")
    @assert liquid.converged
    println(liquid.rho_mol_m3)
    println(liquid.lnphi)

    pressure = evaluate_pressure(110.0, liquid.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)
    println(bubble)

The module can also be loaded directly with `include("src/TitanPCSAFT.jl")` followed by `using .TitanPCSAFT`.

All component vectors share one ordering. Mole fractions must be nonnegative and sum to one within 1e-10; only this small normalization error is removed. Segment numbers, diameters, energies, and molar masses must be finite and positive. `kij` must be finite, symmetric, and have zero diagonal. It is held constant when taking temperature derivatives.

Units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). The explicit exceptions are input `sigma_A` in angstrom and input molar masses in g/mol. Energy parameters are epsilon/k in K. Constants are R = 8.31446261815324 J/(mol K) and Avogadro's number = 6.02214076e23 mol⁻¹. One angstrom cubed is 1e-30 m³.

`evaluate_state` returns all contracted fields, `lnphi`, and additional diagnostic fields. `lnphi` contains natural logarithms of fugacity coefficients; component fugacity is `x[i] * P * exp(lnphi[i])`. `Z` is the full compressibility factor, including the ideal contribution of one.

The entropy convention needs particular care:

- `Ares_J_mol` is relative to the ideal gas at the same temperature and density.
- `Hres_J_mol` is residual molar enthalpy.
- `Sres_J_mol_K` is residual entropy at the same temperature and density, matching the supplied public numerical table.
- `Sres_TP_J_mol_K` is residual entropy at the same temperature and pressure: `Sres_J_mol_K + R*log(Z)`.
- `Gres_J_mol = Hres_J_mol - T*Sres_TP_J_mol_K`.

Density searches bracket mechanically stable roots between spinodals. `"vapor"` selects the lowest-density root, `"liquid"` the highest, and `"stable"` the root with lowest homogeneous molar Gibbs energy. All selectors return the same result when only one root exists. The stable selector does not perform a mixture phase-split stability analysis.

Bubble calculations enforce both fugacity equalities, positive pressure, normalized vapor composition, and distinct liquid/vapor densities. A binary pure endpoint invokes a pure saturation calculation. There is no general flash calculation or critical-point solver. Very near criticality, at extremely small saturation pressures, or with unusual parameters producing complicated phase behavior, a solution may remain unresolved.

Invalid inputs raise clear errors. An unresolved state or bubble point returns `converged=false`, a message, and NaN mandatory numerical fields. Always inspect `converged`. Fixed-density pressure evaluation permits the exact zero-density limit and can return negative pressure inside a tensile or unstable homogeneous region. The supported density domain ends just below packing fraction pi/(3*sqrt(2)).

Scientific details and migration corrections are in `docs/SCIENTIFIC_NOTES.md`. Run the supplied checks with `julia --project=. test/runtests.jl`. These include all 20 supplied public reference states, thermodynamic derivative identities, component permutation, pressure closure, and phase equilibrium.

This frozen delivery was reviewed by reasoning only. No Julia execution, compilation, or numerical test execution was available; the included tests are executable checks for the runner, not claims of completed validation.