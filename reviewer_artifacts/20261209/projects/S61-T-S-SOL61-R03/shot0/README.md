# PCSAFTTitan

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. Only Julia standard libraries are required. Parameters are supplied explicitly; there is no component database, external executable, or reference-result lookup in the implementation.

From the project directory, run:

    julia --project=. examples/titan.jl
    julia --project=. -e 'using Pkg; Pkg.test()'

Alternatively, load the entry file directly:

    include("src/PCSAFTTitan.jl")
    using .PCSAFTTitan

Example parameters and calculations:

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(110.0, 1e5, x, m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(110.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

All component vectors share the same order. Composition must be nonnegative and sum to one within 1e-10; only rounding-level discrepancies are normalized. Interaction matrices must be finite, symmetric, and have a zero diagonal. Arbitrary positive segment numbers are supported, including values below one.

External units are K, Pa, mol/m3, kg/m3, J/mol, and J/(mol K). Diameter inputs are angstrom and molar-mass inputs are g/mol, as required by the contract. Energy parameters are epsilon/k in K. Constants are R = 8.31446261815324 J/(mol K), Avogadro's constant = 6.02214076e23 mol^-1, and Boltzmann's constant = R/Avogadro's constant. One angstrom is 1e-10 m.

`Z` is the total compressibility factor, including the ideal-gas contribution. `lnphi` contains natural logarithms of component fugacity coefficients. Component fugacity is x_i P exp(lnphi_i).

`Ares_J_mol` compares Helmholtz energy with ideal gas at the same temperature and density. `Hres_J_mol` uses the temperature derivative of reduced Helmholtz energy at fixed density and composition. The public reference table's entropy convention is also the same-temperature, same-density ideal gas: this is returned as `Sres_J_mol_K`. For a same-temperature, same-pressure ideal-gas comparison, use `Sres_PT_J_mol_K`, which adds R log(Z). `Gres_J_mol` uses the latter pressure convention.

The density solver searches below the close-packing limit and partitions the isotherm at spinodals. `"vapor"` selects the smallest mechanically stable density root; `"liquid"` selects the largest. With one root, both requests return it. `"stable"` selects the minimum Gibbs energy among mechanically stable roots at the supplied composition. It does not perform a global mixture flash or determine a split composition.

Bubble calculations solve both fugacity equalities with positive pressure and normalized vapor composition. A separate density formulation supplies fallback trajectories. Final solutions must use distinct, mechanically stable liquid and vapor roots. Binary endpoint compositions use pure-fluid saturation. Unresolved calculations return `converged=false`, a message, and NaN pressure/densities. Very near criticality, density ratios below 1.001 are deliberately treated as unresolved. Bubble calculations are local equilibrium calculations; global multiphase stability is not claimed.

Fixed-density pressure evaluation allows zero density and negative calculated pressures on homogeneous EOS branches. State calculations require positive temperature and pressure. Invalid inputs and unavailable homogeneous density roots raise clear exceptions. Association, polar contributions, empirical solid heat capacities, and legacy ideal-gas heat-capacity fits are outside this project's scope.

The equations and universal constants follow Gross and Sadowski, Ind. Eng. Chem. Res. 40 (2001), 1244–1260, DOI 10.1021/ie0003887. The Titan example uses the supplied Cordier implementation's N2/CH4 parameters and fixed interaction parameter. The original Titan Fortran implementation was written by Daniel Cordier.

The migration consolidates the duplicated density/packing-fraction kernels, removes database and saved-state dependencies, and replaces unbounded Newton iterations with bracketed density searches. Independent composition derivatives retain the chain logarithm term identified in the Fortran comments. The squared contact-function denominator follows Appendix A.7. Thermal derivatives hold density fixed and use reduced Helmholtz energy, correcting the legacy PT enthalpy path.

Submission discovery uses `submission.toml`, with entry file `src/PCSAFTTitan.jl`. Reasoning-based self-review covered equations, units, derivative constraints, phase selection, zero-density limits, and failure reporting. No tools, compilation, or runtime tests were used during the frozen attempt. Included self-checks cover all 20 public reference states, thermodynamic derivative identities, invalid inputs, phase branches, and binary bubble fugacity equality; the runner can execute them after extraction.