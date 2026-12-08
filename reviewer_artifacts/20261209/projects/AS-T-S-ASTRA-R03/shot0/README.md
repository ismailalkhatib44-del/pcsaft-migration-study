# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures, based on the supplied Daniel Cordier Titan implementation and Gross & Sadowski (2001). Runtime calculations use explicit parameters and Julia Base only.

Requires Julia 1.9 or newer. From the project directory, run:

    julia --project=. examples/demo.jl
    julia --project=. test/runtests.jl

The evaluator entry points are declared in `submission.toml`; the entry file is `src/TitanPCSAFT.jl`.

## Usage

    using TitanPCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    liquid = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                            mass, kij, "liquid")
    vapor = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                           mass, kij, "vapor")
    pressure = evaluate_pressure(90.0, liquid.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

Check `converged` before using a result. Input errors raise exceptions; a failed root or equilibrium search returns `converged=false` and a message.

Inputs use K, Pa, mol/m³, segment diameter in Å, segment energy divided by Boltzmann's constant in K, and molar mass in g/mol. Energies are J/mol and entropies are J/(mol K). Additional mass-density output is kg/m³. Composition must be nonnegative and sum to one within 1e-10; roundoff within that tolerance is normalized. Interaction matrices must be symmetric with zero diagonal within 1e-12.

`Z` is the total compressibility factor, including the ideal contribution. Fugacity coefficients are returned as `lnphi`, with natural logarithms.

**Entropy convention:** `Sres_J_mol_K` is relative to an ideal gas at the same temperature and density, matching the supplied public reference table. The additional `Sres_PT_J_mol_K` is relative to an ideal gas at the same temperature and pressure and equals `Sres_J_mol_K + R*log(Z)`. Residual enthalpy uses the ideal gas at the same temperature.

## Roots and equilibrium

`"vapor"` selects the lowest mechanically stable density root; `"liquid"` selects the highest. `"stable"` selects the lowest homogeneous Gibbs energy at the specified composition. When only one admissible root exists, all three selections return it. This is homogeneous root selection, not a global mixture flash or composition-stability analysis.

The bubble solver enforces both component fugacity equalities, positive pressure, normalized vapor composition, mechanical stability, and distinct liquid/vapor densities. Endpoints with one zero liquid mole fraction use pure-fluid saturation. A supercritical system need not have a bubble solution.

Packing fractions are restricted to less than π/(3√2). Spinodals are located using a finite sampling grid followed by refinement. Extremely close critical roots, unusually narrow additional loops, or very small saturation pressures can exceed the numerical resolution; unsuccessful searches are reported rather than replaced with a homogeneous bubble result. The minimum accepted liquid/vapor density contrast is 1e-5 relative.

Association, polar contributions, solid heat capacities, and the legacy empirical ideal-gas heat-capacity fits are outside this implementation's scope. No component database is required.

## Validation and provenance

`test/runtests.jl` includes all 20 supplied public reference states, thermodynamic derivative checks, mixture chemical-potential checks, phase-root checks, bubble fugacity/pressure closure, a pure endpoint, and invalid-input checks. Reference data are confined to the tests.

Scientific equations, corrections, constants, and numerical choices are described in `docs/SCIENCE.md`. The original Titan implementation is by Daniel Cordier; its documentation requests citation of Cordier et al. (2021) or Cordier et al. (2017). The underlying EOS is Gross & Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887.

Frozen-delivery note: `submission.toml` identifies `src/TitanPCSAFT.jl` and all three required functions. A reasoning-based review checked coefficient transcription, dimensions, density conversion, derivatives, entropy references, root selection, and bubble constraints. Compilation and tests were not executed in the tool-free attempt; the included checks are for subsequent execution.