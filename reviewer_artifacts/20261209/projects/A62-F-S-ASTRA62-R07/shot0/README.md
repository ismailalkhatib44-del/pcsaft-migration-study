# ChainEOS

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. It uses the explicit component parameters supplied by the caller and has no external dependencies.

The submission manifest is `submission.toml`. The entry file is `src/ChainEOS.jl`, and the module is `ChainEOS`.

## Usage

Start Julia from the project directory with `julia --project=.` and enter the following Julia commands.

    using ChainEOS

    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    x = [0.5, 0.5]
    kij = [0.0 0.030; 0.030 0.0]

    state = evaluate_state(298.15, 8.0e6, x, m, sigma, epsilon, mass, kij, "stable")
    pressure = evaluate_pressure(298.15, state.rho_mol_m3, x, m, sigma, epsilon, kij)

    println(state)
    println(pressure)

A binary bubble-point calculation can be performed as follows.

    m = [2.0020, 3.0576]
    sigma = [3.6184, 3.7983]
    epsilon = [208.110, 236.770]
    mass = [44.0956, 86.1754]
    bubble = bubble_point(300.0, [0.5, 0.5], m, sigma, epsilon, mass, zeros(2, 2))
    println(bubble)

For a pure component, use length-one vectors and `zeros(1,1)` for the interaction matrix.

## Inputs and conventions

Temperature is in K, pressure in Pa, molar density in mol/m³, segment diameter in Å, segment energy divided by Boltzmann's constant in K, and input molar mass in g/mol. Segment numbers, mole fractions and interaction parameters are dimensionless.

The gas constant is 8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076 × 10²³ mol⁻¹. Molecular number density in Å⁻³ is obtained by multiplying molar density by Avogadro's constant and 10⁻³⁰.

The returned `Z` includes the ideal contribution. `Ares_J_mol` and `Hres_J_mol` are molar residual Helmholtz energy and enthalpy. `Sres_J_mol_K` uses the equal-temperature, equal-volume ideal-gas reference consistent with the supplied public table. `Sres_TP_J_mol_K` additionally provides the equal-temperature, equal-pressure reference by adding `R log(Z)`. Natural logarithms of fugacity coefficients are returned in `lnphi`.

The homogeneous state function also returns mass density in `rho_kg_m3`.

## Scientific implementation

The equations follow Gross and Sadowski, *Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules*, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887.

The model uses Table 1, the temperature-dependent segment diameters, the hard-chain reference, and both dispersion contributions from Appendix A. Unlike segment diameters use arithmetic averaging and unlike energies use geometric averaging multiplied by `1-kij`.

Pressure follows the analytic packing-fraction derivative of residual Helmholtz energy. Temperature and binary composition derivatives use complex-step differentiation of the complete Helmholtz expression at fixed molar density. For a binary composition, the derivative follows the direction `(1,-1)`, giving the chemical-potential difference directly.

The density solver partitions the physical packing interval into mechanically stable branches using the pressure slope. `"vapor"` selects the lowest available density, `"liquid"` selects the highest, and `"stable"` minimizes homogeneous residual Gibbs energy among the available roots.

The bubble solver uses equality of both component fugacities, damped Newton updates in logarithmic pressure and vapor composition ratio, and multiple initial estimates. Pure-composition endpoints use equality of the two pure-phase Gibbs energies. The solver rejects coincident phases and checks local stability.

This implementation does not include association, explicit polar interactions, or a global multiphase flash. Near criticality, distinct roots can become numerically unresolved. Bubble searches that cannot establish separate coexisting phases return `converged=false` and NaN outputs. Invalid inputs and unavailable homogeneous roots raise errors.

## Verification

Run `julia --project=. test/runtests.jl` from the project directory.

The included checks cover all 20 supplied public reference states, pressure round trips, Helmholtz derivatives, the ideal-gas limit, component-order invariance, Gibbs and caloric identities, binary fugacity equality, a pure bubble endpoint, and invalid compositions.

The submission received a reasoning-based review of the equations, unit conversions, entropy reference, density selection and equilibrium residuals. The frozen tool-free delivery environment prevented compilation and execution of the test suite before submission.