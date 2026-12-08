# ChainSAFT

ChainSAFT implements non-associating PC-SAFT for pure fluids and binary mixtures using explicit component parameters.

The scientific basis is J. Gross and G. Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887. The implementation uses Table 1 and Appendix A of the supplied paper.

## Loading

From the project directory, start Julia with `julia --project=.` and enter `using ChainSAFT`.

The package uses Julia Base for calculations. Its tests use the standard-library Test module.

The discovery manifest is `submission.toml`. The entry file is `src/ChainSAFT.jl`, which defines module `ChainSAFT`.

## Example

The following commands calculate a methane–propane homogeneous state and recover its pressure at the resulting density.

    using ChainSAFT
    m = [1.0000, 2.0020]
    sigma = [3.7039, 3.6184]
    energy = [150.030, 208.110]
    mass = [16.0425, 44.0956]
    x = [0.5, 0.5]
    kij = zeros(2, 2)
    state = evaluate_state(423.15, 8.0e6, x, m, sigma, energy, mass, kij, "stable")
    @assert state.converged
    pressure = evaluate_pressure(423.15, state.rho_mol_m3, x, m, sigma, energy, kij)
    println(state)
    println(pressure.P_Pa)

A propane–hexane bubble calculation uses the following inputs.

    b = bubble_point(300.0, [0.5, 0.5], [2.0020, 3.0576],
                     [3.6184, 3.7983], [208.110, 236.770],
                     [44.0956, 86.1754], zeros(2, 2))
    if b.converged
        println((b.P_Pa, b.y_vapor, b.rho_liquid_mol_m3, b.rho_vapor_mol_m3))
    end

For a pure fluid, supply one-element vectors and `zeros(1,1)` for the interaction matrix.

## Units and conventions

| Quantity | Convention |
|---|---|
| Temperature | K |
| Pressure | Pa |
| Molar density | mol/m³ |
| Mass density | kg/m³ |
| Segment count | Dimensionless, positive real |
| Segment diameter | Å |
| Segment energy divided by Boltzmann constant | K |
| Molar mass input | g/mol |
| Composition | Mole fractions summing to one |
| Interaction matrix | Dimensionless, symmetric, zero diagonal |
| Residual energies | J/mol |
| Residual entropy | J/(mol K) |
| Fugacity output | Natural logarithm of the fugacity coefficient |

The gas constant is 8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076 × 10²³ mol⁻¹. The molecular number density in Å⁻³ is the SI molar density multiplied by Avogadro's constant and 10⁻³⁰.

`Z` includes the ideal-gas contribution. `Ares_J_mol` is the molar residual Helmholtz energy at the specified temperature and density.

`Sres_J_mol_K` follows the supplied public reference convention. It is the entropy departure relative to an ideal gas at the same temperature and molar density, calculated as the negative temperature derivative of residual molar Helmholtz energy at fixed density and composition.

`Sres_TP_J_mol_K` additionally supplies the equal-temperature, equal-pressure entropy departure from Appendix A.47–A.48. It equals `Sres_J_mol_K + R*log(Z)`.

`Hres_J_mol` includes the residual pressure-volume contribution. `lnphi` uses the equal-temperature, equal-pressure fugacity convention of A.32.

## Numerical method

The Helmholtz calculation combines the hard-chain and dispersion contributions. The analytic density derivative gives pressure. Complex-step differentiation of the complete Helmholtz expression supplies temperature and composition derivatives at fixed molar density. This includes the explicit composition dependence of the chain-bond weights in A.4.

Density inversion locates increasing isotherm branches and brackets roots in packing fraction. The vapor and liquid selectors choose the lowest and highest available mechanically stable density roots. The stable selector minimizes homogeneous molar Gibbs energy among those roots at the supplied composition. A single available root serves all three selectors.

The bubble solver iterates vapor composition using chemical-potential differences and varies pressure to establish component fugacity equality. It checks both EOS pressures, positive mechanical slopes, and distinct liquid and vapor densities before returning success.

These calculations describe homogeneous phases and binary vapor-liquid equilibrium. They exclude association, explicit polar contributions, solids, and general multiphase flash calculations. The homogeneous stable selector does not determine global stability against composition splitting.

The solver limits packing fractions to π/(3√2). Near-critical, extremely asymmetric, and very low-pressure calculations can become ill-conditioned. Check `converged` before using results. Unsuccessful state and bubble searches return false with NaN numerical fields. Invalid inputs raise descriptive exceptions.

## Verification and delivery note

Run `julia --project=. test/runtests.jl` from the project directory.

The test suite contains the 20 supplied public reference states, fixed-density pressure round trips, Helmholtz derivative checks, thermodynamic identities, component-order invariance, binary coexistence, a pure saturation endpoint, and invalid-input checks. Reference values appear only in the tests.

The delivery manifest is `submission.toml` and the entry file is `src/ChainSAFT.jl`. A reasoning-based review covered the coefficient transcription, density conversion, analytic pressure derivative, composition derivative, entropy reference, and equilibrium residuals. Compilation and numerical tests were not executed under the frozen tool-free delivery conditions.