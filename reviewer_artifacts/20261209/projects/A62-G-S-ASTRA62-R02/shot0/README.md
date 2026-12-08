# GrossPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. It uses explicit component parameters and requires no external packages at runtime.

The submission manifest is `submission.toml`. The entry file is `src/GrossPCSAFT.jl`.

## Usage

Start Julia with `julia --project=.` in the project directory. The following example uses methane and propane.

    using GrossPCSAFT

    m = [1.0000, 2.0020]
    sigma = [3.7039, 3.6184]
    epsilon = [150.030, 208.110]
    mass = [16.0425, 44.0956]
    kij = zeros(2,2)
    x = [0.4, 0.6]

    state = evaluate_state(300.0, 2.0e6, x, m, sigma,
                           epsilon, mass, kij, "stable")

    fixed = evaluate_pressure(300.0, state.rho_mol_m3,
                              x, m, sigma, epsilon, kij)

    bubble = bubble_point(230.0, x, m, sigma, epsilon, mass, kij)

    if bubble.converged
        println(bubble.P_Pa, " ", bubble.y_vapor)
    end

For a pure fluid, supply single-entry vectors and a 1 by 1 matrix.

    methane = evaluate_state(298.15, 1.0e6, [1.0], [1.0],
                             [3.7039], [150.030], [16.0425],
                             zeros(1,1), "stable")

## Inputs and units

- Temperature is in K and pressure in Pa.
- Molar density is in mol/m³ and mass density in kg/m³.
- `m` is the dimensionless number of segments.
- `sigma_A` is the segment diameter in angstrom.
- `epsilon_K` is the segment well depth divided by Boltzmann's constant, in K.
- Molar masses are in g/mol.
- Mole fractions must be nonnegative and sum to one within 1e-8.
- `kij` must be a symmetric matrix with zero diagonal.

The gas constant is 8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076e23 mol⁻¹. The molecular number density in inverse cubic angstrom is the molar density multiplied by Avogadro's constant and 1e-30.

## Properties and conventions

All three public functions return named tuples with a `converged` field.

`evaluate_pressure` returns `P_Pa`, `Z`, `Ares_J_mol`, the isothermal pressure derivative and packing fraction. It also permits inspection of negative-pressure and unstable portions of an isotherm at specified positive density.

`evaluate_state` returns molar and mass density, total compressibility `Z`, residual molar Helmholtz energy, enthalpy, entropy, Gibbs energy and natural logarithms of fugacity coefficients in component order.

The public reference values satisfy the equal-density entropy identity

    T*Sres = Hres - Ares - (Z-1)*R*T

Accordingly, `Sres_J_mol_K` uses an ideal gas at the same temperature and density. `Sres_TP_J_mol_K` adds `R*log(Z)` to give the equal-pressure entropy departure in Appendix A.48 and the original Fortran H_EOS routine. `Gres_J_mol` uses the equal-pressure convention. Energies are in J/mol and entropies in J/(mol K).

A `"vapor"` request selects the lowest mechanically stable density root, and `"liquid"` selects the highest. `"stable"` minimizes the homogeneous Gibbs energy over those mechanically stable roots at fixed composition. A unique root serves all three selectors. This homogeneous selection does not perform a mixture flash or a global composition stability analysis.

`bubble_point` fixes liquid composition and solves for pressure, normalized vapor composition and both molar densities. It checks fugacity equality, mechanical stability, local composition stability and phase separation. A failed search returns `converged=false` with unavailable properties represented by NaN. The search can fail near critical points or when no distinct vapor-liquid solution exists.

Invalid inputs raise an informative exception. Homogeneous calculations also raise an error if density inversion or property evaluation fails.

## Scientific implementation

The model follows Gross and Sadowski, *Industrial & Engineering Chemistry Research* 40 (2001), 1244–1260, DOI 10.1021/ie0003887, and the supplied Gross Fortran property routines.

The dispersion coefficients retain the precision and multipliers of PERTPAR. The calculation uses the corrected reciprocal compressibility expression in equation A.11. A shared residual Helmholtz function supplies density, temperature and composition derivatives through a small second-order differentiation implementation. Density inversion uses safeguarded Newton iteration on intervals separated by mechanical spinodals. The maximum packing fraction is π/(3√2).

Association and explicit polar interactions are outside the model.

## Verification

Run `julia --project=. test/runtests.jl` from the project root.

The test suite includes the 20 supplied homogeneous reference cases, fixed-density pressure round trips, independent finite-difference derivatives, component permutation, the dilute limit, Gibbs and fugacity identities, binary coexistence and invalid inputs. Reference rows occur only in the tests.

The submission received a reasoning-based review of the equations, coefficient transcription, units, derivative propagation, phase selection, entropy references and interface names. The frozen tool-free delivery environment prevented compilation and execution of the tests before submission.