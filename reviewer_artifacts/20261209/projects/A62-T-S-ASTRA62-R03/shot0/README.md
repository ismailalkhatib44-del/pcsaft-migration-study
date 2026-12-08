# TitanPCSAFT

A self-contained Julia implementation of non-associating PC-SAFT for pure fluids and binary mixtures. It uses explicit component parameters and has no runtime package dependencies.

The interoperability manifest is `submission.toml`. The entry file is `src/TitanPCSAFT.jl`.

## Quick start

Start Julia from the project directory with `julia --project=.` and enter the following example.

    using TitanPCSAFT

    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    M = [28.0134, 16.0425]
    K = [0.0 0.03; 0.03 0.0]
    x = [0.2, 0.8]

    liquid = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, M, K, "liquid")
    vapor = evaluate_state(90.0, 1.5e5, x, m, sigma, epsilon, M, K, "vapor")

    p = evaluate_pressure(90.0, liquid.rho_mol_m3, x, m, sigma, epsilon, K)
    bubble = bubble_point(110.0, x, m, sigma, epsilon, M, K)

    println(liquid.rho_kg_m3)
    println(vapor.lnphi)
    println(p.P_Pa)
    println((bubble.P_Pa, bubble.y_vapor))

For pure methane, use one-element vectors and a 1 by 1 interaction matrix.

    methane = evaluate_state(298.15, 1e6, [1.0], [1.0], [3.7039],
                             [150.03], [16.0425], zeros(1, 1), "stable")

## Inputs and units

- Temperature is in K, pressure in Pa, and molar density in mol/m³.
- `m` is the positive real segment count, `sigma_A` is in angstrom, and `epsilon_K` is the segment energy divided by Boltzmann's constant in K.
- Molar masses are supplied in g/mol, as specified by the interface. Returned mass density is in kg/m³.
- Mole fractions must be nonnegative and sum to one within 1e-8. Small normalization discrepancies are removed internally.
- `kij` is a symmetric dimensionless matrix with zero diagonal. Its supplied values are held constant during temperature differentiation.
- The gas constant is 8.31446261815324 J/(mol K), Avogadro's constant is 6.02214076e23 mol⁻¹, and one angstrom is 1e-10 m.

The model uses arithmetic segment-diameter mixing and geometric energy mixing with the multiplier `(1-kij)`.

## Results and reference states

All functions return named tuples containing `converged=true` on success. Invalid inputs and unsuccessful numerical calculations raise descriptive exceptions.

`evaluate_pressure` returns `P_Pa`, total compressibility `Z`, and `Ares_J_mol`. Direct evaluation permits negative EOS pressures inside unstable regions. Density must be positive and the packing fraction cannot exceed π/(3√2).

`evaluate_state` returns the required molar density, compressibility, residual energies, residual entropy, and natural logarithms of fugacity coefficients. It also returns `rho_kg_m3`, `mu_res_over_RT`, and `Sres_TP_J_mol_K`.

For reduced residual Helmholtz energy `a = Ares/(RT)`, the implemented relations are

    Z = 1 + rho * (∂a/∂rho)_T,x
    Hres = RT * (Z - 1 - T * (∂a/∂T)_rho,x)
    Sres = R * (-a - T * (∂a/∂T)_rho,x)
    Sres_TP = Sres + R * log(Z)
    lnphi_i = mu_res_i/(RT) - log(Z)

`Sres_J_mol_K` uses the equal-temperature, equal-density ideal-gas reference consistent with the supplied public numerical table. The additional `Sres_TP_J_mol_K` follows the equal-temperature, equal-pressure convention of Gross and Sadowski equation A.48.

The vapor and liquid options select the lowest and highest mechanically stable density roots. Both select the same root when only one exists. The stable option minimizes homogeneous residual Gibbs energy over these roots at the specified composition. This selection does not perform a mixture flash or a global composition stability analysis.

`bubble_point` returns pressure, normalized vapor composition, and both molar densities. It solves pressure equality and component chemical-potential equality using damped Newton iterations. Binary compositions with one zero fraction use the pure saturation limit. A distinct vapor and liquid solution is required.

## Scientific implementation

The EOS follows Gross and Sadowski (2001), DOI 10.1021/ie0003887, Table 1 and Appendix A, and the supplied Titan implementation by Daniel Cordier. The Titan example uses parameters documented in Cordier et al. (2021), *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers*.

The code factors the hard-sphere moments and contact values to avoid dilute-density divisions. Pressure uses the analytic density derivative. Temperature and normalized binary composition derivatives use complex-step differentiation of the full Helmholtz expression. This retains the explicit chain-weight derivative identified in the Fortran source and evaluates enthalpy at fixed density.

Density inversion brackets roots on mechanically stable intervals separated by pressure extrema. Bubble calculations use logarithmic density updates and a vapor composition log ratio. Multiple initial estimates reduce sensitivity to the initial phase split. Extremely close critical points and unusual multiphase systems can remain difficult to resolve.

Association, explicit polar interactions, ideal-gas caloric correlations, and solid-property tables are outside this project's scope.

## Verification

Run the included tests from the project directory with

    julia --project=. test/runtests.jl

The tests cover all 20 supplied public states, pressure inversion, Helmholtz derivative identities, composition derivatives, Titan liquid and vapor branches, bubble-point fugacity equality, pure saturation limits, and invalid inputs. The public reference values occur only in the tests.

The submission received a reasoning-based review of equation transcription, dimensions, reference states, composition projection, root selection, and the coexistence Jacobian. Compilation and numerical tests were not executed before submission under the tool-free delivery conditions.