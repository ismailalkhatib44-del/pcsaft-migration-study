# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT for one- and two-component systems. Component parameters and binary interactions are explicit inputs. The implementation uses Julia Base and the LinearAlgebra standard library; tests additionally use Test. Julia 1.9 or later is supported.

The interoperability manifest is `submission.toml`. It identifies module `TitanPCSAFT`, entry file `src/TitanPCSAFT.jl`, and the three public functions below.

## Running

From the project directory:

- Run the example: `julia --project=. examples/nitrogen_methane.jl`
- Run tests directly: `julia --project=. test/runtests.jl`
- Alternatively run package tests: `julia --project=. -e 'using Pkg; Pkg.test()'`

A runner may also load the module with `include("src/TitanPCSAFT.jl")` followed by `using .TitanPCSAFT`. Package users can use `using TitanPCSAFT` with this project active.

No external database, executable, network service, or thermodynamic package is required. Public reference values are stored only in the test directory.

## Inputs

All component vectors have the same order and contain one or two elements:

| Argument | Meaning and units |
| --- | --- |
| `T_K` | Temperature, K; positive |
| `P_Pa` | Pressure, Pa; positive |
| `rho_mol_m3` | Molar density, mol/m3; nonnegative |
| `x` or `x_liquid` | Nonnegative mole fractions summing to one |
| `m` | Positive segment numbers |
| `sigma_A` | Positive segment diameters, angstrom |
| `epsilon_K` | Positive segment energies divided by Boltzmann's constant, K |
| `molar_mass_g_mol` | Positive molar masses, g/mol |
| `kij` | Finite symmetric interaction matrix with zero diagonal |
| `phase` | `"stable"`, `"vapor"`, or `"liquid"` |

Normalization errors within 1e-10 are treated as floating-point rounding and corrected. Larger errors are rejected. The small tolerance for matrix symmetry and its zero diagonal is 1e-12.

The supplied `kij` is held constant when differentiating with respect to temperature. A caller can provide different matrices for different state calculations, but a temperature-dependent interaction law is not part of this interface.

Constants are `R = 8.31446261815324 J/(mol K)` and `N_A = 6.02214076e23 mol^-1`. Number density is converted internally using `n = rho_mol_m3 * N_A * 1e-30`, yielding molecules per angstrom cubed. Mass-density output uses the mole-fraction-weighted molar mass and converts g/mol to kg/mol.

## Homogeneous state

Call `evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`.

For example, the supplied nitrogen/methane system uses `x = [0.2, 0.8]`, `m = [1.2414, 1.0]`, `sigma_A = [3.2992, 3.7039]`, `epsilon_K = [89.223, 150.03]`, `molar_mass_g_mol = [28.0134, 16.0425]`, and `kij = [0.0 0.03; 0.03 0.0]`.

Required result fields are:

- `rho_mol_m3`
- `Z`, the total compressibility factor
- `Ares_J_mol`
- `Hres_J_mol`
- `Sres_J_mol_K`
- `lnphi`, natural logarithms of component fugacity coefficients
- `converged`

Additional fields include mass density, packing fraction, residual Gibbs energy, reduced residual chemical potentials, the fixed-pressure-reference entropy, pressure closure, and the number of accepted density roots.

The solver searches packing fractions between zero and the close-packing bound `pi/(3*sqrt(2))`, with a small inward margin. It combines logarithmic and linear sampling, spinodal location, and safeguarded pressure-root refinement. Roots must satisfy pressure closure and have positive isothermal pressure slope.

`"vapor"` selects the lowest-density accepted root and `"liquid"` the highest-density accepted root. They coincide when only one root exists. `"stable"` selects minimum Gibbs energy among the accepted homogeneous roots at the supplied composition. It does not perform composition stability analysis or a two-phase flash.

## Fixed-density pressure

Call `evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`.

The result contains `P_Pa`, `Z`, `Ares_J_mol`, `eta`, and `converged`. Zero density gives exactly zero pressure and residual energy, with `Z = 1`. At a specified nonzero density, the EOS can yield negative pressure or an unstable homogeneous state; the returned pressure is the mathematical EOS evaluation, not a phase-stability certification.

## Bubble point

Call `bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`.

The result contains:

- `P_Pa`
- normalized `y_vapor`
- `rho_liquid_mol_m3`
- `rho_vapor_mol_m3`
- `converged`

Successful results also contain mass densities and equilibrium residuals.

The solver imposes equal pressure and equal component chemical potentials between two phases. Its variables are logarithmic packing fractions and logarithmic vapor composition ratio. It uses damped Newton iteration, numerical Jacobians, regularized fallback steps, and deterministic initial guesses generated from the EOS and general packing-fraction values. The model is not fitted to the supplied public states.

A successful result requires distinct phases, positive pressure, pressure and chemical equilibrium closure, positive mechanical slopes, and agreement with the outer liquid and vapor density branches. A zero liquid mole fraction reduces the problem to saturation of the present component. One-component input is also accepted for pure-fluid saturation.

The finite searches do not guarantee discovery of every possible root for extreme parameters, retrograde envelopes, or states arbitrarily close to criticality. If no acceptable distinct coexistence solution is found, the routine returns `converged = false`, NaN result fields, and an explanatory `message`.

## Thermodynamic conventions

The dimensionless residual Helmholtz energy is `a = Ares/(R*T)`, referred to an ideal gas at the same temperature, density, and composition.

The implementation uses:

- `Z = 1 + rho * (partial a / partial rho)`, at fixed temperature and composition.
- `Hres/(R*T) = -T * (partial a / partial T) + Z - 1`, at fixed density and composition.
- `mu_res_i/(R*T) = a + Z - 1 + a_xi - sum(x_j*a_xj)`.
- `lnphi_i = mu_res_i/(R*T) - log(Z)`.

Composition derivatives are unconstrained partial derivatives at fixed molecular number density. Internal differentiation does not renormalize perturbed mole fractions.

The supplied public entropy table follows the ideal-gas reference at the same temperature and density:

`Sres_J_mol_K = -R * (a + T * partial(a)/partial(T))`.

Equivalently, `Sres = (Hres - Ares)/T - R*(Z - 1)`.

Gross and Sadowski Appendix A.48 instead uses the ideal-gas reference at the same temperature and pressure. That convention is returned separately:

`Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)`.

Accordingly, `Gres_J_mol = Hres_J_mol - T*Sres_PT_J_mol_K`. The public table's displayed compressibility entry was Z minus one; the fixture uses the supplied total `Z_derived` values.

## Scientific implementation and source review

The model follows Gross and Sadowski, “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI: 10.1021/ie0003887. The supplied Daniel Cordier PC-SAFT-Titan source and Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers,” provide migration context and example parameters.

The implemented terms are the hard-chain reference and first- and second-order dispersion contributions. Association, polar terms, transport models, ideal-gas heat-capacity correlations, and solid properties are outside the frozen interface.

The review retains these corrections and distinctions:

- The hard-sphere contact function uses the squared denominator in the second term of Appendix A.7.
- `C1` is the reciprocal compressibility expression, and `C2` has its negative derivative sign.
- Differentiating the chain term includes `-(m_i - 1)*log(g_ii)`, omitted from printed Eq. A.35 but present in the supplied Fortran implementation.
- Caloric derivatives hold density fixed and differentiate the reduced energy consistently. The legacy optional enthalpy calculation is not copied.
- Molar and mass densities remain distinct; the mixture molar mass is mole-fraction weighted.
- A single shared Helmholtz model underlies pressure, composition derivatives, and temperature derivatives.

Analytic compressibility expressions are evaluated alongside the Helmholtz energy. A small internal forward-mode derivative type supplies exact first derivatives of those implemented expressions, up to floating-point arithmetic. Density-moment ratios and `log1p` avoid removable dilute-limit singularities.

## Validation and failure behavior

Invalid dimensions, nonfinite values, nonpositive temperature or input pressure, invalid compositions, and invalid parameter matrices raise clear errors. A failed homogeneous density solve raises an error. Bubble-point failure is represented explicitly by `converged = false`. Accepted calculations recompute and check their final properties.

The included tests cover the 20 supplied public reference states, pressure round trips, independent finite-difference thermodynamic identities, fugacity from total-energy derivatives, component permutation, molar-mass independence of molar EOS results, dilute limits, zero fractions, liquid/vapor root selection, bubble equilibrium, endpoint saturation, and invalid inputs. Public comparisons use tolerances that allow for the displayed reference precision.

Finalization note: the manifest is `submission.toml`, and the entry file is `src/TitanPCSAFT.jl`. The submission received a reasoning-based review of equations, units, interfaces, endpoint behavior, and convergence checks. No tools, compiler, Julia execution, or evaluator feedback were available; the included tests have not been run during preparation.