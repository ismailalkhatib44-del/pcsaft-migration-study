TitanPCSAFT is a self-contained Julia implementation of non-associating PC-SAFT using explicit component parameters. It implements the frozen homogeneous-state, fixed-density pressure, and binary bubble-point interfaces. Julia 1.6 or later and the LinearAlgebra standard library are sufficient.

Run the example with `julia --project=. examples/usage.jl`. Run the supplied tests with `julia --project=. test/runtests.jl`. No parameter database, external executable, package download, or thermodynamic service is required.

Load with `using TitanPCSAFT` under this project, or use `include("src/TitanPCSAFT.jl"); using .TitanPCSAFT`.

The public calls are:

- `evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)`
- `evaluate_pressure(T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)`
- `bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)`

All component vectors share their component order. Compositions must be nonnegative and sum to one within 1e-10; only accepted roundoff is normalized. Parameters and molar masses must be finite and positive. The interaction matrix must be finite, symmetric, and have zero diagonal. Inputs are copied. Calls have no mutable global state.

Units are K, Pa, mol/m³, kg/m³, J/mol, and J/(mol K). The explicitly named parameter inputs use diameters in Å, epsilon/k in K, and molar masses in g/mol. Constants are R = 8.31446261815324 J/(mol K), N_A = 6.02214076e23 mol⁻¹, and 1 Å³ = 1e-30 m³. Thus the implied Boltzmann constant is R/N_A = 1.380649e-23 J/K.

Results are named tuples. The state result includes density, full Z, residual Helmholtz energy, residual enthalpy, residual entropy, `lnphi`, and `converged`. Fugacity is `x[i] * P * exp(result.lnphi[i])`. `rho_mass_kg_m3` uses the mole-fraction-weighted molar mass.

Entropy conventions require care: the supplied public caloric table uses the ideal gas at equal temperature and density. Accordingly, `Sres_J_mol_K = -R*(a + T*da/dT)` with a = Ares/(RT) and the derivative at fixed molar density and composition. The paper's equal-pressure residual entropy is also returned as `Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)`. The returned Gibbs energy satisfies `Gres = Hres - T*Sres_PT`. Enthalpy uses the fixed-density derivative of reduced Helmholtz energy, `Hres/(RT) = -T*da/dT + Z - 1`. The supplied kij is held constant during temperature differentiation.

The EOS follows Gross and Sadowski (2001), Table 1 and Appendix A. It uses the temperature-dependent segment diameter, BMCSL hard-sphere reference, chain contribution, and both dispersion terms. Analytic pressure formulas and complex-step Helmholtz derivatives share one kernel. Composition differentiation holds number density fixed and treats mole fractions independently before applying A.33. This automatically includes the explicit chain-composition term missing from printed A.35.

Density inversion scans the physical packing-fraction interval, locates spinodals, and refines pressure brackets. `"vapor"` selects the smallest mechanically stable root; `"liquid"` selects the largest. Both return the same root when only one exists. `"stable"` selects minimum molar Gibbs energy among homogeneous roots at the specified composition; it does not perform a composition-changing flash calculation.

Bubble calculations solve equality of pressure and both total chemical potentials using logarithmic densities and a normalized vapor-composition parameterization. Multiple parameter-based starting guesses and damped Newton steps are used. Final results independently verify pressure, fugacity, mechanical stability, and liquid/vapor root selection. Pure binary endpoints reduce to pure-fluid saturation. Unsuccessful searches return `converged=false` with NaN outputs and a message. Invalid inputs and unsuccessful homogeneous inversions raise clear errors.

The physical packing bound is π/(3√2). Close-to-critical coexistence, exceptionally narrow density loops, and unusual parameter sets can exceed the numerical search resolution. The bubble solver rejects density ratios within 1.0001 of unity rather than accepting a trivial equal-phase solution. Association, polar terms, solid heat capacities, and empirical ideal-gas heat-capacity adjustments are outside this project's contract.

Scientific provenance: Gross, J. and Sadowski, G. (2001), Industrial & Engineering Chemistry Research 40, 1244–1260, DOI 10.1021/ie0003887; Daniel Cordier's supplied Titan Fortran implementation; and Cordier et al. (2021), “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers.” The Julia implementation retains the intended non-associating equations while replacing database state, duplicated kernels, and unrestricted Newton iterations. It uses no FOUL code.

The manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`. Reasoning-based self-review covered coefficient transcription, unit conversions, the C1 reciprocal, contact-value denominators, independent composition derivatives, fixed-density caloric differentiation, entropy reference conventions, and rejection of trivial bubble solutions. Tests include all 20 supplied caloric states, six fugacity references, nine bubble references, thermodynamic identities, component permutation, dilute limits, and invalid inputs. Under the frozen tool-free envelope, compilation and tests were not executed.