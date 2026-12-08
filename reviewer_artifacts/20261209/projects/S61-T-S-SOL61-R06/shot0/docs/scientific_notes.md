# Scientific implementation notes

The residual Helmholtz energy is the sum of hard-chain and dispersion contributions. All properties derive from this same parameterized model.

The effective segment diameter is

    d_i = sigma_i * [1 - 0.12 exp(-3 epsilon_i_K/T)].

Arithmetic diameter mixing and energy mixing

    epsilon_ij_K = sqrt(epsilon_i_K * epsilon_j_K) * (1-kij)

follow the supplied source and Gross–Sadowski combining rules. Both dispersion averages include the full double sum. `kij` remains fixed in temperature derivatives because the interface supplies a numerical matrix, not a temperature-dependent interaction law.

The hard-sphere contact expression uses the squared denominator in its second term, as in equation A.7. The chain composition derivative includes the direct derivative of the chain-bond term, which is missing from printed A.35 but retained in the supplied Fortran correction. Automatic differentiation of A.4 includes this term without a separate special case.

Temperature differentiation is at fixed molar density and composition. Reduced Helmholtz energy is differentiated before forming residual enthalpy. This corrects the legacy optional enthalpy calculation, which perturbs temperature along pressure roots and differentiates dimensional Helmholtz energy.

Composition derivatives are independent partial derivatives at fixed total number density. Internal differentiated compositions are not normalized. The residual chemical potential is

    mu_i_res/(RT) = a + Z - 1 + a_xi - sum_j(x_j*a_xj),

and `lnphi_i = mu_i_res/(RT) - log(Z)`. The molecular `kT` and molar `RT` dimensionless chemical potentials coincide.

The analytic compressibility expression is A.25–A.31. Its density derivative is evaluated with directional automatic differentiation for mechanical stability and spinodal detection. Horner polynomials avoid zero times a negative power at zero density. Moment-ratio rearrangement makes hard-sphere Helmholtz energy regular at zero density; `log1p` preserves dilute-state accuracy.

The public entropy convention can be identified directly from the reference rows. For PUB-03, `(Hres-Ares)/T - R*(Z-1)` is approximately -0.2367 J/(mol K), the tabulated entropy. The pressure-reference entropy instead includes `R*log(Z)`. Both outputs are supplied explicitly.

Density roots are bracketed on monotone isotherm intervals separated by spinodals. A logarithmic dilute grid and a linear packing-fraction grid locate slope sign changes. Refinement of local slope extrema improves detection near criticality. The finite search is not a proof of finding every possible root for extreme parameter sets.

Bubble initial estimates come from pure EOS saturation. When a component is supercritical, a lower-temperature EOS saturation and its calculated latent heat supply an extrapolated initial pressure scale. These estimates are never returned as equilibrium results: convergence requires the actual binary fugacity equations and distinct phase densities.

Molar masses affect mass-density conversion only. The legacy unweighted mean molar mass is not used. External pressures and molar energies consistently use the contract's gas constant rather than the slightly inconsistent rounded constants in the Fortran source.