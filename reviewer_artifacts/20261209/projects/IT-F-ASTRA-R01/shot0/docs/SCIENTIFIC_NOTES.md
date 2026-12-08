# Scientific implementation and review

The scientific basis is Gross and Sadowski, “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887, especially Table 1 and Appendix A. The supplied Daniel Cordier Titan Fortran implementation, demonstrations, parameter slice, and Cordier et al. (2021) Titan alkanofer paper informed the migration and examples.

The implementation uses only the non-associating hard-chain and dispersion terms. It does not introduce association or polar contributions, reproduce the unfinished Fortran association routine, or incorporate species-dependent empirical heat-capacity adjustments.

For molar density c, internal molecular number density is c*NA*1e-30 in angstrom⁻³. The packing fraction is pi/6 times that number density times sum(x*m*d³). The temperature-dependent diameter is sigma*(1 - 0.12*exp(-3*epsilon_K/T)). Unlike-pair energy is sqrt(epsilon_i*epsilon_j)*(1-kij), with the interaction factor outside the square root; unlike diameter is the arithmetic mean.

The reduced residual Helmholtz energy a = Ares/(RT) follows A.3–A.19. Analytic pressure follows A.24–A.31 and P = c*R*T*Z. The code includes the squared denominator in the second term of the contact radial distribution function, as in A.7, and the reciprocal in C1. C2 is the negative derivative expression in A.31.

Temperature and composition derivatives use complex-step differentiation of this same Helmholtz kernel. The internal equations are analytic on the evaluated real physical domain. Derivative calculations contain no root search, composition normalization, absolute values, or branch-dependent real projections. The imaginary perturbation is 1e-20. The analytic pressure expression is likewise differentiated by complex step to locate spinodals.

Composition derivatives hold temperature and total molar density fixed while treating each mole fraction as an independent coordinate. Consequently,

    mu_res_i/(RT) = a + Z - 1 + a_xi - sum(x_j*a_xj)
    lnphi_i = mu_res_i/(RT) - log(Z).

Differentiating the hard-chain Helmholtz energy directly automatically retains the explicit -(m_i-1)*log(g_ii) contribution omitted from printed equation A.35 and identified in the supplied Fortran comments.

With a_T evaluated at fixed density and composition,

    Hres = RT*(-T*a_T + Z - 1)
    Sres_Tdensity = -R*(a + T*a_T)
    Sres_TP = Sres_Tdensity + R*log(Z).

The public entropy values follow the density reference. For example, the supplied methane 100-bar row satisfies, within display rounding,

    Sres = (Hres - Ares)/T - R*(Z - 1).

The additional entropy at fixed T and P implements the distinction in A.47–A.48. This resolves the difference between the public table's convention and the pressure-reference entropy in the appendix.

The migration corrects the legacy optional enthalpy calculation: the derivative is of reduced Helmholtz energy at fixed density, rather than dimensional Helmholtz energy along an isobar. It also uses one consistent gas constant for energy and pressure and mole-fraction-weighted molar mass for mass density.

Root selection compares homogeneous Gibbs energies only among mechanically stable density roots. Spinodal searches use a combined logarithmic/uniform density grid and refinement of sampled slope extrema. Bracketed pressure solves check pressure closure. This is a numerical search, not a proof of finding every possible root for arbitrary extreme parameters.

The binary solver works in log pressure and vapor log mole-fraction ratio. It uses damped Newton steps, fugacity-substitution fallback directions, multiple starting pressures, and explicit rejection of the trivial equal-density solution. Successful results require both log-fugacity residuals below 2e-9. Pure endpoints solve equality of liquid and vapor Gibbs energy in their pressure-overlap interval.

The reasoning review checked coefficient transcription, density units, zero-density limits, pure-fluid reduction, polynomial derivative indexing, the sign of C2, unconstrained composition differentiation, reference-state entropy conversion, pressure closure criteria, and nontrivial bubble convergence. Runtime verification remains pending in accordance with the tool-free delivery envelope.