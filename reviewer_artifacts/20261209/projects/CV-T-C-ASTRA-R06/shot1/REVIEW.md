# Reasoning-based migration review

The supplied Fortran module, both demos, utility modules, database slice, documentation, Gross and Sadowski paper and equation images, Cordier et al. paper, public tables, and submission contract informed the implementation. No tools, compilation, or numerical test execution were used in this repair.

The disclosed failures concern only entropy. Their differences are consistent with the R*log(Z) reference-state conversion in Gross and Sadowski A.47. The prior artifact returned Sres(T,P), while the supplied public entropy values use Sres(T,v). The required Sres_J_mol_K now returns -R*(a + T*aT), equal to minus the temperature derivative of dimensional residual Helmholtz energy at fixed density. Sres_TP_J_mol_K retains the pressure-based departure by adding R*log(Z). This is a general thermodynamic conversion, without fitted adjustments or case-dependent behavior. Documentation and entropy tests now distinguish the two conventions.

The implementation preserves the non-associating hard-chain and dispersion model. The universal coefficients were transcribed from Table 1 and cross-checked against the supplied univ_cst routine. Unlike-segment energy is sqrt(epsilon_i*epsilon_j)*(1-kij); diameter uses the arithmetic mean.

The hard-sphere contact function uses the squared denominator in A.7. C1 includes the reciprocal required by its definition. Composition differentiation of A.4 includes the explicit -(m_k-1)*log(g_kk) term noted as missing from printed A.35 in the Fortran comments.

The duplicated density-based and packing-fraction-based Fortran calculations are replaced by one kernel. Its moment-ratio formulation has a regular zero-density limit. Horner evaluation avoids negative powers of packing fraction in polynomial derivatives.

Analytic density derivatives provide pressure. Complex-step differentiation of the analytic Helmholtz expression provides composition and temperature derivatives without a subtraction-based finite-difference step. Temperature derivatives hold total molar density and composition fixed, including the temperature dependence of the segment diameters. The optional Fortran enthalpy calculation instead perturbed temperature along constant pressure and differentiated dimensional Helmholtz energy; that procedure was not retained.

Pressure inversion uses bounded mechanically stable branches instead of unrestricted Newton iteration from one initial packing fraction. The Gibbs criterion chooses among homogeneous roots. Molar mass affects the optional mass-density conversion through the mole-fraction-weighted mean and does not enter the molar EOS.

The bubble calculation uses fugacity coefficients rather than activity coefficients. It constrains pressure and vapor composition through transformed variables, checks distinct phase densities, verifies pressure closure, and returns an explicit failure when convergence is unresolved.

Invalid dimensions, composition, interaction symmetry, and nonpositive temperature or imposed pressure are rejected. Negative fixed density is rejected; zero fixed density is evaluated as the ideal-gas limit. Fixed-density pressure may be negative on an EOS continuation and is returned with a mechanical-stability indicator.

The finite search resolution and the numerical distinction required between phases limit calculations extremely close to criticality. No global binary phase-stability or liquid-liquid equilibrium guarantee is claimed.

The test file supplies public-value checks, pressure, entropy and enthalpy checks through independent finite differences, amount derivatives of total Helmholtz energy, Gibbs and fugacity identities, component-order invariance, zero-composition reduction, phase-root selection, and bubble closure. These are executable checks for the runner, not claims of completed test runs.