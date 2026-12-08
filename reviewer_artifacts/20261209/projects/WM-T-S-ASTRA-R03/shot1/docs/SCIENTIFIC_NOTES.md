# Scientific conventions and changes

The implementation follows the supplied Gross–Sadowski equations A.3–A.45 and the corresponding active Fortran code. It includes the hard-sphere, chain and first/second-order dispersion contributions, with no association or explicit polar term. Parameters are fully variable; no test identifiers or expected results enter the EOS.

## Constants and units

The common contract requires R=8.31446261815324 J/(mol K). This project uses NA=6.02214076e23 mol^-1, kB=R/NA, and one angstrom=1e-10 m throughout, including source wrappers. The original Fortran used R=8.3144621, NA=6.0221413e23 and kB=1.3806488e-23 independently. This small numerical change is deliberate and documented.

Internal molecular number density is rho_mol_m3*NA*1e-30, in angstrom^-3. Source mass density is molar density times sum(x_i*M_i), with M in kg/mol. The source database masses are in kg/mol; the explicit-parameter contract masses are in g/mol.

## Equations and derivatives

The kernel implements d_i=sigma_i[1-0.12 exp(-3 epsilon_i/T)], arithmetic unlike diameters, and epsilon_ij=sqrt(epsilon_i epsilon_j)*(1-kij). Epsilon inputs already represent epsilon/kB, in K. Dispersion coefficients retain every supplied digit.

Pressure uses an analytic density derivative of the residual Helmholtz energy. Composition and temperature derivatives use complex-step differentiation of the analytic Helmholtz expression, with step 1e-20. This is numerical differentiation of the supplied equations, not a replacement equation of state. The hard-sphere Helmholtz formula is algebraically rewritten using density-independent moment ratios and log1p to avoid dilute-density cancellation.

Composition derivatives are evaluated at constant molecular number density with all other fractions held fixed, without renormalizing the perturbed composition. The chemical potential is
mu_i/(kT)=a+(Z-1)+a_xi-sum(x_j*a_xj).
Consequently lnphi_i=mu_i/(kT)-ln Z.

The source correctly includes -(m_i-1)ln(g_ii) in the hard-chain composition derivative, although printed A.35 omits it. Differentiating A.4 retains this term automatically. The source also correctly uses the squared second denominator in g_ij, the reciprocal C1, and negative derivative C2. Those source corrections to printed equations are preserved, not reversed.

For the explicit-parameter interface kij is constant during temperature differentiation:
Hres/(RT)=-T*a_T+(Z-1),
Sres(T,rho)/R=-T*a_T-a.
Ares is residual molar Helmholtz energy at the same T and density. The required `Sres_J_mol_K` likewise uses an ideal gas at the same T, density and composition.

The separate `Sres_PT_J_mol_K` uses ideal gas at the same P and T:
Sres(P,T)/R=-T*a_T-a+ln Z.
Gross and Sadowski A.47 explicitly relates these two entropy conventions. Gres/(RT)=a+Z-1-ln Z, so Hres-T*Sres_PT=Gres, whereas Hres-T*Sres=Ares+RT*(Z-1).

## Bounded entropy repair

The disclosed public failures all concern entropy. Their differences are consistent, to the precision of the supplied reference values, with the R*ln(Z) conversion between the two ideal-gas reference states. The previous artifact returned the A.48 same-P,T departure under `Sres_J_mol_K`, while the supplied public values use the same-T,density residual. Removing that conversion from the required field follows directly from Sres(T,rho)=-(partial Ares/partial T) at fixed density and composition.

The original same-P,T quantity remains available as `Sres_PT_J_mol_K`. The additional corrected source-wrapper entropies use these same field conventions. All pressure, density, Helmholtz, enthalpy, fugacity, solver and correlation calculations are unchanged. No fitted adjustment or case-specific value is used.

The revised tests check the fixed-density derivative of dimensional Ares independently by central differences, the reference-state conversion, and both energy identities. They have not been executed during this repair.

## Preserved legacy caloric behavior

Fortran pcsaft_PT's optional hressRT evaluates dimensional molar Ares at fixed P, freezes kij, divides its derivative by RT, then multiplies by -T. This is neither a derivative of reduced a nor a constant-density derivative. The wrapper returns that legacy quantity under its native name. It also returns independently corrected Hres_J_mol, Sres_J_mol_K, Sres_PT_J_mol_K and hressRT_corrected. These use a fixed-density five-point derivative and update a temperature-dependent database kij.

The common contract never uses the legacy hressRT convention.

cpcv_ssound preserves the source 1e-3 finite-difference step, dimensional Ares second derivative, pressure derivatives, mole-fraction-weighted Cp0, and its arithmetic average of component molar masses in Cp-Cv. That arithmetic average is scientifically inconsistent for unequal fractions; `correct_molar_mass=true` explicitly enables the independently identified correction. The fixed-density residual contribution to Cv includes temperature-dependent kij, as in source rhoT calls.

Source Cp0 values are not replaced with generic ideal-gas formulas:

- N2 is the active constant 16.8 J/(mol K), chosen to match an acoustic result around 77 K.
- CH4 is the line through (90.729 K,43.5) and (100 K,44.0).
- C2H6 is the line through (90.36 K,2.6) and (100 K,4.60).
- C3H8 is the line through (89.49 K,-8.46700) and (200 K,20.542187).
- All active Joback groups, including differing aromatic signs in benzene versus ethylphenol and positive CN signs, retain source values.

These empirical adjustments can yield negative or unrealistic capacities outside their intended context. The standalone correlations retain extrapolation rather than substituting a new correlation. Acoustic calculations reject nonpositive Cp or Cv.

Solid tables are interpolated exactly as supplied, without smoothing unusual entries, modifying phase-transition regions or restricting their ranges using melting-point comments. The upper endpoint, erroneously rejected by the original interpolation routine, is now accepted. Four tables contain 49+39+44+49=181 pairs.

## Solvers and limits

Density search combines 110 logarithmic points and 640 dense-fluid points below pi/(3sqrt(2)). Increasing pressure crossings are refined by bisection with a pressure tolerance max(1e-7 Pa,2e-11*P). This replaces the unbounded source Newton algorithm. It avoids unstable crossings but cannot guarantee detection of arbitrarily narrow near-critical root intervals. Results expose root count and pressure residual.

The binary bubble solver enforces equality of both component fugacities at a shared pressure, using damped Newton iteration in log pressure and logit vapor composition. It rejects merged density branches and requires a maximum logarithmic fugacity residual below 2e-8. Multiple physically motivated initialization attempts are used; no vapor-pressure correlation has been introduced. Pure endpoints are handled through a separate pure-fluid fugacity-equality bracket. Exact critical points and unresolved coexistence loops can fail clearly.

These algorithms find local fluid coexistence; they do not establish global stability against every possible phase split, solid phase or liquid-liquid equilibrium.

The native P-rho inversion now updates kij at trial temperatures, correcting use of uninitialized T in the source wrapper. Bracketing also removes the erroneous derivative normalization in Zandmu_pcsaft_Prho. Search is explicitly bounded to 0.01–100000 K, and the root logarithmically closest to the source's 273 K starting point is chosen if there are several.

Strict dimensions, finite values, nonnegative normalized composition, positive temperature/density/pressure as applicable, symmetric kij, and zero diagonal are enforced. Neither source warning-only normalization nor undefined variables are reproduced. Public compositions are not silently normalized.

## Data scope

The named EOS default is exactly the two-compound frozen database, not the broader upstream project or all substances in either paper. Missing interactions raise an error even when a listed species has zero fraction. Additional local database rows are supported; nonzero association flags are rejected.

Protocol propane and n-hexane parameters are preserved separately. The paper's nitrogen parameters differ from the Titan database and are never substituted for N2. Cordier's ethane parameters and pairs are archived as paper-only data.

Gross Appendix B is available only through explicit `alkane_parameters`; it is a parameter correlation for n-alkanes and an extrapolation for very high molar masses, not a general compound-identification rule.

## Reasoning review

Reviewed without execution:

1. The dilute limit gives a→0, Z→1, lnphi→0 and both residual entropy conventions→0.
2. Pressure units follow mol/m^3 times J/(mol K) times K.
3. The Gibbs identity sum(x_i lnphi_i)=a+Z-1-ln Z follows by cancellation of unconstrained composition derivatives.
4. The chemical-potential correction absent from printed A.35 follows directly from differentiating its explicit x_i factor.
5. The A.6 moment-ratio rewrite gives the same A.26 density derivative.
6. Temperature-dependent kij is frozen only where preserving the legacy hressRT behavior requires it.
7. Successful bubble calculations require separated densities and component fugacity equality; trivial single-phase y=x solutions are rejected.
8. Database-only EOS restrictions are separate from source Cp correlations for compounds absent from the frozen EOS slice.
9. Differentiating Ares=RT*a at fixed density gives Sres=-R*(a+T*a_T); A.47 adds R*ln(Z) only for the same-P,T reference.

No execution, repaired public-row pass, binary-diagram completion or performance measurement is claimed.