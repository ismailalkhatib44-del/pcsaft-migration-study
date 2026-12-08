# Reasoning-based review

No tools, compilation or execution were used before this submission was frozen.

Reviewed scientific identities:
- Number density in angstrom^-3 is n_mol_m3*Navo*1e-30; mass density is n*sum(x*M_kg_mol).
- eta=(pi/6)*number_density*sum(x*m*d^3).
- The rewritten hard-sphere Helmholtz expression is algebraically A.6; density factors cancel before evaluation. `log1p(-eta)` improves the dilute limit without changing the model.
- At fixed T and x, Z=1+n*(da/dn). Differentiating both hard-chain and dispersion free energies gives the source pressure expressions.
- Unconstrained composition derivatives hold molecular number density fixed. The resulting chemical potential is a+(Z-1)+a_xk-sum(x*a_x). No renormalization occurs inside that differentiation.
- The direct derivative of x_k*(m_k-1)*log(g_kk) is included automatically. This is the term Cordier independently added to the printed paper formula.
- Hres/(RT)=-T*a_T+Z-1, and Sres/R=-T*a_T-a+log(Z). Therefore Gres/(RT)=a+Z-1-log(Z) and weighted lnphi equals that Gibbs quantity.
- Dilute limit: a, Z-1, residual chemical potential and lnphi vanish.
- C1 remains reciprocal; universal coefficient order is i=0:6 and family=0:2. Matrix transposition in univ_cst restores source layout.
- The acoustic relation uses dP/dn divided by weighted molar mass, equivalent to source dP/drho. Cp-Cv=T*(dP/dT)^2/(n^2*dP/dn).
- Explicit kij is fixed with temperature. Named kij(T) derivatives include only the supplied linear correlation.
- Bubble residuals are log(x_i)+lnphi_L,i-log(y_i)-lnphi_V,i. Pressure cancels because phases share P. Pressure and composition transformations enforce their domains. Identical-density solutions are rejected.

Reviewed implementation boundaries:
- Public vector dimensions, normalization, positivity, matrix symmetry and diagonal validation precede calculations.
- Root grids include extrema and dilute pressure-adapted points; reported roots require positive mechanical slope and pressure residual tolerance.
- No-root, iteration-limit, singular-system and nonphysical caloric results expose failure.
- Fixed-density pressure does not silently claim a fugacity for negative Z.
- Endpoint pure-component bubble inputs use saturation equality rather than log(0).
- Source database entries and correlations have distinct scopes.
- Solid table lengths are 49,39,44,49; all values and 4.184 conversion were checked against the packet.
- Active ideal Cp0 branches were checked individually; commented branches remain inactive.
- Last interpolation endpoint and two-point case are handled using an endpoint segment.
- All common interfaces are parameterized; reference rows are not read by thermodynamic functions.
- Files have safe relative paths, module includes resolve relative to source, and package dependency boundary contains no external modules.

Remaining numerical limitations:
- Root discovery uses finite sampling and localized extrema; extremely pathological parameter sets or critical degeneracy can still fail.
- Binary bubble solving uses multiple starts and a damped numerical Jacobian, without a global proof of coexistence or a full phase stability calculation. Failure is explicit.
- Temperature inversion has stated finite bounds and a source-compatible selection preference.
- Cp/Cv/sound use source finite-difference step 1e-3; near critical points curvature and response functions can be ill-conditioned.
- Public EgiChem rows are rounded and do not fully specify caloric conventions. The implementation follows the supplied paper's thermodynamic definitions rather than adjusting formulas to fit displayed outputs.

`test/runtests.jl` provides executable checks for later evaluation. They have not been run. `examples/public_comparison.jl` reports deviations against all twenty retained public reference rows without embedding any case-specific behavior in the EOS.