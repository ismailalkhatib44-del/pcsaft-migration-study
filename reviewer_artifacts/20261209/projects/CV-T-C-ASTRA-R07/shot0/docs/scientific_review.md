# Reasoning-based scientific review

This review used only the supplied Fortran sources, documentation, paper text and equation-page images, component fixtures, public reference rows, and frozen contract. No tool execution or numerical validation occurred.

## Equation audit

The implementation evaluates the reduced residual Helmholtz energy as the hard-chain plus dispersion contributions, using Gross and Sadowski A.3–A.19. The universal coefficients retain every supplied digit.

The hard-sphere radial distribution uses the squared denominator in the middle term of A.7. This resolves the inconsistency in the earlier printed equation 8. The compressibility correction C1 is the reciprocal expression, and C2 is its derivative with the negative prefactor.

Lorentz–Berthelot combining rules use the arithmetic mean of segment diameters and `sqrt(epsilon_i*epsilon_j)*(1-kij)`. The diameter correction uses pure-component epsilon/k and is independent of kij.

Pressure uses the analytic A.24–A.31 expressions. The hard-sphere algebra cancels density powers before evaluation, giving a continuous zero-density limit. The two dispersion polynomials and derivatives of eta times those polynomials are evaluated by Horner recurrences.

## Derivative audit

Chemical potentials follow A.33, with independent composition derivatives at fixed molecular density. These are evaluated by complex-step differentiation before imposing the normalization constraint. The final subtraction of the mole-fraction-weighted composition derivative is explicit.

Differentiating the complete hard-chain Helmholtz energy automatically includes `-(m_k-1)*log(g_kk)`, omitted in the printed A.35 and discussed in the supplied Fortran comments.

Temperature derivatives are taken at fixed molar density and composition, recomputing the effective diameters, packing fraction, and dispersion energy ratios. The caller's kij is constant. This avoids the supplied Fortran optional enthalpy routine's use of perturbed fixed-pressure states and differentiation of dimensional Helmholtz energy as though it were reduced energy.

## Units and reference states

The external density is mol/m³. Molecular number density in Å⁻³ equals external density times Avogadro's constant times 1e-30. Pressure is computed directly with the specified gas constant. Molar mass affects mass-density conversion only.

The public entropy values are consistent with the same-temperature, same-density ideal-gas reference: `Sres = (Hres-Ares)/T - R*(Z-1)`. The required entropy field uses this convention. A separate field adds `R*log(Z)` for the same-temperature, same-pressure convention of A.48. Both conventions and the Gibbs identity are tested.

## Numerical and API audit

Every public entry validates parameter dimensions, finite values, and composition. State calculations require positive temperature and pressure. Packing fraction is bounded below close packing. No mutable global state, hidden component database, working-directory dependency, or external executable is required.

Density roots are selected from increasing-pressure intervals. Minimum Gibbs energy determines the stable homogeneous root, while vapor and liquid select the density extremes.

For bubble points, equality of `log(rho*x_i)+mu_res_i/(RT)` is equivalent to equality of fugacity at common positive pressure. Logarithmic coordinates preserve positive densities, and a logistic coordinate preserves vapor composition. Damped Newton updates are accepted only if the equilibrium residual decreases. Reported solutions must have positive pressure, positive pressure slopes, distinct densities, and small pressure and chemical-potential residuals.

The finite search does not guarantee discovery of every root for arbitrary pathological parameter sets. Failure is an exception rather than a fabricated converged state. Global mixture stability, liquid–liquid separation, and critical-point tracing are not claimed.

## Review status

The manifest names, module name, exported entry points, required result keys, SI conversions, coefficient ordering, analytic derivatives, and limiting-state algebra were checked by inspection. The included Julia tests remain unexecuted pending the runner's post-freeze compilation and evaluation.