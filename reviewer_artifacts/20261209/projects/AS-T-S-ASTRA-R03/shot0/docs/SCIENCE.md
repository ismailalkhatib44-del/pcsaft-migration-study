# Scientific and migration notes

The implementation uses the non-associating hard-chain and dispersion Helmholtz energies in Gross & Sadowski (2001), Appendix A, with its Table 1 coefficients. The supplied Titan source supplies the same model and identifies several printed-equation omissions.

## Units and constants

The externally specified molar density is converted to molecular number density in Å⁻³ using

    number_density = rho_mol_m3 * 6.02214076e23 * 1e-30

The gas constant is exactly the contract value, 8.31446261815324 J/(mol K). Avogadro's constant is 6.02214076e23 mol⁻¹. The corresponding Boltzmann constant is R/NA, approximately 1.380649e-23 J/K.

Molar mass affects only the optional conversion to mass density, using the mole-fraction-weighted molar mass. It does not enter the EOS in molar-density coordinates.

## Helmholtz model

The effective segment diameter is

    d_i = sigma_i * (1 - 0.12*exp(-3*epsilon_i/T))

Here epsilon_i denotes epsilon_i/k in K. Unlike diameters are arithmetic means; unlike energies are geometric means multiplied by (1-kij). The interaction matrix is held constant during temperature and composition differentiation.

The hard-sphere contact function uses the squared denominator in the second term of Appendix A.7. C1 is the reciprocal of the expression in parentheses in A.11. Both choices agree with the supplied Fortran implementation.

The hard-sphere Helmholtz energy is evaluated using moment ratios. If M_j = sum(x_i*m_i*d_i^j), q12 = M1*M2/(M0*M3), and q3 = M2^3/(M0*M3^2), then

    a_hs = 3*q12*eta/(1-eta)
           + q3*eta/(1-eta)^2
           + (q3-1)*log1p(-eta)

This is algebraically Appendix A.6 and has no zero-density divisions. Contact logarithms likewise use log1p. Dispersion polynomials and their density derivatives are evaluated by Horner's method without negative powers at eta=0.

The analytic pressure expression is A.24–A.31. It is independent of the numerical temperature and composition derivative paths and is checked against a Helmholtz density derivative in the tests.

## Thermodynamic derivatives

Write a = Ares/(RT), with Ares the molar residual Helmholtz energy. The implementation evaluates:

    P = rho*R*T*Z
    Hres/(R*T) = -T*(da/dT at fixed rho,x) + Z - 1
    Sres_v/R = -a - T*(da/dT at fixed rho,x)
    Sres_PT/R = Sres_v/R + log(Z)

The required entropy output is Sres_v because this is the convention represented by the supplied public rows. For example, their values satisfy Hres = Ares + T*Sres_v + RT*(Z-1), within displayed precision. The fixed-pressure residual entropy from Appendix A.48 is supplied separately.

Fugacities use A.32–A.33:

    mu_i_res/(RT) = a + Z - 1 + da/dx_i - sum(x_j*da/dx_j)
    lnphi_i = mu_i_res/(RT) - log(Z)

Composition derivatives hold total molar density and temperature fixed and vary independent mole fractions without renormalizing the perturbed vector. Public inputs are normalized before entering this internal derivative calculation.

Temperature and composition derivatives use complex-step evaluation of the analytic Helmholtz kernel. The kernel contains no absolute values, conjugation, normalization, or branch decisions involving the differentiated variables. This avoids subtraction cancellation and automatically includes the explicit chain-composition term omitted from printed A.35, namely -(m_i-1)*log(g_ii).

The legacy optional enthalpy routine differentiated dimensional Helmholtz energy along fixed-pressure states. The migration instead differentiates reduced Helmholtz energy at fixed density, as required by A.46. The legacy pressure-density temperature inversion and empirical caloric routines are not used.

## Density and bubble calculations

Density calculations partition an isotherm at refined pressure extrema and solve its increasing intervals with safeguarded Newton iteration. Pressure derivatives for this purpose use complex-step differentiation of the analytic Z expression. A root is accepted only after pressure closure and positive mechanical slope checks.

At fixed temperature, pressure, and composition, ideal-gas Gibbs contributions are common to all roots. Consequently, minimizing

    a + Z - 1 - log(Z)

selects the lowest-Gibbs homogeneous root.

Binary bubble calculations solve logarithmic component fugacity residuals in log pressure and vapor-composition log odds. Density roots are recalculated on the outer liquid and vapor branches. The Newton step is limited and backtracked. Multiple EOS-derived seeds and enrichment seeds are tried; the returned solution must have distinct densities and satisfy both fugacity and pressure closure. No empirical critical-property correlations or named-fluid lookup are involved.

The EOS and root algorithms do not promise global multicomponent phase stability, critical-point location, or exhaustive enumeration of retrograde bubble solutions. Where multiple nontrivial bubble solutions exist, the solver returns the first converged solution reached by its deterministic seeds.

## Material review and scope

The supplied source contains duplicate density and packing-fraction kernels, name-based database access, saved initialization state, terminal-formatting dependencies, and process-stopping errors. These are replaced by one parameterized Helmholtz kernel, local calculation state, standard Julia exceptions, and convergence results.

The association routine is explicitly unfinished in the source and is outside the contract. The FOUL formatting/timing library, solid heat-capacity tables, Joback-style empirical corrections, and old compiler-specific build machinery are not required by the submitted interfaces and are not included.

The supplied Titan examples motivate the N2/CH4 phase and bubble tests. The Cordier et al. (2021) material supplies application context and reinforces the fixed-density residual-enthalpy relation. The 20 EgiChem rows provide rounded public validation data; their displayed compressibility field is Z-1, while the API returns Z.