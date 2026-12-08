# Assigned-material inventory and migration decisions

The supplied Fortran modules, demos, Makefile, README, database slices, papers, equation images, contract and public tables were reviewed from the packet. No external material or tools were used.

## Scientific source

| Source routine | Migrated behavior |
|---|---|
| read_database_pcsaft | Property and interaction parsing, duplicate detection, association metadata, module-relative file selection. |
| extract_species_prop | Exact-name extraction and original -99 undefined-field sentinels. |
| P_pcsaft_rho | Pressure, Z, chemical potentials and residual Helmholtz energy at mass density and T. |
| P_pcsaft_eta | Same properties at packing fraction, including mass-density conversion. |
| Zandmu_pcsaft_PT | Density inversion on a requested homogeneous root. |
| Zandmu_pcsaft_Prho | Temperature inversion, with source derivative-scaling and undefined interaction-temperature defects corrected. |
| pcsaft_PT | Named-species P,T evaluation, fugacity, legacy optional hressRT and separate thermodynamic H. |
| pcsaft_rhoT | Named-species fixed-density properties. |
| pcsaft_Prho | Named-species inverse-temperature properties. |
| alphaV | Fixed-pressure centered density difference with relative T step 1e-4. |
| cpcv_ssound | Dimensional Helmholtz second derivative, pressure derivatives, Cp/Cv and sound with relative step 1e-3. |
| cp0_idealgas_joback | Every active source species branch and coefficient. |
| cp_solid | All 181 supplied table points, linear interpolation and factor 4.184. |
| univ_cst | All 42 Gross Table 1 constants. |
| intext_linear | Linear values, slope, zero curvature and optional extrapolation; upper endpoint accepted. |
| association_terms | Explicitly unfinished and unsupported. |
| binary_N2CH4_demo | Bubble equations, continuation, source grid and output units/files. |
| resol_sys2x2 | Cramer solution and structured singularity failure. |
| pcsaft_demo | Two binary examples; explicit database augmentation enables the ternary example. |

The common positional interfaces accept explicit parameters, arbitrary homogeneous component count, SI density, thermodynamic H and both entropy reference conventions, Gibbs root selection and binary bubble equilibrium. The native interfaces preserve source names and units.

## Equations and decisions

The effective segment diameter, BMCSL hard-sphere energy, chain formation, dispersion polynomials and mixing rules are retained. Energy mixing is sqrt(epsilon_i*epsilon_j)*(1-kij).

The source already corrects two printed defects: the squared denominator in the second contact-function term, and the chain composition derivative term -(m_k-1)*log(g_kk). Differentiating the Helmholtz expression retains these. C2 has the negative derivative sign of Appendix A.31.

Chemical potentials use a+Z-1+a_xk-sum(x_j*a_xj). Composition derivatives are unconstrained at fixed number density. No derivative of mass-density conversion is added.

Caloric definitions are H/(RT)=-T*a_T+Z-1, S(V,T)/R=-T*a_T-a and S(P,T)/R=S(V,T)/R+log(Z), as distinguished in Gross A.47-A.48. The required Sres_J_mol_K field uses S(V,T), consistent with the disclosed public values. Both Sres_V_J_mol_K and Sres_PT_J_mol_K are returned. The Gibbs identity uses pressure-reference entropy: G/(RT)=a+Z-1-log(Z)=sum(x*lnphi).

Density inversion replaces unrestricted Newton iteration with bracketed negative-to-positive pressure crossings. Phase labels select extreme stable roots; stable selects minimum homogeneous Gibbs energy. The physical packing limit is pi/(3sqrt(2)). No promise is made for roots arbitrarily close to critical degeneracy.

Compositions must be finite, nonnegative and normalized within 1e-10. Within that tolerance they are normalized for roundoff.

The source temperature inversion uses a normalized pressure residual with incorrectly scaled derivative and computes interactions from undefined output T. Julia solves the dimensional residual and evaluates kij(T) during inversion. Its default starting temperature is 273 K and fallback bounds are 1e-4 to 1e7 K.

Native hressRT preserves the original dimensional-A, fixed-P calculation with frozen kij; it is distinct from Appendix A.46. Common H is the fixed-density derivative of reduced a. Native acoustic Cp preserves arithmetic mean molar mass by default and offers an explicit mole-weighted alternative.

Association metadata is parsed, but no unfinished site model is activated. Associative custom rows require an explicit nonassociating projection.

Interpolation accepts the highest endpoint and rejects duplicate abscissas. Bubble solving preserves fugacity equality, using log-pressure, logit vapor composition, damping and a finite density-separation check. Pure endpoint saturation scanning covers 1e-4 to 1e9 Pa and can fail explicitly.

## Correlations

Solid table counts are C4H10 49, C6H6 39, CH3CN 44 and HCN 49. Original transition features are retained. Intervals are inclusive and not extrapolated.

Active source Cp0 branches are:

- N2: 16.8 J/(mol K), overriding 7R/2 as in the source.
- CH4: line through (90.729 K,43.5) and (100 K,44).
- C2H6: line through (90.36 K,2.6) and (100 K,4.60).
- C3H8: line through (89.49 K,-8.46700) and (200 K,20.542187).
- ethylphenol: active group counts 1,1,4,2,1.
- octane and C4H10: CH3/CH2 counts 2/6 and 2/2.
- benzene/C6H6: six copies of the source positive aromatic coefficients.
- CH3CN and HCN: original nitrile coefficients and signs.

The polynomial is sumA-37.93+(sumB+0.210)*T+(sumC-3.91e-4)*T^2+(sumD+2.06e-7)*T^3. Negative extrapolated values are possible. No coefficients are repaired using absent references.

Inactive alternatives remain inactive: methane's oscillator model with n0=4.0016, n=[0.008449,4.6942,3.4865,1.6572,1.4115] and theta=[648,1957,3895,5705,15080] K; methane's one-CH3 and ethane's two-CH3 Joback alternatives.

Gross Appendix B's nine constants are exposed by alkane_parameters for M>=16.043 g/mol, with its n-alkane/polyethylene scope. They do not automatically populate a database.

## Data and unsupported material

Both source database files are retained. Default nitrogen remains the Titan row, not the different Gross row. All supplied public protocol and reference CSVs, all 78 Gross Table 2 rows and PC-SAFT Table 4 interaction coefficients are retained separately. Reference values do not drive or select EOS calculations.

paper_titan_database explicitly adds Cordier's distinct ethane row and two interaction pairs. The default database remains unchanged.

The packet provides no executable alkanofers transport/crust simulator, ice EOS coefficients, viscosity/conductivity correlations, kinetic gas coefficients, Kihara/Langmuir data or MD trajectories. Reservoir integration, Haase factors, clathrate occupancies and MD simulation are unsupported. The README-referenced notebook, experimental directories, result directories, Dockerfile and graphics were not supplied and are not invented.

Fortran numeric kinds, allocation checks, call-path strings, ANSI formatting, padded string conversions, conditional utilities and timers are replaced by Julia Float64, exceptions, stack traces and native presentation facilities. Exact FOUL compatibility is omitted. The source reset_timer side effect of resetting all timers is not reproduced. Project.toml replaces the compiler/linker Makefile.

## Repair history and current correction

The preceding repair added the scalar Number/literal-power protocol, explicit chemical-potential vector construction, deferred database IO and density aliases. These remain.

The newest disclosed report says the required suite passes and lists only entropy failures. The systematic differences equal the R*log(Z) reference conversion, allowing for the rounded reference Z values. Repair 2 corrects the required entropy output convention to S(V,T), preserves S(P,T) under an explicit field and updates identities and documentation accordingly. No pressure, energy, fugacity, parameter, root or equilibrium algorithm is adjusted to the listed cases.

Manifest: submission.toml. Entry: src/TitanPCSAFT.jl. Reasoning checks covered entropy offsets and reference conversion, fixed-density differentiation, Gibbs identities and propagation through native wrappers. Tests were updated but not executed. Compilation or evaluator success is not claimed.