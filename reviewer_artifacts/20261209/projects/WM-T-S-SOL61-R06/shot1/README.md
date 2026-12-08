TitanPCSAFT is a self-contained Julia migration of the supplied PC-SAFT-Titan scientific routines. It uses the active non-associating hard-chain and dispersion model, arbitrary explicit component parameters, and Julia standard facilities only.

Load with `julia --project=.`, then `using TitanPCSAFT`. The interoperability manifest is `submission.toml`; the module entry is `src/TitanPCSAFT.jl`. Named source capabilities are discoverable through `capabilities.toml`.

A parameterized calculation:

    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(298.15, 2e6, [0.5,0.5],
                       m, sigma, epsilon, mass, kij, "stable")
    p = evaluate_pressure(298.15, s.rho_mol_m3, [0.5,0.5],
                          m, sigma, epsilon, kij)
    b = bubble_point(110.0, [0.2,0.8], m, sigma, epsilon, mass, kij)

The three positional interfaces implement the supplied common contract. Density is mol/m3, temperatures K, pressures Pa, molar masses g/mol, sigma angstrom, epsilon/k K, energies J/mol, and entropy J/(mol K). `Z` includes the ideal contribution. `lnphi` is the natural logarithm of the fugacity coefficient.

The repaired `Sres_J_mol_K` uses an ideal gas at the same temperature and molar density, matching the supplied public entropy convention. `Sres_VT_J_mol_K` explicitly names this same result. `Sres_PT_J_mol_K` retains the entropy relative to an ideal gas at the same temperature and pressure. Gross and Sadowski A.47 relates them:

    Sres_PT = Sres_VT + R*log(Z)

Only the entropy output convention was corrected in this bounded repair. EOS equations, derivatives, density selection, enthalpy, fugacity, bubble solving, correlations and datasets are retained. The disclosed entropy discrepancies are consistent with the `R*log(Z)` reference-state conversion; no case-specific adjustment is used.

Named wrappers each accept exactly one NamedTuple and ignore unused fields:

    q = (species=["N2","CH4"], x=[0.2,0.8],
         phase="liquid", T_K=90.0, P_Pa=1.5e5)
    r = pcsaft_PT(q)
    inverse = pcsaft_Prho((species=q.species, x=q.x, phase=q.phase,
                          P_Pa=q.P_Pa, rho_kg_m3=r.rho))
    expansion = alphaV(q)
    thermal_native = cpcv_ssound(q)
    thermal_corrected = cpcv_ssound_corrected(q)
    solid = cp_solid((species=["HCN"], T_K=100.0))

Native mass-density outputs `rho` use kg/m3. `muskT_k`, `ln_phi_k`, and native coefficient names remain available. `P_pcsaft_eta` additionally accepts dimensionless `eta`. Correlation wrappers require one species, independent of EOS database availability.

The default database is exactly the supplied two-compound N2/CH4 slice, with its single interaction. Unknown names and missing interaction pairs are errors, including when a missing component has zero mole fraction. The migration does not silently add paper parameters or invent zero interactions.

`parameter_set="protocol"` explicitly selects the four supplied benchmark compounds and only its three stated pairs. `parameter_set="titan2021"` explicitly selects N2, CH4 and C2H6 from Cordier 2021 Table 1 and its stated interactions. The latter enables the documented ternary example without modifying source defaults:

    q3 = (species=["N2","CH4","C2H6"], x=[0.2,0.2,0.6],
          phase="liquid", T_K=90.0, P_Pa=1.5e5,
          parameter_set="titan2021")
    r3 = pcsaft_PT(q3)

`read_database_pcsaft((;))` returns source records. Optional `compound_path` and `interaction_path` support explicitly supplied extensions. The reader retains association metadata but the EOS rejects associating records. All selected parameter records retain their provenance. `paper_parameters((species=["ethane","nitrogen"],))` accesses Gross Table 2 separately; its nitrogen parameters differ from the Titan N2 parameters. `alkane_correlation((M_g_mol=114.231,))` implements Appendix B only for its documented n-alkane/polyethylene scope.

Scientific inventory:

- `mod_pcsaft`: database reading, property extraction, universal constants, pressure from mass density or reduced density, PT density inversion, Prho temperature inversion, residual chemical potentials, fugacity coefficients, residual Helmholtz energy, optional source enthalpy expression, volumetric expansion, Cp/Cv/sound speed, ideal-gas heat-capacity correlations, four experimental solid-Cp tables, and linear interpolation are provided.
- Both copies of the source EOS body are consolidated into one Helmholtz implementation. The source's squared contact-function denominator and its explicit derivative of the chain coefficient are preserved. Composition derivatives hold number density fixed and do not enforce sum(x)=1 internally, as required by the chemical-potential relation.
- `pcsaft_demo` is recreated in `examples/pcsaft_demo.jl`. Its third example requires the explicit Titan-paper dataset because the assigned source database lacks ethane.
- `binary_N2CH4_demo` is available as a point wrapper and through `binary_diagram`. The source's default 110 K, composition bounds, 3000-point setup and 2999 output rows are retained. `examples/binary_N2CH4_demo.jl` writes the liquid and vapor two-column ASCII files in mole fraction and bar. The source's variable labelled Phi_C2H6 actually referred to CH4 and is not used as an ethane assumption.
- `resol_sys2x2`, `concapath`, and numerical precision metadata are callable. Julia exceptions replace process-wide STOP and allocation-status handling.
- The source's active Cp0 names are N2, CH4, C2H6, C3H8, ethylphenol, octane, C4H10, benzene/C6H6, CH3CN and HCN. N2 retains the empirical 16.8 value. CH4, ethane and propane retain the source's linear cryogenic fits, including extrapolated negative values. Joback counts and signs are preserved even where source comments suggest questionable signs. No alternative literature correlation is silently substituted.
- Solid Cp retains all 181 observations: 49 butane, 39 benzene, 44 acetonitrile and 49 HCN values. The source's anomalous acetonitrile points and measurements beyond quoted melting temperatures remain unchanged. Values are interpolated only inside each source table and converted from cal/(mol K) using 4.184.
- Gross 2001 supplies the EOS equations, all 42 universal coefficients, 78 separately retained pure-component rows, paper interaction values and Appendix B coefficients. These reference datasets are distinct from the operational source slice and protocol conventions.
- Cordier 2021 supplies context for EOS use in diffusion, expansion, acoustics and ternary mixtures. Its complete barodiffusion/Soret/Haase profile model, crust model, ice EOS, viscosity/diffusion models, molecular dynamics and clathrate calculations are not routines in the assigned executable source. They are unsupported rather than approximated with new assumptions. Missing external parameterizations and datasets are recorded in the capability manifest.
- Association is explicitly unfinished in the source, is disconnected from both EOS bodies, and stops before assigning its outputs. It remains unsupported. Commented Cp0 alternatives are preserved as inactive data.
- FOUL ANSI output, string formatting, conditional helpers, section formatting and its 256-timer registry are omitted non-scientific APIs. Ordinary Julia output replaces demo presentation; fixed-width truncation, cursor movement and timer side effects are not reproduced. Every routine family is recorded in the manifest. The Fortran Makefile, compiler-options display and allocation status API are replaced by the Julia project and exceptions.
- The README's notebook, experimental datasets, result datasets, images and Dockerfile were not supplied. They cannot be reproduced. No external article, website or unsupplied repository was consulted.

Scientific and numerical decisions:

1. The contract requires R=8.31446261815324. The source's Navo=6.0221413e23 is retained for number-density conversion. Pressure uses R consistently, equivalent to kB=R/Navo. The historical source kB and R are retained as named constants for provenance; their small inconsistency is not propagated into thermodynamic identities.

2. First derivatives are obtained by local forward automatic differentiation of the supplied Helmholtz equations. No external AD library is used. This also preserves the chain-composition derivative missing from printed Gross equation A.35 but already corrected in the source code. The hard-sphere Helmholtz expression is algebraically rearranged to improve its low-density limit.

3. With reduced Helmholtz energy a and its constant-density derivative a_T, the common interface returns:
   Hres/(RT)=-T*a_T+Z-1 and Sres_VT/R=-T*a_T-a.
   The separately returned Sres_PT/R=-T*a_T-a+ln(Z) follows Gross A.48.
   Their identities are:
   Hres-T*Sres_VT=Ares+RT*(Z-1);
   Gres=Hres-T*Sres_PT=Ares+RT*(Z-1-ln(Z)).
   The source optional `hressRT` differentiates dimensional Ares along constant pressure and freezes kij. Its native wrapper output preserves that historical calculation; it must not be interpreted as the corrected thermodynamic enthalpy. Both `Hres_J_mol` and `hressRT_thermodynamic` are returned alongside it.

4. The native Cp/Cv/sound wrapper preserves the source arithmetic mean component molar mass. This is incorrect for a general non-equimolar mixture's molar conversion. `cpcv_ssound_corrected` explicitly substitutes the mole-fraction-weighted mass; all other active formulas and pd=1e-3 remain the same. The core parameterized H/S calculations are independent of empirical Cp0 fits.

5. The source Prho routine evaluates kij using unassigned output T and divides its Newton pressure derivative by temperature rather than target pressure. These independently identified defects are corrected. Trial-temperature interactions are evaluated consistently and a bracket closest to the source's 273 K start is selected.

6. The source interpolation mistakenly rejects x0 equal to the final endpoint. Endpoints now work, repeated abscissae are rejected, and generic interpolation still allows explicitly reported linear extrapolation. Solid Cp itself forbids extrapolation.

7. PT inversion scans packing fractions and bisects positive-slope pressure crossings. Vapor selects the smallest root; liquid selects the largest. Either may be metastable. `"stable"` selects minimum molar Gibbs energy among these homogeneous roots at the specified composition; it is not a multicomponent flash or global phase-stability analysis. There is no negative-density Newton excursion. Closest packing is the paper's pi/(3*sqrt(2)) limit.

8. Binary coexistence uses equality of component fugacities with log pressure and a logit vapor composition. Starting pure saturation pressures are computed from this same EOS, not a substituted vapor-pressure correlation. Damping, multiple numerical starts, normalized y and a finite density gap reject trivial identical-phase solutions. Pure composition endpoints are handled through EOS pure saturation. Critical/near-critical roots may be unresolved by finite scanning and are reported as unsuccessful, not certified absent.

Behavior and limitations:

Invalid dimensions, nonfinite parameters, nonpositive T/P/density, invalid phases, missing data and invalid composition throw clear errors. Composition must sum to one within 1e-10; only roundoff-scale renormalization is performed. Named phases use `"liquid"` or `"vapor"`. Parameterized state additionally accepts `"stable"`.

Successful wrappers include `converged=true`. Failed density or temperature inversion throws `ConvergenceError`. Bubble failure returns `converged=false`, NaN result fields and a message. Continuation stops at the first failed point and returns its index and already converged rows. Nonphysical caloric/acoustic results return `converged=false`. Fixed-density pressure can legitimately return signed pressure; fugacity/entropy wrappers require Z>0.

The model is parameterized for any component count; the common boundary requires one or two. Mixture bubble solving is binary only. Finite scans can miss very narrow branches near criticality. The temperature search interval is 0.1 to 100000 K, not an empirical validity guarantee. Cryogenic Cp0 fits are source-specific calibrations, not general ideal-gas correlations. Derivative properties near branch disappearance may fail.

Data and verification:

Original source database rows, protocol inputs, all 20 public input rows and public expected values are retained. Expected results never enter the EOS algorithms. Paper table values preserve their supplied precision and questionable entries rather than silently correcting data.

The prior artifact compared entropy referenced at (P,T) with the supplied public entropy referenced at (V,T). Its claim that the public entropy was inconsistent was mistaken: Gross A.47 explicitly distinguishes these reference states. The repair selects the (V,T) convention for `Sres_J_mol_K` and retains both conventions under explicit names. `examples/public_comparison.jl` compares the matching entropy field.

Reasoning-based review checked the entropy derivative of dimensional Ares at fixed molar density, the sign and units of the R*ln(Z) conversion, both residual-property identities, and that no EOS or phase-selection calculation depends on the changed output field. The supplied tests now independently finite-difference Ares at fixed density to check entropy and check both reference-state identities.

The prior public report states that the required suite passed and lists only entropy comparison failures in the challenge suite. No tools, compilation or numerical tests were run during this repair, and no repaired evaluator result is claimed.

Run checks after extraction with `julia --project=. -e 'using Pkg; Pkg.test()'`. They cover entropy conventions, thermodynamic identities, pressure round trips, the source inverse-temperature example, invalid inputs, correlation calibration points, upper table endpoints, interpolation, linear solving and binary fugacity equality. Example programs run with `julia --project=. examples/pcsaft_demo.jl` and `julia --project=. examples/binary_N2CH4_demo.jl 100 110`.

Attribution: scientific source implementation by Daniel Cordier, 2013-2021; PC-SAFT theory by Joachim Gross and Gabriele Sadowski, Ind. Eng. Chem. Res. 40 (2001), 1244-1260, DOI 10.1021/ie0003887; Titan context by Cordier et al. (2021), supplied alkanofer manuscript. The source FOUL library identifies Philipp Emanuel Weidmann and GPL version 3; its implementation is not included in this project.

Final delivery: `submission.toml` identifies `src/TitanPCSAFT.jl`; `capabilities.toml` inventories callable, changed and unsupported capabilities. Repair self-checks were reasoning-based; executable checks are supplied for the runner.