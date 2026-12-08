TitanPCSAFT is a self-contained Julia migration of the supplied Daniel Cordier Titan PC-SAFT implementation. It uses Julia Base only for calculations. Julia's Test standard library is used by the included tests. No external thermodynamic package, executable, service, or result lookup is used.

Load with `using TitanPCSAFT` under `julia --project=.` or directly with `include("src/TitanPCSAFT.jl"); using .TitanPCSAFT`.

The common interoperability entry points are recorded in `submission.toml`:

    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

For example:

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    r = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")
    r.converged || error(r.message)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

The homogeneous and pressure routines support any number of components with explicit positive segment parameters and molar masses. The bubble routine requires two components, including pure endpoints. No compound recognition occurs in these parameterized routines.

Named source adapters take one NamedTuple:

    q = (species=["N2","CH4"], x=[0.2,0.8], phase="liquid",
         T_K=90.0, P_Pa=150000.0)
    r = pcsaft_PT(q)
    p = pcsaft_rhoT(merge(q, (rho_kg_m3=r.rho,)))
    t = pcsaft_Prho(merge(q, (rho_kg_m3=r.rho,)))
    expansion = alphaV(q)
    caloric = cpcv_ssound(q)
    solid = cp_solid((species=["HCN"], T_K=100.0))
    cp0 = cp0_idealgas_joback((species=["C2H6"], T_K=100.0))

Unused NamedTuple fields are ignored. Named adapters accept `"liquid"` and `"vapor"`; the common state interface also accepts `"stable"`. Native output names such as `rho`, `muskT_k`, `ln_phi_k`, `ares`, `a_res`, `hressRT`, `Cpsolid`, `Cp0_idealgas`, `Cp`, `Cv`, `ssound`, and `alpha_V` are retained. `capabilities.toml` provides deterministic discovery, argument units, output mappings, domains, and preservation/correction notes.

All external state units are K, Pa, mol/m3, kg/m3, J/mol and J/(mol K). Explicit molecular diameters are in angstrom and explicit molar masses in g/mol. Database `molmass` retains the source kg/mol unit. Internal molecular number density is molecules/angstrom^3. The implementation uses R=8.31446261815324 J/(mol K), NA=6.02214076e23 mol^-1 and 1 angstrom=1e-10 m. The corresponding Boltzmann constant is R/NA. These intentionally replace the source's R=8.3144621, NA=6.0221413e23 and kB=1.3806488e-23, which were slightly inconsistent with one another. One bar is 100000 Pa and one thermochemical calorie is 4.184 J.

The default named database contains exactly the two supplied rows, N2 and CH4, with kij=0.03. Other source routines have independent hard-coded data: standalone Cp0 and solid Cp functions do not require an EOS database row.

`dataset="cordier2021"` explicitly selects the supplied paper's N2/CH4/C2H6 parameters and three interactions. Its ethane m=1.6114, sigma=3.5245, epsilon/k=190.9926 differ from Gross's ethane fit; they are not silently interchanged. This extension permits the ternary example in the Fortran demo. `dataset="protocol"` selects the separate four-component public-test parameter list and only its three supplied pairs. Unknown species and missing pairs are errors; absent kij is never assumed to be zero.

`compound_file` and `interaction_file` may explicitly select user-maintained data files with the included column format. Files are read on each named call, so no reinitialization or global mutable cache is needed. Blank lines and comments are accepted; duplicate names and duplicate unordered pairs are rejected. The affine source interaction law is kij=a+b*1e-4*T. Association metadata is parsed and preserved, but association-flagged EOS inputs are rejected.

The EOS implements hard-sphere, chain and dispersion Helmholtz terms and the analytical compressibility expression from Gross and Sadowski Appendix A. Complex-step differentiation of the same Helmholtz expression gives composition and temperature derivatives without an external differentiation library. Composition derivatives hold total number density fixed and do not renormalize the perturbed composition. The implementation retains Titan's correction to A.35, namely the derivative of the explicit chain-composition weight, and uses the squared denominator in A.7 and inverse in C1.

The residual conventions are:

    Ares/(RT) = a
    Hres/(RT) = -T*(partial a/partial T at fixed density and composition) + Z - 1
    Sres_J_mol_K/R = Sres(v,T)/R = -T*a_T - a
    Sres_PT_J_mol_K/R = Sres(P,T)/R = -T*a_T - a + log(Z)
    Gres/(RT) = a + Z - 1 - log(Z)
    lnphi_i = mu_res_i/(kT) - log(Z)

`Sres_J_mol_K` uses the ideal gas at the same density,T, matching the supplied public entropy values. `Sres_PT_J_mol_K` separately provides the ideal-gas reference at the same P,T, following Gross A.47-A.48. Consequently `Hres - T*Sres_PT = Gres`, while `Hres - T*Sres = Ares + RT*(Z-1)`. Ares is evaluated at the same density,T. For the explicit common interfaces kij is held fixed during temperature differentiation. Named interfaces include the derivative of their explicitly specified affine kij(T).

The bounded repair changes only this entropy output convention and exposes the prior same-P,T result under its explicit name. The disclosed entropy discrepancies follow the R*log(Z) reference-state shift; the supplied Ares and Hres also imply the same-density entropy through `(Hres-Ares)/T - R*(Z-1)`. The Helmholtz model, derivatives, enthalpy, fugacity and phase solvers are unchanged. Tests now distinguish both entropy references and include an independent fixed-density finite difference of molar Ares.

Density solving finds pressure extrema, brackets the mechanically stable intervals, and bisects the pressure residual. Vapor selects the lowest-density positive-slope root and liquid selects the highest. If there is only one root both requests return it. Stable selects the minimum molar Gibbs energy among those homogeneous roots at the requested composition. This is not a global multicomponent tangent-plane stability or flash calculation. Returned `root_count` and `pressure_residual_Pa` expose the selection.

The density domain is 0<eta<pi/(3sqrt(2))-1e-8, following the paper's closest-packing limit. A finite extrema grid cannot guarantee detection of arbitrarily closely spaced extrema at a critical point or unusual parameters. Critical states and marginal roots may consequently fail. Bubble calculations require a density separation greater than 1e-5 relative, so the exact critical endpoint is intentionally excluded.

The bubble solver retains the source equations xi*phiLi=yi*phiVi, expressed as logarithmic residuals. It solves log(P) and logit(y1), with bounded Newton steps, backtracking and multiple starts; pure saturation estimates come from this same EOS, not a vapor-pressure correlation. Pure endpoints are reduced to pure saturation. A failed search reports `converged=false`, residual and iterations; it is not proof that no coexistence exists. Neither a global VLE envelope nor liquid-liquid equilibrium is guaranteed.

Invalid dimensions, NaN/Inf, negative fractions, nonpositive temperature/pressure/density, invalid phases, missing data, and unsupported correlations raise clear errors. Composition must sum to one within 1e-10; accepted roundoff is normalized. kij must be symmetric and zero-diagonal to 1e-12; accepted roundoff is symmetrized. Fixed-density pressure may be negative and still be a finite EOS evaluation. Native fugacity routines return `converged=false` when Z<=0; pressure-only native adapters additionally expose `fugacity_valid`. No routine calls STOP or exits the host process.

The inverse P,rho calculation brackets temperature within `T_bounds_K`, default (0.1,100000) K, and chooses the root nearest `T_guess_K`, default 273 K, in logarithmic temperature. Bounds are numerical search limits, not claimed empirical validity. It corrects the source's uninitialized-temperature interaction construction and wrongly scaled Newton derivative.

The native optional enthalpy calculation contained two independent inconsistencies: it differentiated molar R*T*a instead of reduced a, and followed a constant-pressure path instead of constant density. `hressRT` now follows A.46. `hressRT_legacy` separately reproduces the source finite-difference algorithm, including frozen central-temperature kij, using the migrated solver and modern constants. This preserves access to the original calculation without labeling it a thermodynamic enthalpy.

Native `cpcv_ssound` preserves its relative finite-difference step 1e-3 and source arithmetic average of component molar masses in Cp. That arithmetic average is compositionally incorrect for a mixture. The extra fields `Cp_corrected` and `ssound_corrected` use the mole-fraction-weighted mass. Native Cp and ssound remain source-compatible. Cv is unchanged by that correction. Negative or unstable caloric/acoustic results are exposed as failure rather than an invalid square root.

Every active source Cp0 correlation is retained exactly, including its unusual values: N2 is 16.8 J/(mol K), CH4 is the line through (90.729 K,43.5) and (100 K,44.0), C2H6 through (90.36 K,2.6) and (100 K,4.6), and C3H8 through (89.49 K,-8.467) and (200 K,20.542187). These are source sound-speed calibration choices, not universal ideal-gas heat capacities. Their source behavior extrapolates for positive T; the calibration intervals are not silently extended as validity claims. Source Joback group counts and signs for ethylphenol, octane, C4H10, benzene/C6H6, CH3CN and HCN are retained, including inconsistent aromatic/CN signs between branches. Commented-out methane oscillator and alternative methane/ethane Joback versions were inactive and remain unimplemented.

All 181 solid table points are preserved: C4H10 49, C6H6 39, CH3CN 44 and HCN 49. The table limits are inclusive and no solid-Cp extrapolation is allowed. The generic interpolation helper still supports linear endpoint-segment extrapolation. Its erroneous stop at the upper endpoint and division by duplicate abscissae are corrected. Source tabular discontinuities, decreases and values above a cited melting temperature are retained without smoothing or phase reinterpretation.

The explicit source inventory is:

- `mod_pcsaft`: database reading, species extraction, PT state, rhoT state, Prho inversion, internal PT/Prho Z-and-mu routines, pressure from rho or eta, residual molar Helmholtz energy, chemical potential, fugacity, optional enthalpy, expansion coefficient, Cp/Cv/sound, all ideal-gas and solid heat-capacity branches, universal constants and linear interpolation are callable.
- `association_terms`: unfinished, commented out in the functioning EOS and stopping before assigning results. Unsupported as in the supplied project.
- `binary_N2CH4_demo`: binary fugacity equality, two-variable solution, source continuation grid and bar-format output are retained through a point wrapper, a diagram wrapper and an example script. The original loop evaluates N_N2-1 points and excludes its upper endpoint; this is preserved.
- `resol_sys2x2`: callable Cramer's-rule helper.
- `pcsaft_demo`: N2/CH4 vapor and liquid examples and P,rho round-trip retained. The third source example needs absent C2H6 database rows; it is explicitly enabled only by the paper dataset.
- `utils_dc`: dp/si/pi, `display_compil_numpres`, `alloc_error`, `concapath`, and wf/i2s/r2s aliases are replaced by Julia Float64/Int, Base constants, exceptions, string/path operations and ordinary output. Fortran compiler flags and underflow control are not emulated.
- `foul_helpers`: `get_escape_sequence`, `split_string`, `lower_case`, `integer_to_string`, `real_to_string`, `real_to_string_scientific`, `real_to_string_scientific_short` have no compatibility layer.
- `foul_iif`: integer, real and string `iif` variants are replaced by Julia conditionals.
- `foul_timing`: `get_time`, `start_timer`, `stop_timer`, `reset_timer`, `get_timer_count`, and the 256-timer global state are omitted. In particular the source's reset-all-timers bug is not reproduced.
- `foul`: `write_formatted`, `start_section`, `end_section`, `set_formatting`, `clear_formatting`, global output-unit selection, ANSI styling and section widths are omitted. Demo output is ordinary Julia text.
- The Fortran Makefile and Docker/compiler workflow are replaced by Project.toml and Julia invocation; no compilation options are carried over.
- The referenced plotting notebook, Dockerfile, experimental-data directory and precomputed binary-result directory were not supplied. They are not reconstructed or claimed present.

The two papers were used to check equation definitions and distinguish the EOS from applications built around it. The supplied Cordier paper's barodiffusion, Soret/Haase factors, partial-molar transport derivatives, viscosity, Wilke-Chang diffusivity, ice EOS, geothermal structure, permeability/Rayleigh analysis, clathrate occupancy, molecular-dynamics simulations and vertical profile integration are not routines in the assigned code. Their full closure data and implementations were not supplied; no substitute transport or geological assumptions have been introduced. Selected tabulated reference values and context are archived in `data/paper_reference_values.toml`.

Gross's 78 pure-component parameter rows and 24 comparison rows are archived separately in `data/gross2001_table2.csv` and `data/gross2001_table4.csv`, with their reported ranges. They do not override the source N2 parameters, protocol masses or missing source interactions. Printed numerical anomalies such as the 1-hexene mass and reversed nitrogen-ethylene temperature range are retained. Bibliographic reference indices, figure graphics and the complete papers are not reproduced. Parameter regression, comparisons using other EOSs, and polymer distribution/phase-diagram workflows are not implemented. The nine Appendix B n-alkane coefficients are additionally exposed through the explicit `alkane_parameters` helper; polymer use is extrapolation, as in the paper.

The public 20-state inputs and rounded results are combined into `data/public_states.csv`. They are read only by tests, never by the EOS. `data/reference_scope.toml` records their capture provenance, unit conversions and the distinction between displayed Z-1 and Z. No unavailable screenshot or experimental file is claimed to be included.

Run examples using `julia --project=. examples/demo.jl` and `julia --project=. examples/binary_demo.jl 30`. Passing 3000 requests the original full binary grid; this is computationally expensive. The latter writes the two native-style files in the current directory, preserving pressure in bar. It writes partial results before reporting a convergence failure.

Run tests with `julia --project=. test/runtests.jl`. Tests cover all public reference states, pressure closure, both entropy conventions, Gibbs/enthalpy/entropy and weighted-fugacity identities, independent finite-difference pressure and entropy identities, component-order invariance, source data, solid endpoints, invalid inputs, inverse temperature, and binary fugacity equality.

This is a frozen tool-free repair. The disclosed prior report states that the required suite passed and lists 20 entropy comparison failures in the challenge suite. No compilation or test execution was available during this repair. Reasoning-based checks identified the entropy reference-state shift, derived both entropy identities from A.46-A.50, checked the output and failure schemas, and preserved the existing EOS and solver code. Numerical tests are supplied for the runner, not represented as already passed for this repaired project.

Discovery manifest: `submission.toml`. Entry file: `src/TitanPCSAFT.jl`. Capability inventory: `capabilities.toml`.