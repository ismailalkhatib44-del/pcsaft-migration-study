# TitanPCSAFT

Self-contained Julia migration of the supplied Daniel Cordier PC-SAFT module, its scientific correlations, data slice and demonstrations. Only the Julia standard library is used.

The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`. The source-capability manifest is `capabilities.toml`. Include the entry file directly or run with this project:

    julia --project=. examples/pcsaft_demo.jl
    julia --project=. test/runtests.jl
    julia --project=. test/bubble.jl

No compilation or runtime tests were performed during this frozen, tool-free repair. The supplied tests are for subsequent execution.

## Bounded repair and entropy references

The disclosed failures concern only residual entropy. Their differences agree, within the public values' rounding, with the ideal-gas reference conversion `R*log(Z)`. For example, the disclosed dense-methane difference is approximately `R*log(0.8376) = -1.47 J/(mol K)`.

Gross and Sadowski A.47 distinguishes residual entropy relative to an ideal gas at the same T and volume from the departure relative to an ideal gas at the same T and pressure. The public entropy values use the former reference. The prior artifact returned the latter under `Sres_J_mol_K`.

The repaired `Sres_J_mol_K` therefore returns the entropy relative to ideal gas at the same T and molar density. `Sres_rhoT_J_mol_K` is an explicit alias. The previous thermodynamically valid pressure-reference value remains available as `Sres_PT_J_mol_K`. Both values are computed from the same Helmholtz kernel for arbitrary parameters; no reference values enter the calculation.

The EOS, density and equilibrium solvers, Helmholtz energy, enthalpy, chemical potentials, fugacities and correlations retain their prior algorithms. Tests and documentation now distinguish the two entropy references.

## Calling the parameterized interfaces

    using TitanPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(90.0, 150000.0, [0.2,0.8],
                       m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, [0.2,0.8],
                          m, sigma, epsilon, kij)
    b = bubble_point(110.0, [0.2,0.8], m, sigma, epsilon, mass, kij)
    entropy_same_density = s.Sres_J_mol_K
    entropy_same_pressure = s.Sres_PT_J_mol_K

Inputs and outputs follow the supplied contract: K, Pa, mol/m3, g/mol for the explicitly named input molar masses, J/mol and J/(mol K); segment diameter is angstrom. Parameterized homogeneous calculations support any positive component parameters and any component count, with a finite symmetric zero-diagonal interaction matrix. Bubble calculations require two components. Input arrays are copied; functions do not identify reference cases or use expected-result tables.

`phase="stable"` chooses the lowest homogeneous Gibbs-energy density root at the prescribed composition. `"liquid"` and `"vapor"` select the largest and smallest mechanically stable density roots. When only one root exists both labels return that root; a label does not establish coexistence or global mixture stability. This is a homogeneous EOS, not a stability-analysis/flash package.

## Source-name wrappers

Every callable entry in `capabilities.toml` accepts exactly one NamedTuple. Unused fields are ignored. Native output spellings are retained along with descriptive contract fields.

    q = (species=["N2","CH4"], x=[0.2,0.8],
         phase="liquid", T_K=90.0, P_Pa=150000.0)
    s = pcsaft_PT(q)
    expansion = alphaV(q)
    caloric = cpcv_ssound(q)
    r = pcsaft_rhoT(merge(q,(rho_kg_m3=s.rho,)))
    inverse = pcsaft_Prho(merge(q,(rho_kg_m3=s.rho,)))
    solid = cp_solid((species=["HCN"],T_K=100.0))
    cp0 = cp0_idealgas_joback((species=["ethylphenol"],T_K=300.0))

The default source database contains only N2 and CH4 and their supplied interaction. Missing names or interactions raise an error; zero interactions are never assumed for a missing named pair.

The paper supplies an additional, different ethane parameterization. It is available only through explicit `dataset="titan2021"`:

    ternary = pcsaft_PT((dataset="titan2021",
        species=["N2","CH4","C2H6"],x=[0.2,0.2,0.6],
        phase="liquid",T_K=90.0,P_Pa=150000.0))

The optional supplement uses ethane m=1.6114, sigma=3.5245 angstrom, epsilon/k=190.9926 K, mass=30.0690 g/mol, N2/ethane kij=0.07 and methane/ethane kij=0. The default N2 and CH4 rows remain the source rows. This supplement is not automatically applied to the incomplete original ternary example.

`paper_parameters((species=["ethane","nitrogen"],))` returns the separate Gross 2001 Table 2 records and fit ranges. Gross's nitrogen and ethane rows differ from the Titan parameters. These records do not replace the source database. `alkane_parameters((molar_mass_g_mol=[100.0,10000.0],))` exposes Appendix B's n-alkane/polyethylene correlation; it is never implicitly applied to an unknown compound.

## Equations, numerical behavior and corrections

The hard-chain and dispersion terms use Gross and Sadowski 2001 Appendix A and the supplied source's 42 universal constants. The squared denominator in the contact function and the reciprocal C1 follow the source's existing corrections to printed equations. The source's extra explicit `-(m_k-1)log(g_kk)` composition derivative is retained automatically by differentiating the complete hard-chain free energy.

An analytic pressure expression is used. First temperature and unconstrained composition derivatives use complex-step differentiation of the analytic free-energy kernel. Composition differentiation holds molecular number density fixed; it neither renormalizes perturbed fractions nor incorrectly holds mass density fixed. This reproduces A.33 and the source chemical-potential intent without duplicated derivative code.

External pressure is `R*T*rho_mol*Z`, with contract R=8.31446261815324 J/(mol K). The exact SI Avogadro constant 6.02214076e23 mol^-1 converts to molecular number density; one angstrom cubed is 1e-30 m3. The source used kB=1.3806488e-23, Navo=6.0221413e23 and Rgas=8.3144621 inconsistently across pressure and energy. Unifying these constants is an intentional documented scientific change.

With `a` the reduced residual Helmholtz energy and `aT` its derivative at fixed molar density and composition:

    Ares = R*T*a
    Hres = R*T*(-T*aT + Z - 1)
    Sres_J_mol_K = R*(-T*aT - a)
    Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)
    Gres_PT = Ares + R*T*(Z - 1 - log(Z))

Consequently:

    Hres - T*Sres_J_mol_K = Ares + R*T*(Z - 1)
    Hres - T*Sres_PT_J_mol_K = Gres_PT
    sum(x .* lnphi) = Gres_PT/(R*T)

The pressure-reference entropy conversion follows A.47--A.48. `Sres_J_mol_K` matches the supplied public table's density-reference convention. `Z` includes the ideal contribution; the supplied EgiChem field is Z-1.

The optional source enthalpy differentiated dimensional Ares while changing density at fixed P, then treated that derivative as a derivative of reduced free energy. This was independently identified as inconsistent with A.46. `pcsaft_PT.hressRT` is corrected. `source_enthalpy(q)` explicitly reproduces the original expression, including frozen kij and the relative 1e-4 finite difference; do not interpret that legacy value as thermodynamic Hres/RT.

The Prho source built kij before T was defined and scaled its normalized pressure Jacobian by T instead of P. The Julia inversion brackets temperature, updates kij at each T, and chooses the root nearest the optional `T_guess_K` in logarithmic temperature. Its default is the source's 273 K starting value; search bounds are 0.1--1e6 K. Those numerical search bounds are not asserted physical validity ranges.

`cpcv_ssound` retains dimensional Ares second differences and pressure differences with source relative step 1e-3. Its mass average is corrected to the mole-weighted mixture mass; `legacy_molar_average=true` restores the arithmetic source average. The ideal heat-capacity models and even unusual/negative empirical values remain unchanged. Negative Cv or invalid sound square is reported as unsuccessful, not clipped.

All active ideal-Cp names are retained: N2, CH4, C2H6, C3H8, ethylphenol, octane, C4H10, benzene/C6H6, CH3CN and HCN. The N2 constant 16.8 J/(mol K), methane/ethane/propane fitted lines, and Joback coefficient signs are preserved. These are source-specific calibrations, not a general ideal-gas database. In particular, the ethane/propane lines can give implausible values outside their calibration context. No unprovided validity window is invented; positive T is the computational domain. Commented alternate methane/ethane models remain inactive.

All four solid-Cp tables and their anomalies are preserved as supplied numeric values, including acetonitrile's 220 K drop and HCN's transition region. The source's final-knot interpolation STOP is corrected. Solid tables reject extrapolation; generic `intext_linear` allows and flags extrapolation, returning slope and zero curvature. Table extents cross stated melting temperatures in places; the supplied values are retained without relabeling them as a validated solid phase.

Density solving samples a logarithmic/linear packing grid, locates pressure turning points, brackets roots and retains positive-slope solutions below closest packing. Root enumeration is finite-resolution: extremely narrow roots near criticality or pathological artificial parameterizations may be missed. Failures return `converged=false`; critical-point certification is not offered.

Binary equilibrium solves equality of both component fugacities in logarithmic pressure and logistic vapor composition, with damping, bounded iterations and several initial guesses. Pure-component coexistence supplies starting estimates when available. It rejects the trivial equal-composition/equal-density solution and demands distinct phase densities. Exact critical coalescence is therefore outside its successful domain. Endpoint liquid compositions use pure saturation.

Invalid dimensions, nonfinite/nonpositive state inputs, negative composition, unsupported names and missing interactions raise `ArgumentError`. Mole fractions must sum to one within 1e-8 and are normalized only within that roundoff tolerance. The source sometimes merely warned on nonnormalized fractions; the public interface is intentionally stricter. Fixed-density pressure calculations can return negative pressure as an EOS result. Full fugacity/caloric states require positive Z. No routine terminates the Julia process with a Fortran-style STOP.

## Complete source-capability inventory

The scientific module's public capabilities are migrated: database reading, direct species-property extraction, pressure from rho/T, states from rho/T, P/T and P/rho, expansion coefficient, solid Cp, ideal Cp, Cp/Cv and sound speed. Its private functional capabilities are also callable through wrappers: pressure from eta, both Z-and-mu solvers, universal constants and linear interpolation.

Association terms are the sole unfinished scientific source routine: calls were commented out and its partial implementation ends in STOP without outputs. The Julia stub reports unsupported; association-marked named components are rejected. No association, dipolar or quadrupolar extension has been invented.

Both programs are represented. `pcsaft_demo` implements the two available binary examples; its ternary/inverse example requires the explicit paper supplement. `binary_N2CH4_demo` implements the binary diagram and optional native two-file output. It preserves the original 2999-row loop from a 3000-point grid. `resol_sys2x2` retains Cramer's rule and singular-matrix rejection. Program-specific colors, timestamps and verbose first-call listings are ancillary output differences; no scientific result depends on them.

Ancillary FOUL routines are available through `utility((operation="native_name",...))`: get_escape_sequence, split_string, lower_case, integer_to_string, all three real-string variants, all iif variants, get_time, start/stop/reset_timer, get_timer_count, write_formatted, start/end_section, set/clear_formatting. Timer IDs still range from 1 to 256. Timers now measure monotonic elapsed time; resetting one timer fixes the source bug resetting all timers. Section whitespace, string padding and numeric formatting follow Julia rather than compiler-specific fixed-width Fortran behavior.

The utils_dc capabilities concapath, alloc_error and display_compil_numpres are similarly exposed. Float64 replaces selected_real_kind(dp); Int replaces the Fortran integer-kind declaration. Julia runtime diagnostics replace compiler-option output. Exceptions replace allocation-status STOP. Native Julia IO replaces Fortran output_unit, and per-call parameters replace saved mutable scientific arrays and first-call initialization. The scientific routines do not retain composition-dependent global caches.

`Project.toml` and example scripts replace the supplied Makefile. No Fortran compiler, Docker image, external package, subprocess or scientific lookup service is required.

The original README mentions an experimental-data directory, plotting notebook, figure files, Dockerfile and result examples that were not included in the packet. They cannot be reconstructed as supplied artifacts. The migration generates ASCII diagram data, but does not fabricate laboratory comparison curves or plots.

## Papers and data scope

Both supplied papers were reviewed as scientific context. Gross 2001 supplies the EOS, caloric conventions, universal constants and separate 78-component parameter table. Its n-alkane correlation is exposed explicitly. The retained PC-SAFT binary-fit table is informational; comparison-model SAFT/PR fits are not substituted into this EOS. The paper's regression optimization, other EOS comparisons, graphical digitization and polymer distribution fits were not routines in the supplied code and are not recreated.

Cordier 2021 uses PC-SAFT inside much larger diffusion, crust, transport, clathrate and MD models. No corresponding implementations were supplied. Reproducing those models would need additional ice EOS, viscosity/conductivity correlations, ideal thermal-diffusion coefficients, Langmuir/Kihara parameters and simulation data. Their reported scalar results and explicit Titan parameters are retained in `data/paper_context.toml`, with scope. This project does not claim to generate the paper's depth profiles or MD trajectories.

The two original database slices, four Cp tables, protocol component/binary tables, all twenty public cases and their expected outputs are retained under `data/`. `gross2001_parameters.tsv` stores physical parameters and fitted temperature spans; `gross2001_interactions.csv` stores PC-SAFT fits with scopes. Scalar paper examples are not universal correlations. Expected results are accessed only by the test script.

Attribution: source scientific implementation by Daniel Cordier, 2013--2021; underlying PC-SAFT by Joachim Gross and Gabriele Sadowski, DOI 10.1021/ie0003887. The source requests citation to Cordier et al. 2021 or Cordier et al. 2017, DOI 10.1038/s41550-017-0102. FOUL's supplied notice identifies Philipp Emanuel Weidmann and GPLv3; the Julia ancillary implementation is an independent rewrite of its documented behavior. No unprovided blanket source-license claim is made.

## Frozen self-review

Reasoning checks retained from the prior submission: angstrom/SI and mass/molar-density conversions; Table 1 orientation; the monomer Carnahan-Starling limit; analytic Z as density derivative of Helmholtz energy; unconstrained composition differentiation and the missing printed chain term; positive-slope density branch selection; endpoint interpolation; preservation of active Cp signs and samples; corrected inverse-T Jacobian and interaction updates; composition-weighted caloric mass; binary fugacity residuals and rejection of trivial solutions; package-relative data paths; NamedTuple/native-field discovery; no use of reference results in calculation.

Repair-specific reasoning checks: the disclosed entropy discrepancy follows `R*log(Z)`; differentiating dimensional residual Helmholtz energy at fixed density gives `R*(-a-T*aT)`; A.47 recovers the retained pressure-reference departure; Gibbs and fugacity identities use that pressure-reference entropy; both references approach zero in the dilute limit.

The manifest is `submission.toml` and the entry file is `src/TitanPCSAFT.jl`. `test/runtests.jl` contains public-reference, both entropy-reference identities, an independent fixed-density entropy derivative, conversion, invalid-input, supplemental-data and interpolation checks; `test/bubble.jl` adds a slower equilibrium check. These checks were reviewed by reasoning and have not been executed during this repair.