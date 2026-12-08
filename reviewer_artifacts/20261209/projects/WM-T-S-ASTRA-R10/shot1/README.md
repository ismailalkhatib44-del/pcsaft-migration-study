# TitanPCSAFT

A self-contained Julia migration of the supplied Daniel Cordier PC-SAFT code. Only Julia Base and the Test standard library are used. No thermodynamic package, network call, foreign code, or case-specific answer lookup is used.

Load with `using TitanPCSAFT` under `julia --project=.` or `include("src/TitanPCSAFT.jl"); using .TitanPCSAFT`. The interoperability manifest is `submission.toml`; the entry module is `src/TitanPCSAFT.jl`. Additional one-NamedTuple wrappers are catalogued in `capabilities.toml`.

For example:

    r = evaluate_state(90.0, 150000.0, [0.2,0.8],
        [1.2414,1.0], [3.2992,3.7039], [89.223,150.030],
        [28.0134,16.0425], [0.0 0.03; 0.03 0.0], "liquid")
    @show r.converged r.rho_kg_m3 r.lnphi

The parameterized interfaces support any positive finite segment counts, diameters, energies and molecular masses, normalized nonnegative compositions, and finite symmetric zero-diagonal interaction matrices. The state/pressure core also supports more than two components. The bubble interface is binary. There is no default interaction value for named species absent from the selected pair database.

External units are K, Pa, mol/m³, kg/m³, J/mol and J/(mol K); segment diameters are Å and epsilon/k is K. `evaluate_pressure` takes molar density, whereas the source wrapper `pcsaft_rhoT` takes mass density.

    p = evaluate_pressure(90.0, r.rho_mol_m3, [0.2,0.8],
        [1.2414,1.0], [3.2992,3.7039], [89.223,150.030],
        [0.0 0.03; 0.03 0.0])
    b = bubble_point(110.0, [0.2,0.8],
        [1.2414,1.0], [3.2992,3.7039], [89.223,150.030],
        [28.0134,16.0425], [0.0 0.03; 0.03 0.0])

Named source interfaces accept exactly one NamedTuple and ignore unrelated fields:

    q = (species=["N2","CH4"], x=[0.2,0.8],
         phase="liquid", T_K=90.0, P_Pa=150000.0)
    s = pcsaft_PT(q)
    a = alphaV(q)
    heat = cpcv_ssound(q)
    back = pcsaft_Prho(merge(q,(rho_kg_m3=s.rho,)))

Always inspect `converged`. Invalid dimensions, compositions, names, temperatures, pressures and packing fractions throw `ArgumentError`. Missing required NamedTuple fields produce Julia's missing-property error. Iteration failures return `converged=false`, NaN outputs and a diagnostic. A fixed-density pressure evaluation can legitimately return negative pressure or a mechanically unstable state: it evaluates the homogeneous isotherm. Fugacity evaluation requires positive Z. No process is stopped by a library routine.

`"vapor"` chooses the least dense mechanical root, `"liquid"` the most dense; when there is one root both select it. `"stable"` minimizes residual molar Gibbs energy among mechanically stable homogeneous roots at the supplied composition. It is not a global multicomponent tangent-plane stability calculation or a flash. Metastable requested branches are allowed. Critical coalescence and branches narrower than the stationary-point search resolution can fail. The search is bounded by the close-packing value pi/(3sqrt(2)), reduced by 1e-9.

Bubble calculations solve both logarithmic fugacity equalities with damped Newton steps in log pressure and logit vapor fraction. They verify phase-density separation, preventing acceptance of the ubiquitous single-phase y=x solution. Pure endpoints use a pure saturation calculation. Numerical seeds use the EOS itself and a parameter-derived pressure scale, not an additional vapor-pressure correlation. No convergence is promised for every possible arbitrary parameter set. A near-critical solution with density ratio below 1.0001 is deliberately reported as unresolved.

## Bounded repair: entropy reference state

The disclosed failures concern only `Sres_J_mol_K`. Their differences track the ideal-gas reference conversion `R*log(Z)` in Gross and Sadowski A.47. The previous common output was residual entropy at the same T and P; the public references use the same T and density. The common `evaluate_state.Sres_J_mol_K` now returns `-R*(T*a_T+a)`, which also equals `-(d Ares/dT)_rho`.

Both conventions are explicit in every successful state result:

- `Sres_Trho_J_mol_K`: ideal gas at the same temperature, density and composition.
- `Sres_TP_J_mol_K`: ideal gas at the same temperature, pressure and composition, equal to the first plus `R*log(Z)`.

The named source wrappers retain their previous `Sres_J_mol_K` meaning, equal to `Sres_TP_J_mol_K`. The EOS, derivatives, root solvers, enthalpy and fugacity calculations are unchanged. Tests now distinguish the two entropy identities and check the common entropy against the fixed-density derivative of dimensional Helmholtz energy. No case-dependent adjustment is used.

## Equations and constants

The common interfaces use R=8.31446261815324 J/(mol K), NA=6.02214076e23 mol⁻¹ and kB=R/NA. Å³=1e-30 m³. Source-name EOS wrappers retain R=8.3144621, NA=6.0221413e23 and kB=1.3806488e-23. Thus their pressure gas constant is kB*NA, slightly different from the source caloric R. This difference is intentional compatibility, not hidden rounding.

The kernel implements Gross and Sadowski (2001) A.3–A.31 and the source hard-chain corrections. Composition derivatives use complex-step differentiation of the same reduced Helmholtz expression at fixed molecular density; unconstrained mole fractions are not renormalized inside derivatives. Temperature derivatives also use complex steps. No finite-difference step subtraction occurs in the common Hres and Sres.

The conventions are:

- Ares = RT*a, relative to ideal gas at the same T and density.
- Hres = RT*(-T*a_T + Z - 1), with a_T at fixed density and composition.
- Sres(T,rho) = R*(-T*a_T - a), the common interface's required entropy output.
- Sres(T,P) = Sres(T,rho) + R*log(Z), also returned explicitly.
- mu_res/(kT) = a + Z - 1 + a_xi - sum(xj*a_xj).
- lnphi_i = mu_res/(kT) - log(Z).

Consequently, Hres - T*Sres(T,rho) = Ares + RT*(Z-1), while Hres - T*Sres(T,P) = Ares + RT*(Z-1-log(Z)) is residual Gibbs energy.

The hard-sphere contact expression uses the squared denominator from A.7, as the Fortran does, rather than the typographical error in equation 8. C1 is the reciprocal compressibility expression, C2 has its negative sign, and the hard-chain composition derivative includes -(mi-1)*log(gii), already identified in the source as missing from printed A.35. These are preserved source corrections.

## Source capability inventory and decisions

All scientific routines in `mod_pcsaft.f08` have entries in the manifest: database reading/extraction; pressure from mass density and packing fraction; PT and P-rho inversions; residual Helmholtz energy, chemical potentials and fugacities; source optional enthalpy; volumetric expansion; Cp/Cv/sound speed; ideal-Cp correlations; solid-Cp tables; universal constants; linear interpolation; and unfinished association. The binary driver and its 2x2 solver are migrated. The example driver is recreated. The manifest separately inventories every routine in `utils_dc` and all FOUL helper, conditional, timer and output routines.

Scientific compatibility and corrections:

1. PT Newton iteration is replaced by stationary-point partitioning and bisection, with pressure residual checks and mechanical-root selection. The EOS is preserved.
2. P-rho inversion fixes two independent source errors: interaction parameters computed from uninitialized output temperature, and an incorrectly scaled Newton derivative. Interactions update with candidate T. Default temperature search is 0.001–100000 K, configurable by `T_bounds_K`; this is a numerical search interval, not a validated empirical range.
3. The native `pcsaft_PT.hressRT` deliberately preserves the source's erroneous constant-pressure derivative of dimensional A with frozen kij. Do not interpret this field as thermodynamic residual enthalpy. `hressRT_corrected` and `Hres_J_mol` implement fixed-density A.46, including the temperature dependence of any supplied kij. The common interface exposes only the correct enthalpy definition.
4. `cpcv_ssound` preserves the source centered differences (relative step 1e-3), source ideal-Cp fits and default unweighted arithmetic mean molecular mass in Cp. The latter is physically incorrect for unequal mixtures; explicitly select `molar_mass_rule="mole_fraction"` for the correction. Source arithmetic behavior remains the default to preserve observable scientific behavior.
5. Solid interpolation accepts the upper endpoint, correcting a source equality test that stopped there. Duplicate abscissae are rejected.
6. Database association columns and references are actually parsed. The original format stopped after epsilon and read the remaining association columns as reference text. `extract_species_prop` retains x=-99 when composition is unspecified but returns actual association metadata rather than -99 placeholders.
7. Input checks now require finite nonnegative fractions summing to one within 1e-10; only discrepancies within that tolerance are normalized. The source often merely printed a warning and accepted sums below one. Public composition derivatives still use unconstrained internal coordinates as required by A.33.
8. No cached first-call species-count allocations or process-global output state remain.

Association is explicitly unfinished in both source and original documentation. It is unsupported, and nonzero association flags are rejected. No polar, electrolyte, water-association, solid equilibrium or general flash term has been invented.

The supplied source database has only N2 and CH4, with kij=0.03. These exact two files are retained. `dataset="source"` is the default. `database_dir` allows edited copies in the same documented format, retaining kij=a+b*1e-4*T. Missing interactions fail even if a listed component has zero fraction.

Two opt-in datasets preserve separately supplied material without silently extending the original slice:

- `dataset="cordier2021"` adds C2H6 with M=0.0300690 kg/mol, m=1.6114, sigma=3.5245 Å, epsilon/k=190.9926 K, k(N2,C2H6)=0.07, k(CH4,C2H6)=0. This is Table 1 and prose on article page 4.
- `dataset="protocol"` adds the supplied propane and n-hexane rows and exactly the two stated zero-kij predictive pairs. It does not add every missing cross interaction.

Ideal-Cp and solid-Cp correlations do not require EOS database entries. All active source branches are retained. N2 is the empirical 16.8 J/(mol K), not 7R/2. CH4 linearly joins (90.729 K,43.5) and (100 K,44.0); C2H6 joins (90.36 K,2.6) and (100 K,4.6); C3H8 joins (89.49 K,-8.467) and (200 K,20.542187). The executable source's 89.49 K is retained despite a nearby comment saying 85.48 K. The remaining branches are the exact supplied Joback group coefficients, including their signs. `benzene` and `C6H6` are aliases only in that correlation. No `propane` to `C3H8` alias is silently applied.

These calibrations are not validated general ideal-gas heat capacities. The source permits extrapolation and can produce negative values; that behavior is preserved. Its commented-out Setzmann–Wagner CH4 oscillator expression and alternative CH4/C2H6 Joback branches were inactive and are not activated here. Source cp_solid tables contain 49,39,44,49 points respectively, all retained in `src/correlations.jl`. Annotated melting temperatures are 279.1 K for benzene, 229.3 K for acetonitrile and 260 K for HCN; their source tables include some higher-temperature points. The table bounds are preserved without claiming a phase-validity range.

The complete supplied papers were reviewed as context. Gross Table 2 and Table 4 parameter columns are retained as reference CSVs, with documented units and scope; they are not silently imported into the Titan dataset. Appendix B is available separately through `paper_alkane_parameters`. Paper fitting, polymer LLE and SAFT/PR comparisons were not Fortran capabilities. Likewise the Cordier article's alkanofer ODEs, Ghorayeb–Firoozabadi transport, Haase Soret model, ice/crust model, clathrate model, viscosity/conductivity and molecular dynamics are not present in this source bundle. They are explicitly unsupported rather than represented by guessed correlations.

Non-scientific omissions are ANSI styles, FOUL fixed-width number strings, section formatting, concurrent timers, compiler/underflow reporting, allocation STOP messages and call-path string helpers. Julia built-ins and exceptions replace the parts needed by the scientific code. The old gfortran Makefile is replaced by Project.toml. The Dockerfile, plotting notebook, figures and experimental/result directories mentioned by the original README were not supplied; no replacements or experimental observations are fabricated.

## Examples and self-review

Run `julia --project=. examples/pcsaft_demo.jl`. The binary diagram driver is `julia --project=. examples/binary_demo.jl`; it writes x or y and pressure in bar using the original filenames. A full 2999-point curve can be expensive because phase roots are recomputed robustly. The callable driver returns partial results and the failed composition when convergence is lost.

Run `julia --project=. test/runtests.jl` for the supplied checks. Public reference fixtures are retained separately under `data/`; neither the EOS nor its solvers read them.

Original reasoning-based review covered moment units, the two density conversions, all universal coefficients, reciprocal C1 and signed C2, the chain composition derivative, pure-component chemical-potential identity, fixed-density temperature derivatives, native enthalpy compatibility, default Cp mass averaging, all solid table lengths/endpoints, matrix shapes, pair symmetry, missing-data handling, distinct-phase bubble acceptance, and project include order.

For this bounded repair, the supplied public report was the only new evaluator information. Algebraic review identified the entropy reference conversion in A.47, checked its sign against the disclosed deviations, and checked both residual energy identities. Tests were updated but not executed; no tools, compilation or new test feedback were available. The manifest remains `submission.toml`, and the entry file remains `src/TitanPCSAFT.jl`.

Attribution: scientific Fortran source by Daniel Cordier; please cite Cordier et al. (2021), *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers*, or Cordier et al. (2017), DOI 10.1038/s41550-017-0102, as requested in the supplied README. Theory: Gross and Sadowski (2001), DOI 10.1021/ie0003887. FOUL was credited to Philipp Emanuel Weidmann, GPLv3; it is inventoried but not copied or translated into this project.