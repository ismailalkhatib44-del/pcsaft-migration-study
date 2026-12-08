# TitanPCSAFT

A self-contained Julia migration of the supplied Daniel Cordier Titan implementation. Only Julia standard libraries are used.

The interoperability manifest is `submission.toml`; the entry file is `src/TitanPCSAFT.jl`. Source capabilities and units are enumerated in `capabilities.toml`. All source-capability wrappers accept one `NamedTuple`. The three common-contract functions retain their required positional signatures.

Run `julia --project=. examples/demo.jl`. Run the supplied, unexecuted checks with `julia --project=. -e 'using Pkg; Pkg.test()'`.

## Bounded repair

The disclosed failures identify an entropy reference-state mismatch. Their differences are consistent with the universal conversion `Sres(T,P) - Sres(T,v) = R*log(Z)` in Gross–Sadowski A.47. The supplied public entropy values use the same-temperature, same-volume ideal-gas reference. The previous artifact returned the same-temperature, same-pressure entropy in that field.

`Sres_J_mol_K` now returns the same-T,v residual entropy. The previous same-T,P quantity remains available as `Sres_PT_J_mol_K`. The EOS, density solver, temperature derivative, enthalpy, fugacity, Gibbs energy, bubble algorithm and source correlations are unchanged. No state-specific correction, fitted offset or reference-table lookup is used.

## Common interfaces

    using TitanPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(90.0, 150000.0, [0.2,0.8],
                       m, sigma, epsilon, mass, kij, "liquid")
    if s.converged
        p = evaluate_pressure(90.0, s.rho_mol_m3, [0.2,0.8],
                              m, sigma, epsilon, kij)
    end
    b = bubble_point(110.0, [0.2,0.8], m, sigma, epsilon, mass, kij)

External units are K, Pa, mol/m3, kg/m3, J/mol and J/(mol K), except explicitly named `sigma_A` in angstrom and the contract's molar-mass input in g/mol. Density conversion uses the source Avogadro value 6.0221413e23 mol^-1. R is the required 8.31446261815324 J/(mol K), and kB is R/Navo. This tiny constant change also applies to named-source interfaces.

`phase="vapor"` selects the lowest-density mechanically stable homogeneous root; `"liquid"` selects the highest. Either may be metastable. `"stable"` selects the smallest homogeneous molar Gibbs energy at the specified composition. It is not a mixture stability analysis or multiphase flash. A single available root serves both branch labels.

Invalid dimensions, nonfinite values, nonpositive temperature/pressure/density, negative fractions, absent species/pairs, asymmetric kij and nonzero diagonal raise clear errors. Fractions must sum to one within 1e-8 and are normalized only for that roundoff allowance. There is no implicit missing-pair zero assumption. Finite symmetric kij is accepted without an invented fitting range. Packing fraction must be strictly between zero and pi/(3sqrt(2)).

Unsuccessful iterative calculations return `converged=false`, a `status`, and NaN outputs or partial diagram arrays. Always inspect convergence. Negative fixed-density EOS pressure is a valid mathematical pressure evaluation; real fugacity requires Z>0.

Density solving samples packing fraction, refines detected stationary points and bisects pressure brackets. Extremely close critical roots can exceed this finite search resolution. Bubble calculations use bounded log-pressure/logit-composition Newton iteration, central differences, line search and multiple starting values, accepting only distinct density branches. The binary pressure search allows exp(-20) through exp(30) Pa; compositions approach endpoints through logits ±35. Exact pure endpoints use EOS saturation search over 1e-9 Pa through min(1e13 Pa, the EOS density-pressure scale). A missed solution is reported as failure, not absence of physical coexistence. No empirical vapor-pressure or Wilson correlation is introduced.

## Source interfaces

    q = (species=["N2","CH4"], x=[0.2,0.8], phase="liquid",
         T_K=90.0, P_Pa=150000.0)
    s = pcsaft_PT(q)
    rt = pcsaft_rhoT(merge(q,(rho_kg_m3=s.rho,)))
    inverse = pcsaft_Prho(merge(q,(rho_kg_m3=s.rho,)))
    expansion = alphaV(q)
    capacities = cpcv_ssound(q)
    solid = cp_solid((species=["HCN"],T_K=100.0))
    ideal = cp0_idealgas_joback((species=["C2H6"],T_K=95.0))

Unused fields are ignored. `pcsaft_Prho` ignores input `T_K`, solving for T instead. Its temperature range is 0.1--100000 K and it selects the root nearest the source initial guess, 273 K. `P_pcsaft_eta` uses an additional dimensionless `eta`.

Source-native outputs retain `rho`, `P`, `Psaft`, `T`, `muskT_k`, `ln_phi_k`, `ares`, `a_res`, `hressRT`, `Cp`, `Cv`, `ssound`, `alpha_V`, `Cpsolid` and `Cp0_idealgas` as applicable. Native rho is kg/m3. `ares` and `a_res` are dimensional J/mol, distinct from `a_reduced`.

The default database contains exactly the assigned N2 and CH4 rows and their 0.03 pair interaction. It does not contain C2H6, even though the source demo and papers discuss it. Explicit parameter interfaces handle ternary and larger nonassociating systems. No paper or protocol parameter is silently added to the default database. The protocol's propane/n-hexane rows and zero pair conventions are preserved separately under `data/protocol`.

An optional `database_dir` field points to files having the retained database filenames. The parser reads association metadata, accepts blank/comment lines, detects duplicate names and unordered interaction pairs, and uses kij(T)=a+b*1e-4*T. Association flag must remain zero for an implemented nonassociating EOS interpretation; adding an associative row does not enable association physics. Reloading is stateless; `re_initialize` is unnecessary.

## Scientific definitions and source corrections

The hard-chain and dispersion equations, universal constants, soft diameter, geometric energy mixing and arithmetic diameter mixing preserve the active source model. Unrestricted composition derivatives are evaluated at fixed molecular number density, then combined using A.33. A local forward derivative implementation replaces handwritten composition and temperature derivatives. It automatically retains the source's extra `-(m_k-1)log(g_kk)` composition term, which follows by differentiating A.4 but is missing from printed A.35.

For reduced residual Helmholtz energy a, with a_T evaluated at fixed molecular density and composition:

    Ares = R*T*a
    Hres/(R*T) = -T*a_T + Z - 1
    Sres_J_mol_K/R = -a - T*a_T
    Sres_PT_J_mol_K/R = -a - T*a_T + log(Z)
    Gres/(R*T) = a + Z - 1 - log(Z)
    lnphi_k = mu_res_k/(kB*T) - log(Z)

`Sres_J_mol_K` is residual relative to ideal gas at the same T,v, matching the supplied public entropy convention. `Sres_PT_J_mol_K` is residual relative to ideal gas at the same T,P, as in A.47--A.50. Consequently:

    Hres - T*Sres_PT = Gres
    Hres - T*Sres = Ares + R*T*(Z-1)
    Sres_PT - Sres = R*log(Z)

These identities use different ideal-gas reference states; neither entropy is an absolute entropy. Temperature-dependent named-database kij is differentiated consistently in corrected thermodynamic fields.

The native optional source `hressRT` is scientifically different: the Fortran routine differences dimensional Ares along constant-P states, divides by R*T, and holds kij fixed. `pcsaft_PT` preserves that quantity in `hressRT` for compatibility and additionally exposes `hressRT_corrected`. The common interface's `Hres_J_mol` always uses the correct fixed-density derivative of reduced a.

Other independent corrections or intentional changes retained from the prior artifact:

- Temperature inversion previously built kij from an undefined output T and used a pressure residual derivative with an incorrect T scaling. Both defects are corrected.
- Linear interpolation previously stopped at its final endpoint. Both endpoints now work; duplicate abscissae are rejected.
- The database reader previously skipped association columns and included them in its reference text. All metadata is now parsed.
- Source composition checks were inconsistent and sometimes only warned. Public wrappers now enforce a normalized nonnegative composition. Internal differentiation remains unrestricted.
- EOS states are bounded by physical closest packing; bounded solvers replace unsafe Newton updates and STOP.
- Saved allocations and initialization printing are replaced by per-call data, preventing failures when subsequent calls change species count.
- `cpcv_ssound` retains the source arithmetic mean mass in Cp-Cv by default. `corrected_mass=true` explicitly changes it to the mole-weighted mixture mass. Its source finite-difference step remains 1e-3.
- Supporting timers use monotonic wall time; resetting a timer affects only that timer, correcting FOUL's whole-array reset.
- Formatting utilities preserve purpose and style vocabulary, not exact Fortran padding/buffer behavior. Printing is explicit through `write=true`.

All four solid tables are retained without smoothing, new fits or phase cuts: C4H10 12.73--268.14 K; C6H6 13--280 K; CH3CN 20--235 K; HCN 79.79--266.57 K. Their source cal/(mol K) data are multiplied by 4.184. Ranges above stated melting temperatures and the acetonitrile 220/225 K values are preserved as supplied.

`cp0_idealgas_joback` preserves the active source's empirical choices: N2=16.8; methane line through (90.729 K,43.5) and (100 K,44.0); ethane line through (90.36 K,2.6) and (100 K,4.6); propane line through (89.49 K,-8.467) and (200 K,20.542187). Values are J/(mol K). These are source sound-speed adjustments, not universally valid ideal-gas correlations. Their extrapolation may be negative. The active group formulas for ethylphenol, octane, butane, benzene, acetonitrile and HCN, including the source's differing aromatic and nitrile coefficient signs, are preserved. Commented-out methane oscillator and methane/ethane Joback alternatives are not active capabilities and are not substituted.

## Complete source-capability inventory

| Supplied source capability | Migration |
|---|---|
| P,T density, residual chemical potentials, fugacity, optional enthalpy | Named wrapper and parameterized common interface; native/corrected enthalpy explicitly separated |
| rho,T pressure, Z, chemical potentials, fugacity, residual Helmholtz energy | Implemented |
| T,eta pressure and mass density | Former private routine exposed |
| P,rho temperature inversion | Implemented with documented corrections |
| P,T and P,rho private Z/mu solvers | Exposed through source-name wrappers |
| Thermal expansion alphaV | Implemented |
| Cp, Cv, sound speed, compressibility and thermal-expansion intermediate values | Implemented; source fits and finite differences retained |
| All active ideal-Cp correlations | Implemented independently of the EOS database |
| All four solid-Cp tables | Implemented, including corrected final endpoints |
| Database read, pair-duplicate check, property extraction | Implemented; raw data retained |
| Universal constants | Implemented and callable |
| Linear interpolation/extrapolation and optional derivatives | Implemented |
| Binary N2-CH4 isotherm, continuation, bar outputs | Implemented; example writes both ASCII files |
| Demo vapor/liquid and inverse calculations | Implemented; missing ternary fixture reported |
| Cramer 2x2 solver | Implemented |
| Association terms | Unsupported: explicitly unfinished, disabled, incomplete and stopping in source |
| Compiler/numeric diagnostics, allocation errors, path concatenation | Julia utility dispatcher |
| FOUL ANSI styles, strings, conditional selection, timers, sections | Julia utility dispatcher with documented behavioral changes |
| Source build system and Docker instructions | Replaced by Julia project workflow |
| Referenced plotting notebook, figures and experimental/result directories | Not supplied; unsupported |
| Paper alkanofer transport, crust, clathrate and MD simulations | Context, not supplied source functionality; unsupported as coupled models |
| Paper regression and alternate SAFT/PR case studies | Not supplied executable capabilities |
| Gross Appendix B n-alkane parameter correlation | Added separately as `alkane_parameters` |
| Gross Table 2 component parameters | Archived under data, never used as default substitutions |

The 2021 paper explains Titan applications but supplies neither the executable coupled models nor all auxiliary correlations/data needed to reproduce its transport, ice, viscosity, clathrate and MD results. Its ethane values differ from Gross Table 2, reinforcing why database substitution would be inappropriate.

`utilities((operation="concapath",sub1="a",sub2="b"))` returns a path; other operations use their original routine names. Numeric formatting uses native argument names. Text operations return `output`; `write=true` prints to optional `io`. Timers use optional `timer_id=1`. Manifest records group related utility routines; their operation dispatcher exposes every listed routine.

## Review and validation status

No tools, compiler or tests were run during this repair. The public report is the only execution feedback used.

Reasoning checks identified the entropy offset as R*log(Z), checked its sign, derived both entropy references from the same Helmholtz derivative and verified the corresponding Gibbs identities. The repair preserves the previously passing numerical paths. `test/runtests.jl` now checks all supplied entropy references, the entropy conversion, and the Gibbs identity using the explicit same-T,P entropy. Other existing checks cover density, Z, Ares, pressure differentiation, units, invalid inputs, correlations, temperature inversion and binary fugacity equality.

Manifest: `submission.toml`. Entry: `src/TitanPCSAFT.jl`. Self-checks supplied in `test/runtests.jl` remain unexecuted pending the runner.

Scientific attribution: Daniel Cordier's supplied Fortran implementation; Gross and Sadowski (2001), DOI 10.1021/ie0003887; Cordier et al. (2021), supplied Titan alkanofers paper. Supporting FOUL source was attributed to Philipp Emanuel Weidmann (2010--2011), GPL version 3. This migration expresses its utility behavior independently in Julia. Cite Cordier et al. (2021) or Cordier et al. (2017), DOI 10.1038/s41550-017-0102, as requested in the supplied README.