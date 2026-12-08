# TitanPCSAFT

Self-contained Julia migration of Daniel Cordier's supplied PC-SAFT-Titan implementation. Uses Julia 1.9 or later and standard libraries only. The entry point is `src/TitanPCSAFT.jl`; `submission.toml` discovers the three common interfaces, and `capabilities.toml` discovers the additional single-NamedTuple wrappers.

Load with `using TitanPCSAFT` under `julia --project=.` or use `include("src/TitanPCSAFT.jl"); using .TitanPCSAFT`. Run `julia --project=. examples/demo.jl`. Tests are supplied in `test/runtests.jl`; they were not executed during this tool-free repair.

## Common interfaces

The following example uses explicit parameters and no database lookup:

    using TitanPCSAFT
    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.03]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    s = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, x, m, sigma, epsilon, kij)
    b = bubble_point(110.0, x, m, sigma, epsilon, mass, kij)

`evaluate_state(T_K,P_Pa,x,m,sigma_A,epsilon_K,molar_mass_g_mol,kij,phase)` returns molar and mass density, Z, molar residual Helmholtz energy and enthalpy, residual entropy, `lnphi`, `phi`, residual chemical potentials divided by kT, and `converged`. `Sres_J_mol_K` uses the ideal gas at the same temperature, density and composition, matching the supplied public table. `Sres_PT_J_mol_K` additionally reports the same-temperature, same-pressure entropy departure.

`evaluate_pressure(T_K,rho_mol_m3,x,m,sigma_A,epsilon_K,kij)` returns `P_Pa`, `Z`, `Ares_J_mol`, `eta`, and `converged`. Zero density has its ideal limiting result. Positive densities must lie below close packing. Negative pressures of unstable homogeneous states are returned without disguising them as equilibrium.

`bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)` returns pressure, normalized vapor composition, both molar densities, both log fugacity coefficients and convergence diagnostics. Exactly two parameter rows are required; a zero liquid fraction reduces the equations to pure-component saturation. No critical-point solution is claimed.

The homogeneous EOS accepts any positive number of components and arbitrary valid positive segment parameters, not only the public one- and two-component fixtures. No case identifiers or reference values appear in the scientific implementation.

All common outputs use SI. Segment diameter input is angstrom; molar mass input is g/mol as prescribed by the contract. Energies are J/mol and entropy is J/(mol K). `R=8.31446261815324`, `N_A=6.02214076e23`, `kB=R/N_A`. This intentionally updates the source constants, which used R=8.3144621, Navo=6.0221413e23 and kB=1.3806488e-23.

## Source-name interfaces

Every implemented function listed in `capabilities.toml` accepts exactly one NamedTuple. Fields not used by a wrapper are ignored.

    q = (species=["N2","CH4"], x=[0.2,0.8], phase="liquid",
         T_K=90.0, P_Pa=150000.0)
    s = pcsaft_PT(q)
    a = alphaV(q)
    c = cpcv_ssound(q)
    r = pcsaft_rhoT(merge(q, (rho_kg_m3=s.rho,)))
    t = pcsaft_Prho((species=q.species, x=q.x, phase=q.phase,
                    P_Pa=q.P_Pa, rho_kg_m3=s.rho))
    cs = cp_solid((species=["C6H6"], T_K=90.0))
    cp = cp0_idealgas_joback((species=["C2H6"], T_K=100.0))

Native output spellings are retained: `rho`, `P`, `T`, `Psaft`, `muskT_k`, `ln_phi_k`, `ares`, `a_res`, `hressRT`, `alpha_V`, `Cp`, `Cv`, `ssound`, `Cp0_idealgas`, and `Cpsolid`. Manifest output mappings specify their units.

The default source database contains **only N2 and CH4**. Unknown names or missing pair parameters raise `ArgumentError`. Database readers preserve the supplied association columns, although association calculations are unsupported. Optional `data_dir` selects another directory with the same two filenames and row format. Each call reads fresh data; source `re_initialize` has no necessary effect.

Cp0 and solid-Cp correlations do not require an EOS database entry. Their complete source species coverage is retained independently. Do not infer that a species with a Cp correlation is in the EOS database.

`paper_parameters((species=["ethane","propane"],))` retrieves separate Gross–Sadowski Table 2 records. `alkane_parameters((molar_mass_g_mol=282.553,))` exposes Appendix B. These never overwrite Titan's nitrogen or ethane parameters. Names containing comma locants use `2_2-dimethylbutane` and `2_3-dimethylbutane` in the CSV.

`examples/ternary.jl` explicitly uses Cordier 2021 parameters to reproduce the ternary example intent. Its ethane parameters differ from Gross 2001. The supplied source database slice cannot run that original example unchanged.

## Equations and numerical behavior

The core implements nonassociating hard-chain plus dispersion PC-SAFT from Gross and Sadowski (2001), especially A.3–A.19, A.22–A.45. All 42 universal coefficients are retained. Pair diameter is the arithmetic mean; pair energy is `sqrt(epsilon_i*epsilon_j)*(1-kij)`. The source's squared contact-function denominator, inverse C1, negative sign in C2 and explicit chain-composition derivative are preserved.

A local first-order forward-differentiation type differentiates the Helmholtz expression with respect to T and unconstrained mole fractions at fixed molecular number density. It does not normalize composition during differentiation. Thus the chain derivative term omitted in printed A.35 but correctly present in Cordier's source is automatically included. Pressure uses the corresponding analytic Z expression.

For the common API, kij is a fixed input matrix during temperature differentiation. Here `a_T` is evaluated at fixed density and composition:

- `Ares = R*T*a`
- `Hres = R*T*(-T*a_T + Z - 1)`
- `Sres_J_mol_K = R*(-T*a_T - a)`
- `Sres_PT_J_mol_K = Sres_J_mol_K + R*log(Z)`
- `mu_res_i/kT = a + Z - 1 + a_xi - sum(x_j*a_xj)`
- `lnphi_i = mu_res_i/kT - log(Z)`

The two entropy references are related by Gross–Sadowski A.47. The primary entropy is `S(T,rho,x)-S_ideal(T,rho,x)`, equivalently `-(dAres/dT)_rho,x`. The additional PT entropy is `S(T,P,x)-S_ideal(T,P,x)`, as in A.48. Consequently, `Hres-T*Sres = Ares+R*T*(Z-1)` for the primary field, whereas the Gibbs departure identity A.50 uses `Hres-T*Sres_PT = Ares+R*T*(Z-1-log(Z))`.

Density inversion brackets pressure roots in packing fraction and inserts detected extrema. It discards roots with nonpositive isothermal pressure slope. `"vapor"` selects the lowest-density available root; `"liquid"` selects the highest. When only one root exists, both return it. `"stable"` minimizes residual molar Gibbs energy among the located homogeneous roots at the specified composition. This is not a global multiphase stability or flash calculation.

Bubble points solve pressure equality and component chemical-potential equality with damped Newton iteration in log densities and logit composition. Bounds and line searches prevent negative density and invalid composition; mechanically unstable and trivial equal-density solutions are rejected. The model uses several numerical initial guesses, without adding a vapor-pressure correlation. Near criticality, retrograde or multiple coexistence solutions, narrow missed root intervals, or extreme arbitrary parameters can cause failure. A finite numerical root search is not a mathematical completeness guarantee. A successful bubble solution is a local coexistence solution, not a proof of global phase stability.

Invalid input dimensions, nonfinite values, nonpositive T/P, negative fractions, missing data, asymmetric kij or nonzero kij diagonal raise clear errors. Composition must sum to one within 1e-8; accepted roundoff is normalized. kij symmetry/diagonal roundoff tolerance is 1e-12. This is stricter than the source's partly disabled, one-sided sum check. Calculations that fail to converge return `converged=false` with NaNs and a message. Overflow from extremely scaled parameters may instead produce a Julia arithmetic/domain error.

## Preserved source behavior and explicit corrections

The common state API reports thermodynamically correct residual enthalpy. The source optional `hressRT` differentiates dimensional Ares along a constant-pressure branch and then uses a formula requiring a reduced-Helmholtz derivative at fixed density. Those are different derivatives.

To make this distinction reviewable:

- Native `pcsaft_PT(q).hressRT` and `source_enthalpy(q).hressRT` preserve the source finite-difference calculation, including frozen base-temperature kij.
- `hressRT_corrected` and common `Hres_J_mol` use A.46 at fixed density.
- Native state convergence and legacy derivative convergence are separate: inspect `enthalpy_source_converged` if using native `hressRT`.
- The corrected extra enthalpy field in source-name wrappers treats their evaluated kij matrix as fixed. It does not add derivatives of a user-edited temperature-dependent kij correlation. Native alphaV and Cp/Cv finite differences do reevaluate kij(T), as did their source call paths.

Native `cpcv_ssound` preserves the source relative finite-difference step 1e-3, Cp0 correlations, and arithmetic mean molar mass used in Cp. That mass average is incorrect for a nonequimolar mixture; additional fields `Cp_corrected` and `ssound_corrected` use the mole-fraction-weighted mean. Cp0 assumptions remain unchanged in both variants. The saved allocation that depended on the first mixture size is removed.

`pcsaft_Prho` corrects the source's uninitialized output-temperature use in kij and its incorrectly scaled Newton derivative. Temperature-dependent kij is evaluated at each trial. The default bounded search is 0.1–1e6 K; optional bounds and `T_guess_K` control it. Multiple roots are resolved by logarithmic proximity to the guess, default 273 K.

Solid interpolation accepts both endpoints, correcting the source's accidental rejection when `x0 == x[end]`. Repeated abscissas now produce an error. General interpolation still permits linear extrapolation and returns an `extrapolated` flag. Solid Cp itself never extrapolates.

No automatic ideal-gas or literature replacement is made for the source's unusual Cp0 values: nitrogen remains 16.8 J/(mol K); methane uses the line anchored at 90.729/100 K and 43.5/44.0; ethane at 90.36/100 K and 2.6/4.6; propane at 89.49/200 K and -8.467/20.542187. Source Joback group signs, including the differing aromatic signs between benzene and ethylphenol, are retained. Source polynomials and lines allow any positive T, but no general physical validity outside their empirical context is claimed. Negative computed caloric response causes the combined Cp/Cv/sound wrapper to report failure.

The 181 solid-Cp points retain all source irregularities. Reported temperature bounds are table bounds, not a claim that every point is a stable solid; some extend above source-cited melting temperatures.

## Explicit source-capability inventory

All scientific routines from `mod_pcsaft.f08` have a manifest entry:

- PT density, chemical potential and fugacity inversion: `pcsaft_PT`, `Zandmu_pcsaft_PT`.
- Fixed mass-density evaluation: `pcsaft_rhoT`, `P_pcsaft_rho`.
- Fixed packing-fraction evaluation: `P_pcsaft_eta`.
- Pressure/density temperature inversion: `pcsaft_Prho`, `Zandmu_pcsaft_Prho`.
- Residual Helmholtz energy and optional source enthalpy; corrected H and both entropy references additionally exposed.
- Volumetric thermal expansion: `alphaV`.
- Source Cp, Cv, acoustic speed: `cpcv_ssound`.
- All active ideal-gas/empirical Cp correlations: `cp0_idealgas_joback`.
- All four experimental solid-Cp tables: `cp_solid`.
- Database loading, species extraction, symmetric temperature-dependent binary interactions.
- Universal constants and interpolation, including derivative outputs.
- Unfinished `association_terms`: unsupported exactly as documented by the source.

The binary demo preserves its scientific equilibrium equations, its default 110 K temperature, 3000-point grid definition, and the original exclusion of the final grid point. With `x` supplied it computes one bubble point. Without `x`, it sweeps until completion or explicit failure. Optional `output_dir` writes liquid and vapor ASCII files with mole fraction and pressure in bar. Header formatting and date stamps are intentionally simplified.

The ordinary demo recreates its available N2/CH4 examples and explicitly reports the missing default ternary data. The standalone 2x2 Cramer solver is retained.

The source Makefile and compiler flags are replaced by Julia packaging. FOUL console colors, section formatting, numeric string helpers, conditional-selection helpers and timers are omitted; Julia Base/Printf provides necessary output. The source timer-reset behavior, which reset every timer, is not reproduced. `utils_dc` compiler diagnostics, allocation-status handling and call-path concatenation are replaced by Julia runtime behavior. These omissions do not remove a thermodynamic operation.

No active source implementations exist for the papers' vertical alkanofer profiles, diffusion tensors, Haase thermal diffusion, clathrate occupancies, Kihara integrals, water-ice EOS, viscosity, thermal conductivity, crust mixing-length convection, molecular dynamics, or noble-gas transport. These are research context, not hidden functionality of the supplied module. They are explicitly unsupported rather than supplied with invented transport or material parameters.

Gross 2001's regression, alternate SAFT/PR comparisons and polymer phase-diagram calculations likewise have no source routines here. Appendix B parameter correlations are supplied as an additional callable interface, but no polymer phase-equilibrium validation is claimed.

## Data and provenance

The two source database files are retained with their rows and references. The reader now actually reads association columns; the original fixed-column parser treated those columns as part of the reference string.

`solid_cp.csv` contains every source table value in original cal/(mol K), converted at runtime with 4.184. The coefficients of all active Cp0 formulas and all universal PC-SAFT coefficients are in source code.

`gross2001_parameters.csv` retains the 78 paper parameter sets and correlation temperature ranges. `gross2001_fit_quality.csv`, `gross2001_cp_comparison.csv` and `gross2001_comparisons.csv` retain numerical comparative tables. They are reference data only and are never used as EOS predictions. In the comparison CSV the printed nitrogen/ethylene temperature ordering -7 to -13 is retained. Table 2's printed 1-hexene molar mass 84.616 is also retained without an unsupported correction. Full table reference-number lists, original PDF layout, bibliography and plotted point coordinates are not duplicated.

`cordier2021.toml` retains the paper's N2/CH4/C2H6 parameters, interactions, diffusion measurements with uncertainty, noble-gas enrichment ratios and principal model constants. It is separate from the supplied default database.

`component_parameters.csv` and `binary_parameters.csv` preserve the public fixture parameters. `public_reference.csv` combines all 20 public test inputs and expected numeric results, converting Celsius and bar to K and Pa. Capture date was 2026-08-21 UTC; all rows were labelled verified_repeatable and referenced corresponding PUB-xx_verified.png snapshots, which were not supplied as files. The displayed compressibility field was Z-1; both it and derived Z are retained. The reference files are read only by tests, never by the EOS.

The README mentions notebooks, experimental directories, Dockerfile, and archived example results absent from the assigned packet. Those files cannot be migrated or reconstructed from the available material.

Scientific provenance: Daniel Cordier's supplied 2013–2021 Fortran implementation; Gross and Sadowski, Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887; Cordier et al., supplied 2021 Titan alkanofers manuscript, arXiv:2107.06348. Source guidance requests citation of Cordier et al. 2021 or Cordier et al. 2017, DOI 10.1038/s41550-017-0102. The supplied FOUL header credits Philipp Emanuel Weidmann and GPLv3; this project does not copy that library. No license for the whole supplied scientific package was included, so no new blanket upstream licensing claim is made.

## Bounded repair and reasoning-based review

The disclosed failures concern only entropy. Their offsets are consistent, to the precision of the supplied reference data, with `R*log(Z)`: the previous primary output used the same-T,P reference, while the public table uses the same-T,density reference. This is the reference conversion in Gross–Sadowski A.47, not a change to the EOS or its temperature derivatives.

The repair sets `Sres_J_mol_K = R*(-T*a_T-a)` for every state and retains the previous pressure-reference quantity under `Sres_PT_J_mol_K`. Failure results include the additional field as NaN. Documentation and entropy identity tests now distinguish the two references. EOS expressions, coefficients, density and coexistence solvers, source capabilities, and reference data are otherwise retained.

No tools or compilation were used during this repair. Reasoning checks covered the A.47 sign, differentiation of dimensional `R*T*a`, the two corresponding energy identities, the ideal limit, and the disclosed entropy offsets. No repaired test-pass claim is made.

The supplied self-tests cover the 20 rounded public references, pressure inversion, Helmholtz pressure and Gibbs identities, component permutation, native temperature inversion, source table/correlation values, invalid inputs, and nontrivial binary fugacity equality. The repair adds a fixed-density finite-difference check of `Sres = -dAres/dT` and checks the distinction between the two entropy references.

Final discovery files: `submission.toml`, `capabilities.toml`, and `src/TitanPCSAFT.jl`.