# TitanPCSAFT

Self-contained Julia 1.9+ migration of the supplied Daniel Cordier PC-SAFT implementation. No third-party packages, executables, network services or thermodynamic lookup tables are used.

The discovery manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`. `capabilities.toml` inventories source routines and discovers one-NamedTuple wrappers. This artifact was reviewed by reasoning only: compilation, numerical tests and evaluator feedback were unavailable before freezing.

## Usage

Run `julia --project=. examples/pcsaft_demo.jl`, or use:

    using TitanPCSAFT
    m = [1.2414, 1.0000]
    sigma = [3.2992, 3.7039]
    epsilon = [89.2230, 150.0300]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(90.0, 1.5e5, [0.2,0.8],
                       m, sigma, epsilon, mass, kij, "liquid")
    p = evaluate_pressure(90.0, s.rho_mol_m3, [0.2,0.8],
                          m, sigma, epsilon, kij)
    b = bubble_point(110.0, [0.2,0.8],
                     m, sigma, epsilon, mass, kij)

Explicit-parameter homogeneous interfaces support any positive component count, including the contract's one- and two-component cases. Bubble calculations require two components; a zero liquid fraction reduces to pure saturation. Parameters are supplied by the caller, with no case recognition or inferred critical-property correlations.

Source-name interfaces use exactly one NamedTuple:

    q = (species=["N2","CH4"], x=[0.2,0.8], phase="liquid",
         T_K=90.0, P_Pa=1.5e5)
    native = pcsaft_PT(q)
    expansion = alphaV(q)
    acoustic = cpcv_ssound(q)
    recovered = pcsaft_Prho((species=q.species, x=q.x, phase=q.phase,
                            P_Pa=q.P_Pa, rho_kg_m3=native.rho))
    solid = cp_solid((species=["C6H6"], T_K=100.0))
    cp0 = cp0_idealgas_joback((species=["C2H6"], T_K=100.0))

Unused NamedTuple fields are ignored. Scientific wrapper outputs retain native names and include `converged`. Sources with scalar compound arguments require a one-element species vector. Correlation availability is independent of EOS database availability.

For tests, run `julia --project=. -e 'using Pkg; Pkg.test()'`. Tests were supplied but not executed during generation.

## Units and conventions

The common interfaces use K, Pa, mol/m3, kg/m3, J/mol and J/(mol K). Molar mass inputs are g/mol and `sigma_A` is Angstrom. Internally molecular number density is Angstrom^-3.

Common constants are R=8.31446261815324 J/(mol K), NA=6.02214076e23 mol^-1, and kB=R/NA J/K. Native wrappers retain source constants R=8.3144621, NA=6.0221413e23 and kB=1.3806488e-23. One Angstrom is 1e-10 m; one bar is 1e5 Pa. These differing source constants are intentionally not forced to satisfy R=NA*kB.

`Z` includes the ideal contribution, whereas the supplied EgiChem displayed value is Z-1. `Ares_J_mol` is residual Helmholtz energy relative to an ideal gas at the same T and density. `Hres_J_mol` follows Gross Appendix A.46, with the derivative of reduced Helmholtz energy at fixed molecular density.

The supplied public entropy rows numerically follow the same-density residual entropy, not Appendix A.48's same-pressure entropy. Therefore `Sres_J_mol_K` and `Sres_V_J_mol_K` return -R*(a+T*a_T). The separately named `Sres_PT_J_mol_K` returns that value plus R*ln(Z), as in A.48. This distinction is explicit because the two supplied conventions differ. For example, the public methane 10-bar row's entropy is consistent with `(H-A)/T-R*(Z-1)`.

`lnphi` is the natural logarithm of the fugacity coefficient, not an activity coefficient relative to a liquid reference. Fugacity is x_i*P*exp(lnphi_i).

## Equations and numerical behavior

The nonassociating EOS preserves the source hard-chain and second-order dispersion terms, all 42 Gross Table 1 constants, diameter softening, Lorentz diameters and Berthelot energies multiplied by (1-kij). The squared denominator in the hard-sphere contact expression and the source's explicit `-(m_k-1)*ln(g_kk)` composition derivative are retained.

First-order forward differentiation of the actual Helmholtz expression provides unconstrained composition and fixed-density temperature derivatives. The analytic pressure expression remains the source A.25-A.31 expression. The hard-sphere Helmholtz expression is algebraically reorganized using moment ratios and `log1p`, avoiding tiny density denominators without adding an ideal-gas approximation.

Density searches sample packing fraction, locate spinodals by differentiating pressure, and refine pressure crossings with safeguarded Newton/bisection. Liquid chooses the largest mechanically stable root; vapor chooses the smallest. Both return the same root when only one exists. `stable` minimizes homogeneous Gibbs energy among these roots. It is not a composition-stability or multiphase flash calculation.

The numerical packing domain is 0 < eta < 0.74048. A small-density grid starts below the pressure's ideal estimate. Numerical root enumeration is finite and does not guarantee finding arbitrary pathological roots for extreme parameters. No claimed empirical temperature validity extends beyond a chosen parameter set's provenance.

Binary bubble points solve the two log-fugacity equalities using bounded pressure/composition variables, numerical Jacobians, damping and multiple initial guesses. Guesses based on low-pressure liquid fugacity do not replace the EOS. Distinct densities are required; a trivial single-phase solution is rejected. States with liquid/vapor density ratio below 1.001, including sufficiently near-critical coexistence, are reported unsuccessful. Pure saturation uses a finite 1e-5 to 1e9 Pa search. Binary pressure search bounds are exp(-15) to exp(25) Pa. Full flash, liquid-liquid equilibrium and critical-point continuation are not implemented.

Invalid dimensions, nonfinite/nonpositive T/P/density, negative fractions, composition sums outside 1e-10, asymmetric kij outside 1e-12, nonzero diagonals and unknown source species/pairs raise clear Julia errors. Accepted roundoff in x and kij is normalized/symmetrized. This tightens the source's inconsistent warning-only composition checks. Numerically unsuccessful inversions return `converged=false`, NaN outputs and a status message. Direct pressure may evaluate a negative EOS pressure; fugacity requires Z>0. Inputs outside the packing domain raise DomainError.

## Source capability inventory and scientific decisions

The supplied `mod_pcsaft.f08` is represented as follows:

- `read_database_pcsaft` and `extract_species_prop`: database records, references and property extraction; extraction retains source -99 sentinels. Association fields are now parsed correctly instead of being swallowed by the original reference column.
- `P_pcsaft_rho` and `P_pcsaft_eta`: direct pressure, Z, residual chemical potentials, dimensional Helmholtz energy and density conversion.
- `Zandmu_pcsaft_PT` and `pcsaft_PT`: density inversion and fugacity coefficients for requested homogeneous phases.
- `Zandmu_pcsaft_Prho` and `pcsaft_Prho`: temperature inversion. Independently identified corrections replace source uninitialized-T interaction evaluation and inconsistent Newton derivative normalization. kij(T) is evaluated during inversion. Temperature roots are sought in 0.01-100000 K and selected nearest the original 273-K initialization.
- `alphaV`: original relative 1e-4 centered constant-pressure density derivative.
- `cp_solid`: all 49 butane, 39 benzene, 44 acetonitrile and 49 HCN nodes; linear interpolation and cal-to-J conversion. No smoothing, sign changes or phase filtering was added.
- `cp0_idealgas_joback`: every active source branch, including N2's empirical 16.8, CH4/C2H6/C3H8 fitted lines, ethylphenol, octane, butane, benzene/C6H6, acetonitrile and HCN groups. Source coefficient signs and negative values are preserved. The commented methane oscillator expression and commented Joback alternatives remain inactive.
- `cpcv_ssound`: original relative 1e-3 finite differences of dimensional molar Helmholtz energy, source Cp0, compressibility, thermal expansion, Cp, Cv and sound speed. Native Cp preserves the arithmetic mean molar mass used by the source. `Cp_corrected_mixture` exposes the independently identified composition-weighted mass correction without changing native Cp.
- `univ_cst`: all universal coefficients.
- `intext_linear`: value, slope, zero second derivative and end-segment extrapolation. The source accidentally rejected x0 equal to the final node; this is corrected. Repeated nodes are rejected.
- `association_terms`: unfinished, disabled, and ending in STOP before outputs; unsupported, as permitted by the task.

The source's optional `pcsaft_PT` output `hressRT` differentiates dimensional A at fixed pressure while freezing kij. That is not A.46. Its native spelling preserves this calculation; `Hres_corrected_J_mol` exposes A.46 separately. Common-contract enthalpy uses A.46 directly. Source finite-difference caloric calculations are kept distinct from these corrected common-contract derivatives.

The binary program's `resol_sys2x2` is callable. `binary_N2CH4_demo` returns one equilibrium point; its example recreates the original grid, temperatures and bar files. It uses safeguarded rather than unbounded Newton iterations and does not reproduce timestamps, color output, immediate process termination or the accidental close of unopened unit 3.

The first two `pcsaft_demo` binary examples are recreated. The third source-name example cannot run with the frozen two-species database: C2H6 and its interactions are absent. The example also demonstrates an explicitly labelled alternative using the separate supplied Titan paper parameters, including its pair interactions. Those parameters are not silently added to the source database.

General Fortran support was inventoried but is not a scientific dependency of this project. `utils_dc`'s numerical kinds use Float64; allocation failures and STOP become Julia exceptions. Compiler-option/underflow reporting, `concapath`, and wf/i2s/r2s aliases are omitted. FOUL ANSI output and section formatting, string splitting/case conversion, padded integer/real/scientific formatting, iif overloads, 256 timers and CPU-time fallback are omitted. The source timer reset-all bug is consequently not reproduced. Julia ordinary printing and strings replace demonstration callers. The Fortran Makefile and Docker workflow are replaced by Project.toml.

No original notebook, Dockerfile, experimental-data directory, binary example output directory or figure assets was included in the assigned packet. They are not fabricated.

## Data provenance and paper scope

The two source database files are preserved verbatim under DATABASE_PCSAFT. Only N2, CH4 and their pair belong to this source-name EOS database. Editing these files extends the default database; all unlike pairs must be supplied, including pairs involving zero-fraction components. The reader checks unordered duplicates and uses k=a+b*1e-4*T. Association entries can be preserved as metadata but do not activate association calculations.

The protocol component and binary tables, all 20 public cases and their expected results are preserved in data/. They are validation inputs only and are never consulted by scientific routines.

Gross Table 2's 78 pure-component rows, regression ranges and AAD values are retained in `data/gross_table2.csv`; they are reference data, not source-name aliases or a default correlation choice. Nitrogen's Gross set differs from the Titan N2 set. The original numeric spellings, including printed unusual molar masses, are retained. Table 4 comparison results and Table 3 caloric deviations are reference-only; fitted kij values are not substituted for the protocol's predictive zero-kij cases. Reference indices correspond to the supplied paper tables.

`alkane_parameters((M_g_mol=...,))` implements the supplied Gross Appendix B n-alkane correlations. Its polymer extrapolation scope is documented in `data/paper_context.toml`; it does not invent polymer distributions or implement polymer liquid-liquid calculations.

Cordier 2021 provides the context for the source implementation, not additional supplied code. Its separate Titan parameter set, diffusion measurements, noble-gas enrichment table and scenario constants are retained in `data/paper_context.toml`. Full alkanofer barodiffusion/thermodiffusion integration, Haase factors, ice EOS/crust integration, BHVW viscosity, WC55 diffusion, clathrate occupancy, Darcy circulation, Rayleigh simulations and GROMACS dynamics are unsupported here. Their full supporting implementations or reference correlations are absent. The module preserves EOS, fugacity and caloric prerequisites without claiming to reproduce the paper's entire reservoir model. Narrative paper text, raster figures and bibliography are not redistributed as project algorithms.

## Reasoning-based self-review

The pre-freeze review checked unit conversions from molecular to molar/mass density, the 7-by-3 coefficient orientation, hard-chain derivative's missing-in-paper explicit composition term, fixed-density versus fixed-pressure derivatives, source versus required constants, entropy conventions, pure-component composition cancellation, and normalization of vapor fractions.

It also checked zero-fraction components, final interpolation nodes, original solid data counts, database association parsing, Prho's uninitialized-temperature defect, source arithmetic mass averaging, bounded pressure/density searches and rejection of trivial VLE solutions.

The supplied tests exercise invalid inputs, retained correlation nodes, dilute limits, pressure/Helmholtz consistency, chemical-potential averaging, caloric identities, all 20 public rows, source PT/Prho recovery and binary fugacity equality. These are planned executable checks, not claims of passed compilation or numerical verification.

Attribution: Daniel Cordier's supplied 2013-2021 implementation; Gross and Sadowski, Ind. Eng. Chem. Res. 2001, 40, 1244-1260, DOI 10.1021/ie0003887; Cordier et al. 2021 Titan alkanofers paper. The source README requests citation of Cordier et al. 2021 or Cordier et al. 2017, DOI 10.1038/s41550-017-0102. FOUL is credited to Philipp Emanuel Weidmann; its GPLv3 implementation is not copied into this project.