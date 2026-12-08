# Source-capability inventory and scientific decisions

## Supplied executable science

| Source routine or program | Migration |
|---|---|
| read_database_pcsaft | Reads both supplied database formats, preserves numeric fields and references, checks duplicate species and unordered interaction pairs. |
| extract_species_prop | Returns source properties and x=-99 sentinel; association metadata is now read correctly instead of returning undefined fields. |
| P_pcsaft_rho | Density/temperature EOS, residual Helmholtz energy, pressure, Z and residual chemical potentials. |
| P_pcsaft_eta | Equivalent packing-fraction interface, including source mass-density conversion. |
| Zandmu_pcsaft_PT | Implemented through pcsaft_PT and the common pressure root engine. |
| Zandmu_pcsaft_Prho | Implemented through pcsaft_Prho with corrected temperature inversion. |
| pcsaft_rhoT | Source density/temperature wrapper, including fugacity coefficients and optional Helmholtz output, now always returned. |
| pcsaft_PT | Source pressure/temperature wrapper, including corrected residual enthalpy. |
| pcsaft_Prho | Source pressure/mass-density wrapper and temperature output. |
| alphaV | Source fixed-pressure density finite difference, relative step 1e-4. |
| cpcv_ssound | Source finite-difference caloric calculation, relative step 1e-3, with corrected mixture mass weighting. |
| cp0_idealgas_joback | All active named correlations preserved, independently of EOS database coverage. |
| cp_solid | All 181 source measurements preserved in source arrays and linearly interpolated. |
| univ_cst | Every Table 1 coefficient preserved; wrapper returns 3 by 7 arrays. |
| intext_linear | Linear interpolation, endpoint extrapolation, first derivative and zero second derivative. |
| resol_sys2x2 | Two-equation linear solve with explicit singularity detection. |
| binary_N2CH4_demo | Binary equilibrium and composition continuation; same default T, initial guesses, and omitted final grid endpoint. |
| pcsaft_demo | Binary vapor/liquid and inverse-state examples; optional ternary example uses an explicitly selected paper dataset. |
| association_terms | Unsupported: unfinished in source, calls disabled, contains STOP and incomplete/inconsistent expressions. |

The four solid datasets have 49, 39, 44 and 49 points, respectively.
The active Cp0 names are N2, CH4, C2H6, C3H8, ethylphenol, octane,
C4H10, benzene, C6H6, CH3CN and HCN. The alternative commented methane
oscillator correlation and commented Joback alternatives are not activated.
Their exclusion preserves source selection, rather than silently replacing
the empirical calibration.

No solid-liquid equilibrium solver, dissolution solver, general flash, or
multiphase stability test was present in the supplied implementation.
Density, chemical potential and fugacity outputs remain available as
building blocks for these applications.

## Source-to-Julia changes

1. R and NA follow the submission contract and current exact NA rather than
   the source constants. The resulting minute numerical difference is intentional.
2. Root solving uses bounded bracketing and explicit failure results rather
   than unconstrained Newton iteration followed by process termination.
3. The source Prho derivative divided dP/dT by temperature while its residual
   was normalized by pressure. It also evaluated kij using an uninitialized
   output temperature. Both are corrected: the EOS is solved directly, with
   kij recomputed at each trial temperature.
4. Source hressRT differentiated dimensional Ares at fixed pressure and then
   treated that derivative as one of reduced a at fixed density. This is
   corrected to Gross & Sadowski A.46. Entropy and Gibbs follow A.48/A.50.
5. Source cpcv_ssound used an unweighted mean molar mass in converting the
   Cp-Cv term. The default now uses sum(x_i M_i). Set
   source_mass_average=true to reproduce that specific source arithmetic.
   Cp0 values, coefficient signs and finite-difference spacing are unchanged.
6. Public wrappers enforce normalized, nonnegative composition. The source
   inconsistently printed warnings or stopped only for sums above one.
   Internal composition derivatives intentionally do not renormalize.
7. The interpolation routine no longer aborts at its final grid point.
   Duplicate abscissae are rejected instead of allowing division by zero.
   Standalone interpolation still permits endpoint extrapolation and labels it.
8. Database parsing reads the association columns and preserves the full
   reference string. The original fixed-format reader mistakenly treated
   those columns as part of the reference. Nonzero association flags are
   rejected for EOS evaluation; reading metadata remains supported.
9. Mutable first-call caches and re_initialize are unnecessary: the small
   source database is read on each wrapper call. Unknown extra query fields,
   including re_initialize, do not affect scientific results.
10. Chemical potentials are derivatives of the full Helmholtz expression.
    This retains Cordier's additional -(m_k-1)log(g_kk) term, missing from
    printed A.35. A.7's squared denominator and reciprocal C1 are retained.
11. No association, polar, quadrupolar or new attraction terms are introduced.
    No missing binary interaction is assumed zero.
12. Wrappers return NaN fugacity/entropy and converged=false for nonpositive
    Z at imposed density, rather than evaluating log(Z). The parameterized
    pressure interface can still return a finite negative pressure.
13. Source program STOP statements, console banners, date stamps and caller
    path arguments are replaced by values, exceptions and explicit examples.

## Non-scientific support

FOUL's get_escape_sequence, split_string, lower_case, integer_to_string,
real_to_string, real_to_string_scientific, real_to_string_scientific_short,
iif_integer, iif_real, iif_string, get_time, start_timer, stop_timer,
reset_timer, get_timer_count, write_formatted, start_section, end_section,
set_formatting and clear_formatting are omitted. They serve formatting and
timing, not thermodynamics. Julia Base provides the required strings and I/O.

utils_dc's alloc_error, concapath and display_compil_numpres are omitted:
Julia exceptions, stack traces and Float64 metadata replace these diagnostics.
Its numeric kind and pi definitions map to Float64, Int and Julia pi.
The Makefile is replaced by the Julia project and examples. The source
Fortran-specific build flags do not apply.

FOUL was authored by Philipp Emanuel Weidmann, copyright 2010-2011, GPLv3.
Its implementation is not copied into this project. The original PC-SAFT
scientific implementation and examples are attributed to Daniel Cordier.
The packet did not include a license for the entire Titan repository; this
migration does not invent a replacement upstream license.

## Papers and supplied data scope

Gross & Sadowski (2001), DOI 10.1021/ie0003887, supplies the EOS, universal
coefficients, thermodynamic identities and literature context. Its Table 2
parameters are retained separately in data/gross2001_parameters.csv.
They are reference values, not replacements for the Titan database: notably
its nitrogen parameters differ. Table 4 PC-SAFT interactions and their
temperature ranges are preserved separately. They are fitted interactions;
the protocol's two predictive zero interactions remain a distinct dataset.

Appendix B's n-alkane mass correlations are separately callable through
alkane_parameters. They do not silently assign parameters to missing
species. Their polymer extrapolation is an approximation described by the
paper, not a validated general polymer model.

Cordier et al. (2021), “Vertical compositional variations of liquid
hydrocarbons in Titan's alkanofers”, supplies context and the explicitly
optional ethane dataset. Its N2/CH4 parameters agree with the frozen source
slice. Its diffusion, hydrostatic, ice-crust, clathrate, molecular dynamics,
viscosity and conductivity models have no corresponding supplied source
routines. They are not claimed as migrated executable capabilities. In
particular, the packet does not supply the required ice EOS, Langmuir/Kihara
parameters or complete transport correlations. No replacements are invented.

The Gross paper's model fitting, alternative SAFT/PR comparisons, polymer
phase diagrams, and experimental reference figures are contextual results,
not implemented Titan routines. Their graphical results are not digitized.
Table 3's Cp validation percentages and the Cordier paper's diffusion and
enrichment results are retained in data/paper_context.csv as context only.

The original README mentions experimental-data directories, plot notebooks,
Dockerfile and saved binary diagrams. These files were not in the packet
and cannot be recreated as original data. Plotting and Docker packaging are
unsupported deliverables; ASCII diagram generation is implemented.

Protocol component parameters, interactions, all 20 public test inputs and
all supplied expected numeric result columns are retained. No public row
or case identifier is consulted by the EOS.

## Reasoning review

The reduced density is eta = pi/6 * rho_mol * NA * 1e-30 * sum(x m d^3).
This gives P = rho_mol R T Z. Both mixing sums include all ordered pairs.
At rho=0 the factored Helmholtz expression and all residual terms vanish.
Chemical composition derivatives hold total number density fixed.
Temperature derivatives hold molar density and composition fixed.

For any successful state, Gres = Hres - T Sres and
sum(x lnphi) = Gres/(RT). This also provides an independent check against
sign and reference-state mistakes.

The supplied public entropy column is not consistently compatible with
the supplied Ares, Hres and Z columns under A.48/A.50. For example, PUB-03
gives Gres approximately -46.44 J/mol using Ares and Z, which together
with Hres implies Sres approximately -0.3934 J/(mol K), whereas the
provided entropy is -0.2367. The scientifically defined entropy is returned;
the reference column is preserved without editing or fitting.

All checks in this document are reasoning-based. No compilation, loading
or numeric execution was performed during generation or repair.

## Bounded repair record

The disclosed report lists only missing/nonfinite candidate results.
The manifest entry included an invalid duplicate database-reader definition
in SourceAPI.jl, while the alternative Load.jl tried to bypass it using
source-text replacement. The malformed field token was `se genergy`.

The existing single-pass DatabaseReader.jl is now included normally by
TitanPCSAFT.jl, and SourceAPI.jl contains only the source wrappers.
Load.jl delegates directly to TitanPCSAFT.jl. The tests use the manifest
entry directly, so they no longer bypass its include chain.

This repair makes the database-reader path consistent across manifest,
package, capability and example loading. It does not change thermodynamic
expressions or numerical tolerances. The public report supplies no numerical
evidence for changing those expressions. Post-repair compilation and test
results remain unavailable.