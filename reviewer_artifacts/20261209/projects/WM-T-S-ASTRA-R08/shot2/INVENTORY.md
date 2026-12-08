# Migration inventory and decisions

## Executable source science

| Source routine/program | Julia implementation |
|---|---|
| read_database_pcsaft | Reads compound and interaction files, metadata and references; checks duplicate species and unordered pairs. |
| extract_species_prop | Returns selected properties and x=-99 sentinel; supplies parsed association metadata. |
| P_pcsaft_rho | Imposed density/temperature EOS with pressure, Z, Helmholtz energy and chemical potentials. |
| P_pcsaft_eta | Equivalent packing-fraction interface and mass-density conversion. |
| Zandmu_pcsaft_PT | Shared pressure-root implementation exposed by pcsaft_PT. |
| Zandmu_pcsaft_Prho | Corrected temperature inversion exposed by pcsaft_Prho. |
| pcsaft_rhoT | Mass-density wrapper and fugacity coefficients. |
| pcsaft_PT | Pressure/temperature wrapper with fixed-density residual enthalpy. |
| pcsaft_Prho | Temperature from pressure and mass density. |
| alphaV | Fixed-pressure density difference with relative temperature step 1e-4. |
| cpcv_ssound | Source caloric finite differences, relative step 1e-3; corrected mean mass weighting. |
| cp0_idealgas_joback | Every active named source correlation. |
| cp_solid | All 181 source measurements, interpolated linearly. |
| univ_cst | All Table 1 coefficients, returned as 3 by 7 arrays. |
| intext_linear | Linear interpolation, first derivative, zero second derivative, labelled endpoint extrapolation. |
| resol_sys2x2 | Algebraic solve with near-singularity detection. |
| binary_N2CH4_demo | Binary equilibrium and composition continuation; source defaults and omitted final grid endpoint. |
| pcsaft_demo | Binary liquid/vapor and inverse-state examples, with explicitly selected paper ethane data for ternary example. |
| association_terms | Unsupported: unfinished, disabled and inconsistent in supplied source. |

The solid datasets have 49, 39, 44 and 49 points.
Active Cp0 names are N2, CH4, C2H6, C3H8, ethylphenol, octane, C4H10,
benzene, C6H6, CH3CN and HCN. Commented alternative correlations stay
inactive. Correlation access does not require an EOS database row.

## Scientific changes from Fortran

1. Contract R and exact NA replace the older source constants.
2. Bounded bracketing and failure values replace unconstrained Newton and STOP.
3. Pressure/density temperature inversion corrects the source's derivative
   scaling and recomputes temperature-dependent kij on every trial.
4. Enthalpy uses A.46, differentiating reduced Helmholtz energy at fixed
   density. The source instead differentiated dimensional energy at fixed
   pressure and used an incompatible conversion.
5. Cp-Cv conversion uses sum(x_i M_i). Optional source_mass_average=true
   reproduces the source's unweighted mean. Source Cp0 coefficients and
   finite-difference spacings remain unchanged.
6. Public compositions are validated on both sides of unity; internal
   unconstrained composition derivatives are not normalized.
7. Interpolation accepts its final endpoint and rejects duplicate abscissae.
8. Association metadata is parsed correctly; nonzero association flags are
   rejected for EOS evaluation because no finished association model exists.
9. First-call caches and caller-path arguments are replaced by ordinary
   Julia values and exceptions. re_initialize is an ignored extra query field.
10. Full Helmholtz composition differentiation retains Cordier's explicit
    -(m_k-1)log(g_kk) term missing from printed A.35. A.7's squared
    denominator and reciprocal C1 are retained.
11. No polar, association, quadrupole or other new attraction term is added.
    Missing interaction data are never silently set to zero.
12. Imposed-density pressure can be negative and finite. Wrappers requiring
    log(Z) report failure when Z is nonpositive.
13. Console banners, date stamps and process termination are replaced by
    returned values, exceptions and standalone examples.

## Repair history and entropy conventions

The preceding repair made the manifest include chain load the valid
DatabaseReader.jl directly, removing a malformed duplicate definition.
Load.jl remains a plain include of the manifest entry.

The latest disclosed report says the required suite passed and lists
20 entropy failures. The difference is the reference conversion in A.47:

    Sres(T,P) = Sres(T,rho) + R*log(Z).

The public values correspond to Sres(T,rho). For example, the prior
PUB-04 candidate entropy is about -4.1954 J/(mol K); removing R*log(Z)
with the displayed Z=0.8376 raises it by about 1.47 J/(mol K), consistent
with the public value -2.7223 after allowing for displayed rounding.
The same explanation applies to pure and mixture states, dilute and dense.

The prior documentation's claim that the public entropy was inconsistent
is withdrawn: it compared different ideal-reference conventions.

Sres_J_mol_K now means same-density residual entropy, -dAres/dT at fixed
density. Explicit Sres_Trho_J_mol_K and Sres_TP_J_mol_K fields distinguish
the two conventions. Gres retains A.50 and its identity with same-pressure
entropy. No density, pressure, Ares, Hres, fugacity, derivative or root
algorithm is changed. All source wrappers receive the correction through
the shared thermo function. Failure objects expose both new entropy fields.

Tests now check both identities, the dimensional Helmholtz derivative and
all supplied public entropy rows. Tests are provided, not executed.

## Non-scientific source support

FOUL's get_escape_sequence, split_string, lower_case, integer_to_string,
real_to_string, real_to_string_scientific, real_to_string_scientific_short,
iif_integer, iif_real, iif_string, get_time, start_timer, stop_timer,
reset_timer, get_timer_count, write_formatted, start_section, end_section,
set_formatting and clear_formatting are omitted as formatting/timing
support. Julia Base supplies required I/O.

utils_dc's alloc_error, concapath and display_compil_numpres are replaced
by Julia exceptions, stack traces and numeric metadata. Float64, Int and
Julia pi replace numeric kind definitions. Project.toml replaces the
Fortran Makefile.

FOUL was authored by Philipp Emanuel Weidmann, copyright 2010-2011,
GPLv3. Its implementation is not copied. Scientific source and demos
are attributed to Daniel Cordier. The packet lacks an overall Titan
repository license; this project does not invent one.

## Papers and retained data

Gross and Sadowski (2001), DOI 10.1021/ie0003887, supplies the nonassociating
EOS, Table 1 and Appendix A. Its Table 2 parameters and Table 4 PC-SAFT
interactions are retained separately in data/. They never replace the
Titan database implicitly; its nitrogen parameterization differs.
The protocol's predictive zero interactions are a separate dataset.

Appendix B mass correlations are callable through alkane_parameters.
Their polymer extrapolation is the paper's approximation, not a general
validated polymer model.

Cordier et al. (2021), Vertical compositional variations of liquid
hydrocarbons in Titan's alkanofers, supplies the optional ethane dataset.
Its diffusion, hydrostatic, ice-crust, clathrate, molecular dynamics,
viscosity and conductivity calculations have no corresponding supplied
source routines. The packet lacks required ice, transport and Kihara/
Langmuir parameterizations; these models are not invented.

No general flash, solid-liquid equilibrium, fitting engine, dissolution
solver, SAFT/PR comparison implementation or polymer phase solver was
supplied. Fugacity and other homogeneous properties remain available
as building blocks. Reported paper validation percentages, diffusion
values and enrichment results remain contextual data, not lookup models.

The README's plot notebook, experimental directories, saved diagrams
and Dockerfile were absent from the packet. Original missing artifacts
are not claimed as migrated; examples generate new ASCII diagrams.

All supplied public inputs and numeric reference columns are preserved
without editing. Only tests read reference rows; the EOS remains fully
parameterized.

## Reasoning review

eta = pi/6 * rho_mol * NA * 1e-30 * sum(x_i m_i d_i^3), hence
P = rho_mol R T Z. Both mixing sums include all ordered pairs.
At zero density the factored Helmholtz expression and residuals vanish.
Composition derivatives hold total density fixed. Temperature derivatives
hold molar density and composition fixed and include supplied kij slopes.

Both entropy references approach zero in the ideal limit. Their difference
is R log(Z). Gibbs and fugacity use the same-pressure reference; density
branch selection therefore remains unchanged.

All review during generation and repair was reasoning-based. No code,
compilation, or tests were executed.