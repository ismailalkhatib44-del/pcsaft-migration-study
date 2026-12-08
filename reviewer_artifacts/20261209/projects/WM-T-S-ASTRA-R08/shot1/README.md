# TitanPCSAFT

Self-contained Julia migration of the supplied Daniel Cordier implementation.
Only Julia Base and the Test standard library are used. The parameterized EOS
supports any number of nonassociating components; the bubble solver is binary.

The discovery manifest is `submission.toml`; its entry file is
`src/TitanPCSAFT.jl` and its module is `TitanPCSAFT`.
Scientific capability discovery is in `capabilities.toml`. The source inventory,
scope limitations, and corrections are in `INVENTORY.md`.

## Bounded repair

The public report contains missing results for every listed comparison.
Static inspection identified a load blocker: the manifest entry included
`SourceAPI.jl`, whose duplicate database reader contained the invalid field
token `se genergy`. The old alternative loader bypassed that reader by
rewriting source text, but the manifest did not use that loader.

The module now includes the existing valid `DatabaseReader.jl` directly.
The malformed duplicate reader is removed, and `Load.jl` is a plain
compatibility include of the manifest entry. Tests now include the manifest
entry directly. Equations, numerical algorithms, constants, correlations,
and reference data are unchanged by this repair.

No tools, compilation, or tests were run during this repair. The include
chain, single database-reader definition, field names, and manifest names
were checked by inspection. The public report does not establish numerical
agreement after loading; no such agreement is claimed.

## Use

From the project directory:

    include("src/TitanPCSAFT.jl")
    using .TitanPCSAFT
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    mass = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]
    s = evaluate_state(90.0, 1.5e5, [0.2,0.8],
                       m, sigma, epsilon, mass, kij, "liquid")
    @assert s.converged
    p = evaluate_pressure(90.0, s.rho_mol_m3, [0.2,0.8],
                          m, sigma, epsilon, kij)
    b = bubble_point(110.0, [0.2,0.8], m, sigma, epsilon, mass, kij)

Alternatively, `using TitanPCSAFT` loads the package with the project active.
`include("src/Load.jl")` remains available for existing examples; choose one
loading method in a session.

Named source interfaces accept exactly one NamedTuple:

    q = (species=["N2","CH4"], x=[0.2,0.8], phase="liquid",
         T_K=90.0, P_Pa=1.5e5)
    s = pcsaft_PT(q)
    a = alphaV(q)
    heat = cpcv_ssound(q)
    inverse = pcsaft_Prho(merge(q,(rho_kg_m3=s.rho,)))
    solid = cp_solid((species=["C6H6"], T_K=100.0))
    cp0 = cp0_idealgas_joback((species=["ethylphenol"], T_K=300.0))

Unused query fields are ignored. `pcsaft_Prho` ignores `T_K`; its optional
temperature selection hint is `T_guess_K`, default 273 K.

The default source database contains only N2 and CH4. An explicit
`dataset="cordier2021"` adds the ethane parameters and interactions supplied
in that paper, enabling the source's ternary example. This does not replace
the default benchmark slice. A custom `database_dir` may provide files with
the two original filenames and the same whitespace-separated columns.
There is no implicit zero interaction fallback.

The protocol's propane and n-hexane parameters are preserved as data and can
be passed directly to the parameterized interfaces. They are not aliases for
source database species.

## Units and thermodynamics

External units are K, Pa, mol/m3, kg/m3, J/mol and J/(mol K).
Parameterized molar masses are g/mol; source database masses are kg/mol.
Segment diameters are angstrom and segment energies are epsilon/k in K.

Constants: R = 8.31446261815324 J/(mol K), NA = 6.02214076e23 /mol,
kB = R/NA, and one angstrom cubed = 1e-30 m3. These deliberately replace
the source's older, slightly inconsistent constants.

Let a = Ares/(RT), evaluated relative to the ideal gas at the same T and
density. The implementation uses:

    Z = 1 + rho * da/drho
    Hres/(RT) = -T * da/dT|rho,x + Z - 1
    Sres(T,P)/R = -T * da/dT|rho,x - a + log(Z)
    Gres(T,P)/(RT) = a + Z - 1 - log(Z)

The source names `ares` and `a_res` returned by wrappers are dimensional J/mol;
`a_reduced` is dimensionless. `muskT_k`, `lnphi`, `ln_phi_k`, and `hressRT`
are dimensionless. Fugacity coefficients are not activity coefficients,
despite occasional source comments calling them that.

Analytic pressure formulas are preserved. Complex-step differentiation of
the Helmholtz expression supplies temperature and unconstrained composition
derivatives without a third-party differentiation dependency.
Named-source temperature derivatives include the database's
kij(T) = a + b*1e-4*T dependence. Explicit-parameter kij is temperature independent.

## Convergence and domain

Invalid inputs raise ArgumentError. Mole fractions must be nonnegative,
finite, and sum to one within 1e-10; accepted rounding errors are normalized.
Density must have packing fraction below pi/(3sqrt(2)); zero density is
accepted by the fixed-density pressure interface as an exact ideal limit.

Pressure roots are bracketed between numerically located extrema.
`vapor` selects the least dense mechanically stable root, `liquid` the most
dense, and `stable` the lowest residual Gibbs energy among such homogeneous
roots at the specified composition. This is not a global multicomponent
flash or tangent-plane stability calculation. A single root is returned
for either phase request when only one exists.

Temperature inversion searches 0.001 to 1e7 K and selects the root nearest
the hint on a logarithmic temperature scale. This is a numerical search
domain, not a physical validation range.

Bubble convergence requires component fugacity equality and distinct phase
densities. Equal-density trivial roots are rejected. The density ratio
cutoff of 1.0001 limits resolution near criticality. Nonconvergence returns
`converged=false`, a message, and NaN outputs; the diagram driver returns
the completed prefix. Numerical scans cannot guarantee finding arbitrarily
narrow critical branches.

The empirical source Cp0 adjustments are retained literally, including
16.8 J/(mol K) for N2 and low-temperature linear fits for methane, ethane,
and propane. These are not general ideal-gas heat-capacity recommendations.
`cpcv_ssound` reports failure when they produce invalid caloric quantities.
Solid tables are interpolated without smoothing or extrapolation, including
their transition-region irregularities and their original endpoint ranges.

## Examples and checks

    julia --project=. examples/demo.jl
    julia --project=. examples/binary.jl
    julia --project=. test/runtests.jl

The binary example writes the original liquid/vapor filenames with pressure
in bar. Its default demonstration has 30 grid positions; setting N_N2=3000
restores the source's 2999 written points.

Reasoning review covered moment units, mixing symmetry, the ideal-density
limit, derivative constraints, caloric identities, root selection, endpoint
handling, and the source data/correlation inventory. Executable checks are
provided for the runner. Public reference entropy values are retained as
supplied but are not forced onto an inconsistent thermodynamic identity.