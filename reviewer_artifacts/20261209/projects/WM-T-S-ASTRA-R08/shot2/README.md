# TitanPCSAFT

Self-contained Julia migration of Daniel Cordier's supplied nonassociating
PC-SAFT implementation. Only Julia Base and the Test standard library are
used. Parameterized homogeneous-state calculations support arbitrary
component counts; the bubble solver is binary.

Discovery manifest: `submission.toml`.
Entry file and module: `src/TitanPCSAFT.jl`, `TitanPCSAFT`.
Source capabilities: `capabilities.toml`; migration inventory: `INVENTORY.md`.

## Repair 2: entropy reference convention

The disclosed report passed the required suite and listed only entropy
failures in the challenge suite. Their pattern is the ideal-reference
conversion in Gross and Sadowski A.47: the previous candidate returned
same-pressure residual entropy, whereas the public column uses
same-density residual entropy.

`Sres_J_mol_K` now returns the same-density quantity, also named
`Sres_Trho_J_mol_K`. The previous same-pressure quantity remains available
as `Sres_TP_J_mol_K`. `Gres_J_mol` retains its same-pressure definition,
so its identity uses `Sres_TP_J_mol_K`. Both successful and failed state
objects expose the new fields, including through source wrappers.

This is a general reference-state correction. No EOS equations, parameters,
root solvers, derivative algorithms, enthalpies, fugacities, correlations,
or numerical tolerances changed. No public identifiers or reference values
are consulted by the implementation.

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

Alternatively, activate this project and use `using TitanPCSAFT`.
`src/Load.jl` is a compatibility include; choose one loading method.

Source interfaces accept one NamedTuple:

    q = (species=["N2","CH4"], x=[0.2,0.8], phase="liquid",
         T_K=90.0, P_Pa=1.5e5)
    s = pcsaft_PT(q)
    expansion = alphaV(q)
    heat = cpcv_ssound(q)
    inverse = pcsaft_Prho(merge(q,(rho_kg_m3=s.rho,)))
    solid = cp_solid((species=["C6H6"], T_K=100.0))
    cp0 = cp0_idealgas_joback((species=["ethylphenol"], T_K=300.0))

Unused query fields are ignored. `pcsaft_Prho` uses `T_guess_K`, default
273 K, as a root-selection hint; it does not use `T_K` as that hint.

The default database contains N2 and CH4. Explicit `dataset="cordier2021"`
adds the supplied paper's ethane data and interactions. A custom
`database_dir` may contain the two original filenames with their
whitespace-separated column order. Missing interactions are errors.

## Units and definitions

External units are K, Pa, mol/m3, kg/m3, J/mol and J/(mol K).
Parameterized molar masses use g/mol; source database masses use kg/mol.
Segment diameters use angstrom; segment energies are epsilon/k in K.

Constants: R = 8.31446261815324 J/(mol K), NA = 6.02214076e23 /mol,
kB = R/NA, and one angstrom cubed = 1e-30 m3.

For a = Ares/(RT), with temperature derivatives at fixed molar density
and composition:

    Z = 1 + rho * da/drho
    Hres/(RT) = -T * da/dT + Z - 1
    Sres_Trho/R = -T * da/dT - a
    Sres_TP/R = Sres_Trho/R + log(Z)
    Gres/(RT) = a + Z - 1 - log(Z)

Thus:

    Sres_J_mol_K == Sres_Trho_J_mol_K
    Gres_J_mol == Hres_J_mol - T*Sres_TP_J_mol_K
    Hres_J_mol - T*Sres_J_mol_K == Ares_J_mol + R*T*(Z-1)
    sum(x .* lnphi) == Gres_J_mol/(R*T)

The same-density entropy is also `-d(Ares_J_mol)/dT` at fixed density.
A state specified by T and P can report either residual convention;
the independent input variables do not fix the ideal reference state.

Source `ares` and `a_res` are dimensional J/mol; `a_reduced`, `muskT_k`,
`lnphi`, `ln_phi_k` and `hressRT` are dimensionless. Fugacity coefficients
are not activity coefficients.

Analytic pressure formulas and complex-step Helmholtz derivatives are used.
Source temperature derivatives include `kij(T)=a+b*1e-4*T`.
Explicit-parameter kij is held constant with temperature.

## Domain and failure behavior

Invalid inputs raise ArgumentError. Composition must be finite,
nonnegative, and normalized within 1e-10. Accepted rounding is normalized.
The fixed-density pressure interface accepts zero as the exact ideal limit.
Packing fractions must be below pi/(3sqrt(2)), with a numerical margin.

Pressure roots are bracketed between located extrema. Vapor selects the
least dense mechanically stable root; liquid selects the most dense.
Stable selects the lowest residual Gibbs energy among such homogeneous
roots at the same composition. This is not a global mixture stability test
or flash. A sole root serves either phase request.

Temperature inversion scans 0.001 to 1e7 K. This is a numerical search
domain, not a physical validation range. Bubble convergence requires
component fugacity equality and distinct densities; the density ratio
cutoff 1.0001 limits critical-point resolution. Numerical scans cannot
guarantee resolving arbitrarily narrow branches. Failed calculations
return `converged=false` and a message, or a clear error; the diagram driver
returns its completed prefix.

All active empirical source Cp0 correlations are retained literally,
including nitrogen's 16.8 J/(mol K) and cryogenic linear fits.
They are not general ideal-gas recommendations. Caloric calculations
report failure for nonpositive caloric or stability quantities.
Solid tables retain all measurements and transition irregularities;
both endpoints are accepted, and extrapolation is rejected.

## Examples and validation

    julia --project=. examples/demo.jl
    julia --project=. examples/binary.jl
    julia --project=. test/runtests.jl

The binary example writes liquid and vapor ASCII files with pressure in bar.
Its demonstration uses 30 grid positions; N_N2=3000 restores the source's
2999 output positions.

No tools, compilation, or tests were run during this repair.
Reasoning checks covered A.47's sign, same-density entropy as the derivative
of dimensional Helmholtz energy, both entropy identities, preservation of
Gibbs/fugacity and phase selection, and propagation through all wrappers
and failure objects. The test file provides entropy derivative checks,
all 20 public entropy comparisons, existing EOS identities, source ancillary
checks, and binary equilibrium checks for subsequent execution.