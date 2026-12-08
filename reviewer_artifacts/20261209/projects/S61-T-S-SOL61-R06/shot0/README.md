# TitanPCSAFT

Self-contained Julia implementation of non-associating PC-SAFT, using the supplied Gross–Sadowski equations and Titan Fortran implementation. Only Julia Base and standard libraries are required. Component parameters are explicit; there is no database lookup.

From this directory, start `julia --project=.` and enter:

    using TitanPCSAFT

    x = [0.2, 0.8]
    m = [1.2414, 1.0]
    sigma = [3.2992, 3.7039]
    epsilon = [89.223, 150.030]
    masses = [28.0134, 16.0425]
    kij = [0.0 0.03; 0.03 0.0]

    liquid = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                            masses, kij, "liquid")
    vapor = evaluate_state(90.0, 150000.0, x, m, sigma, epsilon,
                           masses, kij, "vapor")

    pressure = evaluate_pressure(90.0, liquid.rho_mol_m3,
                                 x, m, sigma, epsilon, kij)

    bubble = bubble_point(110.0, x, m, sigma, epsilon, masses, kij)
    if bubble.converged
        println((bubble.P_Pa, bubble.y_vapor))
    else
        println(bubble.reason)
    end

For a pure fluid, supply one-element vectors and `zeros(1,1)` for `kij`.

Inputs use K, Pa, angstrom for `sigma_A`, K for `epsilon_K = epsilon/kB`, and g/mol for the explicitly named molar mass argument. Density outputs use mol/m³ and kg/m³; energies use J/mol and entropies J/(mol K). The required gas constant is `R = 8.31446261815324`; Avogadro's constant is `NA = 6.02214076e23 mol⁻¹`. The equivalent Boltzmann constant is `R/NA`. One angstrom is `1e-10 m`.

`x` must be nonnegative and sum to one within `1e-8`; roundoff within that tolerance is normalized. All parameter vectors must have matching lengths, and all component parameters must be finite and positive. Segment numbers below one are permitted. The interaction matrix must be finite, symmetric, and have zero diagonal. Negative interaction parameters are permitted. Inputs are copied, and calculations have no mutable global state.

`evaluate_state` finds mechanically stable pressure roots below the closest-packing fraction, π/(3√2). `"vapor"` chooses the smallest density and `"liquid"` the largest. Both names select the same root when only one exists. `"stable"` minimizes homogeneous molar Gibbs energy among these roots at the supplied composition; it does not perform a mixture flash or test stability against composition splitting.

`evaluate_pressure` also permits mechanically unstable homogeneous densities and negative calculated pressures. Zero density returns the vacuum limit. Invalid inputs raise descriptive errors. Failure to find an admissible pressure root raises `ConvergenceError`. A failed bubble calculation returns `converged=false` and NaN outputs; inspect this flag before using results.

The binary bubble solver equates both component fugacities, selects the liquid and vapor density branches, and excludes the trivial single-phase solution. Pure endpoints use saturation calculated from the EOS. Numerical searches are bounded and can fail near critical points, for extremely asymmetric systems, or when no vapor-liquid equilibrium exists.

## Entropy convention

The supplied public entropy values use an ideal gas at the same temperature and density. Accordingly, the required `Sres_J_mol_K` is

    Sres(T,rho) / R = -a - T * (∂a/∂T)_rho,x

where `a = Ares/(RT)`. This convention satisfies

    Hres = Ares + T*Sres(T,rho) + RT*(Z-1).

The additional `Sres_PT_J_mol_K` uses an ideal gas at the same temperature and pressure:

    Sres(P,T) = Sres(T,rho) + R*log(Z).

It satisfies `Gres = Hres - T*Sres(P,T)`. These are the two references distinguished in Gross–Sadowski equations A.47–A.50. `lnphi` and `Gres_J_mol` use the pressure reference.

Association, polar interactions, empirical solid heat capacities, and the legacy ideal-gas heat-capacity fits are outside this project's scope.

## Verification and submission

Run the included tests with:

    julia --project=. -e 'using Pkg; Pkg.test()'

Tests cover all 20 supplied public states, pressure round trips, thermodynamic derivative identities, composition derivatives of extensive Helmholtz energy, the ideal limit, input rejection, and binary fugacity equality.

This artifact was produced under the tool-free envelope. No compilation or tests were executed. Reasoning-based self-review checked coefficient transcription, mixing rules, density conversions, entropy references, fixed-density temperature derivatives, independent composition derivatives, root selection, and rejection of single-phase bubble solutions.

The interoperability manifest is `submission.toml`; its entry file is `src/TitanPCSAFT.jl`, defining module `TitanPCSAFT`.

Scientific provenance: Gross and Sadowski (2001), *Industrial & Engineering Chemistry Research* 40, 1244–1260, DOI 10.1021/ie0003887; Daniel Cordier's supplied PC-SAFT Titan Fortran implementation; and Cordier et al. (2021), *Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers*.