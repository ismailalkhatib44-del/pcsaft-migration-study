module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R_GAS, AVOGADRO

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const MAX_PACKING_FRACTION = 0.7404

# Universal PC-SAFT dispersion coefficients from Gross and Sadowski (2001).
# Rows correspond to powers 0:6; columns are the 0, 1, and 2 chain terms.
const A_COEFF = [
      0.91056314451539    -0.30840169182720    -0.09061483509767
      0.63612814494991     0.18605311591713     0.45278428063920
      2.68613478913903    -2.50300472586548     0.59627007280101
    -26.5473624914884     21.4197936296668     -1.72418291311787
     97.7592087835073    -65.2558853303492     -4.13021125311661
   -159.591540865600      83.3186804808856     13.7766318697211
     91.2977740839123    -33.7469229297323     -8.67284703679646
]

const B_COEFF = [
      0.72409469413165     -0.57554980753450      0.09768831158356
      2.23827918609380      0.69950955214436     -0.25575749816100
     -4.00258494846342      3.89256733895307     -9.15585615297321
    -21.0035768148465     -17.2154716477721      20.6420759743972
     26.8556413626615     192.672264465250      -38.8044300520628
    206.551338406619     -161.826461648765       93.6267740770146
   -355.602356122080     -165.207693455601      -29.6669055851473
]

const ETA_GRID = let
    logarithmic = exp.(range(log(1.0e-14), log(0.08), length=190))
    dense = collect(range(0.08, MAX_PACKING_FRACTION, length=280))
    sort(vcat(logarithmic, dense))
end

function _normalized_vector(values, name::AbstractString)
    v = Float64.(collect(values))
    isempty(v) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, v) || throw(ArgumentError("$name must contain finite values"))
    all(z -> z >= 0.0, v) || throw(ArgumentError("$name must be nonnegative"))
    total = sum(v)
    total > 0.0 || throw(ArgumentError("$name must have a positive sum"))
    return v ./ total
end

function _positive_vector(values, n::Int, name::AbstractString)
    v = Float64.(collect(values))
    length(v) == n || throw(DimensionMismatch("$name must have length $n"))
    all(isfinite, v) || throw(ArgumentError("$name must contain finite values"))
    all(z -> z > 0.0, v) || throw(ArgumentError("$name must be strictly positive"))
    return v
end

function _interaction_matrix(kij, n::Int)
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be an $n by $n matrix"))
    k = Float64.(Matrix(kij))
    all(isfinite, k) || throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(k .- transpose(k))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs(k[i, i]) for i in 1:n) <= 1.0e-10 ||
        throw(ArgumentError("kij must have a zero diagonal"))
    all((1.0 .- k) .> 0.0) ||
        throw(ArgumentError("all kij values must be less than one"))
    return k
end

function _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive and finite"))

    xx = _normalized_vector(x, "composition")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))

    mm = _positive_vector(m, n, "m")
    sigma = _positive_vector(sigma_A, n, "sigma_A")
    epsilon = _positive_vector(epsilon_K, n, "epsilon_K")
    kk = _interaction_matrix(kij, n)
    return T, xx, mm, sigma, epsilon, kk
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))
end

function _packing_factor(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    return (π / 6) * (AVOGADRO / ANGSTROM3_PER_M3) *
           sum(x .* m .* d.^3)
end

"""
Dimensionless residual molar Helmholtz energy, Ares/(nRT).

`rho_mol_m3` is molecular molar density. Segment diameters are evaluated in
angstrom and number density internally in inverse cubic angstrom.
"""
function _ares(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    rho_number = rho_mol_m3 * (AVOGADRO / ANGSTROM3_PER_M3)
    c = π / 6

    zeta0 = c * rho_number * sum(x .* m)
    zeta1 = c * rho_number * sum(x .* m .* d)
    zeta2 = c * rho_number * sum(x .* m .* d.^2)
    zeta3 = c * rho_number * sum(x .* m .* d.^3)
    one_minus_eta = one(zeta3) - zeta3
    mbar = sum(x .* m)

    ahs_segment =
        (3 * zeta1 * zeta2 / one_minus_eta +
         zeta2^3 / (zeta3 * one_minus_eta^2) +
         (zeta2^3 / zeta3^2 - zeta0) * log(one_minus_eta)) / zeta0

    ahc = mbar * ahs_segment
    for i in eachindex(x)
        delta_ii = d[i] / 2
        gii = inv(one_minus_eta) +
              3 * delta_ii * zeta2 / one_minus_eta^2 +
              2 * (delta_ii * zeta2)^2 / one_minus_eta^3
        ahc -= x[i] * (m[i] - 1) * log(gii)
    end

    invm = inv(mbar)
    chain1 = one(mbar) - invm
    chain2 = chain1 * (one(mbar) - 2 * invm)
    apar = A_COEFF[:, 1] .+ chain1 .* A_COEFF[:, 2] .+
           chain2 .* A_COEFF[:, 3]
    bpar = B_COEFF[:, 1] .+ chain1 .* B_COEFF[:, 2] .+
           chain2 .* B_COEFF[:, 3]

    I1 = sum(apar[j + 1] * zeta3^j for j in 0:6)
    I2 = sum(bpar[j + 1] * zeta3^j for j in 0:6)

    c1 = inv(
        one(zeta3) +
        mbar * (8 * zeta3 - 2 * zeta3^2) / one_minus_eta^4 +
        (one(mbar) - mbar) *
        (20 * zeta3 - 27 * zeta3^2 + 12 * zeta3^3 - 2 * zeta3^4) /
        (one_minus_eta * (2 - zeta3))^2
    )

    worktype = promote_type(typeof(T), typeof(rho_mol_m3), eltype(x))
    order1 = zero(worktype)
    order2 = zero(worktype)
    n = length(x)

    for i in 1:n, j in 1:n
        sigma_ij = (sigma[i] + sigma[j]) / 2
        epsilon_ij = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j])
        base = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
        reduced_energy = epsilon_ij / T
        order1 += base * reduced_energy
        order2 += base * reduced_energy^2
    end

    adisp = -2 * π * rho_number * I1 * order1 -
            π * rho_number * mbar * c1 * I2 * order2

    return ahc + adisp
end

function _rho_derivative_ares(T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-20 * max(1.0, abs(rho))
    value = _ares(T, complex(rho, h), x, m, sigma, epsilon, kij)
    return imag(value) / h
end

function _temperature_derivative_ares(T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-20 * max(1.0, abs(T))
    value = _ares(complex(T, h), rho, x, m, sigma, epsilon, kij)
    return imag(value) / h
end

function _zfactor(T, rho, x, m, sigma, epsilon, kij)
    return 1 + rho * _rho_derivative_ares(
        T, rho, x, m, sigma, epsilon, kij
    )
end

function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
    return rho * R_GAS * T * z
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, z)
    n = length(x)
    a = _ares(T, rho, x, m, sigma, epsilon, kij)
    partial = Vector{Float64}(undef, n)
    h = 1.0e-20

    for k in 1:n
        xc = ComplexF64.(x)
        xc[k] += complex(0.0, h)
        partial[k] = imag(
            _ares(T, rho, xc, m, sigma, epsilon, kij)
        ) / h
    end

    mean_partial = sum(x .* partial)
    return a .+ (z - 1) .+ partial .- mean_partial .- log(z)
end

function _properties_at_density(T, rho, x, m, sigma, epsilon, kij)
    eta = rho * _packing_factor(T, x, m, sigma, epsilon)
    if !(isfinite(rho) && rho > 0.0 && isfinite(eta) &&
         0.0 < eta < MAX_PACKING_FRACTION)
        return nothing
    end

    a = Float64(real(_ares(T, rho, x, m, sigma, epsilon, kij)))
    z = Float64(real(_zfactor(T, rho, x, m, sigma, epsilon, kij)))
    if !(isfinite(a) && isfinite(z) && z > 0.0)
        return nothing
    end

    a_T = _temperature_derivative_ares(
        T, rho, x, m, sigma, epsilon, kij
    )
    hres = R_GAS * T * (-T * a_T + z - 1)

    # Residual entropy on the Helmholtz (T,rho,x) reference used by the
    # supplied public material. The pressure-reference conversion would add
    # R*log(Z), but that is intentionally not part of this returned quantity.
    sres = R_GAS * (-T * a_T - a)

    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, z)

    if !(isfinite(hres) && isfinite(sres) && all(isfinite, lnphi))
        return nothing
    end

    phi = exp.(clamp.(lnphi, -700.0, 700.0))
    return (
        rho=rho,
        Z=z,
        a=a,
        Ares=R_GAS * T * a,
        Hres=hres,
        Sres=sres,
        lnphi=lnphi,
        phi=phi,
        eta=eta
    )
end

function _bisect_density(T, P, x, m, sigma, epsilon, kij,
                         lo, hi, flo, fhi)
    for _ in 1:100
        mid = (lo + hi) / 2
        fm = _pressure_raw(T, mid, x, m, sigma, epsilon, kij) - P
        if !isfinite(fm)
            hi = mid
            fhi = fm
            continue
        end
        if abs(fm) <= max(1.0e-8 * P, 1.0e-4) ||
           abs(hi - lo) <= 1.0e-11 * max(mid, 1.0)
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end
    return (lo + hi) / 2
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    eta_per_density = _packing_factor(T, x, m, sigma, epsilon)
    roots = Float64[]

    eta0 = ETA_GRID[1]
    rho0 = eta0 / eta_per_density
    f0 = _pressure_raw(T, rho0, x, m, sigma, epsilon, kij) - P

    previous_rho = rho0
    previous_f = f0

    for eta in @view ETA_GRID[2:end]
        rho = eta / eta_per_density
        f = _pressure_raw(T, rho, x, m, sigma, epsilon, kij) - P

        if isfinite(previous_f) && isfinite(f)
            if f == 0.0
                push!(roots, rho)
            elseif signbit(previous_f) != signbit(f)
                root = _bisect_density(
                    T, P, x, m, sigma, epsilon, kij,
                    previous_rho, rho, previous_f, f
                )
                if isempty(roots) ||
                   abs(root - roots[end]) > 1.0e-7 * max(root, 1.0)
                    push!(roots, root)
                end
            end
        end

        previous_rho = rho
        previous_f = f
    end

    return roots
end

function _select_density(T, P, x, m, sigma, epsilon, kij,
                         phase::AbstractString)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false, roots

    if phase == "vapor"
        return first(roots), true, roots
    elseif phase == "liquid"
        return last(roots), true, roots
    end

    scores = fill(Inf, length(roots))
    for (i, rho) in pairs(roots)
        z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
        if isfinite(z) && z > 0.0
            a = _ares(T, rho, x, m, sigma, epsilon, kij)
            scores[i] = real(a + z - 1 - log(z))
        end
    end
    index = argmin(scores)
    isfinite(scores[index]) || return NaN, false, roots
    return roots[index], true, roots
end

function _failed_state(n::Int)
    return (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        phi=fill(NaN, n),
        lnphi=fill(NaN, n),
        converged=false
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous non-associating PC-SAFT state. The phase selector is
`"stable"`, `"vapor"`, or `"liquid"`. Inputs and outputs use SI units except
for `sigma_A`, which is in angstrom, and molar mass, which is in g/mol.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, mm, sigma, epsilon, kk =
        _prepare(T_K, x, m, sigma_A, epsilon_K, kij)

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be positive and finite"))

    masses = _positive_vector(
        molar_mass_g_mol, length(xx), "molar_mass_g_mol"
    )
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    rho, root_ok, _ = _select_density(
        T, P, xx, mm, sigma, epsilon, kk, phase_name
    )
    root_ok || return _failed_state(length(xx))

    properties = _properties_at_density(
        T, rho, xx, mm, sigma, epsilon, kk
    )
    properties === nothing && return _failed_state(length(xx))

    mean_molar_mass_kg_mol = sum(xx .* masses) / 1000
    return (
        rho_mol_m3=properties.rho,
        rho_mass_kg_m3=properties.rho * mean_molar_mass_kg_mol,
        Z=properties.Z,
        Ares_J_mol=properties.Ares,
        Hres_J_mol=properties.Hres,
        Sres_J_mol_K=properties.Sres,
        phi=properties.phi,
        lnphi=properties.lnphi,
        converged=true
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate pressure and residual Helmholtz energy at a fixed molar density.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, mm, sigma, epsilon, kk =
        _prepare(T_K, x, m, sigma_A, epsilon_K, kij)

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be positive and finite"))

    eta = rho * _packing_factor(T, xx, mm, sigma, epsilon)
    if !(0.0 < eta < MAX_PACKING_FRACTION)
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            converged=false
        )
    end

    a = Float64(real(_ares(T, rho, xx, mm, sigma, epsilon, kk)))
    z = Float64(real(_zfactor(T, rho, xx, mm, sigma, epsilon, kk)))
    pressure = rho * R_GAS * T * z
    ok = isfinite(a) && isfinite(z) && isfinite(pressure) &&
         z > 0.0 && pressure > 0.0

    if !ok
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            converged=false
        )
    end

    return (
        P_Pa=pressure,
        Z=z,
        Ares_J_mol=R_GAS * T * a,
        converged=true
    )
end

function _bubble_evaluation(
    T, P, x, m, sigma, epsilon, kij, initial_y
)
    liquid_roots = _density_roots(T, P, x, m, sigma, epsilon, kij)

    # A distinct liquid-like root is required. This prevents a lone vapor or
    # supercritical root from being reported as a two-phase solution.
    length(liquid_roots) >= 2 || return nothing
    rho_liquid = last(liquid_roots)
    liquid = _properties_at_density(
        T, rho_liquid, x, m, sigma, epsilon, kij
    )
    liquid === nothing && return nothing

    y = copy(initial_y)
    y ./= sum(y)
    vapor = nothing
    sum_kx = NaN

    for iteration in 1:100
        vapor_roots = _density_roots(
            T, P, y, m, sigma, epsilon, kij
        )
        isempty(vapor_roots) && return nothing
        rho_vapor = first(vapor_roots)
        vapor = _properties_at_density(
            T, rho_vapor, y, m, sigma, epsilon, kij
        )
        vapor === nothing && return nothing

        logK = liquid.lnphi .- vapor.lnphi
        K = exp.(clamp.(logK, -100.0, 100.0))
        raw_y = x .* K
        sum_kx = sum(raw_y)
        isfinite(sum_kx) && sum_kx > 0.0 || return nothing
        target_y = raw_y ./ sum_kx

        error = maximum(abs.(target_y .- y))
        if error < 2.0e-10
            y = target_y
            vapor_roots = _density_roots(
                T, P, y, m, sigma, epsilon, kij
            )
            isempty(vapor_roots) && return nothing
            rho_vapor = first(vapor_roots)
            vapor = _properties_at_density(
                T, rho_vapor, y, m, sigma, epsilon, kij
            )
            vapor === nothing && return nothing

            K = exp.(clamp.(
                liquid.lnphi .- vapor.lnphi, -100.0, 100.0
            ))
            sum_kx = sum(x .* K)
            return (
                P=P,
                F=sum_kx - 1,
                y=y,
                rho_liquid=rho_liquid,
                rho_vapor=rho_vapor
            )
        end

        damping = iteration < 20 ? 0.55 : 0.3
        y .= (1 - damping) .* y .+ damping .* target_y
        y ./= sum(y)
    end

    return nothing
end

function _failed_bubble()
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

function _bubble_result(evaluation)
    return (
        P_Pa=evaluation.P,
        y_vapor=evaluation.y ./ sum(evaluation.y),
        rho_liquid_mol_m3=evaluation.rho_liquid,
        rho_vapor_mol_m3=evaluation.rho_vapor,
        converged=true
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by enforcing equality of component
fugacities. A failed or nonexistent subcritical two-phase solution is returned
with `converged=false`.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mm, sigma, epsilon, kk =
        _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij)

    length(x) == 2 ||
        throw(ArgumentError(
            "bubble_point requires exactly two components"
        ))
    all(z -> z > 0.0, x) ||
        throw(ArgumentError(
            "both liquid mole fractions must be positive"
        ))
    _positive_vector(molar_mass_g_mol, 2, "molar_mass_g_mol")

    pressures = exp.(range(log(10.0), log(1.0e9), length=58))
    y_guess = copy(x)
    previous = nothing
    bracket = nothing

    for P in pressures
        evaluation = _bubble_evaluation(
            T, P, x, mm, sigma, epsilon, kk, y_guess
        )
        evaluation === nothing && continue
        y_guess = evaluation.y

        if abs(evaluation.F) < 1.0e-8
            return _bubble_result(evaluation)
        end

        if previous !== nothing &&
           signbit(previous.F) != signbit(evaluation.F)
            bracket = (previous, evaluation)
            break
        end
        previous = evaluation
    end

    bracket === nothing && return _failed_bubble()
    lower, upper = bracket

    for _ in 1:70
        Pmid = sqrt(lower.P * upper.P)
        ymid = (lower.y .+ upper.y) ./ 2
        evaluation = _bubble_evaluation(
            T, Pmid, x, mm, sigma, epsilon, kk, ymid
        )
        evaluation === nothing && return _failed_bubble()

        if abs(evaluation.F) < 1.0e-9 ||
           abs(upper.P - lower.P) <= 1.0e-9 * Pmid
            return _bubble_result(evaluation)
        end

        if signbit(evaluation.F) == signbit(lower.F)
            lower = evaluation
        else
            upper = evaluation
        end
    end

    best = abs(lower.F) <= abs(upper.F) ? lower : upper
    if abs(best.F) <= 1.0e-6
        return _bubble_result(best)
    end
    return _failed_bubble()
end

end