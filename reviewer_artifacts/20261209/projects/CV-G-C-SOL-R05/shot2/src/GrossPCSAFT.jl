module GrossPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_LIMIT = 0.7405

const A_COEFF = [
     0.91056314451539   -0.30840169182720   -0.09061483509767
     0.63612814494991    0.18605311591713    0.45278428063920
     2.68613478913903   -2.50300472586548    0.59627007280101
   -26.5473624914884    21.4197936296668    -1.72418291311787
    97.7592087835073   -65.2558853303492    -4.13021125311661
  -159.591540865600     83.3186804808856    13.7766318697211
    91.2977740839123   -33.7469229297323    -8.67284703679646
]

const B_COEFF = [
     0.72409469413165   -0.57554980753450     0.09768831158356
     2.23827918609380    0.69950955214436    -0.25575749816100
    -4.00258494846342    3.89256733895307    -9.15585615297321
   -21.0035768148465   -17.2154716477721     20.6420759743972
    26.8556413626615   192.672264465250     -38.8044300520629
   206.551338406619   -161.826461648765      93.6267740770148
  -355.602356122079   -165.207693455561     -29.6669055851473
]

struct ModelData
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function normalized_composition(x, n::Int)
    length(x) == n ||
        throw(DimensionMismatch("composition length must equal component count"))
    y = Float64.(collect(x))
    all(isfinite, y) ||
        throw(ArgumentError("composition must contain finite values"))
    all(v -> v >= 0.0, y) ||
        throw(ArgumentError("composition cannot contain negative values"))
    total = sum(y)
    total > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    y ./= total
    return y
end

function make_model(m, sigma_A, epsilon_K, kij)
    n = length(m)
    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(sigma_A) == n ||
        throw(DimensionMismatch("sigma_A length must equal component count"))
    length(epsilon_K) == n ||
        throw(DimensionMismatch("epsilon_K length must equal component count"))

    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))

    all(isfinite, mv) && all(v -> v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers m must be finite and positive"))
    all(isfinite, sv) && all(v -> v > 0.0, sv) ||
        throw(ArgumentError("all sigma_A values must be finite and positive"))
    all(isfinite, ev) && all(v -> v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be finite and positive"))

    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    kv = Float64.(Matrix(kij))
    all(isfinite, kv) ||
        throw(ArgumentError("kij must contain finite values"))

    for i in 1:n
        abs(kv[i, i]) <= 1e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        for j in 1:n
            isapprox(kv[i, j], kv[j, i]; atol=1e-12, rtol=1e-12) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return ModelData(mv, sv, ev, kv)
end

function validate_molar_mass(molar_mass_g_mol, n::Int)
    length(molar_mass_g_mol) == n ||
        throw(DimensionMismatch(
            "molar_mass_g_mol length must equal component count"
        ))
    values = Float64.(collect(molar_mass_g_mol))
    all(isfinite, values) && all(v -> v > 0.0, values) ||
        throw(ArgumentError("all molar masses must be finite and positive"))
    return values
end

function temperature_quantities(
    T::Float64,
    x::Vector{Float64},
    model::ModelData,
)
    d = model.sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* model.epsilon ./ T))
    mbar = sum(x .* model.m)

    n = length(x)
    sigmaij = Matrix{Float64}(undef, n, n)
    epsilonij = similar(sigmaij)

    for i in 1:n, j in 1:n
        sigmaij[i, j] = 0.5 * (model.sigma[i] + model.sigma[j])
        epsilonij[i, j] =
            sqrt(model.epsilon[i] * model.epsilon[j]) *
            (1.0 - model.kij[i, j])
    end

    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    a = Vector{Float64}(undef, 7)
    b = similar(a)

    for q in 1:7
        a[q] =
            A_COEFF[q, 1] +
            f1 * A_COEFF[q, 2] +
            f2 * A_COEFF[q, 3]
        b[q] =
            B_COEFF[q, 1] +
            f1 * B_COEFF[q, 2] +
            f2 * B_COEFF[q, 3]
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        common =
            x[i] * x[j] * model.m[i] * model.m[j] * sigmaij[i, j]^3
        reduced_energy = epsilonij[i, j] / T
        order1 += common * reduced_energy
        order2 += common * reduced_energy^2
    end

    return d, mbar, a, b, order1, order2
end

function core(
    T::Float64,
    rho_mol::Float64,
    x::Vector{Float64},
    model::ModelData,
)
    T > 0.0 ||
        throw(DomainError(T, "temperature must be positive"))
    rho_mol > 0.0 ||
        throw(DomainError(rho_mol, "molar density must be positive"))

    d, mbar, acoef, bcoef, order1, order2 =
        temperature_quantities(T, x, model)

    rho_num = rho_mol * N_A * 1e-30
    prefactor = pi * rho_num / 6.0
    z0 = prefactor * sum(x .* model.m)
    z1 = prefactor * sum(x .* model.m .* d)
    z2 = prefactor * sum(x .* model.m .* d.^2)
    z3 = prefactor * sum(x .* model.m .* d.^3)
    eta = z3

    eta < ETA_LIMIT ||
        throw(DomainError(
            eta,
            "packing fraction must be below $ETA_LIMIT",
        ))
    eta > 0.0 ||
        throw(DomainError(eta, "packing fraction must be positive"))

    one_minus = 1.0 - eta
    log_one_minus = log1p(-eta)

    ahs = (
        3.0 * z1 * z2 / one_minus +
        z2^3 / (z3 * one_minus^2) +
        (z2^3 / z3^2 - z0) * log_one_minus
    ) / z0

    n = length(x)
    gij = Matrix{Float64}(undef, n, n)
    dg_deta = similar(gij)
    z2_eta = z2 / eta

    for i in 1:n, j in 1:n
        dij = d[i] * d[j] / (d[i] + d[j])
        q = dij * z2

        gij[i, j] =
            1.0 / one_minus +
            3.0 * dij * z2 / one_minus^2 +
            2.0 * q^2 / one_minus^3

        dg_deta[i, j] =
            1.0 / one_minus^2 +
            3.0 * dij * z2_eta *
            (1.0 / one_minus^2 + 2.0 * eta / one_minus^3) +
            4.0 * dij^2 * z2_eta^2 * eta / one_minus^3 +
            6.0 * dij^2 * z2_eta^2 * eta^2 / one_minus^4
    end

    ahc = mbar * ahs
    zchain = 0.0

    for i in 1:n
        ahc -= x[i] * (model.m[i] - 1.0) * log(gij[i, i])
        zchain +=
            x[i] *
            (1.0 - model.m[i]) *
            eta *
            dg_deta[i, i] /
            gij[i, i]
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0

    for j in 0:6
        power = eta^j
        I1 += acoef[j + 1] * power
        I2 += bcoef[j + 1] * power
        d_eta_I1 += acoef[j + 1] * (j + 1) * power
        d_eta_I2 += bcoef[j + 1] * (j + 1) * power
    end

    cden =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / one_minus^4 +
        (1.0 - mbar) *
        (
            20.0 * eta -
            27.0 * eta^2 +
            12.0 * eta^3 -
            2.0 * eta^4
        ) / ((one_minus * (2.0 - eta))^2)

    c1 = 1.0 / cden
    c2 = -c1^2 * (
        mbar *
        (-4.0 * eta^2 + 20.0 * eta + 8.0) /
        one_minus^5 +
        (1.0 - mbar) *
        (
            2.0 * eta^3 +
            12.0 * eta^2 -
            48.0 * eta +
            40.0
        ) / ((one_minus * (2.0 - eta))^3)
    )

    adisp =
        -2.0 * pi * rho_num * I1 * order1 -
        pi * rho_num * mbar * c1 * I2 * order2

    zhs = mbar * (
        eta / one_minus +
        3.0 * z1 * z2 / (z0 * one_minus^2) +
        z2^3 * (3.0 - eta) / (z0 * one_minus^3)
    )

    zdisp =
        -2.0 * pi * rho_num * d_eta_I1 * order1 -
        pi * rho_num * order2 * mbar *
        (c2 * I2 * eta + c1 * d_eta_I2)

    ares = ahc + adisp
    Z = 1.0 + zhs + zchain + zdisp

    return (ares=ares, Z=Z, eta=eta)
end

function max_density(
    T::Float64,
    x::Vector{Float64},
    model::ModelData,
)
    d =
        model.sigma .*
        (1.0 .- 0.12 .* exp.(-3.0 .* model.epsilon ./ T))
    segment_volume = sum(x .* model.m .* d.^3)

    return (
        (0.999 * ETA_LIMIT) *
        6.0 /
        (pi * segment_volume) /
        (N_A * 1e-30)
    )
end

function pressure_value(
    T::Float64,
    rho::Float64,
    x::Vector{Float64},
    model::ModelData,
)
    c = core(T, rho, x, model)
    return c.Z * rho * R * T, c
end

function density_roots(
    T::Float64,
    P::Float64,
    x::Vector{Float64},
    model::ModelData,
)
    ideal = P / (R * T)
    lower = max(ideal * 1e-7, 1e-8)
    upper = max_density(T, x, model)
    lower < upper || return Float64[]

    points = exp.(range(log(lower), log(upper), length=280))
    roots = Float64[]
    previous_rho = points[1]
    previous_f = try
        pressure_value(T, previous_rho, x, model)[1] - P
    catch
        NaN
    end

    for index in 2:length(points)
        current_rho = points[index]
        current_f = try
            pressure_value(T, current_rho, x, model)[1] - P
        catch
            NaN
        end

        if isfinite(previous_f) && isfinite(current_f)
            if previous_f == 0.0
                push!(roots, previous_rho)
            elseif current_f == 0.0 ||
                   signbit(previous_f) != signbit(current_f)
                lo = previous_rho
                hi = current_rho
                flo = previous_f

                for _ in 1:100
                    mid = sqrt(lo * hi)
                    fmid = pressure_value(T, mid, x, model)[1] - P

                    if abs(fmid) <= max(1e-8 * P, 1e-4)
                        lo = mid
                        hi = mid
                        break
                    elseif signbit(fmid) == signbit(flo)
                        lo = mid
                        flo = fmid
                    else
                        hi = mid
                    end

                    abs(hi - lo) <= 1e-11 * mid && break
                end

                root = sqrt(lo * hi)
                if isempty(roots) ||
                   abs(root - roots[end]) > 1e-7 * root
                    push!(roots, root)
                end
            end
        end

        previous_rho = current_rho
        previous_f = current_f
    end

    return roots
end

function choose_density(
    T::Float64,
    P::Float64,
    x::Vector{Float64},
    model::ModelData,
    phase::String,
)
    roots = density_roots(T, P, x, model)
    isempty(roots) && return nothing

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    elseif phase == "stable"
        best = roots[1]
        best_g = Inf

        for rho in roots
            c = core(T, rho, x, model)
            c.Z > 0.0 || continue
            reduced_g = log(rho) + c.ares + c.Z - 1.0

            if reduced_g < best_g
                best_g = reduced_g
                best = rho
            end
        end

        return best
    else
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))
    end
end

function log_temperature_derivative(
    T::Float64,
    rho::Float64,
    x::Vector{Float64},
    model::ModelData,
)
    h = 2e-4
    fm2 = core(T * exp(-2h), rho, x, model).ares
    fm1 = core(T * exp(-h), rho, x, model).ares
    fp1 = core(T * exp(h), rho, x, model).ares
    fp2 = core(T * exp(2h), rho, x, model).ares

    return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
end

function residual_chemical_potentials(
    T::Float64,
    rho::Float64,
    x::Vector{Float64},
    model::ModelData,
)
    ncomp = length(x)
    volume = 1.0 / rho

    function total_residual_helmholtz(amounts::Vector{Float64})
        ntotal = sum(amounts)
        ntotal > 0.0 || return NaN
        composition = amounts ./ ntotal
        density = ntotal / volume
        return ntotal * core(T, density, composition, model).ares
    end

    base = copy(x)
    f0 = total_residual_helmholtz(base)
    mu = Vector{Float64}(undef, ncomp)

    for k in 1:ncomp
        step = min(1e-6, max(1e-8, 0.2 * base[k]))

        if base[k] > 1.1 * step
            plus = copy(base)
            minus = copy(base)
            plus[k] += step
            minus[k] -= step

            mu[k] =
                (
                    total_residual_helmholtz(plus) -
                    total_residual_helmholtz(minus)
                ) / (2.0 * step)
        else
            plus1 = copy(base)
            plus2 = copy(base)
            plus1[k] += step
            plus2[k] += 2.0 * step

            mu[k] =
                (
                    -3.0 * f0 +
                    4.0 * total_residual_helmholtz(plus1) -
                    total_residual_helmholtz(plus2)
                ) / (2.0 * step)
        end
    end

    return mu
end

function phase_properties(
    T::Float64,
    P::Float64,
    x::Vector{Float64},
    model::ModelData,
    phase::String,
)
    rho = choose_density(T, P, x, model, phase)
    rho === nothing && return nothing

    c = core(T, rho, x, model)
    if !(isfinite(c.Z) && c.Z > 0.0)
        return nothing
    end

    mu = residual_chemical_potentials(T, rho, x, model)
    lnphi = mu .- log(c.Z)

    return (rho=rho, core=c, lnphi=lnphi)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Inputs are K,
mol/m³, mole fractions, segment number, angstrom, kelvin, and a symmetric
dimensionless interaction matrix.
"""
function evaluate_pressure(
    T_K,
    rho_mol_m3,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij,
)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)

    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be finite and positive"))
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError(
            "rho_mol_m3 must be finite and positive"
        ))

    model = make_model(m, sigma_A, epsilon_K, kij)
    composition = normalized_composition(x, length(model.m))
    c = core(T, rho, composition, model)
    pressure = c.Z * rho * R * T
    ok =
        isfinite(pressure) &&
        isfinite(c.ares) &&
        isfinite(c.Z)

    return (
        P_Pa=pressure,
        Z=c.Z,
        Ares_J_mol=c.ares * R * T,
        converged=ok,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`.
"""
function evaluate_state(
    T_K,
    P_Pa,
    x,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
    phase,
)
    T = Float64(T_K)
    P = Float64(P_Pa)

    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be finite and positive"))
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    model = make_model(m, sigma_A, epsilon_K, kij)
    composition = normalized_composition(x, length(model.m))
    molar_masses =
        validate_molar_mass(molar_mass_g_mol, length(model.m))

    phase_name = lowercase(string(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    props = phase_properties(T, P, composition, model, phase_name)

    if props === nothing
        return (
            rho_mol_m3=NaN,
            molar_density_mol_m3=NaN,
            mass_density_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=fill(NaN, length(composition)),
            phi=fill(NaN, length(composition)),
            converged=false,
        )
    end

    c = props.core
    qT = log_temperature_derivative(
        T,
        props.rho,
        composition,
        model,
    )
    hres = R * T * (-qT + c.Z - 1.0)

    # The public/legacy convention is the residual entropy at the
    # state's temperature and molar density:
    # Sres/R = -T*(∂ares/∂T)_rho - ares.
    # No additional ideal-gas pressure-coordinate term R*ln(Z) is
    # included in this returned property.
    sres = R * (-qT - c.ares)

    pressure_check = c.Z * props.rho * R * T
    mean_molar_mass_g_mol = sum(composition .* molar_masses)
    mass_density = props.rho * mean_molar_mass_g_mol / 1000.0

    ok =
        all(isfinite, props.lnphi) &&
        isfinite(hres) &&
        isfinite(sres) &&
        isfinite(mass_density) &&
        abs(pressure_check - P) <= max(2e-7 * P, 0.1)

    return (
        rho_mol_m3=props.rho,
        molar_density_mol_m3=props.rho,
        mass_density_kg_m3=mass_density,
        Z=c.Z,
        Ares_J_mol=c.ares * R * T,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        lnphi=props.lnphi,
        phi=exp.(props.lnphi),
        converged=ok,
    )
end

function bubble_residual(
    T::Float64,
    P::Float64,
    x::Vector{Float64},
    model::ModelData,
    y_initial::Vector{Float64},
)
    liquid = phase_properties(T, P, x, model, "liquid")
    liquid === nothing && return nothing

    y = normalized_composition(y_initial, 2)
    vapor = nothing
    residual = NaN

    for _ in 1:60
        vapor = phase_properties(T, P, y, model, "vapor")
        vapor === nothing && return nothing

        logK = liquid.lnphi .- vapor.lnphi
        maximum(abs, logK) < 700.0 || return nothing
        terms = x .* exp.(logK)
        total = sum(terms)
        isfinite(total) && total > 0.0 || return nothing

        ynew = terms ./ total
        residual = log(total)

        if maximum(abs.(ynew .- y)) < 2e-10
            y = ynew
            vapor = phase_properties(T, P, y, model, "vapor")
            vapor === nothing && return nothing
            terms =
                x .* exp.(liquid.lnphi .- vapor.lnphi)
            residual = log(sum(terms))
            break
        end

        y = normalized_composition(
            0.35 .* y .+ 0.65 .* ynew,
            2,
        )
    end

    vapor === nothing && return nothing
    liquid.rho > vapor.rho * 1.00001 || return nothing

    return (
        residual=residual,
        y=y,
        liquid=liquid,
        vapor=vapor,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equality of component
fugacities. Pressure is returned in Pa and densities in mol/m³.
"""
function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be finite and positive"))

    model = make_model(m, sigma_A, epsilon_K, kij)
    length(model.m) == 2 ||
        throw(ArgumentError(
            "bubble_point requires exactly two components"
        ))

    x = normalized_composition(x_liquid, 2)
    validate_molar_mass(molar_mass_g_mol, 2)

    pressures =
        exp.(range(log(100.0), log(1.0e9), length=100))
    previous = nothing
    bracket = nothing

    for P in pressures
        result = bubble_residual(T, P, x, model, copy(x))
        result === nothing && continue

        if abs(result.residual) < 2e-8
            return (
                P_Pa=P,
                y_vapor=result.y,
                rho_liquid_mol_m3=result.liquid.rho,
                rho_vapor_mol_m3=result.vapor.rho,
                converged=true,
            )
        end

        if previous !== nothing &&
           signbit(previous.result.residual) !=
           signbit(result.residual)
            bracket = (
                lo=previous.P,
                hi=P,
                rlo=previous.result.residual,
            )
            break
        end

        previous = (P=P, result=result)
    end

    if bracket === nothing
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false,
        )
    end

    lo = bracket.lo
    hi = bracket.hi
    rlo = bracket.rlo
    best = nothing
    pmid = sqrt(lo * hi)

    for _ in 1:70
        pmid = sqrt(lo * hi)
        result = bubble_residual(T, pmid, x, model, copy(x))

        if result === nothing
            pmid = (lo + hi) / 2.0
            result =
                bubble_residual(T, pmid, x, model, copy(x))
            result === nothing && break
        end

        best = result

        if abs(result.residual) < 2e-9 ||
           abs(log(hi / lo)) < 2e-9
            break
        elseif signbit(result.residual) == signbit(rlo)
            lo = pmid
            rlo = result.residual
        else
            hi = pmid
        end
    end

    if best === nothing
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false,
        )
    end

    converged =
        abs(best.residual) < 2e-6 &&
        best.liquid.rho > best.vapor.rho * 1.00001

    return (
        P_Pa=pmid,
        y_vapor=best.y ./ sum(best.y),
        rho_liquid_mol_m3=best.liquid.rho,
        rho_vapor_mol_m3=best.vapor.rho,
        converged=converged,
    )
end

end