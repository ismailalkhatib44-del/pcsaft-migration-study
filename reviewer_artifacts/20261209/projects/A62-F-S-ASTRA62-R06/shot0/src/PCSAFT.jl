module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const PACK = (pi / 6) * NA * 1.0e-30
const ETA_MAX = pi / (3 * sqrt(2.0))
const CS_STEP = 1.0e-20

# Pure fluids use an identical second component with zero mole fraction.
# This keeps the thermodynamic kernel identical for both system sizes.
struct Model
    n::Int
    m::NTuple{2,Float64}
    sigma::NTuple{2,Float64}
    energy::NTuple{2,Float64}
    cross_energy::Float64
    pair_volume::NTuple{3,Float64}
end

function _positive(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    a = Float64(v)
    isfinite(a) && a > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return a
end

function _checkvector(v, n, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    length(v) == n || throw(DimensionMismatch("$label must have length $n"))
    return nothing
end

function _parameter(v, n, label)
    _checkvector(v, n, label)
    a = _positive(v[1], label)
    b = n == 1 ? a : _positive(v[2], label)
    return (a, b)
end

function _model(m, sigma_A, epsilon_K, kij)
    (m isa AbstractVector || m isa Tuple) ||
        throw(ArgumentError("m must be a vector"))
    n = length(m)
    n in (1, 2) || throw(ArgumentError("expected one or two components"))
    mm = _parameter(m, n, "m")
    ss = _parameter(sigma_A, n, "sigma_A")
    ee = _parameter(epsilon_K, n, "epsilon_K")
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be $n by $n"))
    for i in 1:n, j in 1:n
        k = kij[i, j]
        k isa Real && isfinite(Float64(k)) ||
            throw(ArgumentError("kij must contain finite real numbers"))
        if i == j
            iszero(k) || throw(ArgumentError("kij must have zero diagonal"))
        end
    end
    k12 = 0.0
    if n == 2
        a = Float64(kij[1, 2])
        b = Float64(kij[2, 1])
        isapprox(a, b; rtol=1.0e-12, atol=1.0e-14) ||
            throw(ArgumentError("kij must be symmetric"))
        k12 = (a + b) / 2
    end
    cross = sqrt(ee[1]) * sqrt(ee[2]) * (1 - k12)
    volumes = (mm[1]^2 * ss[1]^3,
               2 * mm[1] * mm[2] * ((ss[1] + ss[2]) / 2)^3,
               mm[2]^2 * ss[2]^3)
    all(isfinite, volumes) && isfinite(cross) ||
        throw(ArgumentError("component parameters exceed numerical range"))
    return Model(n, mm, ss, ee, cross, volumes)
end

function _composition(x, n)
    _checkvector(x, n, "composition")
    for z in x
        z isa Real && isfinite(Float64(z)) && 0 <= z <= 1 ||
            throw(ArgumentError("mole fractions must be finite and in [0,1]"))
    end
    a = Float64(x[1])
    b = n == 1 ? 0.0 : Float64(x[2])
    total = a + b
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return (a / total, b / total)
end

include("helmholtz.jl")
include("density.jl")
include("bubble.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous PC-SAFT at a specified molar density. Zero density
returns the ideal-gas limit. Mechanical stability is not imposed here.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    t = _positive(T_K, "temperature")
    c = _model(m, sigma_A, epsilon_K, kij)
    z = _composition(x, c.n)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    s = _mix(c, t, z)
    eta = rho * s.scale
    0.0 <= eta <= ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the physical range"))
    a = _helm(s, eta)
    Z = 1 + _zr(s, eta)
    p = rho * R * t * Z
    A = R * t * a
    all(isfinite, (p, Z, A)) || error("nonfinite pressure calculation")
    return (P_Pa=p, Z=Z, Ares_J_mol=A, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol,
                   kij, phase)

Solve the homogeneous equation of state. Phase may be "stable", "vapor"
or "liquid". The returned Sres_J_mol_K uses the equal-T,V ideal reference
of the supplied public data. Sres_TP_J_mol_K uses equal T,P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    t = _positive(T_K, "temperature")
    p = _positive(P_Pa, "pressure")
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor or liquid"))
    c = _model(m, sigma_A, epsilon_K, kij)
    mass = _parameter(molar_mass_g_mol, c.n, "molar_mass_g_mol")
    z = _composition(x, c.n)
    s = _mix(c, t, z)
    target = p * s.scale / (R * t)
    isfinite(target) && target > 0 ||
        throw(ArgumentError("pressure is outside numerical range"))
    roots = _roots(s, target, _branches(s))
    isempty(roots) && error("no mechanically stable density root in the physical range")
    eta = _select(s, roots, target, phase)
    rho = eta / s.scale
    Z = target / eta
    a = _helm(s, eta)
    ta = _temperature_derivative(c, t, z, rho)
    ax = c.n == 1 ? 0.0 : _ax(c, t, z, rho)
    lp = _logphi(a, Z, z, ax)
    lnphi = c.n == 1 ? [lp[1]] : [lp[1], lp[2]]
    A = R * t * a
    H = R * t * (Z - 1 - ta)
    Sv = -R * (a + ta)
    Sp = Sv + R * log(Z)
    density_mass = rho * (z[1] * mass[1] + z[2] * mass[2]) * 1.0e-3
    all(isfinite, (rho, Z, A, H, Sv, Sp, density_mass)) &&
        all(isfinite, lnphi) || error("nonfinite homogeneous state")
    return (rho_mol_m3=rho, rho_kg_m3=density_mass, Z=Z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=Sv,
            Sres_TP_J_mol_K=Sp, lnphi=lnphi, converged=true)
end

end