# Non-associating PC-SAFT, Gross and Sadowski (2001), Appendix A.
# Each row contains the coefficients with subscripts 0, 1, and 2.
const A_COEFF = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)

const B_COEFF = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    pair1::Matrix{Float64}
    pair2::Matrix{Float64}
end

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _vector(value, label)
    value isa AbstractVector ||
        throw(ArgumentError("$label must be a vector"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$label must contain real numbers"))
    v = Float64.(collect(value))
    all(isfinite, v) ||
        throw(ArgumentError("$label must contain finite numbers"))
    return v
end

function _parameters(x, m, sigma_A, epsilon_K, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma_A, "sigma_A")
    ee = _vector(epsilon_K, "epsilon_K")
    n = length(xx)
    1 <= n <= 2 ||
        throw(ArgumentError("one or two components are required"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("all component vectors must have the same length"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    isfinite(sx) && sx > 0.0 && abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    # Remove only floating-point normalization error; do not normalize
    # arbitrary concentrations or normalize internal composition derivatives.
    xx ./= sx
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v >= 0.0, ee) ||
        throw(ArgumentError("segment energies must be nonnegative"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            q = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = q
            kk[j, i] = q
        end
    end

    p1 = zeros(n, n)
    p2 = zeros(n, n)
    for i in 1:n, j in 1:n
        sij = (ss[i] + ss[j]) / 2.0
        eij = sqrt(ee[i]) * sqrt(ee[j]) * (1.0 - kk[i, j])
        factor = mm[i] * mm[j] * sij^3
        p1[i, j] = factor * eij
        p2[i, j] = factor * eij^2
    end
    all(isfinite, p1) && all(isfinite, p2) ||
        throw(ArgumentError("component parameters overflow floating-point arithmetic"))
    return xx, Parameters(mm, ss, ee, kk, p1, p2)
end

function _masses(molar_mass_g_mol, n)
    masses = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(masses) == n ||
        throw(DimensionMismatch("molar mass vector has the wrong length"))
    all(v -> v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    return masses
end

# T and x may be complex internally for complex-step differentiation.
# No normalization, absolute values, or real-part projections belong here.
function _prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    moments = ntuple(j -> sum(x[i] * p.m[i] * d[i]^(j - 1)
                              for i in 1:n), 4)
    mb = moments[1]
    f1 = (mb - 1.0) / mb
    f2 = f1 * (mb - 2.0) / mb
    a = ntuple(j -> A_COEFF[j][1] + f1 * A_COEFF[j][2] +
                   f2 * A_COEFF[j][3], 7)
    b = ntuple(j -> B_COEFF[j][1] + f1 * B_COEFF[j][2] +
                   f2 * B_COEFF[j][3], 7)
    e1 = zero(T + x[1])
    e2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        e1 += x[i] * x[j] * p.pair1[i, j]
        e2 += x[i] * x[j] * p.pair2[i, j]
    end
    e1 /= T
    e2 /= T^2
    # rho_mol_m3 = eta * density_scale
    density_scale = 6.0 / (pi * NUMBER_DENSITY_FACTOR * moments[4])
    return (T=T, x=x, m=p.m, d=d, moments=moments, mb=mb,
            a=a, b=b, e1=e1, e2=e2, density_scale=density_scale)
end

function _core(c, eta)
    s0, s1, s2, s3 = c.moments
    t = 1.0 - eta
    zeta2 = eta * s2 / s3

    # Algebraic rearrangement of A.6 and A.26 removes divisions by
    # density. log1p also preserves the dilute and zero-density limits.
    r12 = s1 * s2 / (s0 * s3)
    r23 = s2^3 / (s0 * s3^2)
    ahs = 3.0 * r12 * eta / t + r23 * eta / t^2 +
          (r23 - 1.0) * log1p(-eta)
    zhs = eta / t + 3.0 * r12 * eta / t^2 +
          r23 * eta^2 * (3.0 - eta) / t^3

    ahc = c.mb * ahs
    zhc = c.mb * zhs
    for i in eachindex(c.x)
        halfd = c.d[i] / 2.0
        gm1 = eta / t + 3.0 * halfd * zeta2 / t^2 +
              2.0 * halfd^2 * zeta2^2 / t^3
        rhodg = eta / t^2 +
                halfd * (3.0 * zeta2 / t^2 + 6.0 * zeta2 * eta / t^3) +
                halfd^2 * (4.0 * zeta2^2 / t^3 +
                            6.0 * zeta2^2 * eta / t^4)
        chain = c.x[i] * (c.m[i] - 1.0)
        ahc -= chain * log1p(gm1)
        zhc -= chain * rhodg / (1.0 + gm1)
    end

    i1 = zero(eta + c.mb)
    i2 = zero(eta + c.mb)
    di1 = zero(eta + c.mb)
    di2 = zero(eta + c.mb)
    for j in 7:-1:1
        i1 = i1 * eta + c.a[j]
        i2 = i2 * eta + c.b[j]
        # Derivatives of eta*I with respect to eta.
        di1 = di1 * eta + j * c.a[j]
        di2 = di2 * eta + j * c.b[j]
    end

    c1 = inv(1.0 + c.mb * (8.0 * eta - 2.0 * eta^2) / t^4 +
             (1.0 - c.mb) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (t^2 * (2.0 - eta)^2))
    c2 = -c1^2 * (
        c.mb * (-4.0 * eta^2 + 20.0 * eta + 8.0) / t^5 +
        (1.0 - c.mb) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (t^3 * (2.0 - eta)^3)
    )

    number_density = eta * c.density_scale * NUMBER_DENSITY_FACTOR
    adisp = -2.0 * pi * number_density * i1 * c.e1 -
            pi * number_density * c.mb * c1 * i2 * c.e2
    zdisp = -2.0 * pi * number_density * di1 * c.e1 -
            pi * number_density * c.mb *
            (c1 * di2 + c2 * eta * i2) * c.e2

    alpha = ahc + adisp
    zr = zhc + zdisp
    Z = 1.0 + zr
    pressure = R * c.T * c.density_scale * eta * Z
    return (alpha=alpha, Z=Z, Zres=zr, P=pressure,
            alpha_hc=ahc, alpha_disp=adisp)
end

function _slope(c, eta)
    # Analytic complex-step derivative of pressure at fixed T and x.
    h = 1.0e-20
    return imag(_core(c, complex(eta, h)).P) / h
end

function _chemical(T, rho, x, p, c)
    base = _core(c, rho / c.density_scale)
    n = length(x)
    if n == 1
        return (mu=[base.alpha + base.Zres], base=base)
    end
    gradient = zeros(n)
    h = 1.0e-20
    for k in 1:n
        perturbed = ComplexF64.(x)
        perturbed[k] += complex(0.0, h)
        cc = _prepare(T, perturbed, p)
        gradient[k] = imag(_core(cc, rho / cc.density_scale).alpha) / h
    end
    common = base.alpha + base.Zres - sum(x .* gradient)
    # Differentiating A.4 here automatically includes the explicit
    # -(m_k-1)*log(g_kk) term missing in the printed equation A.35.
    return (mu=common .+ gradient, base=base)
end

function _temperature_derivative(T, rho, x, p)
    h = 1.0e-20 * max(T, 1.0)
    cc = _prepare(complex(T, h), x, p)
    return imag(_core(cc, rho / cc.density_scale).alpha) / h
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at a specified molar density. Zero density
returns the ideal-gas limiting values. Negative pressures on unstable or
stretched homogeneous branches are returned without phase selection.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("molar density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    xx, p = _parameters(x, m, sigma_A, epsilon_K, kij)
    c = _prepare(T, xx, p)
    eta = rho / c.density_scale
    isfinite(eta) && 0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below closest packing"))
    q = _core(c, eta)
    all(isfinite, (q.P, q.Z, q.alpha)) ||
        throw(ConvergenceError("nonfinite fixed-density EOS result"))
    return (P_Pa=q.P, Z=q.Z, Ares_J_mol=R * T * q.alpha,
            rho_mol_m3=rho, eta=eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density ("vapor"), highest-density ("liquid"), or
minimum-Gibbs-energy ("stable") mechanically stable homogeneous root.

Sres_J_mol_K uses the public reference table's same-temperature,
same-density ideal-gas reference. Sres_TP_J_mol_K additionally supplies
the same-temperature, same-pressure entropy departure of equation A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    xx, p = _parameters(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString || phase isa Symbol ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    branch = lowercase(String(phase))
    branch in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _prepare(T, xx, p)
    breaks = _density_partition(c)
    roots = _roots_at_pressure(c, P, breaks)
    isempty(roots) &&
        throw(ConvergenceError("no mechanically stable density root was found"))

    index = 1
    if branch == "liquid"
        index = length(roots)
    elseif branch == "stable"
        gibbs = [begin
            q = _core(c, e)
            rho = e * c.density_scale
            q.alpha + q.Zres - log(P / (rho * R * T))
        end for e in roots]
        index = argmin(gibbs)
    end
    eta = roots[index]
    rho = eta * c.density_scale
    chem = _chemical(T, rho, xx, p, c)
    q = chem.base
    q.Z > 0.0 ||
        throw(ConvergenceError("selected density root has nonpositive Z"))
    abs(q.P - P) <= max(1.0e-6, 2.0e-8 * P) ||
        throw(ConvergenceError("density root failed its pressure residual check"))
    dadt = _temperature_derivative(T, rho, xx, p)
    Ares = R * T * q.alpha
    Ures = -R * T^2 * dadt
    Hres = Ures + R * T * q.Zres
    Sres = -R * (q.alpha + T * dadt)
    SresTP = Sres + R * log(q.Z)
    lnphi = chem.mu .- log(q.Z)
    all(isfinite, (Ares, Ures, Hres, Sres, SresTP)) &&
        all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite thermodynamic state result"))
    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * sum(xx .* masses) * 1.0e-3,
        Z=q.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        Sres_TP_J_mol_K=SresTP,
        Ures_J_mol=Ures,
        Gres_J_mol=R * T * (q.alpha + q.Zres - log(q.Z)),
        lnphi=lnphi,
        mu_res_over_RT=chem.mu,
        P_Pa=q.P,
        eta=eta,
        phase=branch,
        density_root_count=length(roots),
        pressure_relative_residual=(q.P - P) / P,
        mechanically_stable=true,
        converged=true,
    )
end