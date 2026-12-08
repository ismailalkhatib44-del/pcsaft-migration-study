# Gross and Sadowski (2001), Table 1 and Appendix A.
# Migration reference: Daniel Cordier's Titan Fortran implementation.

const A_COEFFICIENTS = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368)
)

const B_COEFFICIENTS = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585)
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _scalar(value, name)
    value isa Real ||
        throw(ArgumentError("$name must be a real number."))
    isfinite(value) ||
        throw(ArgumentError("$name must be finite."))
    result = Float64(value)
    isfinite(result) ||
        throw(ArgumentError("$name is outside the Float64 range."))
    return result
end

function _positive(value, name)
    result = _scalar(value, name)
    result > 0.0 || throw(ArgumentError("$name must be positive."))
    return result
end

function _nonnegative(value, name)
    result = _scalar(value, name)
    result >= 0.0 || throw(ArgumentError("$name must be nonnegative."))
    return result
end

function _vector(values, name)
    values isa AbstractVector ||
        throw(ArgumentError("$name must be a vector."))
    all(v -> v isa Real && isfinite(v), values) ||
        throw(ArgumentError("$name must contain finite real numbers."))
    result = Float64.(collect(values))
    all(isfinite, result) ||
        throw(ArgumentError("$name contains values outside Float64 range."))
    return result
end

function _parameters(x, m, sigma, epsilon, kij)
    xx = _vector(x, "composition")
    mm = _vector(m, "segment numbers")
    ss = _vector(sigma, "segment diameters")
    ee = _vector(epsilon, "segment energies")
    n = length(xx)
    n > 0 || throw(ArgumentError("At least one component is required."))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("All component vectors must have equal length."))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("Mole fractions must be nonnegative."))
    sx = sum(xx)
    isfinite(sx) && sx > 0.0 && abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("Mole fractions must sum to one within 1e-10."))
    xx ./= sx
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("Segment numbers must be positive."))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("Segment diameters must be positive."))
    all(v -> v >= 0.0, ee) ||
        throw(ArgumentError("Segment energies must be nonnegative."))

    kij isa AbstractMatrix && size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix."))
    all(v -> v isa Real && isfinite(v), kij) ||
        throw(ArgumentError("kij must contain finite real numbers."))
    kk = Float64.(Matrix(kij))
    all(isfinite, kk) ||
        throw(ArgumentError("kij contains values outside Float64 range."))
    for i in 1:n
        abs(kk[i,i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal."))
        kk[i,i] = 0.0
        for j in (i+1):n
            abs(kk[i,j] - kk[j,i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric."))
            v = kk[i,j]/2.0 + kk[j,i]/2.0
            kk[i,j] = v
            kk[j,i] = v
        end
    end
    return xx, Parameters(mm, ss, ee, kk)
end

function _masses(values, n)
    result = _vector(values, "molar masses")
    length(result) == n ||
        throw(ArgumentError("Molar masses must match the component count."))
    all(v -> v > 0.0, result) ||
        throw(ArgumentError("Molar masses must be positive."))
    return result
end

function _phase_name(phase)
    phase isa AbstractString || phase isa Symbol ||
        throw(ArgumentError("phase must be stable, vapor, or liquid."))
    ph = String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid."))
    return ph
end

# Internal calculations deliberately do not normalize composition. The
# composition derivatives of a_res hold T and total molar density fixed and
# treat all x_i as independent, as required in Appendix A.33.
function _prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i]*(1.0 - 0.12*exp(-3.0*p.epsilon[i]/T))
         for i in 1:n]
    moments = ntuple(k -> sum(x[i]*p.m[i]*d[i]^(k-1) for i in 1:n), 4)
    s0, s1, s2, s3 = moments
    f1 = (s0 - 1.0)/s0
    f2 = f1*(s0 - 2.0)/s0
    aa = ntuple(i -> A_COEFFICIENTS[i][1] +
                     f1*A_COEFFICIENTS[i][2] +
                     f2*A_COEFFICIENTS[i][3], 7)
    bb = ntuple(i -> B_COEFFICIENTS[i][1] +
                     f1*B_COEFFICIENTS[i][2] +
                     f2*B_COEFFICIENTS[i][3], 7)
    e1 = zero(T + x[1])
    e2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j])/2.0
        epsilonij = sqrt(p.epsilon[i])*sqrt(p.epsilon[j])*(1.0-p.kij[i,j])
        weight = x[i]*x[j]*p.m[i]*p.m[j]*sigmaij^3
        reduced_energy = epsilonij/T
        e1 += weight*reduced_energy
        e2 += weight*reduced_energy^2
    end
    return (T=T, x=x, m=p.m, d=d, mbar=s0, s2=s2, s3=s3,
            qa=3.0*s1*s2/(s0*s3), qb=s2^3/(s0*s3^2),
            aa=aa, bb=bb, e1=e1, e2=e2,
            vol=(pi/6.0)*NUMBER_DENSITY_FACTOR*s3)
end

# Density-free moment ratios remove the apparent 0/0 singularities of A.6.
# log1p also preserves the dilute-gas limit.
function _core(eta, number_density, c)
    q = 1.0 - eta
    zeta2 = eta*c.s2/c.s3
    ahs = c.qa*eta/q + c.qb*eta/q^2 +
          (c.qb-1.0)*log1p(-eta)
    zhs = eta/q + c.qa*eta/q^2 +
          c.qb*eta^2*(3.0-eta)/q^3

    chain_a = zero(eta + c.mbar)
    chain_z = zero(eta + c.mbar)
    for i in eachindex(c.x)
        halfd = c.d[i]/2.0
        gminus1 = eta/q + halfd*3.0*zeta2/q^2 +
                  halfd^2*2.0*zeta2^2/q^3
        rho_dg = eta/q^2 +
                 halfd*(3.0*zeta2/q^2 + 6.0*zeta2*eta/q^3) +
                 halfd^2*(4.0*zeta2^2/q^3 + 6.0*zeta2^2*eta/q^4)
        weight = c.x[i]*(c.m[i]-1.0)
        chain_a += weight*log1p(gminus1)
        chain_z += weight*rho_dg/(1.0+gminus1)
    end
    ahc = c.mbar*ahs - chain_a
    zhc = c.mbar*zhs - chain_z

    I1 = zero(eta + c.aa[1])
    I2 = zero(eta + c.bb[1])
    D1 = zero(I1)
    D2 = zero(I2)
    for i in 7:-1:1
        I1 = I1*eta + c.aa[i]
        I2 = I2*eta + c.bb[i]
        D1 = D1*eta + i*c.aa[i]
        D2 = D2*eta + i*c.bb[i]
    end

    C1 = inv(1.0 + c.mbar*(8.0*eta-2.0*eta^2)/q^4 +
             (1.0-c.mbar)*
             (20.0*eta-27.0*eta^2+12.0*eta^3-2.0*eta^4)/
             (q^2*(2.0-eta)^2))
    C2 = -C1^2*(
        c.mbar*(-4.0*eta^2+20.0*eta+8.0)/q^5 +
        (1.0-c.mbar)*(2.0*eta^3+12.0*eta^2-48.0*eta+40.0)/
        (q^3*(2.0-eta)^3)
    )

    adisp = -2.0*pi*number_density*I1*c.e1 -
             pi*number_density*c.mbar*C1*I2*c.e2
    zdisp = -2.0*pi*number_density*D1*c.e1 -
             pi*number_density*c.mbar*(C1*D2+C2*eta*I2)*c.e2
    return (a=ahc+adisp, Z=1.0+zhc+zdisp,
            ahc=ahc, adisp=adisp)
end

_at_density(rho, c) = _core(rho*c.vol, rho*NUMBER_DENSITY_FACTOR, c)

function _at_eta(eta, c)
    return _core(eta, (eta/c.vol)*NUMBER_DENSITY_FACTOR, c)
end

function _ares(T, rho, x, parameters)
    return _at_density(rho, _prepare(T, x, parameters)).a
end

function _check_density(rho, c)
    eta = rho*c.vol
    isfinite(eta) && 0.0 <= eta < ETA_LIMIT ||
        throw(ArgumentError("Density gives an invalid packing fraction; require 0 <= eta < pi/(3sqrt(2))."))
    return nothing
end

# Complex-step differentiation of the same Helmholtz expression includes
# the explicit -(m_k-1)*log(g_kk) composition derivative omitted in the
# printed A.35, but included in the supplied Fortran correction.
function _lnphi(T, rho, x, parameters, q)
    q.Z > 0.0 ||
        throw(ConvergenceError("Fugacity requires positive compressibility factor."))
    derivatives = Vector{Float64}(undef, length(x))
    for k in eachindex(x)
        xc = ComplexF64.(x)
        xc[k] += complex(0.0, COMPLEX_STEP)
        derivatives[k] = imag(_ares(T, rho, xc, parameters))/COMPLEX_STEP
    end
    common = q.a + q.Z - 1.0 - sum(x .* derivatives) - log(q.Z)
    result = derivatives .+ common
    all(isfinite, result) ||
        throw(ConvergenceError("Nonfinite fugacity coefficient."))
    return result
end