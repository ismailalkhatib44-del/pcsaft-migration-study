module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point
export read_database_pcsaft, extract_species_prop, pcsaft_PT, pcsaft_rhoT
export pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta, Zandmu_pcsaft_PT
export Zandmu_pcsaft_Prho, alphaV, cp_solid, cp0_idealgas_joback
export cpcv_ssound, univ_cst, intext_linear, resol_sys2x2
export bubble_named, binary_diagram, pcsaft_demo, alkane_parameters

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const ANGSTROM = 1.0e-10
const ETA_MAX = pi / (3sqrt(2.0))
const CS_H = 1.0e-20

# Rows correspond to i=0,...,6; columns to the three chain-length terms.
const UA = [
     0.9105631445 -0.3084016918 -0.0906148351
     0.6361281449  0.1860531159  0.4527842806
     2.6861347891 -2.5030047259  0.5962700728
   -26.547362491  21.419793629 -1.7241829131
    97.759208784 -65.255885330 -4.1302112531
  -159.59154087   83.318680481 13.776631870
    91.297774084 -33.746922930 -8.6728470368
]
const UB = [
     0.7240946941 -0.5755498075  0.0976883116
     2.2382791861  0.6995095521 -0.2557574982
    -4.0025849485  3.8925673390 -9.1558561530
   -21.003576815 -17.215471648 20.642075974
    26.855641363 192.67226447 -38.804430052
   206.55133841 -161.82646165 93.626774077
  -355.60235612 -165.20769346 -29.666905585
]

function positive(v, name)
    v isa Real && isfinite(v) && v > 0 ||
        throw(ArgumentError("$name must be a finite positive real number"))
    return Float64(v)
end

function composition(x)
    y = Float64.(collect(x))
    !isempty(y) && all(isfinite, y) && all(v -> v >= 0, y) ||
        throw(ArgumentError("x must be a nonempty finite nonnegative vector"))
    s = sum(y)
    abs(s - 1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one; received $s"))
    return y ./ s
end

function model(x, m, sigma, energy, kij)
    xx = composition(x)
    mm, ss, ee = Float64.(collect(m)), Float64.(collect(sigma)), Float64.(collect(energy))
    n = length(xx)
    length(mm) == length(ss) == length(ee) == n ||
        throw(ArgumentError("component vector dimensions disagree"))
    for (v, name) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        all(t -> isfinite(t) && t > 0, v) ||
            throw(ArgumentError("$name must contain finite positive values"))
    end
    kk = Matrix{Float64}(kij)
    size(kk) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    all(isfinite, kk) || throw(ArgumentError("kij contains nonfinite values"))
    maximum(abs.(kk .- permutedims(kk))) <= 1e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs(kk[i, i]) for i in 1:n) <= 1e-12 ||
        throw(ArgumentError("kij diagonal must be zero"))
    kk = (kk .+ permutedims(kk)) ./ 2
    for i in 1:n
        kk[i, i] = 0
    end
    return (x=xx, m=mm, sigma=ss, epsilon=ee, kij=kk)
end

function masses(v, n)
    mm = Float64.(collect(v))
    length(mm) == n || throw(ArgumentError("molar mass dimensions disagree"))
    all(t -> isfinite(t) && t > 0, mm) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    return mm
end

function phasecheck(phase)
    phase in ("liquid", "vapor", "stable") ||
        throw(ArgumentError("phase must be liquid, vapor, or stable"))
    return String(phase)
end

diameters(T, p) = [p.sigma[i] * (1 - 0.12exp(-3p.epsilon[i] / T)) for i in eachindex(p.m)]
packing_factor(T, p) = pi / 6 * NA * 1e-30 * sum(p.x .* p.m .* diameters(T, p).^3)

# Analytic expression, including its unconstrained-composition extension.
# rho is mol/m^3. Complex arguments are used only to differentiate this
# expression; no conjugating dot products or normalization occur here.
function raw_eos(T, rho, p; x=p.x, kij=p.kij)
    n = length(x)
    d = diameters(T, p)
    r = rho * NA * 1e-30
    mb = sum(x .* p.m)
    z = [pi / 6 * r * sum(x .* p.m .* d.^j) for j in 0:3]
    z0, z1, z2, eta = z
    u = 1 - eta
    g = [1 / u + (d[i] / 2) * 3z2 / u^2 +
         (d[i] / 2)^2 * 2z2^2 / u^3 for i in 1:n]
    rg = [eta / u^2 + (d[i] / 2) * (3z2 / u^2 + 6z2 * eta / u^3) +
          (d[i] / 2)^2 * (4z2^2 / u^3 + 6z2^2 * eta / u^4) for i in 1:n]
    ahs = (3z1 * z2 / u + z2^3 / eta / u^2 +
           (z2^3 / eta^2 - z0) * log1p(-eta)) / z0
    ahc = mb * ahs - sum(x[i] * (p.m[i] - 1) * log(g[i]) for i in 1:n)
    zhs = eta / u + 3z1 * z2 / z0 / u^2 + (3 - eta) * z2^3 / z0 / u^3
    zhc = mb * zhs - sum(x[i] * (p.m[i] - 1) * rg[i] / g[i] for i in 1:n)
    c1 = 1 / (1 + mb * (8eta - 2eta^2) / u^4 +
              (1 - mb) * (20eta - 27eta^2 + 12eta^3 - 2eta^4) / u^2 / (2 - eta)^2)
    c2 = -c1^2 * (mb * (-4eta^2 + 20eta + 8) / u^5 +
                    (1 - mb) * (2eta^3 + 12eta^2 - 48eta + 40) / u^3 / (2 - eta)^3)
    aa = [UA[j, 1] + (mb - 1) / mb * UA[j, 2] +
          (mb - 1) * (mb - 2) / mb^2 * UA[j, 3] for j in 1:7]
    bb = [UB[j, 1] + (mb - 1) / mb * UB[j, 2] +
          (mb - 1) * (mb - 2) / mb^2 * UB[j, 3] for j in 1:7]
    i1 = sum(aa[j + 1] * eta^j for j in 0:6)
    i2 = sum(bb[j + 1] * eta^j for j in 0:6)
    di1 = sum((j + 1) * aa[j + 1] * eta^j for j in 0:6)
    di2 = sum((j + 1) * bb[j + 1] * eta^j for j in 0:6)
    s1 = zero(eta + mb + T)
    s2 = zero(s1)
    for i in 1:n, j in 1:n
        sig = (p.sigma[i] + p.sigma[j]) / 2
        e = sqrt(p.epsilon[i] * p.epsilon[j]) * (1 - kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sig^3
        s1 += w * e
        s2 += w * e^2
    end
    adisp = -2pi * r * i1 * s1 - pi * r * mb * c1 * i2 * s2
    zdisp = -2pi * r * di1 * s1 - pi * r * mb * (c1 * di2 + c2 * eta * i2) * s2
    a = ahc + adisp
    Z = 1 + zhc + zdisp
    return (a=a, Z=Z, P=rho * R * T * Z, eta=eta, ahc=ahc, adisp=adisp)
end

function densitycheck(T, rho, p)
    positive(rho, "rho_mol_m3")
    eta = packing_factor(T, p) * rho
    0 < eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must lie between zero and pi/(3sqrt(2))"))
    return eta
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive(T_K, "T_K")
    rho = positive(rho_mol_m3, "rho_mol_m3")
    p = model(x, m, sigma_A, epsilon_K, kij)
    densitycheck(T, rho, p)
    e = raw_eos(T, rho, p)
    ok = all(isfinite, (e.P, e.Z, e.a))
    return (P_Pa=e.P, Z=e.Z, Ares_J_mol=R * T * e.a,
            rho_mol_m3=rho, eta=e.eta, converged=ok,
            message=ok ? "evaluated homogeneous isotherm" : "nonfinite EOS value")
end

# A bracket with opposite signs, not necessarily increasing.
function bisect_zero(f, lo, hi; maxiter=100)
    fl, fh = f(lo), f(hi)
    isfinite(fl) && isfinite(fh) || return NaN
    fl == 0 && return lo
    fh == 0 && return hi
    signbit(fl) != signbit(fh) || return NaN
    for _ in 1:maxiter
        mid = (lo + hi) / 2
        fm = f(mid)
        isfinite(fm) || return NaN
        if fm == 0 || hi - lo <= 2e-13 * max(abs(mid), 1e-12)
            return mid
        end
        if signbit(fm) == signbit(fl)
            lo, fl = mid, fm
        else
            hi, fh = mid, fm
        end
    end
    return (lo + hi) / 2
end

# Locate stationary points first, so subsequent pressure solves operate on
# monotone intervals. This is also used repeatedly for the fixed liquid x.
function isotherm(T, p)
    fac = packing_factor(T, p)
    pressure(e) = e == 0 ? 0.0 : real(raw_eos(T, e / fac, p).P)
    slope(e) = e == 0 ? R * T / fac :
        imag(raw_eos(T, (e + CS_H * im) / fac, p).P) / CS_H
    grid = sort!(unique!(vcat([0.0],
        exp.(range(log(1e-14), log(0.03), length=100)),
        collect(range(0.03, ETA_MAX * (1 - 1e-10), length=641)))))
    cuts = [0.0]
    last_e, last_s = grid[1], slope(grid[1])
    for e in grid[2:end]
        s = slope(e)
        if isfinite(s) && isfinite(last_s)
            if s == 0
                push!(cuts, e)
            elseif signbit(s) != signbit(last_s)
                root = bisect_zero(slope, last_e, e)
                isfinite(root) && push!(cuts, root)
            end
        end
        last_e, last_s = e, s
    end
    push!(cuts, grid[end])
    sort!(unique!(cuts))
    return (T=T, p=p, fac=fac, cuts=cuts, pressure=pressure, slope=slope)
end

function density_roots(iso, P)
    found = Float64[]
    tol = max(1e-7, 1e-10 * P)
    for i in 1:length(iso.cuts)-1
        lo, hi = iso.cuts[i], iso.cuts[i + 1]
        # Only mechanically stable or metastable branches.
        iso.slope((lo + hi) / 2) > 0 || continue
        flo, fhi = iso.pressure(lo) - P, iso.pressure(hi) - P
        isfinite(flo) && isfinite(fhi) || continue
        flo <= 0 <= fhi || continue
        guess = clamp(P * iso.fac / (R * iso.T), lo, hi)
        if !(lo < guess < hi)
            guess = (lo + hi) / 2
        end
        for _ in 1:100
            f = iso.pressure(guess) - P
            if abs(f) <= tol
                break
            end
            if f > 0
                hi = guess
            else
                lo = guess
            end
            deriv = iso.slope(guess)
            trial = guess - f / deriv
            if !isfinite(trial) || !(lo < trial < hi)
                trial = (lo + hi) / 2
            end
            if trial == guess
                break
            end
            guess = trial
        end
        err = abs(iso.pressure(guess) - P)
        if err <= max(tol, 1e-8 * P) && iso.slope(guess) > 0
            rho = guess / iso.fac
            if isempty(found) || abs(rho - found[end]) > 1e-7 * max(rho, 1)
                push!(found, rho)
            end
        end
    end
    return sort!(found)
end

function select_density(iso, P, phase)
    roots = density_roots(iso, P)
    isempty(roots) && return (NaN, roots)
    if phase == "vapor"
        return (first(roots), roots)
    elseif phase == "liquid"
        return (last(roots), roots)
    end
    gg = [begin
        e = raw_eos(iso.T, rho, iso.p)
        e.a + e.Z - 1 - log(e.Z)
    end for rho in roots]
    return (roots[argmin(gg)], roots)
end

function chemical(T, rho, p)
    e = raw_eos(T, rho, p)
    dx = zeros(length(p.x))
    for i in eachindex(dx)
        xc = complex.(p.x)
        xc[i] += CS_H * im
        dx[i] = imag(raw_eos(T, rho, p; x=xc).a) / CS_H
    end
    mu = e.a .+ (e.Z - 1) .+ dx .- sum(p.x .* dx)
    lnphi = e.Z > 0 ? mu .- log(e.Z) : fill(NaN, length(dx))
    return (mu=mu, lnphi=lnphi)
end

function failed_state(n, message; T=NaN, P=NaN)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN, Ares_J_mol=NaN,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN, Sres_PT_J_mol_K=NaN,
            lnphi=fill(NaN, n), muskT_k=fill(NaN, n), eta=NaN, T_K=T, P_Pa=P,
            pressure_residual_Pa=NaN, converged=false, message=message)
end

function state_at(T, P, rho, p, M; kij_at=nothing)
    e = raw_eos(T, rho, p)
    c = chemical(T, rho, p)
    tc = T + CS_H * im
    kc = isnothing(kij_at) ? p.kij : kij_at(tc)
    at = imag(raw_eos(tc, rho, p; kij=kc).a) / CS_H
    h = -T * at + e.Z - 1
    # Public reference entropy uses the ideal gas at the same T and density:
    # Sres(T,rho) = -(d Ares/dT)_rho = R*(-a-T*a_T).
    # Preserve the pressure-reference entropy separately (Gross A.47-A.48).
    s = -T * at - e.a
    spt = e.Z > 0 ? s + log(e.Z) : NaN
    ok = all(isfinite, (e.P, e.Z, e.a, h, s, spt)) &&
         all(isfinite, c.lnphi) &&
         abs(e.P - P) <= max(1e-6, 1e-8 * abs(P))
    return (rho_mol_m3=rho, rho_kg_m3=rho * sum(p.x .* M) / 1000,
            Z=e.Z, Ares_J_mol=R * T * e.a, Hres_J_mol=R * T * h,
            Sres_J_mol_K=R * s, Sres_PT_J_mol_K=R * spt,
            lnphi=c.lnphi, muskT_k=c.mu, eta=e.eta,
            T_K=T, P_Pa=e.P, pressure_residual_Pa=e.P - P,
            converged=ok, message=ok ? "converged" : "nonfinite state or pressure residual")
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)
    T, P = positive(T_K, "T_K"), positive(P_Pa, "P_Pa")
    phasecheck(phase)
    p = model(x, m, sigma_A, epsilon_K, kij)
    M = masses(molar_mass_g_mol, length(p.x))
    iso = isotherm(T, p)
    rho, roots = select_density(iso, P, phase)
    if !isfinite(rho)
        return failed_state(length(p.x), "no mechanically stable density root in packing domain"; T=T, P=P)
    end
    return merge(state_at(T, P, rho, p, M),
                 (density_roots_mol_m3=roots, phase=String(phase)))
end

include("bubble.jl")
include("database.jl")
include("caloric.jl")
include("native.jl")

function univ_cst(q::NamedTuple)
    return (converged=true, a=permutedims(copy(UA)), b=permutedims(copy(UB)))
end

function intext_linear(q::NamedTuple)
    xx, yy = Float64.(collect(q.x)), Float64.(collect(q.y))
    length(xx) == length(yy) && length(xx) >= 2 ||
        throw(ArgumentError("interpolation requires equal-length x,y with at least two points"))
    all(isfinite, xx) && all(isfinite, yy) && all(diff(xx) .> 0) ||
        throw(ArgumentError("interpolation nodes must be finite and strictly increasing"))
    t = Float64(q.x0)
    isfinite(t) || throw(ArgumentError("x0 must be finite"))
    i = clamp(searchsortedlast(xx, t), 1, length(xx) - 1)
    slope = (yy[i + 1] - yy[i]) / (xx[i + 1] - xx[i])
    value = yy[i] + slope * (t - xx[i])
    return (converged=true, y0=value, dydx0=slope, d2ydx20=0.0,
            extrapolated=t < first(xx) || t > last(xx))
end

function resol_sys2x2(q::NamedTuple)
    A, B = Float64.(q.A), Float64.(q.B)
    size(A) == (2, 2) && length(B) == 2 ||
        throw(ArgumentError("A must be 2x2 and B length two"))
    all(isfinite, A) && all(isfinite, B) || throw(ArgumentError("nonfinite linear system"))
    det = A[1, 1] * A[2, 2] - A[2, 1] * A[1, 2]
    if det == 0
        return (converged=false, X=fill(NaN, 2), message="singular matrix")
    end
    X = [(B[1] * A[2, 2] - B[2] * A[1, 2]) / det,
         (A[1, 1] * B[2] - A[2, 1] * B[1]) / det]
    return (converged=all(isfinite, X), X=X, message="Cramer solution")
end

function alkane_parameters(q::NamedTuple)
    M = positive(q.molar_mass_g_mol, "molar_mass_g_mol")
    M >= 16.043 || throw(DomainError(M, "Appendix B correlation is for methane and heavier n-alkanes"))
    w = (M - 16.043) / M
    v = w * (M - 2 * 16.043) / M
    sig = 3.7039 - 0.3226w + 0.6907v
    ratio = 0.06233 - 0.02236w - 0.01563v
    energy = 150.03 + 80.68w + 38.96v
    return (converged=true, molmass=M / 1000, numseg=M * ratio,
            segdiam=sig, segenerg=energy, m_over_M=ratio)
end

end