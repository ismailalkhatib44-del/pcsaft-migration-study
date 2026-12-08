module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point
export read_database_pcsaft, extract_species_prop, pcsaft_PT, pcsaft_rhoT
export pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta, Zandmu_pcsaft_PT
export Zandmu_pcsaft_Prho, alphaV, cpcv_ssound, cp_solid
export cp0_idealgas_joback, univ_cst, intext_linear, resol_sys2x2
export binary_N2CH4_demo, pcsaft_demo, alkane_parameters

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const ANGSTROM3 = 1.0e-30
const NUMBER_FACTOR = NA * ANGSTROM3
const ETA_MAX = pi / (3 * sqrt(2.0)) - 1.0e-9

# Columns are the three chain-length coefficients; rows represent powers 0:6.
const AC = [
 0.9105631445 -0.3084016918 -0.0906148351
 0.6361281449  0.1860531159  0.4527842806
 2.6861347891 -2.5030047259  0.5962700728
 -26.547362491 21.419793629 -1.7241829131
 97.759208784 -65.255885330 -4.1302112531
 -159.59154087 83.318680481 13.776631870
 91.297774084 -33.746922930 -8.6728470368
]
const BC = [
 0.7240946941 -0.5755498075 0.0976883116
 2.2382791861 0.6995095521 -0.2557574982
 -4.0025849485 3.8925673390 -9.1558561530
 -21.003576815 -17.215471648 20.642075974
 26.855641363 192.67226447 -38.804430052
 206.55133841 -161.82646165 93.626774077
 -355.60235612 -165.20769346 -29.666905585
]

function positive(v, label)
    a = Float64(v)
    isfinite(a) && a > 0 || throw(ArgumentError("$label must be finite and positive"))
    return a
end

function composition(x, n)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    length(x) == n || throw(ArgumentError("composition dimension mismatch"))
    xx = Float64.(x)
    all(isfinite, xx) && all(t -> t >= 0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    s = sum(xx)
    abs(s - 1) <= 1e-10 || throw(ArgumentError("mole fractions must sum to one"))
    return xx / s
end

function parameters(m, sigma, epsilon, kij)
    m isa AbstractVector && sigma isa AbstractVector && epsilon isa AbstractVector ||
        throw(ArgumentError("component parameters must be vectors"))
    n = length(m)
    n > 0 && length(sigma) == n && length(epsilon) == n ||
        throw(ArgumentError("component parameter dimensions disagree"))
    mm, ss, ee = Float64.(m), Float64.(sigma), Float64.(epsilon)
    for (v, label) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        all(isfinite, v) && all(t -> t > 0, v) ||
            throw(ArgumentError("$label must contain positive finite values"))
    end
    kij isa AbstractMatrix && size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    K = Float64.(kij)
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(K - transpose(K))) <= 1e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs(K[i,i]) for i in 1:n) <= 1e-12 ||
        throw(ArgumentError("kij must have zero diagonal"))
    K = (K + transpose(K)) / 2
    for i in 1:n
        K[i,i] = 0
    end
    return (m=mm, s=ss, e=ee, K=K, n=n)
end

function masses(M, n)
    M isa AbstractVector && length(M) == n ||
        throw(ArgumentError("molar mass dimension mismatch"))
    return [positive(v, "molar_mass_g_mol") for v in M]
end

function phase_name(phase)
    s = lowercase(String(phase))
    s == "l" && return "liquid"
    s == "v" && return "vapor"
    s in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return s
end

# This internal function intentionally allows unconstrained complex composition.
# Composition differentiation is at fixed total molar/number density, not mass density.
function context(T, x, p)
    d = [p.s[i] * (1 - 0.12 * exp(-3 * p.e[i] / T)) for i in 1:p.n]
    mom = [sum(x[i] * p.m[i] * d[i]^j for i in 1:p.n) for j in 0:3]
    mb = mom[1]
    c = (pi / 6) * NUMBER_FACTOR * mom[4]
    ratios = mom ./ mom[4]
    ai = [AC[j,1] + (mb-1)/mb * AC[j,2] +
          (mb-1)*(mb-2)/mb^2 * AC[j,3] for j in 1:7]
    bi = [BC[j,1] + (mb-1)/mb * BC[j,2] +
          (mb-1)*(mb-2)/mb^2 * BC[j,3] for j in 1:7]
    S1 = zero(T + x[1])
    S2 = zero(S1)
    for i in 1:p.n, j in 1:p.n
        sig = (p.s[i] + p.s[j]) / 2
        eijT = sqrt(p.e[i] * p.e[j]) * (1 - p.K[i,j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sig^3
        S1 += w * eijT
        S2 += w * eijT^2
    end
    return (T=T, x=x, p=p, d=d, mb=mb, c=c, ratios=ratios,
            ai=ai, bi=bi, S1=S1, S2=S2)
end

# Algebraically equivalent to the supplied hard-chain and dispersion equations.
# Ratios of density moments avoid removable zero-density singularities.
function eos(c, eta)
    u = 1 - eta
    r0, r1, r2 = c.ratios[1:3]
    z2 = eta * r2
    hs = 3*r1*r2/r0 * eta/u +
         r2^3/r0 * eta/u^2 + (r2^3/r0 - 1)*log1p(-eta)
    Zhs = eta/u + 3*r1*r2/r0 * eta/u^2 +
          r2^3/r0 * eta^2*(3-eta)/u^3
    ahc = c.mb * hs
    Zhc = c.mb * Zhs
    for i in 1:c.p.n
        v = c.d[i] / 2
        g = 1/u + v*3*z2/u^2 + v^2*2*z2^2/u^3
        rg = eta/u^2 + v*(3*z2/u^2 + 6*z2*eta/u^3) +
             v^2*(4*z2^2/u^3 + 6*z2^2*eta/u^4)
        w = c.x[i] * (c.p.m[i] - 1)
        ahc -= w * log(g)
        Zhc -= w * rg / g
    end
    I1 = zero(eta + c.T)
    I2 = zero(I1)
    D1 = zero(I1)
    D2 = zero(I1)
    power = one(I1)
    for j in 1:7
        I1 += c.ai[j] * power
        I2 += c.bi[j] * power
        D1 += j * c.ai[j] * power
        D2 += j * c.bi[j] * power
        power *= eta
    end
    C1 = inv(1 + c.mb*(8*eta-2*eta^2)/u^4 +
        (1-c.mb)*(20*eta-27*eta^2+12*eta^3-2*eta^4)/(u^2*(2-eta)^2))
    C2 = -C1^2 * (c.mb*(-4*eta^2+20*eta+8)/u^5 +
        (1-c.mb)*(2*eta^3+12*eta^2-48*eta+40)/(u^3*(2-eta)^3))
    rhoN = eta / c.c * NUMBER_FACTOR
    adisp = -2*pi*rhoN*I1*c.S1 - pi*rhoN*c.mb*C1*I2*c.S2
    Zdisp = -2*pi*rhoN*D1*c.S1 -
        pi*rhoN*c.mb*(C1*D2+C2*eta*I2)*c.S2
    Z = 1 + Zhc + Zdisp
    return (a=ahc+adisp, Z=Z, P=(eta/c.c)*R*c.T*Z,
            a_hc=ahc, a_disp=adisp, Z_hc=Zhc, Z_disp=Zdisp)
end

pressure_eta(c, eta) = eos(c, eta).P
dpdeta(c, eta) = imag(pressure_eta(c, complex(eta, 1e-20))) / 1e-20

function bisect(f, a, b; xtol=2e-14, ftol=0.0, maxiter=110)
    fa, fb = f(a), f(b)
    isfinite(fa) && isfinite(fb) || return (NaN, false)
    abs(fa) <= ftol && return (a, true)
    abs(fb) <= ftol && return (b, true)
    signbit(fa) != signbit(fb) || return (NaN, false)
    z = (a+b)/2
    for k in 1:maxiter
        z = (a+b)/2
        fz = f(z)
        isfinite(fz) || return (z, false)
        if abs(fz) <= ftol || b-a <= xtol * max(1.0, abs(z))
            return (z, true)
        end
        if signbit(fz) == signbit(fa)
            a, fa = z, fz
        else
            b, fb = z, fz
        end
    end
    return (z, false)
end

function spinodals(c)
    grid = sort!(unique!(vcat([0.0],
        exp.(collect(range(log(1e-14), log(0.08); length=100))),
        collect(range(0.0, ETA_MAX; length=301)))))
    ans = Float64[]
    a = grid[1]
    fa = dpdeta(c, a)
    for b in grid[2:end]
        fb = dpdeta(c, b)
        if isfinite(fa) && isfinite(fb) && signbit(fa) != signbit(fb)
            z, ok = bisect(t -> dpdeta(c,t), a, b)
            if ok && (isempty(ans) || abs(z-ans[end]) > 1e-10)
                push!(ans, z)
            end
        end
        a, fa = b, fb
    end
    return ans
end

function density_roots(c, P)
    bounds = vcat(0.0, spinodals(c), ETA_MAX)
    roots = Float64[]
    for j in 1:length(bounds)-1
        a, b = bounds[j], bounds[j+1]
        fa, fb = pressure_eta(c,a)-P, pressure_eta(c,b)-P
        if !isfinite(fa) || !isfinite(fb)
            continue
        end
        if signbit(fa) != signbit(fb) || fa == 0 || fb == 0
            z, ok = bisect(t -> pressure_eta(c,t)-P, a, b;
                          ftol=max(1e-8, P*1e-12))
            if ok && z > 0 && dpdeta(c,z) > 0 &&
               abs(pressure_eta(c,z)-P) <= max(1e-4, P*1e-8)
                if isempty(roots) || abs(z-roots[end]) > 1e-10
                    push!(roots,z)
                end
            end
        end
    end
    return roots
end

function choose_root(c, roots, phase)
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    g = [begin
        v = eos(c,t)
        v.a + v.Z - 1 - log(v.Z)
    end for t in roots]
    return roots[findmin(g)[2]]
end

function chemical(c, eta)
    v = eos(c,eta)
    rho = eta/c.c
    dx = zeros(c.p.n)
    if c.p.n > 1
        for i in 1:c.p.n
            xc = complex.(c.x)
            xc[i] += 1e-20im
            cc = context(c.T, xc, c.p)
            dx[i] = imag(eos(cc, rho*cc.c).a)/1e-20
        end
    end
    mu = v.a + v.Z - 1 .+ dx .- sum(c.x .* dx)
    lp = v.Z > 0 ? mu .- log(v.Z) : fill(NaN,c.p.n)
    return (muskT_k=mu, lnphi=lp)
end

function failed_state(n, message)
    return (converged=false, message=message, rho_mol_m3=NaN, rho_kg_m3=NaN,
        Z=NaN, Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_PT_J_mol_K=NaN, Gres_PT_J_mol=NaN, lnphi=fill(NaN,n),
        muskT_k=fill(NaN,n), eta=NaN, P_Pa=NaN, T_K=NaN)
end

function state_at_eta(c, eta, M)
    v = eos(c,eta)
    v.Z > 0 && isfinite(v.Z) || return failed_state(c.p.n,"nonpositive compressibility")
    rho = eta/c.c
    ct = context(complex(c.T,1e-20), c.x, c.p)
    at = imag(eos(ct,rho*ct.c).a)/1e-20
    ch = chemical(c,eta)
    H = R*c.T*(-c.T*at+v.Z-1)
    Sv = R*(-c.T*at-v.a)
    Sp = Sv + R*log(v.Z)
    good = all(isfinite,ch.lnphi) && isfinite(H) && isfinite(Sv)
    return (converged=good, message=good ? "ok" : "nonfinite thermodynamic result",
        rho_mol_m3=rho, rho_kg_m3=rho*sum(c.x .* M)/1000,
        Z=v.Z, Ares_J_mol=R*c.T*v.a, Hres_J_mol=H,
        Sres_J_mol_K=Sv, Sres_PT_J_mol_K=Sp,
        Gres_PT_J_mol=R*c.T*(v.a+v.Z-1-log(v.Z)),
        lnphi=ch.lnphi, muskT_k=ch.muskT_k, eta=eta, P_Pa=v.P, T_K=c.T)
end

"""
Fixed-density pressure. rho_mol_m3 is mol/m³. Sums of x must be one.
Ares is the molar residual Helmholtz energy at the same T and density.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive(T_K,"T_K")
    rho = positive(rho_mol_m3,"rho_mol_m3")
    p = parameters(m,sigma_A,epsilon_K,kij)
    xx = composition(x,p.n)
    c = context(T,xx,p)
    eta = rho*c.c
    0 < eta < ETA_MAX || throw(ArgumentError("packing fraction outside (0, pi/(3sqrt(2)))"))
    v = eos(c,eta)
    return (P_Pa=v.P, Z=v.Z, Ares_J_mol=R*T*v.a, eta=eta,
        converged=isfinite(v.P) && isfinite(v.a) && isfinite(v.Z),
        mechanically_stable=dpdeta(c,eta)>0)
end

"""
Homogeneous state; stable selects minimum Gibbs energy among mechanically
stable density roots at this composition. This is not a mixture flash.
Sres_J_mol_K follows the supplied public table's same-density ideal reference.
Sres_PT_J_mol_K supplies the same-pressure ideal reference of Appendix A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, P = positive(T_K,"T_K"), positive(P_Pa,"P_Pa")
    p = parameters(m,sigma_A,epsilon_K,kij)
    xx = composition(x,p.n)
    M = masses(molar_mass_g_mol,p.n)
    ph = phase_name(phase)
    c = context(T,xx,p)
    roots = density_roots(c,P)
    isempty(roots) && return failed_state(p.n,"no resolved mechanically stable density root")
    eta = choose_root(c,roots,ph)
    r = state_at_eta(c,eta,M)
    return merge(r,(pressure_residual_Pa=r.P_Pa-P,
        density_root_count=length(roots), phase=ph))
end

include("Bubble.jl")
include("Correlations.jl")
include("SourceAPI.jl")

end