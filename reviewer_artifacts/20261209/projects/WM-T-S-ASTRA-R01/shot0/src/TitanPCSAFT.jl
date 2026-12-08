module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho
export read_database_pcsaft, extract_species_prop, interaction_parameters
export alphaV, cp_solid, cp0_idealgas_joback, cpcv_ssound
export source_enthalpy, univ_cst, intext_linear, resol_sys2x2
export binary_N2CH4_demo, pcsaft_demo, alkane_parameters

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const ANGSTROM_M = 1e-10
const BAR_PA = 1e5
const ETA_MAX = pi / (3 * sqrt(2.0))
const CS = 1e-20

# Rows correspond to powers eta^0,...,eta^6; columns to 0,1,2.
const UA = [
 0.9105631445 -0.3084016918 -0.0906148351
 0.6361281449  0.1860531159  0.4527842806
 2.6861347891 -2.5030047259  0.5962700728
 -26.547362491 21.419793629 -1.7241829131
 97.759208784 -65.255885330 -4.1302112531
 -159.59154087 83.318680481 13.776631870
 91.297774084 -33.746922930 -8.6728470368
]
const UB = [
 0.7240946941 -0.5755498075  0.0976883116
 2.2382791861  0.6995095521 -0.2557574982
 -4.0025849485 3.8925673390 -9.1558561530
 -21.003576815 -17.215471648 20.642075974
 26.855641363 192.67226447 -38.804430052
 206.55133841 -161.82646165 93.626774077
 -355.60235612 -165.20769346 -29.666905585
]

function positive(v, name)
    v isa Real && isfinite(v) && v > 0 ||
        throw(ArgumentError("$name must be finite and positive"))
    Float64(v)
end

function composition(x, n)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    length(x) == n && n > 0 || throw(ArgumentError("invalid composition dimensions"))
    xx = Float64.(x)
    all(isfinite, xx) && all(t -> t >= 0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    abs(sum(xx) - 1) <= 1e-10 ||
        throw(ArgumentError("mole fractions must sum to one; no implicit normalization"))
    xx
end

function parameters(x, m, sig, epsk, kij)
    m isa AbstractVector && sig isa AbstractVector && epsk isa AbstractVector ||
        throw(ArgumentError("component parameters must be vectors"))
    n = length(m)
    length(sig) == n && length(epsk) == n ||
        throw(ArgumentError("component parameter dimensions differ"))
    xx = composition(x, n)
    mm, ss, ee = Float64.(m), Float64.(sig), Float64.(epsk)
    all(t -> isfinite(t) && t > 0, mm) &&
    all(t -> isfinite(t) && t > 0, ss) &&
    all(t -> isfinite(t) && t > 0, ee) ||
        throw(ArgumentError("m, sigma_A and epsilon_K must be finite and positive"))
    kij isa AbstractMatrix && size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("nonfinite kij"))
    maximum(abs.(kk - transpose(kk))) <= 1e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diagvalues(kk))) <= 1e-12 ||
        throw(ArgumentError("kij must have zero diagonal"))
    # Remove only roundoff-level asymmetry admitted by validation.
    kk = (kk + transpose(kk)) / 2
    for i in 1:n
        kk[i,i] = 0
    end
    xx, mm, ss, ee, kk
end

diagvalues(a) = [a[i,i] for i in axes(a,1)]

function masses(mw, n)
    mw isa AbstractVector && length(mw) == n ||
        throw(ArgumentError("invalid molar mass dimensions"))
    [positive(v, "molar_mass_g_mol") for v in mw]
end

function phasecheck(phase)
    p = String(phase)
    p in ("stable", "liquid", "vapor") ||
        throw(ArgumentError("phase must be stable, liquid, or vapor"))
    p
end

# No conjugating dot products: complex perturbations represent unconstrained
# mole-fraction derivatives at fixed molecular/molar density.
function prepare(T, x, m, sig, epsk, kij)
    n = length(x)
    d = [sig[i] * (1 - 0.12 * exp(-3 * epsk[i] / T)) for i in 1:n]
    s0 = sum(x[i] * m[i] for i in 1:n)
    s1 = sum(x[i] * m[i] * d[i] for i in 1:n)
    s2 = sum(x[i] * m[i] * d[i]^2 for i in 1:n)
    s3 = sum(x[i] * m[i] * d[i]^3 for i in 1:n)
    ai = [UA[j,1] + (s0-1)/s0 * UA[j,2] +
          (s0-1)*(s0-2)/s0^2 * UA[j,3] for j in 1:7]
    bi = [UB[j,1] + (s0-1)/s0 * UB[j,2] +
          (s0-1)*(s0-2)/s0^2 * UB[j,3] for j in 1:7]
    e1 = zero(T + s0)
    e2 = zero(T + s0)
    for i in 1:n, j in 1:n
        sij = (sig[i] + sig[j]) / 2
        eijT = sqrt(epsk[i] * epsk[j]) * (1-kij[i,j]) / T
        pref = x[i] * x[j] * m[i] * m[j] * sij^3
        e1 += pref * eijT
        e2 += pref * eijT^2
    end
    ceta = (pi/6) * NA * 1e-30 * s3
    (; T, x, m, d, s0, s1, s2, s3, ai, bi, e1, e2, ceta,
       Q=s1*s2/(s0*s3), W=s2^3/(s0*s3^2))
end

function poly_and_density_derivative(a, eta)
    v = a[7]
    dv = 7*a[7]
    for j in 6:-1:1
        v = v*eta + a[j]
        dv = dv*eta + j*a[j]
    end
    v, dv
end

# Gross & Sadowski Appendix A, with the source's corrections to A.7,
# A.11 and the composition derivative of A.4 retained.
function az(p, eta)
    u = 1 - eta
    z2 = eta * p.s2 / p.s3
    ahs = 3*eta*p.Q/u + eta*p.W/u^2 + (p.W-1)*log1p(-eta)
    zhs = eta/u + 3*eta*p.Q/u^2 + eta^2*(3-eta)*p.W/u^3
    ahc = p.s0 * ahs
    zhc = p.s0 * zhs
    for i in eachindex(p.x)
        t = p.d[i]/2
        g = 1/u + t*3*z2/u^2 + t^2*2*z2^2/u^3
        rg = eta/u^2 + t*(3*z2/u^2 + 6*z2*eta/u^3) +
             t^2*(4*z2^2/u^3 + 6*z2^2*eta/u^4)
        chain = p.x[i]*(p.m[i]-1)
        ahc -= chain*log(g)
        zhc -= chain*rg/g
    end
    c1 = inv(1 + p.s0*(8*eta-2*eta^2)/u^4 +
        (1-p.s0)*(20*eta-27*eta^2+12*eta^3-2*eta^4)/(u^2*(2-eta)^2))
    c2 = -c1^2 * (p.s0*(-4*eta^2+20*eta+8)/u^5 +
        (1-p.s0)*(2*eta^3+12*eta^2-48*eta+40)/(u^3*(2-eta)^3))
    i1, di1 = poly_and_density_derivative(p.ai, eta)
    i2, di2 = poly_and_density_derivative(p.bi, eta)
    number_density = 6*eta/(pi*p.s3)
    adisp = -2*pi*number_density*i1*p.e1 -
             pi*number_density*p.s0*c1*i2*p.e2
    zdisp = -2*pi*number_density*di1*p.e1 -
             pi*number_density*p.s0*(c1*di2+c2*eta*i2)*p.e2
    (; a=ahc+adisp, Z=1+zhc+zdisp, ahc, adisp, zhc, zdisp)
end

function alpha_at(T, c, x, m, sig, epsk, kij)
    p = prepare(T, x, m, sig, epsk, kij)
    az(p, c*p.ceta).a
end

function pressure_eta(p, eta)
    R*p.T * eta/p.ceta * az(p, eta).Z
end

function slope_eta(p, eta)
    t = az(p, eta)
    dZ = imag(az(p, eta + im*CS).Z)/CS
    R*p.T/p.ceta * (t.Z + eta*dZ)
end

function bisect(f, lo, hi; atol=1e-9, rtol=1e-12, maxiter=110)
    fl, fh = f(lo), f(hi)
    isfinite(fl) && isfinite(fh) ||
        return (root=NaN, converged=false, iterations=0)
    abs(fl) <= atol && return (root=lo, converged=true, iterations=0)
    abs(fh) <= atol && return (root=hi, converged=true, iterations=0)
    signbit(fl) != signbit(fh) ||
        return (root=NaN, converged=false, iterations=0)
    mid = (lo+hi)/2
    for it in 1:maxiter
        mid = (lo+hi)/2
        fm = f(mid)
        isfinite(fm) || return (root=mid, converged=false, iterations=it)
        if abs(fm) <= atol || hi-lo <= rtol*max(abs(mid), 1e-12)
            return (root=mid, converged=true, iterations=it)
        end
        if signbit(fm) == signbit(fl)
            lo, fl = mid, fm
        else
            hi, fh = mid, fm
        end
    end
    (root=mid, converged=false, iterations=maxiter)
end

# Split the EOS into monotone intervals using its spinodals. This also
# brackets narrow pressure-root pairs that a pressure-only mesh could miss.
function density_roots(p, P)
    cap = ETA_MAX*(1-1e-10)
    grid = sort!(unique(vcat([0.0],
        [10.0^v for v in range(-14, log10(0.025); length=90)],
        collect(range(0.025, cap; length=360)))))
    cuts = [0.0]
    olde = grid[1]
    olds = slope_eta(p, olde)
    for e in grid[2:end]
        ds = slope_eta(p, e)
        if isfinite(olds) && isfinite(ds) && signbit(olds) != signbit(ds)
            b = bisect(t -> slope_eta(p,t), olde, e; atol=1e-7, rtol=2e-13)
            b.converged && push!(cuts, b.root)
        end
        olde, olds = e, ds
    end
    push!(cuts, cap)
    sort!(cuts)
    roots = Float64[]
    for j in 1:length(cuts)-1
        lo, hi = cuts[j], cuts[j+1]
        fl, fh = pressure_eta(p,lo)-P, pressure_eta(p,hi)-P
        # Only mechanically stable increasing branches.
        if isfinite(fl) && isfinite(fh) && fl <= 0 && fh >= 0 &&
           slope_eta(p,(lo+hi)/2) > 0
            b = bisect(t -> pressure_eta(p,t)-P, lo, hi;
                       atol=max(1e-7, P*1e-11), rtol=2e-14)
            if b.converged && b.root > 0 && slope_eta(p,b.root) > 0 &&
               abs(pressure_eta(p,b.root)-P) <= max(1e-5, P*2e-8)
                if isempty(roots) || abs(b.root-roots[end]) > 1e-10
                    push!(roots, b.root)
                end
            end
        end
    end
    roots
end

function pick_density(p, P, phase)
    roots = density_roots(p, P)
    isempty(roots) && return (eta=NaN, nroots=0, converged=false)
    idx = if phase == "vapor"
        1
    elseif phase == "liquid"
        length(roots)
    else
        gs = [begin
            v = az(p,e)
            v.a + v.Z - 1 - log(v.Z)
        end for e in roots]
        argmin(gs)
    end
    (eta=roots[idx], nroots=length(roots), converged=true)
end

function chemical(p, c, m, sig, epsk, kij)
    v = az(p,c*p.ceta)
    deriv = zeros(length(p.x))
    for j in eachindex(p.x)
        xc = ComplexF64.(p.x)
        xc[j] += im*CS
        deriv[j] = imag(alpha_at(p.T,c,xc,m,sig,epsk,kij))/CS
    end
    mu = v.a + v.Z - 1 .+ deriv .- sum(p.x .* deriv)
    lnphi = v.Z > 0 ? mu .- log(v.Z) : fill(NaN,length(mu))
    (; mu, lnphi)
end

function failure(n, message; T=NaN, P=NaN)
    (; converged=false, message, T_K=T, P_Pa=P, rho_mol_m3=NaN,
       rho_kg_m3=NaN, Z=NaN, Ares_J_mol=NaN, Hres_J_mol=NaN,
       Sres_J_mol_K=NaN, Sres_PT_J_mol_K=NaN, Gres_J_mol=NaN,
       lnphi=fill(NaN,n), phi=fill(NaN,n), mu_res_kT=fill(NaN,n),
       eta=NaN, pressure_residual_Pa=NaN, nroots=0)
end

function at_density(T,c,x,m,sig,epsk,mw,kij;
                    kslope=zeros(length(x),length(x)), caloric=true)
    p = prepare(T,x,m,sig,epsk,kij)
    eta = c*p.ceta
    0 < eta < ETA_MAX ||
        throw(DomainError(eta,"packing fraction must be between zero and closest packing"))
    v = az(p,eta)
    P = R*T*c*v.Z
    ch = chemical(p,c,m,sig,epsk,kij)
    if caloric
        at = imag(alpha_at(T+im*CS,c,x,m,sig,epsk,kij+im*CS*kslope))/CS
        H = R*T*(-T*at+v.Z-1)
        # The supplied public entropy values use the same-density ideal gas.
        SV = R*(-v.a-T*at)
        SP = v.Z > 0 ? SV+R*log(v.Z) : NaN
    else
        H, SV, SP = NaN, NaN, NaN
    end
    G = v.Z > 0 ? R*T*(v.a+v.Z-1-log(v.Z)) : NaN
    ok = isfinite(P) && v.Z > 0 && all(isfinite,ch.lnphi) &&
         (!caloric || all(isfinite,(H,SV,SP)))
    (; converged=ok, message=ok ? "ok" : "nonpositive Z or nonfinite state",
       T_K=T, P_Pa=P, rho_mol_m3=c, rho_kg_m3=c*sum(x.*mw)/1000,
       Z=v.Z, Ares_J_mol=R*T*v.a, Hres_J_mol=H,
       Sres_J_mol_K=SV, Sres_PT_J_mol_K=SP, Gres_J_mol=G,
       lnphi=ch.lnphi, phi=exp.(ch.lnphi), mu_res_kT=ch.mu, eta,
       pressure_residual_Pa=0.0, nroots=1)
end

function state_internal(T,P,x,m,sig,epsk,mw,kij,phase;
                        kslope=zeros(length(x),length(x)), caloric=true)
    p = prepare(T,x,m,sig,epsk,kij)
    root = pick_density(p,P,phase)
    root.converged || return failure(length(x),"no stable density root bracketed"; T=T,P=P)
    s = at_density(T,root.eta/p.ceta,x,m,sig,epsk,mw,kij;
                   kslope=kslope,caloric=caloric)
    residual = s.P_Pa-P
    merge(s,(nroots=root.nroots, pressure_residual_Pa=residual,
             converged=s.converged && abs(residual) <= max(1e-5,P*2e-8)))
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Nonassociating PC-SAFT. `stable` minimizes homogeneous residual Gibbs
energy among mechanically stable density roots at the specified composition.
Sres_J_mol_K uses an ideal gas at the same T and density, as in the public
reference table. Sres_PT_J_mol_K instead uses the same T and pressure.
"""
function evaluate_state(T_K,P_Pa,x,m,sigma_A,epsilon_K,molar_mass_g_mol,kij,phase)
    T, P = positive(T_K,"T_K"), positive(P_Pa,"P_Pa")
    xx, mm, ss, ee, kk = parameters(x,m,sigma_A,epsilon_K,kij)
    mw = masses(molar_mass_g_mol,length(xx))
    state_internal(T,P,xx,mm,ss,ee,mw,kk,phasecheck(phase))
end

function evaluate_pressure(T_K,rho_mol_m3,x,m,sigma_A,epsilon_K,kij)
    T, c = positive(T_K,"T_K"), positive(rho_mol_m3,"rho_mol_m3")
    xx, mm, ss, ee, kk = parameters(x,m,sigma_A,epsilon_K,kij)
    p = prepare(T,xx,mm,ss,ee,kk)
    eta = c*p.ceta
    0 < eta < ETA_MAX ||
        throw(DomainError(eta,"packing fraction outside physical domain"))
    v = az(p,eta)
    P = R*T*c*v.Z
    (; P_Pa=P, Z=v.Z, Ares_J_mol=R*T*v.a,
       converged=all(isfinite,(P,v.Z,v.a)), eta)
end

function bubble_failure(message)
    (; converged=false, message, P_Pa=NaN, y_vapor=fill(NaN,2),
       rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
       fugacity_residual=Inf, iterations=0)
end

# At trial pressure, solve the normalized vapor composition. logS is
# zero at a bubble point. No saturation-pressure correlation is used.
function bubble_trial(T,P,x,m,sig,epsk,mw,kij,yseed)
    l = state_internal(T,P,x,m,sig,epsk,mw,kij,"liquid"; caloric=false)
    l.converged || return nothing
    active = findall(t -> t > 0,x)
    y = copy(yseed)
    y[setdiff(1:2,active)] .= 0
    sum(y) > 0 || (y = copy(x))
    y ./= sum(y)
    logw = fill(-Inf,2)
    for it in 1:160
        v = state_internal(T,P,y,m,sig,epsk,mw,kij,"vapor"; caloric=false)
        v.converged || return nothing
        for i in active
            logw[i] = log(x[i])+l.lnphi[i]-v.lnphi[i]
        end
        lm = maximum(logw)
        isfinite(lm) || return nothing
        weights = exp.(logw .- lm)
        logS = lm + log(sum(weights))
        yn = weights ./ sum(weights)
        if maximum(abs.(yn-y)) < 2e-11
            # Reject the ever-present trivial single-phase solution.
            l.rho_mol_m3 > v.rho_mol_m3*(1+1e-5) || return nothing
            return (; logS, y=copy(y), liquid=l, vapor=v, iterations=it)
        end
        y = 0.65 .* yn .+ 0.35 .* y
    end
    nothing
end

function bubble_internal(T,x,m,sig,epsk,mw,kij; P0=nothing,y0=nothing)
    seed = y0 === nothing ? copy(x) : copy(y0)
    p = prepare(T,x,m,sig,epsk,kij)
    scale = R*T/p.ceta
    global_grid = exp.(collect(range(log(scale*1e-10),log(scale*2);length=105)))
    local_grid = P0 === nothing ? Float64[] : P0 .* [0.5,0.8,0.95,1.0,1.05,1.2,2.0]
    for grid in (local_grid,global_grid)
        isempty(grid) && continue
        prev = nothing
        for P in grid
            t = bubble_trial(T,P,x,m,sig,epsk,mw,kij,seed)
            if t === nothing
                prev = nothing
                continue
            end
            seed = t.y
            if abs(t.logS) < 2e-9
                return bubble_result(P,t,0)
            end
            if prev !== nothing && signbit(prev.trial.logS) != signbit(t.logS)
                lo, hi = log(prev.P), log(P)
                flo = prev.trial.logS
                best = t
                midP = P
                for it in 1:90
                    u = (lo+hi)/2
                    midP = exp(u)
                    best = bubble_trial(T,midP,x,m,sig,epsk,mw,kij,seed)
                    best === nothing &&
                        return bubble_failure("lost distinct liquid/vapor branches in bubble bracket")
                    seed = best.y
                    if abs(best.logS) < 2e-9
                        return bubble_result(midP,best,it)
                    end
                    if signbit(best.logS) == signbit(flo)
                        lo, flo = u, best.logS
                    else
                        hi = u
                    end
                end
                return bubble_failure("bubble pressure iteration limit")
            end
            prev = (P=P,trial=t)
        end
    end
    bubble_failure("no distinct-phase bubble point bracketed; may be above the phase envelope")
end

function bubble_result(P,t,it)
    active = findall(z -> z > 0,t.y)
    # Inner normalization residual is bounded separately in bubble_trial.
    (; converged=true, message="ok", P_Pa=P, y_vapor=t.y,
       rho_liquid_mol_m3=t.liquid.rho_mol_m3,
       rho_vapor_mol_m3=t.vapor.rho_mol_m3,
       fugacity_residual=abs(t.logS), iterations=it+t.iterations)
end

function bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    T = positive(T_K,"T_K")
    xx, mm, ss, ee, kk = parameters(x_liquid,m,sigma_A,epsilon_K,kij)
    length(xx) == 2 || throw(ArgumentError("bubble_point requires two components"))
    mw = masses(molar_mass_g_mol,2)
    bubble_internal(T,xx,mm,ss,ee,mw,kk)
end

include("database.jl")
include("caloric.jl")
include("wrappers.jl")

end