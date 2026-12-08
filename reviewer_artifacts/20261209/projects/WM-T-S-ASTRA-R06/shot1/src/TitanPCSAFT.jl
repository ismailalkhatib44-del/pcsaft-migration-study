module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho, alphaV, cpcv_ssound
export cp_solid, cp0_idealgas_joback, read_database_pcsaft, extract_species_prop
export univ_cst, intext_linear, resol_sys2x2, binary_N2CH4_demo, pcsaft_demo
export binary_equilibrium, alkane_parameters

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM = 1.0e-10
const NUMBER_FACTOR = NA * 1.0e-30
const ETA_MAX = pi / (3sqrt(2.0)) - 1.0e-8
const CS = 1.0e-20
const DATA_DIR = normpath(joinpath(@__DIR__, "..", "data"))

# Rows correspond to polynomial powers 0:6; columns to chain terms 0:2.
const A = [
  0.9105631445  -0.3084016918  -0.0906148351
  0.6361281449   0.1860531159   0.4527842806
  2.6861347891  -2.5030047259   0.5962700728
 -26.547362491  21.419793629   -1.7241829131
  97.759208784 -65.255885330   -4.1302112531
 -159.59154087  83.318680481   13.776631870
  91.297774084 -33.746922930   -8.6728470368
]
const B = [
  0.7240946941  -0.5755498075   0.0976883116
  2.2382791861   0.6995095521  -0.2557574982
 -4.0025849485   3.8925673390  -9.1558561530
 -21.003576815 -17.215471648   20.642075974
  26.855641363 192.67226447   -38.804430052
 206.55133841 -161.82646165    93.626774077
 -355.60235612 -165.20769346  -29.666905585
]

positive(v, name) = (isfinite(v) && v > 0) ||
    throw(ArgumentError("$name must be finite and positive"))

function phase_name(phase; stable=true)
    s = lowercase(String(phase))
    allowed = stable ? ("liquid", "vapor", "stable") : ("liquid", "vapor")
    s in allowed || throw(ArgumentError("phase must be one of $(allowed)"))
    s
end

function parameters(x, m, sigma, epsilon, mass, kij)
    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))
    ww = Float64.(collect(mass))
    n = length(xx)
    n > 0 || throw(ArgumentError("at least one component is required"))
    all(length(v) == n for v in (mm, ss, ee, ww)) ||
        throw(ArgumentError("component vectors have different lengths"))
    all(isfinite, xx) && all(t -> t >= 0, xx) ||
        throw(ArgumentError("x must contain finite nonnegative mole fractions"))
    abs(sum(xx) - 1) <= 1e-10 ||
        throw(ArgumentError("x must sum to one (absolute tolerance 1e-10)"))
    for (v, name) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"),
                      (ww, "molar_mass_g_mol"))
        all(t -> isfinite(t) && t > 0, v) ||
            throw(ArgumentError("$name must contain finite positive values"))
    end
    kk = Matrix{Float64}(kij)
    size(kk) == (n, n) || throw(ArgumentError("kij must be n by n"))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(kk .- transpose(kk))) <= 1e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag_values(kk))) <= 1e-12 ||
        throw(ArgumentError("kij diagonal must be zero"))
    # Remove roundoff in otherwise valid normalization and symmetry.
    xx ./= sum(xx)
    kk = (kk + transpose(kk)) / 2
    for i in 1:n
        kk[i, i] = 0
    end
    (x=xx, m=mm, s=ss, e=ee, M=ww, k=kk)
end

diag_values(a) = [a[i, i] for i in axes(a, 1)]

function polynomial(c, z)
    ans = c[end] + zero(z)
    for j in length(c)-1:-1:1
        ans = ans * z + c[j]
    end
    ans
end

# This kernel deliberately accepts complex T, x, and kij. Complex-step
# differentiation computes derivatives of the same Helmholtz expression.
function kernel(T, x, m, s, e, kij)
    d = [s[i] * (1 - 0.12exp(-3e[i] / T)) for i in eachindex(x)]
    moments = [sum(x[i] * m[i] * d[i]^j for i in eachindex(x)) for j in 0:3]
    mb = moments[1]
    f1 = (mb - 1) / mb
    f2 = (mb - 1) * (mb - 2) / mb^2
    ai = [A[j, 1] + f1*A[j, 2] + f2*A[j, 3] for j in 1:7]
    bi = [B[j, 1] + f1*B[j, 2] + f2*B[j, 3] for j in 1:7]
    mix1 = zero(T + x[1])
    mix2 = zero(mix1)
    for i in eachindex(x), j in eachindex(x)
        sig = (s[i] + s[j]) / 2
        en = sqrt(e[i] * e[j]) * (1 - kij[i, j]) / T
        w = x[i] * x[j] * m[i] * m[j] * sig^3
        mix1 += w * en
        mix2 += w * en^2
    end
    (T=T, x=x, m=m, d=d, moments=moments, mb=mb, ai=ai, bi=bi,
     mix1=mix1, mix2=mix2)
end

kernel(T, p) = kernel(T, p.x, p.m, p.s, p.e, p.k)

# Gross & Sadowski A.3-A.31, with the corrections already present in Titan.
# Rewriting zeta ratios using moments makes the eta -> 0 limit nonsingular.
function eos_eta(c, eta)
    u = 1 - eta
    r0, r1, r2 = c.moments[1:3] ./ c.moments[4]
    z2 = eta * r2
    ahs = (3eta*r1*r2/u + eta*r2^3/u^2 +
           (r2^3-r0)*log1p(-eta)) / r0
    Zhs = eta/u + 3eta*r1*r2/(r0*u^2) +
          (3-eta)*eta^2*r2^3/(r0*u^3)
    ahc = c.mb * ahs
    Zhc = c.mb * Zhs
    for i in eachindex(c.x)
        h = c.d[i] / 2
        g = 1/u + 3h*z2/u^2 + 2h^2*z2^2/u^3
        rdg = eta/u^2 + h*(3z2/u^2 + 6z2*eta/u^3) +
              h^2*(4z2^2/u^3 + 6z2^2*eta/u^4)
        ahc -= c.x[i] * (c.m[i]-1) * log(g)
        Zhc -= c.x[i] * (c.m[i]-1) * rdg/g
    end
    C1 = inv(1 + c.mb*(8eta-2eta^2)/u^4 +
             (1-c.mb)*(20eta-27eta^2+12eta^3-2eta^4)/(u^2*(2-eta)^2))
    C2 = -C1^2 * (c.mb*(-4eta^2+20eta+8)/u^5 +
           (1-c.mb)*(2eta^3+12eta^2-48eta+40)/(u^3*(2-eta)^3))
    I1 = polynomial(c.ai, eta)
    I2 = polynomial(c.bi, eta)
    J1 = polynomial([j*c.ai[j] for j in 1:7], eta)
    J2 = polynomial([j*c.bi[j] for j in 1:7], eta)
    number_density = 6eta / (pi*c.moments[4])
    adisp = -2pi*number_density*I1*c.mix1 -
             pi*number_density*c.mb*C1*I2*c.mix2
    Zdisp = -2pi*number_density*J1*c.mix1 -
             pi*number_density*c.mb*(C1*J2 + C2*eta*I2)*c.mix2
    (a=ahc+adisp, Z=1+Zhc+Zdisp, eta=eta,
     a_hs=ahs, a_hc=ahc, a_disp=adisp, Z_hs=Zhs, Z_hc=Zhc, Z_disp=Zdisp)
end

function eos(T, n, p)
    c = kernel(T, p)
    eta = pi/6 * NUMBER_FACTOR * n * c.moments[4]
    eos_eta(c, eta)
end

function validate_density(T, n, p)
    positive(T, "T_K")
    positive(n, "rho_mol_m3")
    eta = pi/6 * NUMBER_FACTOR*n*kernel(T, p).moments[4]
    0 < eta < ETA_MAX ||
        throw(ArgumentError("packing fraction $eta is outside (0, $ETA_MAX)"))
    eta
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    p = parameters(x, m, sigma_A, epsilon_K, ones(length(x)), kij)
    T, n = Float64(T_K), Float64(rho_mol_m3)
    validate_density(T, n, p)
    z = eos(T, n, p)
    P = n*R*T*z.Z
    ok = all(isfinite, (P, z.Z, z.a))
    (P_Pa=P, Z=z.Z, Ares_J_mol=R*T*z.a, converged=ok,
     eta=z.eta, message=ok ? "evaluated" : "nonfinite EOS result")
end

function bisect(f, lo, hi; ftol=0.0, rtol=2e-13, maxiter=120)
    flo, fhi = f(lo), f(hi)
    isfinite(flo) && isfinite(fhi) ||
        return (root=NaN, converged=false, iterations=0)
    abs(flo) <= ftol && return (root=lo, converged=true, iterations=0)
    abs(fhi) <= ftol && return (root=hi, converged=true, iterations=0)
    signbit(flo) != signbit(fhi) ||
        return (root=NaN, converged=false, iterations=0)
    for it in 1:maxiter
        mid = (lo+hi)/2
        fm = f(mid)
        isfinite(fm) || return (root=mid, converged=false, iterations=it)
        if abs(fm) <= ftol || hi-lo <= rtol*max(abs(mid), 1e-30)
            return (root=mid, converged=true, iterations=it)
        end
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
    end
    (root=(lo+hi)/2, converged=false, iterations=maxiter)
end

pressure_eta(c, eta) = 6/(pi*c.moments[4]*NUMBER_FACTOR) *
                        R*c.T*eta*eos_eta(c, eta).Z

function pressure_slope(c, eta)
    imag(pressure_eta(c, eta + im*CS)) / CS
end

# Locate extrema first, so a very narrow pressure crossing near a spinodal
# is not lost merely because both ends of a density grid have the same sign.
function curve(c)
    grid = sort!(unique!(vcat([0.0],
        10.0 .^ collect(range(-12.0, -2.0; length=90)),
        collect(range(0.002, ETA_MAX; length=460)))))
    extrema = Float64[]
    prev, dp = grid[1], pressure_slope(c, grid[1])
    for eta in grid[2:end]
        dn = pressure_slope(c, eta)
        if isfinite(dp) && isfinite(dn)
            if dp == 0
                push!(extrema, prev)
            elseif dn != 0 && signbit(dp) != signbit(dn)
                r = bisect(t -> pressure_slope(c, t), prev, eta)
                r.converged && push!(extrema, r.root)
            end
        end
        prev, dp = eta, dn
    end
    knots = sort!(unique!(vcat([0.0], extrema, [ETA_MAX])))
    (c=c, knots=knots)
end

function density_roots(cv, P)
    roots = Float64[]
    for j in 1:length(cv.knots)-1
        lo, hi = cv.knots[j], cv.knots[j+1]
        pressure_slope(cv.c, (lo+hi)/2) > 0 || continue
        fl = pressure_eta(cv.c, lo) - P
        fh = pressure_eta(cv.c, hi) - P
        isfinite(fl) && isfinite(fh) || continue
        if fl <= 0 <= fh
            rr = bisect(t -> pressure_eta(cv.c, t)-P, lo, hi;
                        ftol=max(1e-8, 1e-11*P))
            if rr.converged && rr.root > 0 &&
               pressure_slope(cv.c, rr.root) > 0
                if isempty(roots) || abs(rr.root-roots[end]) > 1e-10*rr.root
                    push!(roots, rr.root)
                end
            end
        end
    end
    roots
end

function failed_state(nc, message)
    (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN, Ares_J_mol=NaN,
     Hres_J_mol=NaN, Sres_J_mol_K=NaN, Sres_PT_J_mol_K=NaN, Gres_J_mol=NaN,
     lnphi=fill(NaN, nc), phi=fill(NaN, nc), muskT_k=fill(NaN, nc),
     eta=NaN, P_Pa=NaN, T_K=NaN, converged=false, message=message)
end

function at_density(T, n, p; dk=zeros(length(p.x), length(p.x)))
    z = eos(T, n, p)
    P = n*R*T*z.Z
    if !(isfinite(z.Z) && z.Z > 0 && isfinite(z.a))
        return merge(failed_state(length(p.x), "nonpositive Z or nonfinite EOS"),
                     (rho_mol_m3=n, rho_kg_m3=n*sum(p.x.*p.M)/1000,
                      Z=z.Z, Ares_J_mol=R*T*z.a, eta=z.eta, P_Pa=P, T_K=T))
    end
    ax = zeros(length(p.x))
    for i in eachindex(p.x)
        xc = ComplexF64.(p.x)
        xc[i] += im*CS
        # Independent mole-fraction derivative, without renormalization.
        cc = kernel(T, xc, p.m, p.s, p.e, p.k)
        etac = pi/6*NUMBER_FACTOR*n*cc.moments[4]
        ax[i] = imag(eos_eta(cc, etac).a) / CS
    end
    mu = z.a + z.Z - 1 .+ ax .- sum(p.x.*ax)
    lp = mu .- log(z.Z)
    pt = merge(p, (k=p.k .+ im*CS .* dk,))
    aT = imag(eos(T+im*CS, n, pt).a) / CS
    H = R*T*(-T*aT + z.Z - 1)
    # The supplied public Sres values use the same-density ideal-gas
    # reference: Sres(v,T) = -(partial (R*T*a)/partial T) at fixed v.
    # Gross A.47 converts this to the same-P,T reference by adding R*log(Z).
    S = R*(-T*aT - z.a)
    S_PT = S + R*log(z.Z)
    G = R*T*(z.a + z.Z - 1 - log(z.Z))
    ok = all(isfinite, lp) && all(isfinite, (H, S, S_PT, G))
    (rho_mol_m3=n, rho_kg_m3=n*sum(p.x.*p.M)/1000,
     Z=z.Z, Ares_J_mol=R*T*z.a, Hres_J_mol=H, Sres_J_mol_K=S,
     Sres_PT_J_mol_K=S_PT, Gres_J_mol=G, lnphi=lp, phi=exp.(lp), muskT_k=mu,
     eta=z.eta, P_Pa=P, T_K=T, converged=ok,
     message=ok ? "converged" : "nonfinite thermodynamic derivative")
end

function state(T, P, p, phase; dk=zeros(length(p.x), length(p.x)), cv=nothing)
    positive(T, "T_K")
    positive(P, "P_Pa")
    ph = phase_name(phase)
    cv === nothing && (cv = curve(kernel(T, p)))
    roots = density_roots(cv, P)
    isempty(roots) && return failed_state(length(p.x),
        "no mechanically stable density root within packing-fraction domain")
    index = ph == "vapor" ? 1 : length(roots)
    if ph == "stable"
        scores = [begin
            z = eos_eta(cv.c, r)
            z.a + z.Z - 1 - log(z.Z)
        end for r in roots]
        index = argmin(scores)
    end
    n = 6roots[index] / (pi*cv.c.moments[4]*NUMBER_FACTOR)
    ans = at_density(T, n, p; dk=dk)
    merge(ans, (root_count=length(roots), pressure_residual_Pa=ans.P_Pa-P,
                selected_phase=ph))
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    p = parameters(x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    state(Float64(T_K), Float64(P_Pa), p, phase)
end

function pure_saturation(T, m, s, e, M)
    p = parameters([1.0], [m], [s], [e], [M], zeros(1,1))
    cv = curve(kernel(T, p))
    length(cv.knots) >= 4 ||
        return (converged=false, P_Pa=NaN, rhoL=NaN, rhoV=NaN)
    pressures = [pressure_eta(cv.c, v) for v in cv.knots[2:end-1]]
    high = maximum(pressures)
    high > 0 || return (converged=false, P_Pa=NaN, rhoL=NaN, rhoV=NaN)
    function f(P)
        rr = density_roots(cv, P)
        length(rr) >= 2 || return NaN
        zl, zv = eos_eta(cv.c, rr[end]), eos_eta(cv.c, rr[1])
        (zl.a+zl.Z-1-log(zl.Z)) - (zv.a+zv.Z-1-log(zv.Z))
    end
    lastP, lastf = NaN, NaN
    for P in exp.(range(log(high*1e-12), log(high*(1-1e-9)); length=120))
        ff = f(P)
        if isfinite(ff) && isfinite(lastf) && signbit(ff) != signbit(lastf)
            sol = bisect(f, lastP, P; ftol=1e-10)
            if sol.converged
                rr = density_roots(cv, sol.root)
                scale = 6/(pi*cv.c.moments[4]*NUMBER_FACTOR)
                return (converged=true, P_Pa=sol.root,
                        rhoL=rr[end]*scale, rhoV=rr[1]*scale)
            end
        end
        if isfinite(ff)
            lastP, lastf = P, ff
        else
            lastP, lastf = NaN, NaN
        end
    end
    (converged=false, P_Pa=NaN, rhoL=NaN, rhoV=NaN)
end

logistic(v) = v >= 0 ? inv(1+exp(-v)) : exp(v)/(1+exp(v))
logit(v) = log(v/(1-v))

function failed_bubble(message; residual=Inf, iterations=0)
    (P_Pa=NaN, y_vapor=fill(NaN,2), rho_liquid_mol_m3=NaN,
     rho_vapor_mol_m3=NaN, converged=false, message=message,
     residual=residual, iterations=iterations)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij;
                      initial_P=nothing, initial_y=nothing, maxiter=70)
    T = Float64(T_K)
    positive(T, "T_K")
    p = parameters(x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    length(p.x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    maxiter > 0 || throw(ArgumentError("maxiter must be positive"))
    if minimum(p.x) == 0
        i = argmax(p.x)
        sat = pure_saturation(T, p.m[i], p.s[i], p.e[i], p.M[i])
        sat.converged || return failed_bubble("no pure-component coexistence found")
        return (P_Pa=sat.P_Pa, y_vapor=copy(p.x),
                rho_liquid_mol_m3=sat.rhoL, rho_vapor_mol_m3=sat.rhoV,
                converged=true, message="pure-component endpoint",
                residual=0.0, iterations=0)
    end
    liquid_curve = curve(kernel(T, p))
    scaleP = R*T / (NUMBER_FACTOR*sum(p.x.*p.m.*p.s.^3))
    function residual(u, v)
        abs(v) <= 32 || return nothing
        -35 < u-log(scaleP) < 8 || return nothing
        P = exp(u)
        yy = logistic(v)
        pv = merge(p, (x=[yy, 1-yy],))
        l = state(T, P, p, "liquid"; cv=liquid_curve)
        l.converged || return nothing
        vap = state(T, P, pv, "vapor")
        vap.converged || return nothing
        # Reject the identical-phase mathematical solution.
        l.rho_mol_m3 > vap.rho_mol_m3*(1+1e-5) || return nothing
        F = log.(p.x) .+ l.lnphi .- log.(pv.x) .- vap.lnphi
        all(isfinite, F) || return nothing
        (F=F, l=l, vap=vap, y=pv.x, P=P)
    end
    sats = [pure_saturation(T, p.m[i], p.s[i], p.e[i], p.M[i]) for i in 1:2]
    estimates = [sats[i].converged ? sats[i].P_Pa : scaleP for i in 1:2]
    Pg = sum(p.x.*estimates)
    yg = clamp(p.x[1]*estimates[1]/Pg, 1e-6, 1-1e-6)
    starts = Tuple{Float64,Float64}[]
    if initial_P !== nothing
        positive(Float64(initial_P), "initial_P")
        iy = initial_y === nothing ? yg :
             (initial_y isa Number ? Float64(initial_y) : Float64(initial_y[1]))
        0 < iy < 1 || throw(ArgumentError("initial_y must be strictly between zero and one"))
        push!(starts, (Float64(initial_P), iy))
    end
    push!(starts, (Pg, yg))
    for factor in (0.3, 1.0, 3.0), yy in (yg, 0.01, 0.25, 0.75, 0.99)
        push!(starts, (Pg*factor, yy))
    end
    for factor in (1e-5, 1e-3, 0.01, 0.1)
        push!(starts, (scaleP*factor, yg))
    end
    best = Inf
    total = 0
    h = 1e-4
    for (P0, y0) in starts
        u, v = log(P0), logit(y0)
        for it in 1:maxiter
            total += 1
            r = residual(u, v)
            r === nothing && break
            normF = maximum(abs.(r.F))
            best = min(best, normF)
            if normF < 2e-9
                return (P_Pa=r.P, y_vapor=r.y,
                        rho_liquid_mol_m3=r.l.rho_mol_m3,
                        rho_vapor_mol_m3=r.vap.rho_mol_m3,
                        converged=true, message="fugacity equality converged",
                        residual=normF, iterations=total)
            end
            rp, rm = residual(u+h,v), residual(u-h,v)
            sp, sm = residual(u,v+h), residual(u,v-h)
            if rp === nothing && rm === nothing
                break
            end
            if sp === nothing && sm === nothing
                break
            end
            duF = rp === nothing ? (r.F-rm.F)/h :
                  rm === nothing ? (rp.F-r.F)/h : (rp.F-rm.F)/(2h)
            dvF = sp === nothing ? (r.F-sm.F)/h :
                  sm === nothing ? (sp.F-r.F)/h : (sp.F-sm.F)/(2h)
            det = duF[1]*dvF[2] - duF[2]*dvF[1]
            isfinite(det) && abs(det) > 1e-14 || break
            du = (-r.F[1]*dvF[2] + r.F[2]*dvF[1])/det
            dv = (-duF[1]*r.F[2] + duF[2]*r.F[1])/det
            limiter = max(1.0, abs(du)/2, abs(dv)/3)
            du /= limiter
            dv /= limiter
            accepted = false
            for ls in 0:15
                step = 0.5^ls
                candidate = residual(u+step*du, v+step*dv)
                if candidate !== nothing &&
                   maximum(abs.(candidate.F)) < normF
                    u += step*du
                    v += step*dv
                    accepted = true
                    break
                end
            end
            accepted || break
        end
    end
    failed_bubble("no distinct liquid/vapor solution found; not a proof of nonexistence";
                  residual=best, iterations=total)
end

include("database.jl")
include("correlations.jl")
include("native.jl")

end