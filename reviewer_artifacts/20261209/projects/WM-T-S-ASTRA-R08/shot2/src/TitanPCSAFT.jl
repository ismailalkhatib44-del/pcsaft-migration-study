module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point
export read_database_pcsaft, extract_species_prop, interaction_parameters
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export alphaV, cpcv_ssound, cp_solid, cp0_idealgas_joback
export univ_cst, intext_linear, resol_sys2x2, binary_N2CH4_demo
export alkane_parameters

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const A3 = 1e-30
const ETA_MAX = pi / (3sqrt(2.0)) - 1e-8
const DATA_DIR = normpath(joinpath(@__DIR__, "..", "DATABASE_PCSAFT"))

# Rows: polynomial orders 0:6; columns: 0,1,2 in Table 1.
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

function positive(v, name)
    z = Float64(v)
    isfinite(z) && z > 0 || throw(ArgumentError("$name must be finite and positive"))
    z
end

function composition(x, n)
    length(x) == n && n > 0 || throw(ArgumentError("composition dimension mismatch"))
    z = Float64.(collect(x))
    all(isfinite, z) && all(t -> t >= 0, z) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    abs(sum(z) - 1) <= 1e-10 || throw(ArgumentError("mole fractions must sum to one"))
    z ./ sum(z)
end

function parameters(T, x, m, sigma, epsilon, kij; mass=nothing)
    t = positive(T, "T_K")
    mm = Float64.(collect(m))
    n = length(mm)
    xx = composition(x, n)
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))
    length(ss) == n && length(ee) == n || throw(ArgumentError("parameter dimension mismatch"))
    all(v -> isfinite(v) && v > 0, mm) || throw(ArgumentError("m must be positive"))
    all(v -> isfinite(v) && v > 0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> isfinite(v) && v > 0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    size(kij) == (n,n) || throw(ArgumentError("kij must be an n by n matrix"))
    kk = Float64.(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(kk - transpose(kk))) <= 1e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(kk[i,i]) <= 1e-12, 1:n) ||
        throw(ArgumentError("kij diagonal must be zero"))
    kk = (kk + transpose(kk)) / 2
    for i in 1:n
        kk[i,i] = 0
    end
    if mass !== nothing
        length(mass) == n || throw(ArgumentError("molar mass dimension mismatch"))
        all(v -> isfinite(v) && v > 0, mass) ||
            throw(ArgumentError("molar masses must be finite and positive"))
    end
    (T=t, x=xx, m=mm, sigma=ss, epsilon=ee, kij=kk)
end

# No normalization here: composition derivatives are unconstrained and
# hold total number density fixed, as specified in Appendix A.
function context(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1 - 0.12exp(-3epsilon[i]/T)) for i in 1:n]
    S = [sum(x[i]*m[i]*d[i]^j for i in 1:n) for j in 0:3]
    mb = S[1]
    ac = [AC[j,1] + (mb-1)/mb*AC[j,2] +
          (mb-1)*(mb-2)/mb^2*AC[j,3] for j in 1:7]
    bc = [BC[j,1] + (mb-1)/mb*BC[j,2] +
          (mb-1)*(mb-2)/mb^2*BC[j,3] for j in 1:7]
    e1 = zero(T + mb)
    e2 = zero(e1)
    for i in 1:n, j in 1:n
        sig = (sigma[i]+sigma[j])/2
        epsij = sqrt(epsilon[i]*epsilon[j])*(1-kij[i,j])/T
        w = x[i]*x[j]*m[i]*m[j]*sig^3
        e1 += w*epsij
        e2 += w*epsij^2
    end
    (; T, x, m, d, S, mb, ac, bc, e1, e2,
       ceta=pi/6*NA*A3*S[4])
end

# A.3--A.31. Factoring density out of A.6 removes its removable
# zero-density singularity. C1 is reciprocal; A.7 uses u^2.
function core_eta(eta, c)
    u = 1-eta
    S0,S1,S2,S3 = c.S
    nr = 6eta/(pi*S3)
    z2 = eta*S2/S3
    q12 = S1*S2/(S0*S3)
    q222 = S2^3/(S0*S3^2)
    ahs = 3eta*q12/u + eta*q222/u^2 + (q222-1)*log1p(-eta)
    zhs = eta/u + 3eta*q12/u^2 + (3-eta)*eta^2*q222/u^3
    ahc = c.mb*ahs
    zhc = c.mb*zhs
    for i in eachindex(c.x)
        h = c.d[i]/2
        g = 1/u + h*3z2/u^2 + h^2*2z2^2/u^3
        rdg = eta/u^2 + h*(3z2/u^2+6z2*eta/u^3) +
              h^2*(4z2^2/u^3+6z2^2*eta/u^4)
        w = c.x[i]*(c.m[i]-1)
        ahc -= w*log(g)
        zhc -= w*rdg/g
    end
    C1 = inv(1 + c.mb*(8eta-2eta^2)/u^4 +
             (1-c.mb)*(20eta-27eta^2+12eta^3-2eta^4)/(u^2*(2-eta)^2))
    C2 = -C1^2*(c.mb*(-4eta^2+20eta+8)/u^5 +
               (1-c.mb)*(2eta^3+12eta^2-48eta+40)/(u^3*(2-eta)^3))
    I1 = zero(eta + c.mb)
    I2 = zero(I1)
    D1 = zero(I1)
    D2 = zero(I1)
    power = one(I1)
    for j in 1:7
        I1 += c.ac[j]*power
        I2 += c.bc[j]*power
        D1 += j*c.ac[j]*power
        D2 += j*c.bc[j]*power
        power *= eta
    end
    adisp = -2pi*nr*I1*c.e1 - pi*nr*c.mb*C1*I2*c.e2
    zdisp = -2pi*nr*D1*c.e1 - pi*nr*c.mb*(C1*D2+C2*eta*I2)*c.e2
    (; a=ahc+adisp, Z=1+zhc+zdisp, ahc, adisp, zhc, zdisp)
end

core_rho(rho, c) = core_eta(rho*c.ceta, c)
peta(eta, c) = core_eta(eta,c).Z * R*c.T*eta/c.ceta
dpeta(eta,c) = imag(peta(complex(eta,1e-20),c))/1e-20

function packing_check(rho, c)
    eta = rho*c.ceta
    isfinite(eta) && 0 <= eta < ETA_MAX ||
        throw(ArgumentError("density is outside the supported packing domain"))
    eta
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    p = parameters(T_K,x,m,sigma_A,epsilon_K,kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 || throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    c = context(p.T,p.x,p.m,p.sigma,p.epsilon,p.kij)
    eta = packing_check(rho,c)
    a = core_eta(eta,c)
    P = a.Z*R*p.T*rho
    ok = isfinite(P) && isfinite(a.a) && isfinite(a.Z)
    (; P_Pa=P, Z=a.Z, Ares_J_mol=R*p.T*a.a, converged=ok, eta,
       message=ok ? "evaluated" : "nonfinite EOS value")
end

function bisect(f, lo, hi; rtol=2e-13, atol=1e-15, maxiter=160)
    fl = f(lo)
    fh = f(hi)
    fl == 0 && return lo
    fh == 0 && return hi
    isfinite(fl) && isfinite(fh) && signbit(fl) != signbit(fh) ||
        throw(ArgumentError("root is not bracketed"))
    for it in 1:maxiter
        mid = (lo+hi)/2
        fm = f(mid)
        isfinite(fm) || throw(ArgumentError("nonfinite value inside root bracket"))
        if fm == 0 || hi-lo <= atol+rtol*max(abs(mid),1e-12)
            return mid
        end
        if signbit(fm) == signbit(fl)
            lo,fl = mid,fm
        else
            hi,fh = mid,fm
        end
    end
    (lo+hi)/2
end

function stationary(c)
    grid = sort!(unique!(vcat(0.0,
        exp.(range(log(1e-13),log(0.03),length=100)),
        collect(range(0.0001,ETA_MAX,length=801)))))
    cuts = Float64[0.0]
    old = grid[1]
    dold = dpeta(old,c)
    for e in grid[2:end]
        de = dpeta(e,c)
        if isfinite(dold) && isfinite(de) && signbit(dold) != signbit(de)
            z = bisect(t -> dpeta(t,c),old,e)
            abs(dpeta(z,c)) < 1e-4*max(abs(dpeta(0.0,c)),1) && push!(cuts,z)
        end
        old,dold = e,de
    end
    push!(cuts,ETA_MAX)
    sort!(unique!(cuts))
end

function density_roots(c,P; cuts=stationary(c))
    roots = Float64[]
    f(e) = peta(e,c)-P
    for i in 1:length(cuts)-1
        lo,hi = cuts[i],cuts[i+1]
        fl,fh = f(lo),f(hi)
        isfinite(fl) && isfinite(fh) || continue
        if fl == 0 || fh == 0 || signbit(fl) != signbit(fh)
            e = fl == 0 ? lo : (fh == 0 ? hi : bisect(f,lo,hi))
            if e > 0 && dpeta(e,c) > 0 &&
               abs(f(e)) <= 2e-8*max(P,1.0)
                rr = e/c.ceta
                if all(r -> abs(r-rr) > 1e-8*max(rr,r), roots)
                    push!(roots,rr)
                end
            end
        end
    end
    sort!(roots)
end

function chemical(T,rho,x,m,sigma,epsilon,kij)
    c = context(T,x,m,sigma,epsilon,kij)
    a = core_rho(rho,c)
    ax = zeros(length(x))
    h = 1e-20
    for i in eachindex(x)
        xx = ComplexF64.(x)
        xx[i] += im*h
        cc = context(T,xx,m,sigma,epsilon,kij)
        ax[i] = imag(core_rho(rho,cc).a)/h
    end
    mu = a.a + a.Z - 1 .+ ax .- sum(x .* ax)
    lnphi = a.Z > 0 ? mu .- log(a.Z) : fill(NaN,length(x))
    (; a=a.a, Z=a.Z, mu, lnphi)
end

function thermo(T,rho,x,m,sigma,epsilon,mass,kij; kslope=zeros(length(x),length(x)))
    cc = context(T,x,m,sigma,epsilon,kij)
    eta = packing_check(rho,cc)
    a = chemical(T,rho,x,m,sigma,epsilon,kij)
    h = 1e-20
    ct = context(T+im*h,x,m,sigma,epsilon,kij .+ im*h.*kslope)
    at = imag(core_rho(rho,ct).a)/h
    Ar = R*T*a.a
    H = R*T*(-T*at+a.Z-1)

    # The disclosed public entropy uses the ideal gas at the SAME T and
    # DENSITY: Sres(T,rho) = -(d Ares/dT)|rho,x = -R*(a + T*a_T).
    # A.47 converts this to the SAME T and PRESSURE reference by adding
    # R*log(Z). Keep both conventions explicitly available.
    Srho = R*(-T*at-a.a)
    Spt = a.Z > 0 ? Srho+R*log(a.Z) : NaN
    G = a.Z > 0 ? Ar+R*T*(a.Z-1-log(a.Z)) : NaN
    ok = a.Z > 0 && all(isfinite,a.mu) && all(isfinite,(Ar,H,Srho,Spt,G))
    (; T_K=T, P_Pa=a.Z*R*T*rho, rho_mol_m3=rho,
       rho_kg_m3=rho*sum(x .* mass)/1000, Z=a.Z,
       Ares_J_mol=Ar, Hres_J_mol=H, Sres_J_mol_K=Srho,
       Sres_Trho_J_mol_K=Srho, Sres_TP_J_mol_K=Spt,
       Gres_J_mol=G, lnphi=a.lnphi, muskT_k=a.mu,
       a_reduced=a.a, eta, converged=ok,
       message=ok ? "evaluated" : "fugacity/entropy undefined or nonfinite")
end

function state_failure(T,P,n,message)
    (; T_K=Float64(T), P_Pa=Float64(P), rho_mol_m3=NaN, rho_kg_m3=NaN,
       Z=NaN, Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
       Sres_Trho_J_mol_K=NaN, Sres_TP_J_mol_K=NaN,
       Gres_J_mol=NaN, lnphi=fill(NaN,n), muskT_k=fill(NaN,n),
       a_reduced=NaN, eta=NaN, converged=false, message,
       roots_found=0)
end

function state_impl(p,P,mass,phase; kslope=zeros(length(p.x),length(p.x)))
    phase in ("liquid","vapor","stable") || throw(ArgumentError("invalid phase"))
    c = context(p.T,p.x,p.m,p.sigma,p.epsilon,p.kij)
    roots = density_roots(c,P)
    isempty(roots) && return state_failure(p.T,P,length(p.x),"no mechanically stable pressure root found")
    rho = if phase == "liquid"
        last(roots)
    elseif phase == "vapor"
        first(roots)
    else
        gg = map(roots) do r
            a = core_rho(r,c)
            a.a + a.Z - 1 - log(a.Z)
        end
        roots[argmin(gg)]
    end
    s = thermo(p.T,rho,p.x,p.m,p.sigma,p.epsilon,mass,p.kij;kslope)
    merge(s,(roots_found=length(roots),))
end

function evaluate_state(T_K,P_Pa,x,m,sigma_A,epsilon_K,molar_mass_g_mol,kij,phase)
    p = parameters(T_K,x,m,sigma_A,epsilon_K,kij;mass=molar_mass_g_mol)
    P = positive(P_Pa,"P_Pa")
    state_impl(p,P,Float64.(molar_mass_g_mol),String(phase))
end

function lin2(A,b)
    det = A[1,1]*A[2,2]-A[1,2]*A[2,1]
    scale = max(abs(A[1,1]*A[2,2]),abs(A[1,2]*A[2,1]),1e-30)
    isfinite(det) && abs(det) > 1e-13*scale || return nothing
    [(b[1]*A[2,2]-b[2]*A[1,2])/det,
     (A[1,1]*b[2]-A[2,1]*b[1])/det]
end

function bubble_failure(message; iterations=0)
    (; P_Pa=NaN, y_vapor=fill(NaN,2), rho_liquid_mol_m3=NaN,
       rho_vapor_mol_m3=NaN, converged=false, message, iterations,
       residual=Inf)
end

function pure_saturation(T,m,sigma,epsilon)
    c = context(T,[1.0],[m],[sigma],[epsilon],zeros(1,1))
    cuts = stationary(c)
    length(cuts) > 2 || return nothing
    extremaP = [peta(e,c) for e in cuts[2:end-1]]
    pmax = maximum(extremaP)
    pmax > 0 || return nothing
    function residual(P)
        rr = density_roots(c,P;cuts)
        length(rr) >= 2 || return nothing
        al,av = core_rho(last(rr),c),core_rho(first(rr),c)
        gl = al.a+al.Z-1-log(al.Z)
        gv = av.a+av.Z-1-log(av.Z)
        (f=gl-gv, rl=last(rr), rv=first(rr))
    end
    grid = sort!(unique!(vcat(
        exp.(range(log(max(pmax*1e-14,1e-12)),log(pmax*(1-1e-9)),length=180)),
        collect(range(max(pmax*1e-12,1e-12),pmax*(1-1e-9),length=180)))))
    prev = nothing
    for P in grid
        z = residual(P)
        if z !== nothing
            if abs(z.f) < 1e-10
                return (; P, z.rl, z.rv)
            end
            if prev !== nothing && signbit(z.f) != signbit(prev.z.f)
                lo,hi = prev.P,P
                for it in 1:100
                    mid = (lo+hi)/2
                    zm = residual(mid)
                    zm === nothing && return nothing
                    if abs(zm.f) < 1e-10
                        return (P=mid,rl=zm.rl,rv=zm.rv)
                    end
                    if signbit(zm.f) == signbit(prev.z.f)
                        lo = mid
                    else
                        hi = mid
                    end
                end
                mid = (lo+hi)/2
                zm = residual(mid)
                zm !== nothing && abs(zm.f) < 1e-8 &&
                    return (P=mid,rl=zm.rl,rv=zm.rv)
            end
            prev = (; P,z)
        else
            prev = nothing
        end
    end
    nothing
end

logistic(v) = v >= 0 ? inv(1+exp(-v)) : exp(v)/(1+exp(v))

function bubble_impl(p,mass; P_guess=nothing,y_guess=nothing)
    length(p.x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    x = p.x
    if any(iszero,x)
        i = x[1] == 0 ? 2 : 1
        z = pure_saturation(p.T,p.m[i],p.sigma[i],p.epsilon[i])
        z === nothing && return bubble_failure("pure endpoint has no resolved saturation state")
        return (P_Pa=z.P,y_vapor=copy(x),rho_liquid_mol_m3=z.rl,
                rho_vapor_mol_m3=z.rv,converged=true,message="pure endpoint",
                iterations=0,residual=0.0)
    end
    cl = context(p.T,x,p.m,p.sigma,p.epsilon,p.kij)
    cutsL = stationary(cl)
    function pair(u,v)
        -28 < u < 32 && abs(v) < 32 || return nothing
        P = exp(u)
        yy = logistic(v)
        y = [yy,1-yy]
        rl = density_roots(cl,P;cuts=cutsL)
        isempty(rl) && return nothing
        cv = context(p.T,y,p.m,p.sigma,p.epsilon,p.kij)
        rv = density_roots(cv,P)
        isempty(rv) && return nothing
        rL,rV = last(rl),first(rv)
        rL > rV*(1+1e-4) || return nothing
        l = chemical(p.T,rL,x,p.m,p.sigma,p.epsilon,p.kij)
        vstate = chemical(p.T,rV,y,p.m,p.sigma,p.epsilon,p.kij)
        l.Z > 0 && vstate.Z > 0 || return nothing
        F = log.(x) .+ l.lnphi .- log.(y) .- vstate.lnphi
        all(isfinite,F) || return nothing
        (; P,y,rL,rV,F)
    end
    volatile_first = p.m[1]*p.epsilon[1] < p.m[2]*p.epsilon[2]
    ys = volatile_first ? [0.99999,0.99,0.9,0.5,0.1] : [0.00001,0.01,0.1,0.5,0.9]
    Ps = [100.0,1e4,1e5,1e6,1e7]
    if P_guess !== nothing
        pushfirst!(Ps,positive(P_guess,"P_guess"))
    end
    if y_guess !== nothing
        y0 = Float64(y_guess)
        0 < y0 < 1 || throw(ArgumentError("y_guess must be between zero and one"))
        pushfirst!(ys,y0)
    end
    total = 0
    for P0 in unique(Ps), y0 in unique(ys)
        u,v = log(P0),log(y0/(1-y0))
        z = pair(u,v)
        z === nothing && continue
        for it in 1:70
            total += 1
            err = maximum(abs.(z.F))
            if err < 2e-8
                return (P_Pa=z.P,y_vapor=z.y,rho_liquid_mol_m3=z.rL,
                        rho_vapor_mol_m3=z.rV,converged=true,
                        message="distinct-phase fugacity equilibrium",
                        iterations=total,residual=err)
            end
            J = zeros(2,2)
            valid = true
            h = 2e-4
            for j in 1:2
                zm = j == 1 ? pair(u-h,v) : pair(u,v-h)
                zp = j == 1 ? pair(u+h,v) : pair(u,v+h)
                if zm !== nothing && zp !== nothing
                    J[:,j] = (zp.F-zm.F)/(2h)
                elseif zp !== nothing
                    J[:,j] = (zp.F-z.F)/h
                elseif zm !== nothing
                    J[:,j] = (z.F-zm.F)/h
                else
                    valid = false
                    break
                end
            end
            valid || break
            step = lin2(J,-z.F)
            step === nothing && break
            all(isfinite,step) || break
            step ./= max(1.0,maximum(abs.(step))/2.0)
            accepted = false
            scale = 1.0
            for ls in 1:18
                zn = pair(u+scale*step[1],v+scale*step[2])
                if zn !== nothing && maximum(abs.(zn.F)) < err
                    u += scale*step[1]
                    v += scale*step[2]
                    z = zn
                    accepted = true
                    break
                end
                scale /= 2
            end
            accepted || break
        end
    end
    bubble_failure("no distinct liquid-vapor solution resolved; may be outside coexistence domain";
                   iterations=total)
end

function bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    p = parameters(T_K,x_liquid,m,sigma_A,epsilon_K,kij;mass=molar_mass_g_mol)
    bubble_impl(p,Float64.(molar_mass_g_mol))
end

include("Correlations.jl")
include("DatabaseReader.jl")
include("SourceAPI.jl")

end