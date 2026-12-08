module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho, alphaV, cpcv_ssound
export cp_solid, cp0_idealgas_joback, read_database_pcsaft, extract_species_prop
export univ_cst, intext_linear, resol_sys2x2, binary_N2CH4_demo
export paper_alkane_parameters

const R = 8.31446261815324
const SI = (R=R, Rp=R, NA=6.02214076e23)
const LEGACY = (R=8.3144621, Rp=1.3806488e-23*6.0221413e23,
                NA=6.0221413e23)
const ETA_MAX = pi/(3sqrt(2.0)) - 1e-9
const CS = 1e-20

# Rows correspond to powers eta^0,...,eta^6; columns to chain coefficients 0,1,2.
const AC = [
 0.9105631445 -0.3084016918 -0.0906148351
 0.6361281449 0.1860531159 0.4527842806
 2.6861347891 -2.5030047259 0.5962700728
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

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    energy::Vector{Float64}
    mass::Vector{Float64}  # g/mol
end

struct CalculationFailure <: Exception
    message::String
end
Base.showerror(io::IO, e::CalculationFailure) = print(io, e.message)

function positive(v, name)
    v isa Real && isfinite(v) && v > 0 ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    Float64(v)
end

function composition(x, n)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    length(x) == n && n > 0 || throw(ArgumentError("composition dimensions"))
    xx = Float64.(x)
    all(isfinite, xx) && all(v -> v >= 0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    abs(sum(xx)-1) <= 1e-10 ||
        throw(ArgumentError("mole fractions must sum to one; no arbitrary normalization"))
    xx ./ sum(xx)
end

function parameters(m, sigma, energy, mass)
    n = length(m)
    n > 0 && length(sigma) == n && length(energy) == n && length(mass) == n ||
        throw(ArgumentError("parameter vectors must have the same nonzero length"))
    for (v, label) in ((m,"m"),(sigma,"sigma_A"),(energy,"epsilon_K"),
                       (mass,"molar_mass_g_mol"))
        v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
        all(z -> z isa Real && isfinite(z) && z > 0, v) ||
            throw(ArgumentError("$label entries must be finite and positive"))
    end
    Parameters(Float64.(m), Float64.(sigma), Float64.(energy), Float64.(mass))
end

function interaction(K, n)
    K isa AbstractMatrix && size(K) == (n,n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    kk = Float64.(K)
    all(isfinite, kk) || throw(ArgumentError("nonfinite kij"))
    maximum(abs.(kk .- transpose(kk))) <= 1e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(kk[i,i]) <= 1e-12, 1:n) ||
        throw(ArgumentError("kij must have zero diagonal"))
    kk = (kk .+ transpose(kk)) ./ 2
    for i in 1:n
        kk[i,i] = 0
    end
    kk
end

function phasecheck(phase)
    s = lowercase(String(phase))
    s in ("liquid","vapor","stable") ||
        throw(ArgumentError("phase must be liquid, vapor, or stable"))
    s
end

# This preparation deliberately accepts complex T and unconstrained complex x.
# Composition derivatives are at fixed molecular number density, without
# renormalizing independent mole fractions (Gross A.33-A.45).
function prepare(T, x, p, K, c; Kd=zeros(size(K)))
    d = p.sigma .* (1 .- 0.12 .* exp.(-3 .* p.energy ./ T))
    s = [sum(x .* p.m .* d.^j) for j in 0:3]
    mb = s[1]
    f1 = (mb-1)/mb
    f2 = f1*(mb-2)/mb
    aa = [AC[i,1]+f1*AC[i,2]+f2*AC[i,3] for i in 1:7]
    bb = [BC[i,1]+f1*BC[i,2]+f2*BC[i,3] for i in 1:7]
    S1 = zero(T + mb)
    S2 = zero(T + mb)
    for i in eachindex(x), j in eachindex(x)
        sigmaij = (p.sigma[i]+p.sigma[j])/2
        eijT = sqrt(p.energy[i]*p.energy[j])*(1-K[i,j])/T
        w = x[i]*x[j]*p.m[i]*p.m[j]*sigmaij^3
        S1 += w*eijT
        S2 += w*eijT^2
    end
    factor = pi/6*c.NA*1e-30*s[4]
    (; T, x, p, K, Kd, d, s, mb, aa, bb, S1, S2, factor)
end

# Reduced residual Helmholtz energy and analytic compressibility.
# s[1:4] are the density-independent moment sums for powers 0:3.
function kernel(n, b, c)
    t = pi/6 * n*c.NA*1e-30
    s0,s1,s2,s3 = b.s
    eta = t*s3
    u = 1-eta
    z2 = t*s2
    ahs = 3t*s1*s2/(s0*u) + t*s2^3/(s0*s3*u^2) +
          (s2^3/(s0*s3^2)-1)*log1p(-eta)
    Zhs = eta/u + 3t*s1*s2/(s0*u^2) +
          t^2*s2^3*(3-eta)/(s0*u^3)
    ahc = b.mb*ahs
    Zhc = b.mb*Zhs
    for i in eachindex(b.x)
        q = b.d[i]/2
        g = 1/u + 3q*z2/u^2 + 2q^2*z2^2/u^3
        rdg = eta/u^2 + q*(3z2/u^2+6z2*eta/u^3) +
              q^2*(4z2^2/u^3+6z2^2*eta/u^4)
        w = b.x[i]*(b.p.m[i]-1)
        ahc -= w*log(g)
        Zhc -= w*rdg/g
    end
    C1 = inv(1 + b.mb*(8eta-2eta^2)/u^4 +
             (1-b.mb)*(20eta-27eta^2+12eta^3-2eta^4)/(u^2*(2-eta)^2))
    C2 = -C1^2*(b.mb*(-4eta^2+20eta+8)/u^5 +
                (1-b.mb)*(2eta^3+12eta^2-48eta+40)/(u^3*(2-eta)^3))
    I1 = zero(eta+b.mb)
    I2 = zero(I1)
    D1 = zero(I1)
    D2 = zero(I1)
    for j in 6:-1:0
        I1 = I1*eta + b.aa[j+1]
        I2 = I2*eta + b.bb[j+1]
        D1 = D1*eta + (j+1)*b.aa[j+1]
        D2 = D2*eta + (j+1)*b.bb[j+1]
    end
    rn = n*c.NA*1e-30
    adisp = -2pi*rn*I1*b.S1-pi*rn*b.mb*C1*I2*b.S2
    Zdisp = -2pi*rn*D1*b.S1-pi*rn*b.mb*(C1*D2+C2*eta*I2)*b.S2
    (; a=ahc+adisp, Z=1+Zhc+Zdisp, eta, ahc, adisp)
end

pressure_eta(eta,b,c) = c.Rp*b.T*(eta/b.factor)*kernel(eta/b.factor,b,c).Z
slope_eta(eta,b,c) = imag(pressure_eta(complex(eta,CS),b,c))/CS

function bisect(f,a,b; maxiter=120)
    fa,fb = f(a),f(b)
    isfinite(fa) && isfinite(fb) ||
        throw(CalculationFailure("nonfinite bracket"))
    fa == 0 && return a
    fb == 0 && return b
    signbit(fa) != signbit(fb) ||
        throw(CalculationFailure("root is not bracketed"))
    for i in 1:maxiter
        mid = (a+b)/2
        mid == a || mid == b || begin
            fm = f(mid)
            isfinite(fm) || throw(CalculationFailure("nonfinite root residual"))
            fm == 0 && return mid
            if signbit(fm) == signbit(fa)
                a,fa = mid,fm
            else
                b,fb = mid,fm
            end
            continue
        end
        return mid
    end
    (a+b)/2
end

# Stationary points partition the isotherm into monotonic intervals. This avoids
# crossing over a narrow pressure root pair when pressure itself is sampled.
function extrema(b,c)
    grid = vcat([0.0], exp.(range(log(1e-10),log(0.02),length=100)),
                collect(range(0.021,ETA_MAX,length=800)))
    ans = Float64[]
    e0 = grid[1]
    d0 = slope_eta(e0,b,c)
    for e1 in grid[2:end]
        d1 = slope_eta(e1,b,c)
        if isfinite(d0) && isfinite(d1)
            if d1 == 0
                push!(ans,e1)
            elseif signbit(d0) != signbit(d1)
                push!(ans,bisect(e -> slope_eta(e,b,c),e0,e1))
            end
        end
        e0,d0 = e1,d1
    end
    sort!(unique(ans))
end

function density_roots(P,b,c,ext=extrema(b,c))
    boundaries = vcat(0.0,ext,ETA_MAX)
    roots = Float64[]
    f(e) = pressure_eta(e,b,c)-P
    for i in 1:length(boundaries)-1
        a,z = boundaries[i],boundaries[i+1]
        fa,fz = f(a),f(z)
        if isfinite(fa) && isfinite(fz) &&
           (fa == 0 || fz == 0 || signbit(fa) != signbit(fz))
            e = fa == 0 ? a : (fz == 0 ? z : bisect(f,a,z))
            e > 0 || continue
            slope_eta(e,b,c) > 0 || continue
            abs(f(e)) <= max(1e-4,2e-8*P) || continue
            n = e/b.factor
            if isempty(roots) || abs(n-roots[end]) > 1e-8*max(n,roots[end])
                push!(roots,n)
            end
        end
    end
    isempty(roots) && throw(CalculationFailure("no mechanically stable density root below close packing"))
    sort!(roots)
end

function chemical(n,b,c)
    base = kernel(n,b,c)
    grad = zeros(length(b.x))
    for i in eachindex(grad)
        xc = complex.(b.x)
        xc[i] += im*CS
        bc = prepare(b.T,xc,b.p,b.K,c)
        grad[i] = imag(kernel(n,bc,c).a)/CS
    end
    mu = base.a + base.Z - 1 .+ grad .- sum(b.x .* grad)
    lnphi = base.Z > 0 ? mu .- log(base.Z) : fill(NaN,length(mu))
    (; base..., mu, lnphi)
end

function properties(n,b,c; caloric=true)
    z = chemical(n,b,c)
    n > 0 && 0 < z.eta < ETA_MAX ||
        throw(ArgumentError("density must be positive and packing fraction below close packing"))
    P = n*c.Rp*b.T*z.Z
    at = NaN
    if caloric
        bc = prepare(complex(b.T,CS),b.x,b.p,b.K .+ im*CS.*b.Kd,c)
        at = imag(kernel(n,bc,c).a)/CS
    end
    H = c.R*b.T*(-b.T*at+z.Z-1)
    # The public reference entropy uses the ideal gas at the same T and
    # density: Sres(T,rho) = -(d Ares/d T)_rho.
    # Gross A.47 converts this to the same-T,P reference with +R*log(Z).
    S = c.R*(-b.T*at-z.a)
    S_TP = z.Z > 0 ? S+c.R*log(z.Z) : NaN
    good = all(isfinite,z.mu) && isfinite(z.a) && isfinite(z.Z) && z.Z > 0
    (; converged=good, message=good ? "ok" : "nonpositive Z or nonfinite fugacity",
       rho_mol_m3=n, rho_kg_m3=n*sum(b.x .* b.p.mass)/1000,
       T_K=Float64(real(b.T)), P_Pa=Float64(real(P)), Z=z.Z,
       Ares_J_mol=c.R*b.T*z.a, Hres_J_mol=H, Sres_J_mol_K=S,
       Sres_Trho_J_mol_K=S, Sres_TP_J_mol_K=S_TP,
       lnphi=z.lnphi, muskT_k=z.mu, eta=z.eta, a_reduced=z.a)
end

function phase_density(P,b,c,phase,ext=extrema(b,c))
    roots = density_roots(P,b,c,ext)
    if phase == "vapor"
        return roots[1]
    elseif phase == "liquid"
        return roots[end]
    end
    gs = [begin
        k = kernel(n,b,c)
        k.a+k.Z-1-log(k.Z)
    end for n in roots]
    roots[argmin(gs)]
end

function failure(n,msg)
    v = fill(NaN,n)
    (; converged=false, message=String(msg),
       rho_mol_m3=NaN, rho_kg_m3=NaN, T_K=NaN, P_Pa=NaN,
       Z=NaN, Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
       Sres_Trho_J_mol_K=NaN, Sres_TP_J_mol_K=NaN,
       lnphi=v, muskT_k=copy(v), eta=NaN, a_reduced=NaN,
       rho=NaN, T=NaN, P=NaN, Psaft=NaN, ares=NaN, a_res=NaN,
       ln_phi_k=copy(v), hressRT=NaN, hressRT_corrected=NaN,
       Cp=NaN, Cv=NaN, ssound=NaN, alpha_V=NaN)
end

function guard(f,n)
    try
        f()
    catch e
        e isa CalculationFailure || rethrow()
        failure(n,e.message)
    end
end

function evaluate_pressure(T_K,rho_mol_m3,x,m,sigma_A,epsilon_K,kij)
    T = positive(T_K,"T_K")
    n = positive(rho_mol_m3,"rho_mol_m3")
    p = parameters(m,sigma_A,epsilon_K,ones(length(m)))
    xx = composition(x,length(m))
    K = interaction(kij,length(m))
    b = prepare(T,xx,p,K,SI)
    n*b.factor < ETA_MAX || throw(ArgumentError("packing fraction exceeds close packing"))
    z = kernel(n,b,SI)
    P = n*R*T*z.Z
    good = all(isfinite,(P,z.Z,z.a))
    (; P_Pa=P, Z=z.Z, Ares_J_mol=R*T*z.a, converged=good,
       message=good ? "evaluated homogeneous isotherm" : "nonfinite EOS")
end

function evaluate_state(T_K,P_Pa,x,m,sigma_A,epsilon_K,molar_mass_g_mol,kij,phase)
    T,P = positive(T_K,"T_K"),positive(P_Pa,"P_Pa")
    p = parameters(m,sigma_A,epsilon_K,molar_mass_g_mol)
    xx = composition(x,length(m))
    K = interaction(kij,length(m))
    ph = phasecheck(phase)
    guard(length(xx)) do
        b = prepare(T,xx,p,K,SI)
        n = phase_density(P,b,SI,ph)
        properties(n,b,SI)
    end
end

function native_result(r)
    # Preserve the existing named-wrapper entropy convention. Both explicitly
    # named reference-state entropies are also retained in the result.
    merge(r,(rho=r.rho_kg_m3, T=r.T_K, P=r.P_Pa, Psaft=r.P_Pa,
             ares=r.Ares_J_mol, a_res=r.Ares_J_mol, ln_phi_k=r.lnphi,
             Sres_J_mol_K=r.Sres_TP_J_mol_K))
end

include("database.jl")
include("correlations.jl")

function native_model(q,T)
    names = strip.(String.(q.species))
    db = database_for(q)
    rec = [get(db.compounds,s,nothing) for s in names]
    any(isnothing,rec) && throw(ArgumentError("species absent from selected database"))
    length(unique(names)) == length(names) ||
        throw(ArgumentError("duplicate species names"))
    all(r -> r.assoflag == 0,rec) ||
        throw(ArgumentError("association terms are unfinished and unsupported"))
    p = parameters([r.numseg for r in rec],[r.segdiam for r in rec],
                   [r.segenerg for r in rec],[1000r.molmass for r in rec])
    xx = composition(q.x,length(names))
    K = zeros(length(names),length(names))
    Kd = similar(K)
    fill!(Kd,0)
    for i in eachindex(names), j in i+1:length(names)
        key = pairkey(names[i],names[j])
        haskey(db.pairs,key) || throw(ArgumentError("missing interaction for $(key)"))
        a,b = db.pairs[key].a,db.pairs[key].b
        K[i,j] = K[j,i] = a+1e-4*b*T
        Kd[i,j] = Kd[j,i] = 1e-4*b
    end
    prepare(T,xx,p,K,LEGACY;Kd=Kd)
end

function pcsaft_rhoT(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    rho = positive(q.rho_kg_m3,"rho_kg_m3")
    phasecheck(get(q,:phase,"liquid"))
    b = native_model(q,T)
    n = rho/(sum(b.x .* b.p.mass)/1000)
    guard(length(b.x)) do
        native_result(properties(n,b,LEGACY))
    end
end
P_pcsaft_rho(q::NamedTuple) = pcsaft_rhoT(q)

function P_pcsaft_eta(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    e = positive(q.eta,"eta")
    e < ETA_MAX || throw(ArgumentError("eta exceeds close packing"))
    b = native_model(q,T)
    guard(length(b.x)) do
        native_result(properties(e/b.factor,b,LEGACY))
    end
end

function native_PT(q; source_enthalpy=true)
    T,P = positive(q.T_K,"T_K"),positive(q.P_Pa,"P_Pa")
    phase = phasecheck(get(q,:phase,"liquid"))
    b = native_model(q,T)
    guard(length(b.x)) do
        n = phase_density(P,b,LEGACY,phase)
        r = native_result(properties(n,b,LEGACY))
        hcorrect = r.Hres_J_mol/(LEGACY.R*T)
        hsource = NaN
        if source_enthalpy
            h = T*1e-4
            # Literal source optional output: differentiate dimensional A at
            # constant P, with kij frozen at the central T.
            b1 = prepare(T-h,b.x,b.p,b.K,LEGACY)
            b2 = prepare(T+h,b.x,b.p,b.K,LEGACY)
            n1 = phase_density(P,b1,LEGACY,phase)
            n2 = phase_density(P,b2,LEGACY,phase)
            A1 = LEGACY.R*(T-h)*kernel(n1,b1,LEGACY).a
            A2 = LEGACY.R*(T+h)*kernel(n2,b2,LEGACY).a
            hsource = -(A2-A1)/(2h*LEGACY.R)+r.Z-1
        end
        merge(r,(hressRT=hsource,hressRT_corrected=hcorrect))
    end
end
pcsaft_PT(q::NamedTuple) = native_PT(q)
Zandmu_pcsaft_PT(q::NamedTuple) = native_PT(q;source_enthalpy=false)

function pcsaft_Prho(q::NamedTuple)
    P = positive(q.P_Pa,"P_Pa")
    rho = positive(q.rho_kg_m3,"rho_kg_m3")
    phasecheck(get(q,:phase,"liquid"))
    base = native_model(q,273.0)
    n = rho/(sum(base.x .* base.p.mass)/1000)
    bounds = get(q,:T_bounds_K,(0.001,1e5))
    length(bounds) == 2 || throw(ArgumentError("T_bounds_K needs two bounds"))
    lo,hi = positive(bounds[1],"lower T"),positive(bounds[2],"upper T")
    lo < hi || throw(ArgumentError("T bounds out of order"))
    at(T) = prepare(T,base.x,base.p,base.K .+ (T-273).*base.Kd,
                    LEGACY;Kd=base.Kd)
    function f(T)
        b = at(T)
        n*b.factor < ETA_MAX || return NaN
        n*LEGACY.Rp*T*kernel(n,b,LEGACY).Z-P
    end
    guard(length(base.x)) do
        grid = sort!(unique(vcat(exp.(range(log(lo),log(hi),length=250)),
                                lo < 273 < hi ? [273.0] : Float64[])))
        roots = Float64[]
        t0,f0 = grid[1],f(grid[1])
        for t1 in grid[2:end]
            f1 = f(t1)
            if isfinite(f0) && isfinite(f1) &&
               (f0 == 0 || f1 == 0 || signbit(f0) != signbit(f1))
                push!(roots,f0 == 0 ? t0 : (f1 == 0 ? t1 : bisect(f,t0,t1)))
            end
            t0,f0 = t1,f1
        end
        isempty(roots) && throw(CalculationFailure("no temperature root in T_bounds_K"))
        T = roots[argmin(abs.(log.(roots ./ 273)))]
        abs(f(T)) <= max(1e-4,2e-8P) ||
            throw(CalculationFailure("temperature pressure residual"))
        native_result(properties(n,at(T),LEGACY))
    end
end
Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function alphaV(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    r = native_PT(q;source_enthalpy=false)
    r.converged || return r
    r1 = native_PT(merge(q,(T_K=T*(1-1e-4),));source_enthalpy=false)
    r2 = native_PT(merge(q,(T_K=T*(1+1e-4),));source_enthalpy=false)
    r1.converged && r2.converged || return failure(length(q.x),"expansion side state failed")
    value = -(r2.rho-r1.rho)/(2e-4*T*r.rho)
    (; converged=isfinite(value),alpha_V=value,rho=r.rho)
end

function cpcv_ssound(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    r = native_PT(q;source_enthalpy=false)
    r.converged || return r
    b = native_model(q,T)
    n = r.rho_mol_m3
    h = T*1e-3
    bm = native_model(q,T-h)
    bp = native_model(q,T+h)
    zm,zp = kernel(n,bm,LEGACY),kernel(n,bp,LEGACY)
    Am = LEGACY.R*(T-h)*zm.a
    Ap = LEGACY.R*(T+h)*zp.a
    ATT = (Ap-2r.Ares_J_mol+Am)/h^2
    dn = 1e-3*n
    Pm = (n-dn)*LEGACY.Rp*T*kernel(n-dn,b,LEGACY).Z
    Pp = (n+dn)*LEGACY.Rp*T*kernel(n+dn,b,LEGACY).Z
    k_T = inv(n*(Pp-Pm)/(2dn))
    alpha = k_T*n*LEGACY.Rp*((T+h)*zp.Z-(T-h)*zm.Z)/(2h)
    cp0 = sum(b.x[i]*ideal_cp(strip(String(q.species[i])),T)
              for i in eachindex(b.x))
    Cv = cp0-LEGACY.R-T*ATT
    # Preserve the source arithmetic mean by default. Explicit correction
    # available as q.molar_mass_rule="mole_fraction".
    rule = get(q,:molar_mass_rule,"source_arithmetic")
    rule in ("source_arithmetic","mole_fraction") ||
        throw(ArgumentError("molar_mass_rule must be source_arithmetic or mole_fraction"))
    M = rule == "source_arithmetic" ? sum(b.p.mass)/length(b.p.mass)/1000 :
                                    sum(b.x .* b.p.mass)/1000
    Cp = Cv+T*alpha^2/k_T/r.rho*M
    w2 = Cp/Cv/k_T/r.rho
    sound = isfinite(w2) && w2 >= 0 ? sqrt(w2) : NaN
    good = all(isfinite,(Cp,Cv,sound,k_T)) && k_T > 0 && Cv > 0 && Cp > 0
    (; converged=good,rho=r.rho,Cp,Cv,ssound=sound,k_T,alpha,
       Cp0_idealgas=cp0,message=good ? "ok" : "unstable caloric or acoustic result")
end

include("equilibrium.jl")

univ_cst(q::NamedTuple) =
    (converged=true,a=copy(transpose(AC)),b=copy(transpose(BC)))

function resol_sys2x2(q::NamedTuple)
    A,B = q.A,q.B
    size(A) == (2,2) && length(B) == 2 || throw(ArgumentError("2 by 2 dimensions required"))
    all(isfinite,A) && all(isfinite,B) || throw(ArgumentError("nonfinite linear system"))
    det = A[1,1]*A[2,2]-A[2,1]*A[1,2]
    det == 0 && return (converged=false,X=fill(NaN,2),message="singular matrix")
    X = [(B[1]*A[2,2]-B[2]*A[1,2])/det,
         (A[1,1]*B[2]-A[2,1]*B[1])/det]
    (; converged=all(isfinite,X),X)
end

function intext_linear(q::NamedTuple)
    xx,yy,t = Float64.(q.x),Float64.(q.y),Float64(q.x0)
    length(xx) == length(yy) && length(xx) >= 2 ||
        throw(ArgumentError("interpolation dimensions"))
    all(isfinite,xx) && all(isfinite,yy) && isfinite(t) ||
        throw(ArgumentError("nonfinite interpolation input"))
    all(diff(xx) .> 0) || throw(ArgumentError("abscissae must strictly increase"))
    j = clamp(searchsortedlast(xx,t),1,length(xx)-1)
    d = (yy[j+1]-yy[j])/(xx[j+1]-xx[j])
    (; converged=true,y0=yy[j]+d*(t-xx[j]),dydx0=d,d2ydx20=0.0,
       extrapolated=t < xx[1] || t > xx[end])
end

# Appendix B is an explicit, separately named paper correlation. It never
# replaces database parameters.
function paper_alkane_parameters(q::NamedTuple)
    M = positive(q.molar_mass_g_mol,"molar_mass_g_mol")
    M >= 16.043 || throw(ArgumentError("Appendix B domain starts at methane"))
    f = (M-16.043)/M
    g = f*(M-2*16.043)/M
    sigma = 3.7039-0.3226*f+0.6907*g
    ratio = 0.06233-0.02236*f-0.01563*g
    energy = 150.03+80.68*f+38.96*g
    (; converged=true,sigma_A=sigma,m=ratio*M,epsilon_K=energy,m_over_M=ratio)
end

end