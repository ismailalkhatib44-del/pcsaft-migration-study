# Columns correspond to the powers 0 through 6.
# Rows correspond to the three chain-length coefficients in Table 1.
const ACOEF = [
    0.9105631445 0.6361281449 2.6861347891 -26.547362491 97.759208784 -159.59154087 91.297774084
    -0.3084016918 0.1860531159 -2.5030047259 21.419793629 -65.255885330 83.318680481 -33.746922930
    -0.0906148351 0.4527842806 0.5962700728 -1.7241829131 -4.1302112531 13.776631870 -8.6728470368
]
const BCOEF = [
    0.7240946941 2.2382791861 -4.0025849485 -21.003576815 26.855641363 206.55133841 -355.60235612
    -0.5755498075 0.6995095521 3.8925673390 -17.215471648 192.67226447 -161.82646165 -165.20769346
    0.0976883116 -0.2557574982 -9.1558561530 20.642075974 -38.804430052 93.626774077 -29.666905585
]

univ_cst(q::NamedTuple) = (converged=true, a=copy(ACOEF), b=copy(BCOEF))

function coefficients(C, m)
    u = (m-1)/m
    v = u*(m-2)/m
    return ntuple(i -> C[1,i]+u*C[2,i]+v*C[3,i], 7)
end

# The context is also evaluated with a complex temperature or composition.
# All sums are analytic, without conjugating complex arguments.
function prepare(T, x, p::Parameters, units=SI)
    n = length(x)
    d = [p.sigma[i]*(1-0.12*exp(-3*p.energy[i]/T)) for i in 1:n]
    D0 = sum(x[i]*p.m[i] for i in 1:n)
    D1 = sum(x[i]*p.m[i]*d[i] for i in 1:n)
    D2 = sum(x[i]*p.m[i]*d[i]^2 for i in 1:n)
    D3 = sum(x[i]*p.m[i]*d[i]^3 for i in 1:n)
    S1 = zero(D3+T)
    S2 = zero(D3+T)
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i]+p.sigma[j])/2
        E = sqrt(p.energy[i]*p.energy[j])*(1-p.kij[i,j])/T
        weight = x[i]*x[j]*p.m[i]*p.m[j]*sigmaij^3
        S1 += weight*E
        S2 += weight*E^2
    end
    h = (pi/6)*units.number*D3
    return (T=T, x=x, p=p, units=units, m=D0, d=d, D3=D3, h=h,
            q1=3*D1*D2/(D0*D3), q2=D2^3/(D0*D3^2),
            radius=[d[i]*D2/(2*D3) for i in 1:n],
            chain=[x[i]*(p.m[i]-1) for i in 1:n],
            a=coefficients(ACOEF,D0), b=coefficients(BCOEF,D0),
            s1=6*S1/D3, s2=6*D0*S2/D3)
end

@inline function series(c, e)
    val = c[7]
    der = 7*c[7]
    for j in 6:-1:1
        val = val*e+c[j]
        der = der*e+j*c[j]
    end
    return val, der
end

@inline function compressibility_terms(m, e)
    t = 1-e
    w = 2-e
    U = (8*e-2*e^2)/t^4
    V = (20*e-27*e^2+12*e^3-2*e^4)/(t*w)^2
    C1 = inv(1+m*U+(1-m)*V)
    C2 = -C1^2*(m*(-4*e^2+20*e+8)/t^5 +
                    (1-m)*(2*e^3+12*e^2-48*e+40)/(t*w)^3)
    return C1,C2
end

# Gross and Sadowski Appendix A. Ratios of moments cancel powers of
# density analytically, including in the dilute limit.
function reduced_parts(c, e)
    t = 1-e
    r = e/t
    ahs = c.q1*r+c.q2*r/t+(c.q2-1)*log1p(-e)
    ahc = c.m*ahs
    for i in eachindex(c.chain)
        v = c.radius[i]*r
        logg = log1p(v)+log1p(2*v)-log1p(-e)
        ahc -= c.chain[i]*logg
    end
    C1,_ = compressibility_terms(c.m,e)
    I1,_ = series(c.a,e)
    I2,_ = series(c.b,e)
    adisp = -2*e*c.s1*I1-e*c.s2*C1*I2
    return ahc,adisp
end

@inline function reduced(c, e)
    hc,disp = reduced_parts(c,e)
    return hc+disp
end

function zparts(c, e)
    t = 1-e
    r = e/t
    zhs = r+c.q1*r/t+c.q2*(3-e)*r^2/t
    zhc = c.m*zhs
    for i in eachindex(c.chain)
        v = c.radius[i]*r
        dlogg = r+(v/(1+v)+2*v/(1+2*v))/t
        zhc -= c.chain[i]*dlogg
    end
    C1,C2 = compressibility_terms(c.m,e)
    _,J1 = series(c.a,e)
    I2,J2 = series(c.b,e)
    zdisp = -2*e*c.s1*J1-e*c.s2*(C1*J2+C2*e*I2)
    return zhc,zdisp
end

@inline function zfactor(c,e)
    a,b = zparts(c,e)
    return 1+a+b
end

@inline scaled_pressure(c,e) = e*zfactor(c,e)
@inline pressure_at(c,e) = scaled_pressure(c,e)*c.units.Rpressure*c.T/c.h
@inline pressure_slope(c,e) = imag(scaled_pressure(c,complex(e,STEP)))/STEP

function check_packing(e)
    isfinite(e) && 0 < e <= ETA_MAX ||
        throw(ArgumentError("packing fraction must be positive and at most pi/(3sqrt(2))"))
    return e
end

function molarmass(c)
    return sum(c.x[i]*c.p.mass[i] for i in eachindex(c.x))*1e-3
end

# A.33 uses independent mole fraction derivatives at fixed number density.
# The complex-step derivative includes the derivative of the explicit
# x_i factor multiplying log(g_ii) in A.4.
function chemical(c, e)
    rho = e/c.h
    a = reduced(c,e)
    Z = zfactor(c,e)
    dx = zeros(length(c.x))
    xc = ComplexF64.(c.x)
    for i in eachindex(xc)
        xc[i] += complex(0.0,STEP)
        cc = prepare(c.T,xc,c.p,c.units)
        dx[i] = imag(reduced(cc,rho*cc.h))/STEP
        xc[i] = complex(c.x[i],0.0)
    end
    avg = sum(c.x[i]*dx[i] for i in eachindex(dx))
    mu = [a+(Z-1)+v-avg for v in dx]
    all(isfinite,mu) && isfinite(a) && isfinite(Z) ||
        throw(NoSolution("nonfinite thermodynamic result"))
    return a,Z,mu
end

function at_temperature_derivative(c, rho)
    ct = prepare(complex(c.T,STEP),c.x,c.p,c.units)
    return imag(reduced(ct,rho*ct.h))/STEP
end

function thermodynamics(c,e)
    check_packing(e)
    rho = e/c.h
    a,Z,mu = chemical(c,e)
    Z > 0 || throw(NoSolution("a real fugacity coefficient requires positive Z"))
    lnphi = mu .- log(Z)
    da = at_temperature_derivative(c,rho)
    rt = c.units.Renergy*c.T
    A = rt*a
    H = rt*(-c.T*da+Z-1)
    Sv = c.units.Renergy*(-c.T*da-a)
    Sp = Sv+c.units.Renergy*log(Z)
    P = rho*c.units.Rpressure*c.T*Z
    all(isfinite,(rho,A,H,Sv,Sp,P)) && all(isfinite,lnphi) ||
        throw(NoSolution("nonfinite state properties"))
    return (converged=true, T_K=c.T, P_Pa=P, rho_mol_m3=rho,
            rho_kg_m3=rho*molarmass(c), Z=Z, eta=e,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=Sv,
            Sres_TV_J_mol_K=Sv, Sres_TP_J_mol_K=Sp,
            Gres_J_mol=rt*(a+Z-1-log(Z)), lnphi=lnphi,
            muskT_k=mu, a_reduced=a)
end

function evaluate_pressure(T_K,rho_mol_m3,x,m,sigma_A,epsilon_K,kij)
    T = positive(T_K,"T_K")
    rho = positive(rho_mol_m3,"rho_mol_m3")
    p = parameters(m,sigma_A,epsilon_K,nothing,kij)
    c = prepare(T,fractions(x,length(p.m)),p)
    e = check_packing(rho*c.h)
    Z = zfactor(c,e)
    P = rho*R*T*Z
    A = R*T*reduced(c,e)
    all(isfinite,(P,Z,A)) || return (converged=false,reason="nonfinite pressure calculation")
    return (converged=true,P_Pa=P,Z=Z,Ares_J_mol=A,eta=e,
            mechanically_stable=pressure_slope(c,e)>0)
end

# Find the mechanical stability boundaries by bracketing stationary
# points of P(eta). A local minimum refinement resolves narrow loops.
function slope_zero(c,a,b)
    fa = pressure_slope(c,a)
    for k in 1:65
        mid = (a+b)/2
        fm = pressure_slope(c,mid)
        if (fa > 0) == (fm > 0)
            a = mid
            fa = fm
        else
            b = mid
        end
        b-a < 3e-15 && break
    end
    return (a+b)/2
end

function stable_spans(c)
    N = 144
    h = ETA_MAX/N
    grid = [i*h for i in 0:N]
    grid[end] = ETA_MAX
    slopes = [pressure_slope(c,e) for e in grid]
    all(isfinite,slopes) || throw(NoSolution("nonfinite pressure derivative"))
    zeros_eta = Float64[]
    for i in 1:N
        if (slopes[i] > 0) != (slopes[i+1] > 0)
            push!(zeros_eta,slope_zero(c,grid[i],grid[i+1]))
        end
    end
    for i in 2:N
        if 0 < slopes[i] < 0.05 && slopes[i] <= slopes[i-1] &&
           slopes[i] <= slopes[i+1] && slopes[i-1] > 0 && slopes[i+1] > 0
            lo,hi = grid[i-1],grid[i+1]
            for k in 1:36
                a = (2*lo+hi)/3
                b = (lo+2*hi)/3
                if pressure_slope(c,a) < pressure_slope(c,b)
                    hi = b
                else
                    lo = a
                end
            end
            v = (lo+hi)/2
            if pressure_slope(c,v) < 0
                push!(zeros_eta,slope_zero(c,grid[i-1],v))
                push!(zeros_eta,slope_zero(c,v,grid[i+1]))
            end
        end
    end
    sort!(zeros_eta)
    edges = vcat(0.0,zeros_eta,ETA_MAX)
    spans = Tuple{Float64,Float64}[]
    for i in 1:length(edges)-1
        a,b = edges[i],edges[i+1]
        if b-a > 1e-13 && pressure_slope(c,(a+b)/2) > 0
            push!(spans,(a,b))
        end
    end
    isempty(spans) && throw(NoSolution("no mechanically stable packing interval"))
    return spans
end

# Solve eta*Z = P*h/(R*T) on one increasing branch using safeguarded
# Newton steps. A missing branch is represented internally by nothing.
function invert_span(c,span,target)
    lo,hi = span
    f0 = scaled_pressure(c,lo)-target
    f1 = scaled_pressure(c,hi)-target
    f0 <= 0 <= f1 || return nothing
    f0 == 0 && return lo
    f1 == 0 && return hi
    e = lo == 0 && target < hi ? target : (lo+hi)/2
    best = e
    error = Inf
    for k in 1:100
        f = scaled_pressure(c,e)-target
        if abs(f) < error
            best = e
            error = abs(f)
        end
        if abs(f) <= 2e-13*target
            return e
        end
        if f > 0
            hi = e
        else
            lo = e
        end
        hi-lo <= 4*eps(max(abs(e),1e-300)) && break
        s = pressure_slope(c,e)
        next = e-f/s
        if !isfinite(next) || !(lo < next < hi) || next == e
            next = (lo+hi)/2
        end
        e = next
    end
    error <= max(2e-9*target,5e-14*max(best,1e-12)) ||
        return nothing
    return best
end

function density_root(c,P,phase)
    target = P*c.h/(c.units.Rpressure*c.T)
    isfinite(target) && target > 0 || throw(NoSolution("pressure scale outside numerical range"))
    spans = stable_spans(c)
    roots = Float64[]
    for span in spans
        e = invert_span(c,span,target)
        if e !== nothing && e > 0 && zfactor(c,e) > 0
            push!(roots,e)
        end
    end
    isempty(roots) && throw(NoSolution("no positive stable density root in the packing domain"))
    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end
    # At fixed pressure and composition, the ideal-gas reference is common.
    g = [reduced(c,e)+zfactor(c,e)-1-log(zfactor(c,e)) for e in roots]
    return roots[argmin(g)]
end

function state_at(c,P,phase)
    e = density_root(c,P,phase)
    state = thermodynamics(c,e)
    err = abs(state.P_Pa-P)
    err <= max(2e-8*P,2e-5) || throw(NoSolution("pressure inversion residual too large"))
    return merge(state,(P_Pa=P, pressure_residual_Pa=state.P_Pa-P,phase=phase))
end

function evaluate_state(T_K,P_Pa,x,m,sigma_A,epsilon_K,molar_mass_g_mol,kij,phase)
    T = positive(T_K,"T_K")
    P = positive(P_Pa,"P_Pa")
    ph = phase_name(phase)
    p = parameters(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    c = prepare(T,fractions(x,length(p.m)),p)
    return guarded() do
        state_at(c,P,ph)
    end
end

# Optional paper correlation. This is kept separate from the Titan database.
function alkane_parameters(q::NamedTuple)
    M = positive(q.molar_mass_g_mol,"molar_mass_g_mol")
    M >= 16.043 || throw(ArgumentError("Appendix B starts with methane at 16.043 g/mol"))
    u = (M-16.043)/M
    v = u*(M-2*16.043)/M
    sig = 3.7039-0.3226*u+0.6907*v
    ratio = 0.06233-0.02236*u-0.01563*v
    E = 150.03+80.68*u+38.96*v
    return (converged=true,sigma_A=sig,m_over_M=ratio,m=M*ratio,epsilon_K=E)
end