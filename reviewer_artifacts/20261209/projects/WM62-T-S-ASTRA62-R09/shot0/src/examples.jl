function binary_equilibrium(q::NamedTuple)
    T = _positive(q.T_K,"T_K")
    names,x,p = _named(q)
    b = _bubble(T,x,p,TITAN)
    b.converged || return b
    merge(b,(P=b.P_Pa,P_bar=b.P_Pa/BAR,x=x,y=b.y_vapor,
             rho_L=b.rho_liquid_mol_m3*_mass(x,p),
             rho_V=b.rho_vapor_mol_m3*_mass(b.y_vapor,p)))
end

function binary_N2CH4_demo(q::NamedTuple)
    T = _positive(get(q,:T_K,110.0),"T_K")
    N = Int(get(q,:N_N2,3000))
    N >= 2 || throw(ArgumentError("N_N2 must be at least two"))
    lo = Float64(get(q,:x_N2_1,0.0001))
    hi = Float64(get(q,:x_N2_2,0.999))
    0 < lo < hi < 1 || throw(ArgumentError("invalid nitrogen composition range"))
    input = merge(q,(species=["N2","CH4"],x=[lo,1-lo]))
    names,x,p = _named(input)
    xl,yv,pb = Float64[],Float64[],Float64[]
    rl,rv = Float64[],Float64[]
    guess = nothing
    for i in 1:N-1
        xn = lo+(i-1)*(hi-lo)/(N-1)
        x = [xn,1-xn]
        b = _bubble(T,x,p,TITAN;guess=guess)
        if !b.converged
            return (converged=false,reason=b.reason,failed_index=i,
                    failed_x_N2=xn,x=xl,y=yv,P=pb .* BAR,P_bar=pb,
                    rho_L=rl,rho_V=rv,T=T)
        end
        guess = (b.P_Pa,b.y_vapor[1])
        push!(xl,xn)
        push!(yv,b.y_vapor[1])
        push!(pb,b.P_Pa/BAR)
        push!(rl,b.rho_liquid_mol_m3*_mass(x,p))
        push!(rv,b.rho_vapor_mol_m3*_mass(b.y_vapor,p))
    end
    (converged=true,x=xl,y=yv,P=pb .* BAR,P_bar=pb,rho_L=rl,rho_V=rv,T=T)
end

function write_diagram(q::NamedTuple)
    result = hasproperty(q,:result) ? q.result : binary_N2CH4_demo(q)
    result.converged || return result
    dir = String(get(q,:output_dir,"."))
    isdir(dir) || mkpath(dir)
    fileL = joinpath(dir,"binary_diag_N2CH4_L.dat")
    fileV = joinpath(dir,"binary_diag_N2CH4_V.dat")
    for (path,values,label) in ((fileL,result.x,"xN2 (liq)"),(fileV,result.y,"yN2 (vap)"))
        open(path,"w") do io
            println(io,"# PC-SAFT-Titan -- Daniel Cordier")
            println(io,"# Temperature: ",result.T," K")
            println(io,"# Species 1: N2")
            println(io,"# Species 2: CH4")
            println(io,"# ",label,"    P (bar)")
            for i in eachindex(values)
                println(io,values[i],"  ",result.P_bar[i])
            end
        end
    end
    merge(result,(file_out_L=fileL,file_out_V=fileV))
end

function pcsaft_demo(q::NamedTuple)
    base = (species=["N2","CH4"],x=[0.2,0.8],T_K=90.0,P_Pa=1.5e5)
    vapor = pcsaft_PT(merge(base,(phase="vapor",)))
    liquid = pcsaft_PT(merge(base,(phase="liquid",)))
    ternary_input = (species=["N2","CH4","C2H6"],x=[0.2,0.2,0.6],
                     T_K=90.0,P_Pa=1.5e5,phase="liquid",include_ethane=true)
    ternary = pcsaft_PT(ternary_input)
    inverse = ternary.converged ?
              pcsaft_Prho(merge(ternary_input,(rho_kg_m3=ternary.rho,))) :
              (converged=false,reason="ternary density unavailable")
    (converged=vapor.converged && liquid.converged && ternary.converged &&
               inverse.converged,
     vapor=vapor,liquid=liquid,ternary=ternary,inverse=inverse,
     T_Prho=inverse.converged ? inverse.T : NaN)
end