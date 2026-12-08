function binary_bubble(q::NamedTuple)
    f,x,_ = _named(q)
    T = _positive(q.T_K,"T_K")
    _require(length(x)==2,"binary_bubble requires a binary composition")
    return _safe() do
        b = _bubble(f,T,x)
        return merge(b,(P=b.P_Pa,P_bar=b.P_Pa/onebar_in_Pa,
                        x=x,y=b.y_vapor,T=T))
    end
end

function display_compil_numpres(q::NamedTuple)
    gradual = try
        !Base.get_zero_subnormals()
    catch
        missing
    end
    return (converged=true,compiler_version=string(VERSION),
            epsilon=eps(Float64),huge=floatmax(Float64),
            tiny=floatmin(Float64),maxexponent=1024,minexponent=-1021,
            precision=floor(Int,(precision(Float64)-1)*log10(2.0)),
            gradual=gradual)
end

"""
    pcsaft_demo((;))

Recreate the 90 K, 1.5 bar binary vapor and liquid examples and
the ternary liquid / inverse-temperature example. The latter uses
the documented Cordier supplement.
"""
function pcsaft_demo(q::NamedTuple)
    T = _positive(get(q,:T_K,90.0),"T_K")
    P = _positive(get(q,:P_Pa,1.5e5),"P_Pa")
    binary = (species=["N2","CH4"],x=[0.2,0.8],T_K=T,P_Pa=P)
    vapor = pcsaft_PT(merge(binary,(phase="vapor",)))
    liquid = pcsaft_PT(merge(binary,(phase="liquid",)))
    ternary = (species=["N2","CH4","C2H6"],x=[0.2,0.2,0.6],
               T_K=T,P_Pa=P,phase="liquid",catalog="cordier")
    tr = pcsaft_PT(ternary)
    inverse = tr.converged ? pcsaft_Prho(merge(ternary,(rho_kg_m3=tr.rho,))) :
              (converged=false,message="ternary PT calculation failed")
    ok = vapor.converged && liquid.converged && tr.converged && inverse.converged
    return (converged=ok,vapor=vapor,liquid=liquid,ternary=tr,
            inverse=inverse,T_Prho=inverse.converged ? inverse.T : NaN,
            numerical_precision=display_compil_numpres((;)))
end

"""
    binary_N2CH4_demo(q)

Trace the N2/CH4 bubble curve. The default 3000-point grid emits
the first 2999 rows, as in the Fortran loop. An explicit x_grid
emits every supplied value. File output is opt-in via output_dir.
"""
function binary_N2CH4_demo(q::NamedTuple)
    T = _positive(get(q,:T_K,110.0),"T_K")
    if haskey(q,:x_grid)
        grid = _vec(q.x_grid,"x_grid")
        _require(!isempty(grid) && all(z -> 0<=z<=1,grid),"invalid liquid N2 grid")
    else
        n = get(q,:N_N2,3000)
        _require(n isa Integer && n>=2,"N_N2 must be an integer of at least two")
        lo = Float64(get(q,:x_N2_1,0.0001))
        hi = Float64(get(q,:x_N2_2,0.999))
        _require(0<=lo<hi<=1,"invalid nitrogen grid endpoints")
        grid = collect(range(lo,hi;length=n))[1:end-1]
    end
    nq = merge(q,(species=["N2","CH4"],x=[grid[1],1-grid[1]]))
    f,_,_ = _named(nq)
    xout,yout,pout = Float64[],Float64[],Float64[]
    rl,rv = Float64[],Float64[]
    previous = nothing
    reason = ""
    for z in grid
        x = [z,1-z]
        b = _safe(() -> _bubble(f,T,x;previous=previous))
        if !b.converged
            reason = "equilibrium failed at x_N2=$z: $(b.message)"
            break
        end
        previous = b.seed
        push!(xout,z)
        push!(yout,b.y_vapor[1])
        push!(pout,b.P_Pa)
        push!(rl,b.rho_liquid_kg_m3)
        push!(rv,b.rho_vapor_kg_m3)
    end
    result = (converged=isempty(reason),message=reason,T=T,T_K=T,
              x=xout,y=yout,xN2=xout,yN2=yout,P=pout,
              P_Pa=pout,P_bar=pout ./ onebar_in_Pa,
              rho_L=rl,rho_V=rv,completed=length(xout),requested=length(grid))
    if haskey(q,:output_dir)
        files = write_binary_diagram(result,String(q.output_dir))
        return merge(result,files)
    end
    return result
end

function write_binary_diagram(result,dir::AbstractString)
    mkpath(dir)
    fileL = joinpath(dir,"binary_diag_N2CH4_L.dat")
    fileV = joinpath(dir,"binary_diag_N2CH4_V.dat")
    for (path,values,label) in ((fileL,result.xN2,"xN2 (liq)"),
                                (fileV,result.yN2,"yN2 (vap)"))
        open(path,"w") do io
            println(io,"# PC-SAFT-Titan -- Daniel Cordier")
            println(io,"# Julia migration")
            println(io,"# Temperature: ",result.T_K," K")
            println(io,"# Species 1: N2")
            println(io,"# Species 2: CH4")
            println(io,"# ",label,"  P (bar)")
            for i in eachindex(values)
                println(io,values[i]," ",result.P_bar[i])
            end
            if !result.converged
                println(io,"# Incomplete curve. ",result.message)
            end
        end
    end
    return (file_out_L=fileL,file_out_V=fileV)
end