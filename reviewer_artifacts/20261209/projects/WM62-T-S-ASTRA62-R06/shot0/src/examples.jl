function binary_bubble(q::NamedTuple)
    data,x = _mixture(q)
    _require(length(x)==2,"binary_bubble requires two species")
    T = _positive(q.T_K,"T_K")
    p = _named_model(data,T)
    return _guard() do
        b = _bubble(p,x,T)
        return merge(b,(P=b.P_Pa,x=copy(x),y=b.y_vapor,
                        P_bar=b.P_Pa/onebar_in_Pa))
    end
end

function _write_diagram(dir,T,xx,yy,pressure)
    _require(isdir(dir),"output_dir must be an existing directory")
    for (phase,values,label) in (("L",xx,"xN2 (liq)"),("V",yy,"yN2 (vap)"))
        file = joinpath(dir,"binary_diag_N2CH4_$(phase).dat")
        open(file,"w") do io
            println(io,"# PC-SAFT-Titan -- Daniel Cordier")
            println(io,"# Julia migration")
            println(io,"# Temperature: ",T," K")
            println(io,"# Species 1: N2")
            println(io,"# Species 2: CH4")
            println(io,"# ",label,"   P (bar)")
            for i in eachindex(values)
                println(io,values[i],"  ",pressure[i]/onebar_in_Pa)
            end
        end
    end
end

function binary_N2CH4_demo(q::NamedTuple)
    T = _positive(get(q,:T_K,110.0),"T_K")
    n = get(q,:N_N2,3000)
    _require(n isa Integer && n>=2,"N_N2 must be an integer of at least two")
    low = Float64(get(q,:x_N2_1,0.0001))
    high = Float64(get(q,:x_N2_2,0.999))
    _require(0<=low<high<=1,"invalid N2 composition interval")
    names = ["N2","CH4"]
    data = _named_data(merge(q,(species=names,)))
    p = _named_model(data,T)
    grid = haskey(q,:x_grid) ? _vector(q.x_grid,"x_grid") :
           [low+(i-1)*(high-low)/(n-1) for i in 1:n-1]
    _require(!isempty(grid) && all(t -> 0<=t<=1,grid),"invalid liquid N2 grid")
    xs,ys,ps = Float64[],Float64[],Float64[]
    rl,rv = Float64[],Float64[]
    warm = nothing
    message = ""
    for x1 in grid
        x = [x1,1-x1]
        answer = _guard() do
            _bubble(p,x,T;warm=warm)
        end
        if !answer.converged
            message = "failure at x_N2=$(x1): $(answer.message)"
            break
        end
        push!(xs,x1)
        push!(ys,answer.y_vapor[1])
        push!(ps,answer.P_Pa)
        push!(rl,answer.rho_liquid_mol_m3)
        push!(rv,answer.rho_vapor_mol_m3)
        warm = (answer.y_vapor,answer.rho_vapor_mol_m3)
    end
    if get(q,:write_files,false)
        _write_diagram(get(q,:output_dir,pwd()),T,xs,ys,ps)
    end
    return (converged=length(xs)==length(grid),message=message,T=T,x=xs,y=ys,
            P=ps,P_bar=ps ./ onebar_in_Pa,rho_liquid_mol_m3=rl,
            rho_vapor_mol_m3=rv,points_completed=length(xs))
end

function pcsaft_demo(q::NamedTuple)
    base = merge(q,(T_K=90.0,P_Pa=150000.0,species=["N2","CH4"],x=[0.2,0.8]))
    vapor = pcsaft_PT(merge(base,(phase="vapor",)))
    liquid = pcsaft_PT(merge(base,(phase="liquid",)))
    ternaryq = merge(base,(phase="liquid",species=["N2","CH4","C2H6"],
                            x=[0.2,0.2,0.6]))
    ternary = pcsaft_PT(ternaryq)
    if !ternary.converged
        return (converged=false,vapor=vapor,liquid=liquid,ternary=ternary,
                message="ternary calculation failed")
    end
    inverse = pcsaft_Prho(merge(ternaryq,(rho_kg_m3=ternary.rho,)))
    ok = vapor.converged && liquid.converged && ternary.converged && inverse.converged
    return (converged=ok,vapor=vapor,liquid=liquid,ternary=ternary,
            inverse=inverse,T_Prho=inverse.converged ? inverse.T : NaN)
end