function pcsaft_demo(q::NamedTuple)
    base = (species=["N2","CH4"],x=[0.2,0.8],P_Pa=1.5e5,T_K=90.0)
    vapor = pcsaft_PT(merge(base,(phase="vapor",)))
    liquid = pcsaft_PT(merge(base,(phase="liquid",)))
    ternary_input = (species=["N2","CH4","C2H6"],x=[0.2,0.2,0.6],
                     P_Pa=1.5e5,T_K=90.0,phase="liquid",database=:cordier)
    ternary = pcsaft_PT(ternary_input)
    inverse = ternary.converged ?
        pcsaft_Prho(merge(ternary_input,(rho_kg_m3=ternary.rho,))) :
        (converged=false,message="ternary state unavailable")
    return (converged=vapor.converged && liquid.converged &&
            ternary.converged && inverse.converged,
            vapor=vapor,liquid=liquid,ternary=ternary,inverse=inverse,
            rho=ternary.converged ? ternary.rho : NaN,
            T_Prho=inverse.converged ? inverse.T : NaN)
end

function _binary_params(q)
    names = get(q,:species,["N2","CH4"])
    length(names) == 2 || throw(ArgumentError("binary calculation requires two species"))
    return _named_params(merge(q,(species=names,)))
end

function _binary_point(T,x,p;seed=nothing)
    b = _bubble(T,x,p;seed=seed)
    return merge(b,(x=copy(x),y=b.y_vapor,P=b.P_Pa,P_bar=b.P_Pa/onebar_in_Pa,
                    rho_L=b.rho_liquid_mol_m3*sum(x .* p.mass),
                    rho_V=b.rho_vapor_mol_m3*sum(b.y_vapor .* p.mass)))
end

function binary_diagram(q::NamedTuple)
    T = _positive(get(q,:T_K,110.0),"T_K")
    p = _binary_params(q)
    if haskey(q,:x_grid)
        grid = _vector(q.x_grid,"x_grid")
    else
        n = get(q,:N_N2,3000)
        n isa Integer && n >= 2 || throw(ArgumentError("N_N2 must be an integer >= 2"))
        a = Float64(get(q,:x_N2_1,0.0001))
        b = Float64(get(q,:x_N2_2,0.999))
        grid = collect(range(a,b;length=n))[1:end-1]
    end
    !isempty(grid) && all(t -> 0 <= t <= 1,grid) ||
        throw(ArgumentError("invalid liquid composition grid"))
    rows = NamedTuple[]
    seed = nothing
    for (i,x1) in enumerate(grid)
        x = [x1,1-x1]
        ans = _guard(() -> _binary_point(T,x,p;seed=seed))
        if !ans.converged
            return (converged=false,points=rows,failed_index=i,T_K=T,
                    message=ans.message,x=[s.x[1] for s in rows],
                    y=[s.y[1] for s in rows],P=[s.P for s in rows],
                    P_bar=[s.P_bar for s in rows])
        end
        push!(rows,ans)
        seed = ans
    end
    return (converged=true,points=rows,T_K=T,x=[s.x[1] for s in rows],
            y=[s.y[1] for s in rows],P=[s.P for s in rows],
            P_bar=[s.P_bar for s in rows])
end

function binary_N2CH4_demo(q::NamedTuple)
    if haskey(q,:x)
        p = _binary_params(q)
        x = _composition(q.x,2)
        T = _positive(get(q,:T_K,110.0),"T_K")
        return _guard(() -> _binary_point(T,x,p))
    end
    return binary_diagram(q)
end

function write_binary_diagram(q::NamedTuple)
    result = binary_diagram(q)
    result.converged || return result
    dir = get(q,:output_dir,".")
    isdir(dir) || throw(ArgumentError("output directory does not exist"))
    names = get(q,:species,["N2","CH4"])
    paths = [joinpath(dir,"binary_diag_N2CH4_L.dat"),
             joinpath(dir,"binary_diag_N2CH4_V.dat")]
    for j in 1:2
        open(paths[j],"w") do io
            println(io,"# PC-SAFT-Titan -- Daniel Cordier")
            @printf(io,"# Temperature: %.2f K\n",result.T_K)
            println(io,"# Species 1: ",names[1])
            println(io,"# Species 2: ",names[2])
            println(io,j == 1 ? "# x1 (liq)      P (bar)" : "# y1 (vap)      P (bar)")
            values = j == 1 ? result.x : result.y
            for i in eachindex(values)
                @printf(io,"%15.7E%15.7E\n",values[i],result.P_bar[i])
            end
        end
    end
    return merge(result,(file_out_L=paths[1],file_out_V=paths[2]))
end