function pcsaft_demo(q::NamedTuple)
    db = read_database_pcsaft((cordier2021=true,))
    base = (species=["N2","CH4"],x=[0.2,0.8],P_Pa=1.5e5,T_K=90.0,database=db)
    vapor = pcsaft_PT(merge(base,(phase="vapor",)))
    liquid = pcsaft_PT(merge(base,(phase="liquid",)))
    ternary_q = (species=["N2","CH4","C2H6"],x=[0.2,0.2,0.6],
                 P_Pa=1.5e5,T_K=90.0,phase="liquid",database=db)
    ternary = pcsaft_PT(ternary_q)
    inverse = ternary.converged ?
        pcsaft_Prho(merge(ternary_q,(rho_kg_m3=ternary.rho,))) :
        _native_failure(3,"ternary forward calculation failed")
    return (converged=vapor.converged && liquid.converged && ternary.converged &&
            inverse.converged,vapor=vapor,liquid=liquid,ternary=ternary,
            rho=[vapor.rho,liquid.rho,ternary.rho],T_Prho=inverse.T,
            inverse=inverse)
end

function _binary_model(q)
    names = _names(get(q,:species,["N2","CH4"]))
    length(names) == 2 || throw(ArgumentError("binary mixture required"))
    c = _named_parameters(merge(q,(species=names,)))
    return names,c
end

function binary_diagram(q::NamedTuple)
    names,c = _binary_model(q)
    T = _positive(get(q,:T_K,110.0),"T_K")
    if haskey(q,:grid)
        grid = _vector(q.grid,"grid")
        isempty(grid) && throw(ArgumentError("empty composition grid"))
    else
        n = get(q,:N_N2,3000)
        n isa Integer && n >= 2 || throw(ArgumentError("N_N2 must be an integer >= 2"))
        a = Float64(get(q,:x_N2_1,0.0001))
        b = Float64(get(q,:x_N2_2,0.999))
        0 <= a < b <= 1 || throw(ArgumentError("invalid diagram interval"))
        # The Fortran loop covers 1:N_N2-1, excluding the final grid point.
        grid = [a+(i-1)*(b-a)/(n-1) for i in 1:(n-1)]
    end
    all(t -> 0 <= t <= 1,grid) || throw(ArgumentError("invalid grid mole fraction"))
    pressures = fill(NaN,length(grid))
    y = fill(NaN,length(grid))
    rl = fill(NaN,length(grid))
    rv = fill(NaN,length(grid))
    ok = falses(length(grid))
    previous = nothing
    for i in eachindex(grid)
        x = [grid[i],1-grid[i]]
        r = _bubble(c,T,x;initial=previous)
        if r.converged
            pressures[i] = r.P_Pa
            y[i] = r.y_vapor[1]
            rl[i] = r.rho_liquid_mol_m3
            rv[i] = r.rho_vapor_mol_m3
            ok[i] = true
            previous = r
        else
            previous = nothing
        end
    end
    return (converged=all(ok),point_converged=ok,species=names,T_K=T,
            x=grid,y=y,P=pressures,P_bar=pressures ./ BAR,
            rho_liquid_mol_m3=rl,rho_vapor_mol_m3=rv)
end

function binary_N2CH4_demo(q::NamedTuple)
    if !haskey(q,:x)
        return binary_diagram(q)
    end
    names,c = _binary_model(q)
    x = _composition(q.x,2)
    T = _positive(get(q,:T_K,110.0),"T_K")
    r = _bubble(c,T,x)
    return merge(r,(species=names,x=x,y=r.y_vapor,P=r.P_Pa,P_bar=r.P_Pa/BAR))
end

function write_diagram(q::NamedTuple)
    diagram = haskey(q,:diagram) ? q.diagram : binary_diagram(q)
    diagram.converged || throw(ArgumentError("diagram has unconverged rows"))
    dir = get(q,:output_dir,".")
    isdir(dir) || throw(ArgumentError("output_dir must already exist"))
    left = joinpath(dir,"binary_diag_N2CH4_L.dat")
    right = joinpath(dir,"binary_diag_N2CH4_V.dat")
    if !get(q,:overwrite,false) && (isfile(left) || isfile(right))
        throw(ArgumentError("diagram file already exists, set overwrite=true to replace"))
    end
    for (path,column,label) in ((left,diagram.x,"x"),(right,diagram.y,"y"))
        open(path,"w") do io
            println(io,"# PC-SAFT-Titan -- Daniel Cordier, Julia migration")
            println(io,"# Temperature (K) ",diagram.T_K)
            println(io,"# Species ",join(diagram.species," "))
            println(io,"# ",label,diagram.species[1],"  P (bar)")
            for i in eachindex(column)
                println(io,column[i]," ",diagram.P_bar[i])
            end
        end
    end
    return (converged=true,file_out_L=left,file_out_V=right)
end