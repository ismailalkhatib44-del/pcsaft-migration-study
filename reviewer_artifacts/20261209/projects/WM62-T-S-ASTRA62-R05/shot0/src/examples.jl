function binary_inputs(q,T)
    names = haskey(q,:species) ? names_of(q) : ["N2","CH4"]
    length(names) == 2 || throw(ArgumentError("binary mixture required"))
    db = database_for(q)
    s = named_inputs((species=names,x=[0.5,0.5],database=db))
    return names,named_parameters(s,T)
end

function binary_row(T,x,p,guess=nothing)
    c = prepare(T,x,p,TITAN)
    r = bubble_internal(c,guess=guess)
    return merge(r,(x=copy(x),y=r.y_vapor,P=r.P_Pa,P_bar=r.P_Pa/onebar_in_Pa,
                    rho_L=r.rho_liquid_mol_m3*molarmass(c),
                    rho_V=r.rho_vapor_mol_m3*
                        sum(r.y_vapor[i]*p.mass[i] for i in 1:2)*1e-3))
end

function binary_N2CH4_demo(q::NamedTuple)
    T = positive(get(q,:T_K,110.0),"T_K")
    names,p = binary_inputs(q,T)
    if !haskey(q,:x)
        return binary_diagram(q)
    end
    x = fractions(q.x,2)
    return guarded() do
        merge(binary_row(T,x,p),(species=names,T_K=T,))
    end
end

function binary_diagram(q::NamedTuple)
    T = positive(get(q,:T_K,110.0),"T_K")
    names,p = binary_inputs(q,T)
    if haskey(q,:x_grid)
        grid = vector64(q.x_grid,"x_grid")
    else
        n = get(q,:N_N2,3000)
        n isa Integer && n >= 2 || throw(ArgumentError("N_N2 must be at least two"))
        grid = [0.0001+(i-1)*(0.999-0.0001)/(n-1) for i in 1:n-1]
    end
    !isempty(grid) && all(x -> 0 <= x <= 1,grid) ||
        throw(ArgumentError("invalid binary composition grid"))
    rows = NamedTuple[]
    guess = nothing
    reason = ""
    for a in grid
        try
            r = binary_row(T,[a,1-a],p,guess)
            push!(rows,r)
            if minimum(r.y) > 0
                guess = (log(r.rho_vapor_mol_m3),log(r.y[1])-log(r.y[2]))
            else
                guess = nothing
            end
        catch err
            err isa NoSolution || rethrow()
            reason = "x1=$a: $(err.message)"
            break
        end
    end
    return (converged=length(rows)==length(grid),reason=reason,rows=rows,
            T_K=T,species=names,x=[r.x[1] for r in rows],
            y=[r.y[1] for r in rows],P=[r.P for r in rows],
            P_bar=[r.P_bar for r in rows])
end

function write_binary_diagram(q::NamedTuple)
    r = haskey(q,:diagram) ? q.diagram : binary_diagram(q)
    r.converged || return r
    dir = get(q,:directory,".")
    isdir(dir) || throw(ArgumentError("output directory does not exist"))
    paths = [joinpath(dir,"binary_diag_N2CH4_L.dat"),
             joinpath(dir,"binary_diag_N2CH4_V.dat")]
    for (j,path) in enumerate(paths)
        open(path,"w") do io
            println(io,"# PC-SAFT-Titan -- Daniel Cordier")
            println(io,"# Temperature: ",r.T_K," K")
            println(io,"# Species 1: ",r.species[1])
            println(io,"# Species 2: ",r.species[2])
            println(io,j == 1 ? "# x1 (liq)    P (bar)" : "# y1 (vap)    P (bar)")
            for i in eachindex(r.P_bar)
                println(io,j == 1 ? r.x[i] : r.y[i],"  ",r.P_bar[i])
            end
        end
    end
    return merge(r,(file_out_L=paths[1],file_out_V=paths[2]))
end

function pcsaft_demo(q::NamedTuple)
    # The supplied database slice lacks ethane. Supply its parameterization
    # explicitly from the companion paper for the original third example.
    db = haskey(q,:database) ? q.database :
         read_database_pcsaft((include_ethane=true,))
    q1 = (species=["N2","CH4"],x=[0.2,0.8],P_Pa=150000.0,T_K=90.0,
          phase="vapor",database=db)
    q2 = merge(q1,(phase="liquid",))
    q3 = merge(q2,(species=["N2","CH4","C2H6"],x=[0.2,0.2,0.6]))
    v = pcsaft_PT(q1)
    l = pcsaft_PT(q2)
    t = pcsaft_PT(q3)
    t.converged || return (converged=false,vapor=v,liquid=l,ternary=t,reason=t.reason)
    invstate = pcsaft_Prho(merge(q3,(rho_kg_m3=t.rho,)))
    return (converged=v.converged && l.converged && invstate.converged,
            vapor=v,liquid=l,ternary=t,inverse=invstate,
            rho=t.rho,T_Prho=invstate.converged ? invstate.T : NaN)
end

function display_compil_numpres(q::NamedTuple)
    return (converged=true,compiler_version=string(VERSION),
            epsilon=eps(Float64),huge=floatmax(Float64),
            maxexponent=1024,minexponent=-1021,precision=15,
            gradual=nextfloat(0.0)>0 && nextfloat(0.0)<floatmin(Float64))
end

concapath(q::NamedTuple) = (converged=true,res=rstrip(q.sub1)*"/"*rstrip(q.sub2))