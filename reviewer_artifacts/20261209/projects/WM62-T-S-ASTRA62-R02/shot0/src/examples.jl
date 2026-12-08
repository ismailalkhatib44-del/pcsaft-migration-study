function pcsaft_demo(q::NamedTuple)
    # The supplied database slice lacks ethane. Use the explicitly identified
    # 2021 paper supplement for the original third demonstration.
    T = _positive(get(q,:T_K,90.0),"T_K")
    P = _positive(get(q,:P_Pa,1.5e5),"P_Pa")
    dbdir = get(q,:database_dir,DATABASE_DIR)
    binary = (species=["N2","CH4"],x=[0.2,0.8],T_K=T,P_Pa=P,database_dir=dbdir)
    vapor = pcsaft_PT(merge(binary,(phase="vapor",)))
    liquid = pcsaft_PT(merge(binary,(phase="liquid",)))
    ternary = (species=["N2","CH4","C2H6"],x=[0.2,0.2,0.6],T_K=T,P_Pa=P,
               phase="liquid",dataset=:cordier2021,database_dir=dbdir)
    third = pcsaft_PT(ternary)
    if !third.converged
        return (converged=false,vapor=vapor,liquid=liquid,ternary=third,
                message="ternary demonstration failed")
    end
    inverse = pcsaft_Prho(merge(ternary,(rho_kg_m3=third.rho,)))
    return (converged=vapor.converged && liquid.converged && inverse.converged,
            vapor=vapor,liquid=liquid,ternary=third,inverse=inverse,
            rho=[get(vapor,:rho,NaN),get(liquid,:rho,NaN),third.rho],
            T_Prho=get(inverse,:T,NaN))
end

function _diagram_model(q,T)
    dbdir = get(q,:database_dir,DATABASE_DIR)
    mix = _mixture((species=["N2","CH4"],x=[0.5,0.5],database_dir=dbdir))
    return _native_model(mix,T)
end

function binary_N2CH4_demo(q::NamedTuple)
    T = _positive(get(q,:T_K,110.0),"T_K")
    model = _diagram_model(q,T)
    if haskey(q,:x)
        names = haskey(q,:species) ? _names(q) : ["N2","CH4"]
        _require(names == ["N2","CH4"],"demo order must be N2, CH4")
        x = _composition(q.x,2)
        return _attempt() do
            w = _bubble(model,T,x)
            merge(w,(x=x,y=w.y_vapor,P=w.P_Pa,P_bar=w.P_Pa/onebar_in_Pa,
                     xN2=x[1],yN2=w.y_vapor[1]))
        end
    end
    return binary_diagram(q)
end

function binary_diagram(q::NamedTuple)
    T = _positive(get(q,:T_K,110.0),"T_K")
    model = _diagram_model(q,T)
    n = get(q,:N_N2,3000)
    _require(n isa Integer && n >= 2,"N_N2 must be an integer of at least two")
    x1 = Float64(get(q,:x_N2_1,0.0001))
    x2 = Float64(get(q,:x_N2_2,0.999))
    _require(0 <= x1 < x2 <= 1,"invalid nitrogen composition interval")
    grid = haskey(q,:x_grid) ? _vec(q.x_grid,"x_grid") :
           collect(range(x1,x2;length=n))[1:end-1]
    _require(!isempty(grid) && all(t -> 0 <= t <= 1,grid),"invalid x_grid")
    xs = Float64[]
    ys = Float64[]
    ps = Float64[]
    rl = Float64[]
    rv = Float64[]
    previous = nothing
    for (i,xn) in enumerate(grid)
        x = [xn,1-xn]
        result = _attempt() do
            _bubble(model,T,x;previous=previous)
        end
        if !result.converged
            return (converged=false,message=result.message,failed_index=i,
                    T_K=T,x=xs,y=ys,P=ps,P_bar=ps./onebar_in_Pa,
                    rho_liquid_mol_m3=rl,rho_vapor_mol_m3=rv)
        end
        push!(xs,xn)
        push!(ys,result.y_vapor[1])
        push!(ps,result.P_Pa)
        push!(rl,result.rho_liquid_mol_m3)
        push!(rv,result.rho_vapor_mol_m3)
        previous = result.log_variables
    end
    return (converged=true,T_K=T,x=xs,y=ys,P=ps,P_bar=ps./onebar_in_Pa,
            rho_liquid_mol_m3=rl,rho_vapor_mol_m3=rv)
end

function write_diagram(q::NamedTuple)
    w = haskey(q,:result) ? q.result : binary_diagram(q)
    w.converged || return w
    dir = String(get(q,:output_dir,"."))
    _require(isdir(dir),"output directory must already exist")
    liquid = joinpath(dir,"binary_diag_N2CH4_L.dat")
    vapor = joinpath(dir,"binary_diag_N2CH4_V.dat")
    for (file,col,title) in ((liquid,w.x,"xN2 (liq)"),(vapor,w.y,"yN2 (vap)"))
        open(file,"w") do io
            println(io,"# PC-SAFT-Titan -- Daniel Cordier")
            println(io,"# Temperature (K) ",w.T_K)
            println(io,"# Species 1 N2")
            println(io,"# Species 2 CH4")
            println(io,"# ",title,"    P (bar)")
            for i in eachindex(w.P_bar)
                println(io,col[i],"    ",w.P_bar[i])
            end
        end
    end
    return (converged=true,file_out_L=liquid,file_out_V=vapor,rows=length(w.x))
end