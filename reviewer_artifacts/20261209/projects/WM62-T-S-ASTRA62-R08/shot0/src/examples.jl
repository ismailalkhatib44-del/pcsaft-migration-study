function display_compil_numpres(q::NamedTuple)
    return (converged=true,compiler_version=string(VERSION),
            compiler_options="Julia Float64",
            epsilon=eps(Float64),huge=floatmax(Float64),
            maxexponent=1024,minexponent=-1021,precision=15,
            gradual=nextfloat(0.0) < floatmin(Float64))
end

function concapath(q::NamedTuple)
    return (converged=true,res=string(rstrip(q.sub1),"/",rstrip(q.sub2)))
end

function pcsaft_demo(q::NamedTuple)
    # The additional ethane row and pair constants are explicitly sourced
    # from the accompanying Titan paper, outside the two-row database.
    db = read_database_pcsaft((include_ethane=true,))
    base = (species=["N2","CH4"],x=[0.20,0.80],T_K=90.0,
            P_Pa=1.5e5,database=db)
    vapor = pcsaft_PT(merge(base,(phase="vapor",)))
    liquid = pcsaft_PT(merge(base,(phase="liquid",)))
    ternary = merge(base,(species=["N2","CH4","C2H6"],
                          x=[0.20,0.20,0.60],phase="liquid"))
    third = pcsaft_PT(ternary)
    inverse = pcsaft_Prho(merge(ternary,(rho_kg_m3=third.rho,)))
    return (converged=true,rho=[vapor.rho,liquid.rho,third.rho],
            T_Prho=inverse.T,vapor=vapor,liquid=liquid,
            ternary=third,inverse=inverse)
end

function _diagram_model(q)
    names = _names(get(q,:species,["N2","CH4"]))
    length(names) == 2 && Set(names) == Set(["N2","CH4"]) ||
        throw(ArgumentError("binary demo requires N2 and CH4"))
    _,_,p = _named_model(merge(q,(species=names,x=[0.5,0.5])))
    return names,p
end

"""
With q.x, solve one bubble point. Without q.x, continue along the
source liquid composition grid, omitting its last endpoint as in the
original loop. The source file unit for pressure is bar.
"""
function binary_N2CH4_demo(q::NamedTuple)
    T = _positive(get(q,:T_K,110.0),"T_K")
    names,p = _diagram_model(q)
    idx = findfirst(==("N2"),names)
    if haskey(q,:x)
        x = _composition(q.x,2)
        r = _bubble(T,x,p)
        return merge(r,(x=x,y=r.y_vapor,P=r.P_Pa,
                        P_bar=r.P_Pa/onebar_in_Pa,
                        xN2=x[idx],yN2=r.y_vapor[idx],T_K=T))
    end
    N = get(q,:N_N2,3000)
    N isa Integer && N >= 2 || throw(ArgumentError("N_N2 must be an integer >= 2"))
    xmin = Float64(get(q,:x_N2_1,0.0001))
    xmax = Float64(get(q,:x_N2_2,0.999))
    0 <= xmin < xmax <= 1 || throw(ArgumentError("invalid nitrogen grid"))
    dx = (xmax-xmin)/(N-1)
    xs = Float64[]
    ys = Float64[]
    pressures = Float64[]
    iterations = Int[]
    seed = nothing
    for i in 0:N-2
        xn = xmin+i*dx
        x = idx == 1 ? [xn,1-xn] : [1-xn,xn]
        r = _bubble(T,x,p;seed=seed)
        if !r.converged
            return (converged=false,T_K=T,x=xs,y=ys,xN2=xs,yN2=ys,
                    P=pressures,P_bar=pressures ./ onebar_in_Pa,
                    iterations=iterations,failed_index=i+1,
                    failed_xN2=xn,reason=r.reason)
        end
        push!(xs,xn)
        push!(ys,r.y_vapor[idx])
        push!(pressures,r.P_Pa)
        push!(iterations,r.iterations)
        seed = (r.P_Pa,r.y_vapor[1])
    end
    return (converged=true,T_K=T,x=xs,y=ys,xN2=xs,yN2=ys,
            P=pressures,P_bar=pressures ./ onebar_in_Pa,iterations=iterations)
end

function write_binary_diagram(q::NamedTuple)
    haskey(q,:x) && throw(ArgumentError("the file writer requires a composition sweep"))
    r = binary_N2CH4_demo(q)
    r.converged || return r
    dir = get(q,:output_dir,".")
    isdir(dir) || throw(ArgumentError("output directory does not exist"))
    files = (joinpath(dir,"binary_diag_N2CH4_L.dat"),
             joinpath(dir,"binary_diag_N2CH4_V.dat"))
    for i in 1:2
        coordinates = i == 1 ? r.xN2 : r.yN2
        label = i == 1 ? "xN2 (liq)" : "yN2 (vap)"
        open(files[i],"w") do io
            println(io,"# PC-SAFT-Titan -- Daniel Cordier")
            println(io,"# Temperature ",r.T_K," K")
            println(io,"# Species 1 N2")
            println(io,"# Species 2 CH4")
            println(io,"# ",label,"    P (bar)")
            for j in eachindex(coordinates)
                println(io,coordinates[j]," ",r.P_bar[j])
            end
        end
    end
    return merge(r,(file_out_L=files[1],file_out_V=files[2]))
end