function numerical_precision(q::NamedTuple)
    return (converged=true,compiler_version=string(VERSION),
            epsilon=eps(Float64),huge=floatmax(Float64),
            minexponent=exponent(floatmin(Float64))+1,
            maxexponent=exponent(floatmax(Float64))+1,
            precision=floor(Int,(precision(Float64)-1)*log10(2)),
            gradual=floatmin(Float64)/2>0)
end

function pcsaft_demo(q::NamedTuple)
    db = haskey(q,:database) ? q.database : titan_database(q)
    base = (species=["N2","CH4"],x=[0.2,0.8],P_Pa=1.5*BAR,T_K=90.0,
            database=db,compute_hressRT=false)
    vapor = pcsaft_PT(merge(base,(phase="vapor",)))
    liquid = pcsaft_PT(merge(base,(phase="liquid",)))
    tern = merge(base,(phase="liquid",species=["N2","CH4","C2H6"],x=[0.2,0.2,0.6]))
    ternary = pcsaft_PT(tern)
    inverse = pcsaft_Prho(merge(tern,(rho_kg_m3=ternary.rho,)))
    return (converged=true,vapor=vapor,liquid=liquid,ternary=ternary,
            rho=[vapor.rho,liquid.rho,ternary.rho],T_Prho=inverse.T)
end

function _binary_data(q)
    names = haskey(q,:species) ? _names(q) : ["N2","CH4"]
    length(names)==2 || throw(ArgumentError("binary diagram requires two species"))
    db = _db(q)
    return names,db
end

# One equilibrium point, with the source's liquid and vapor output names.
function binary_N2CH4_demo(q::NamedTuple)
    names,db = _binary_data(q)
    T = _positive(get(q,:T_K,110.0),"T_K")
    x = _composition(get(q,:x,[0.0001,0.9999]))
    d = _native_data((species=names,x=x,database=db))
    p = _native_params(d,T)
    result = _bubble(T,p,TITAN)
    return merge(result,(x=x,y=result.y_vapor,P=result.P_Pa,
                         P_bar=result.P_Pa/BAR,T=T))
end

# The original loop writes N_N2-1 points and excludes its last grid node.
function binary_diagram(q::NamedTuple)
    names,db = _binary_data(q)
    T = _positive(get(q,:T_K,110.0),"T_K")
    n = Int(get(q,:N_N2,3000))
    n>=2 || throw(ArgumentError("N_N2 must be at least two"))
    a = Float64(get(q,:x_N2_1,0.0001))
    b = Float64(get(q,:x_N2_2,0.999))
    0<=a<b<=1 || throw(ArgumentError("invalid composition bounds"))
    d = _native_data((species=names,x=[a,1-a],database=db))
    p0 = _native_params(d,T)
    xs = Float64[]
    ys = Float64[]
    ps = Float64[]
    rl = Float64[]
    rv = Float64[]
    warm = nothing
    failure = 0
    for i in 1:n-1
        x = a+(i-1)*(b-a)/(n-1)
        p = merge(p0,(x=[x,1-x],))
        ans = _bubble(T,p,TITAN;warm=warm)
        if !ans.converged
            failure = i
            break
        end
        push!(xs,x)
        push!(ys,ans.y_vapor[1])
        push!(ps,ans.P_Pa)
        push!(rl,ans.rho_liquid_mol_m3)
        push!(rv,ans.rho_vapor_mol_m3)
        warm = ans
    end
    return (converged=failure==0,failed_index=failure,species=names,T=T,
            x=xs,y=ys,P=ps,P_bar=ps ./ BAR,
            rho_liquid_mol_m3=rl,rho_vapor_mol_m3=rv)
end

# Writing is explicit so calculations have no filesystem side effects.
function write_diagram(q::NamedTuple)
    result = haskey(q,:result) ? q.result : binary_diagram(q)
    result.converged || throw(ErrorException("incomplete diagram at index $(result.failed_index)"))
    dir = get(q,:output_directory,".")
    isdir(dir) || throw(ArgumentError("output directory does not exist"))
    fileL = joinpath(dir,"binary_diag_N2CH4_L.dat")
    fileV = joinpath(dir,"binary_diag_N2CH4_V.dat")
    for (file,values,label) in ((fileL,result.x,"x (liq)"),(fileV,result.y,"y (vap)"))
        open(file,"w") do io
            println(io,"# PC-SAFT-Titan -- Daniel Cordier")
            println(io,"# Temperature (K) ",result.T)
            println(io,"# Species ",join(result.species," "))
            println(io,"# ",label,"    P (bar)")
            for i in eachindex(values)
                @printf(io,"%15.7E%15.7E\n",values[i],result.P_bar[i])
            end
        end
    end
    return (converged=true,file_out_L=fileL,file_out_V=fileV,
            nrows=length(result.x))
end