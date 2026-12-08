# Single-pass reader. Kept separately to make database parsing reviewable.
function read_database_pcsaft(q::NamedTuple)
    dir = get(q,:database_dir,DATA_DIR)
    cpfile = joinpath(dir,"COMPOUNDS_DATA_PC-SAFT_withASSO.data")
    kifile = joinpath(dir,"COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data")
    compounds = NamedTuple[]
    interactions = NamedTuple[]
    names = Set{String}()
    pairs = Set{Tuple{String,String}}()
    for line in eachline(cpfile)
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        f = split(s;limit=9)
        length(f) >= 8 || throw(ArgumentError("malformed compound database row"))
        name = String(f[1])
        name in names && throw(ArgumentError("duplicate compound $name"))
        push!(names,name)
        mass,m,sig,epsi = parse.(Float64,f[2:5])
        flag = parse(Int,f[6])
        ae,av = parse.(Float64,f[7:8])
        all(v -> isfinite(v) && v > 0,(mass,m,sig,epsi)) ||
            throw(ArgumentError("invalid compound parameters"))
        all(isfinite,(ae,av)) || throw(ArgumentError("invalid association metadata"))
        push!(compounds,(name=name,molmass=mass,numseg=m,segdiam=sig,
            segenerg=epsi,assoflag=flag,assenerg=ae,assvol=av,
            ref=length(f) == 9 ? String(f[9]) : ""))
    end
    for line in eachline(kifile)
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        f = split(s;limit=5)
        length(f) >= 4 || throw(ArgumentError("malformed interaction database row"))
        n1,n2 = String(f[1]),String(f[2])
        key = n1 <= n2 ? (n1,n2) : (n2,n1)
        key in pairs && throw(ArgumentError("duplicate interaction pair"))
        push!(pairs,key)
        a,b = parse.(Float64,f[3:4])
        all(isfinite,(a,b)) || throw(ArgumentError("invalid interaction coefficients"))
        push!(interactions,(name1=n1,name2=n2,a=a,b=b,
            ref=length(f) == 5 ? String(f[5]) : ""))
    end
    dataset = get(q,:dataset,"source")
    if dataset == "cordier2021"
        if !("C2H6" in names)
            push!(compounds,(name="C2H6",molmass=0.0300690,numseg=1.6114,
                segdiam=3.5245,segenerg=190.9926,assoflag=0,assenerg=0.0,
                assvol=0.0,ref="Cordier et al. 2021, Table 1 and page 4"))
            for (n,a) in (("N2",0.07),("CH4",0.0))
                key = n <= "C2H6" ? (n,"C2H6") : ("C2H6",n)
                key in pairs && throw(ArgumentError("supplemental interaction duplicates custom database"))
                push!(interactions,(name1="C2H6",name2=n,a=a,b=0.0,
                    ref="Cordier et al. 2021 page 4"))
            end
        end
    elseif dataset != "source"
        throw(ArgumentError("dataset must be source or cordier2021"))
    end
    (; compdatabase=compounds, compdatabase_interac=interactions, converged=true)
end