# Consolidated compatibility interface for nonthermodynamic source utilities.
const TIMER_RUNNING = falses(256)
const TIMER_START = zeros(256)
const TIMER_COUNT = zeros(256)
const STYLE_CODES = Dict(
"bright"=>1,"faint"=>2,"italic"=>3,"underline"=>4,"blink_slow"=>5,"blink_fast"=>6,
"black"=>30,"red"=>31,"green"=>32,"yellow"=>33,"blue"=>34,"magenta"=>35,"cyan"=>36,"white"=>37,
"background_black"=>40,"background_red"=>41,"background_green"=>42,
"background_yellow"=>43,"background_blue"=>44,"background_magenta"=>45,
"background_cyan"=>46,"background_white"=>47)

function escape_sequence(style)
    codes = [0]
    for w in split(lowercase(style))
        haskey(STYLE_CODES,w) && push!(codes,STYLE_CODES[w])
    end
    "\e["*join(codes,";")*"m"
end

function fixed_string(v,ilen,flen)
    ilen>=0 && flen>=0 || throw(ArgumentError("negative format width"))
    s = Printf.format(Printf.Format("%.$(flen)f"),Float64(v))
    lpad(s,max(length(s),ilen+1+flen))
end

function utilities(q::NamedTuple)
    op = String(q.operation)
    if op == "concapath"
        return (converged=true,res=rstrip(q.sub1)*"/"*rstrip(q.sub2))
    elseif op == "alloc_error"
        return (converged=q.nstat==0,nstat=q.nstat)
    elseif op == "display_compil_numpres"
        return (converged=true,compiler_version=string(VERSION),epsilon=eps(Float64),
            huge=floatmax(Float64),maxexponent=1024,minexponent=-1021,precision=53,
            underflow_support=true,gradual=nextfloat(0.0)>0)
    elseif startswith(op,"iif")
        return (converged=true,result=q.expression ? q.true_value : q.false_value)
    elseif op == "lower_case"
        return (converged=true,string=lowercase(q.string))
    elseif op == "split_string"
        v = split(q.string,q.delimiter;keepempty=true)
        return (converged=true,substrings=String.(v),substring_count=length(v))
    elseif op == "integer_to_string"
        return (converged=true,result=lpad(string(q.integer_value),get(q,:string_length,0)))
    elseif startswith(op,"real_to_string")
        v = Float64(q.real_value)
        il,fl,el = get(q,:integer_length,1),get(q,:fractional_length,6),get(q,:exponent_length,2)
        if op == "real_to_string" || !isfinite(v)
            return (converged=true,result=fixed_string(v,il,fl))
        end
        ex = v==0 ? 0 : floor(Int,log10(abs(v)))
        coeff = v==0 ? 0.0 : v/10.0^ex
        s = fixed_string(coeff,il,fl)
        if op == "real_to_string_scientific"
            s *= ex==0 ? repeat(" ",8+el) : " x (10^"*lpad(string(ex),el)*")"
        else
            estr = ex<0 ? "-"*lpad(string(-ex),max(0,el-1),'0') : lpad(string(ex),el,'0')
            s = ex==0 ? repeat(" ",1+el)*s : s*"E"*estr
        end
        return (converged=true,result=s)
    elseif op in ("get_time","start_timer","stop_timer","reset_timer","get_timer_count")
        t = time_ns()/1e9
        op=="get_time" && return (converged=true,get_time=t)
        id = get(q,:timer_id,1)
        id in 1:256 || throw(ArgumentError("timer_id must be 1:256"))
        if op=="start_timer" && !TIMER_RUNNING[id]
            TIMER_START[id]=t
            TIMER_RUNNING[id]=true
        elseif op=="stop_timer" && TIMER_RUNNING[id]
            TIMER_COUNT[id]+=t-TIMER_START[id]
            TIMER_RUNNING[id]=false
        elseif op=="reset_timer"
            TIMER_RUNNING[id]=false
            TIMER_START[id]=0
            TIMER_COUNT[id]=0
        end
        count = TIMER_COUNT[id]+(TIMER_RUNNING[id] ? t-TIMER_START[id] : 0.0)
        return (converged=true,get_timer_count=count)
    elseif op == "get_escape_sequence"
        return (converged=true,escape_sequence=escape_sequence(q.style_string))
    elseif op in ("write_formatted","wf","start_section","end_section","set_formatting","clear_formatting")
        esc = get(q,:use_escape_codes,true)
        width = get(q,:section_width,60)
        text = String(get(q,:text,""))
        style = String(get(q,:style,"normal"))
        result = ""
        if op in ("write_formatted","wf")
            pieces = get(q,:pieces,[(text,style)])
            result = join([(esc ? escape_sequence(s) : "")*t for (t,s) in pieces])
            result *= esc ? "\e[m\n" : "\n"
        elseif op=="start_section"
            result = esc ? escape_sequence(style)*rpad(text,width)*"\e[m\n\n" :
                           text*"\n"*repeat("-",width)*"\n\n"
        elseif op=="end_section"
            result = (esc ? escape_sequence("bright underline")*repeat(" ",width)*"\e[m" :
                repeat("-",width))*"\n"*lpad(text,width)*"\n"
        elseif op=="set_formatting"
            result = esc ? escape_sequence(get(q,:style_string,style)) : ""
        else
            result = esc ? "\e[m" : ""
        end
        print(get(q,:io,stdout),result)
        return (converged=true,rendered=result)
    end
    throw(ArgumentError("unknown utility operation $op"))
end