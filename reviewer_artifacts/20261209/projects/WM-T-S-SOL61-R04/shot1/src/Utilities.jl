# Independently expressed Julia replacements for the supporting utilities.
# Timing uses monotonic wall time, not the FOUL CPU-time preference.
const TIMER_START = zeros(UInt64,256)
const TIMER_COUNT = zeros(Float64,256)
const TIMER_RUNNING = falses(256)
const STYLE_CODES = Dict(
"bright"=>1,"faint"=>2,"italic"=>3,"underline"=>4,"blink_slow"=>5,"blink_fast"=>6,
"black"=>30,"red"=>31,"green"=>32,"yellow"=>33,"blue"=>34,"magenta"=>35,
"cyan"=>36,"white"=>37,"background_black"=>40,"background_red"=>41,
"background_green"=>42,"background_yellow"=>43,"background_blue"=>44,
"background_magenta"=>45,"background_cyan"=>46,"background_white"=>47)

function escape_sequence(style)
    codes = [string(STYLE_CODES[s]) for s in split(lowercase(String(style))) if haskey(STYLE_CODES,s)]
    "\e[0"*(isempty(codes) ? "" : ";"*join(codes,";"))*"m"
end

function timer_id(q)
    i = Int(get(q,:timer_id,1))
    1 <= i <= 256 || throw(ArgumentError("timer_id must lie in 1:256"))
    i
end

function utilities(q::NamedTuple)
    op = String(q.operation)
    if op == "concapath"
        return (res=rstrip(String(q.sub1))*"/"*rstrip(String(q.sub2)),converged=true)
    elseif op == "alloc_error"
        get(q,:nstat,0)==0 || throw(OutOfMemoryError())
        return (converged=true,)
    elseif op == "display_compil_numpres"
        return (compiler_version=string(VERSION),compiler_options="Julia runtime; Float64",
                epsilon=eps(Float64),huge=floatmax(Float64),precision=15,
                maxexponent=1024,minexponent=-1021,
                gradual_underflow=!get_zero_subnormals(),converged=true)
    elseif op == "get_escape_sequence"
        return (escape_sequence=escape_sequence(q.style_string),converged=true)
    elseif op == "split_string"
        parts = split(String(q.string),String(q.delimiter);keepempty=true)
        return (substrings=String.(parts),substring_count=length(parts),converged=true)
    elseif op == "lower_case"
        return (string=lowercase(String(q.string)),converged=true)
    elseif op in ("iif","iif_integer","iif_real","iif_string")
        return (result=q.expression ? q.true_value : q.false_value,converged=true)
    elseif op == "integer_to_string"
        s = lpad(string(q.integer_value),max(0,Int(get(q,:string_length,0))))
        return (integer_to_string=s,converged=true)
    elseif op in ("real_to_string","real_to_string_scientific","real_to_string_scientific_short")
        v = Float64(q.real_value)
        fl = Int(get(q,:fractional_length,6))
        il = Int(get(q,:integer_length,1))
        el = Int(get(q,:exponent_length,2))
        fl >= 0 && il >= 0 && el >= 0 || throw(ArgumentError("negative format width"))
        if !isfinite(v)
            s = string(v)
        elseif op == "real_to_string"
            s = Printf.format(Printf.Format("%.$(fl)f"),v)
            s = lpad(s,il+1+fl)
        else
            exponent = v==0 ? 0 : floor(Int,log10(abs(v)))
            # Avoid overflow in 10^exponent for subnormal values.
            coefficient = v==0 ? 0.0 : parse(Float64,split(@sprintf("%.16e",v),'e')[1])
            s = lpad(Printf.format(Printf.Format("%.$(fl)f"),coefficient),il+1+fl)
            if op == "real_to_string_scientific"
                s *= exponent==0 ? repeat(" ",8+el) :
                    " x (10^"*lpad(string(exponent),el)*")"
            else
                estr = exponent < 0 ? "-"*lpad(string(-exponent),max(el-1,1),'0') :
                    lpad(string(exponent),el,'0')
                s = exponent==0 ? repeat(" ",1+el)*s : s*"E"*estr
            end
        end
        return (result=s,converged=true)
    elseif op == "get_time"
        return (get_time=Float64(time_ns())/1e9,converged=true)
    elseif op in ("start_timer","stop_timer","reset_timer","get_timer_count")
        i = timer_id(q)
        now = time_ns()
        if op == "start_timer" && !TIMER_RUNNING[i]
            TIMER_START[i]=now; TIMER_RUNNING[i]=true
        elseif op == "stop_timer" && TIMER_RUNNING[i]
            TIMER_COUNT[i] += Float64(now-TIMER_START[i])/1e9
            TIMER_RUNNING[i]=false
        elseif op == "reset_timer"
            TIMER_RUNNING[i]=false; TIMER_COUNT[i]=0.0; TIMER_START[i]=0
        end
        count = TIMER_COUNT[i] +
            (TIMER_RUNNING[i] ? Float64(now-TIMER_START[i])/1e9 : 0.0)
        return (get_timer_count=count,timer_id=i,converged=true)
    elseif op in ("write_formatted","start_section","end_section","set_formatting","clear_formatting")
        enabled = get(q,:use_escape_codes,true)
        width = Int(get(q,:section_width,60))
        width >= 0 || throw(ArgumentError("negative section width"))
        if op == "write_formatted"
            texts = get(q,:texts,[get(q,:text,"")])
            styles = get(q,:styles,fill("normal",length(texts)))
            length(texts)==length(styles) || throw(ArgumentError("text/style dimensions differ"))
            s = join([(enabled ? escape_sequence(styles[i]) : "")*String(texts[i])
                      for i in eachindex(texts)])*(enabled ? "\e[m" : "")*"\n"
        elseif op == "start_section"
            text,style = String(q.text),String(get(q,:style,"normal"))
            s = enabled ? escape_sequence(style)*text*escape_sequence("bright underline")*
                          repeat(" ",max(0,width-length(text)))*"\e[m\n\n" :
                          text*"\n"*repeat("-",width)*"\n\n"
        elseif op == "end_section"
            text,style = String(q.text),String(get(q,:style,"normal"))
            s = enabled ? escape_sequence("bright underline")*repeat(" ",width)*"\e[m\n"*
                          repeat(" ",max(0,width-length(text)))*escape_sequence(style)*text*"\e[m\n" :
                          "\n"*repeat("-",width)*"\n"*lpad(text,width)*"\n"
        elseif op == "set_formatting"
            s = enabled ? escape_sequence(q.style_string) : ""
        else
            s = enabled ? "\e[m" : ""
        end
        get(q,:write,false) && print(get(q,:io,stdout),s)
        return (output=s,converged=true)
    end
    throw(ArgumentError("unknown utility operation $op"))
end