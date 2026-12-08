# Ancillary routines are independent rewrites using Julia standard libraries.
const TIMER_RUNNING = falses(256)
const TIMER_START = zeros(256)
const TIMER_COUNT = zeros(256)

function escape_sequence(style)
    codes = Dict("bright"=>1,"faint"=>2,"italic"=>3,"underline"=>4,
                 "blink_slow"=>5,"blink_fast"=>6)
    for (i,color) in enumerate(("black","red","green","yellow","blue","magenta","cyan","white"))
        codes[color] = 29+i
        codes["background_"*color] = 39+i
    end
    parts = ["0"]
    for word in split(lowercase(String(style)), ' ';keepempty=true)
        haskey(codes,word) && push!(parts,string(codes[word]))
    end
    return "\e["*join(parts,';')*"m"
end

function timer_id(q)
    i = Int(get(q,:timer_id,1))
    1 <= i <= 256 || throw(ArgumentError("timer_id must be in 1:256"))
    return i
end

function utility(q::NamedTuple)
    op = String(q.operation)
    if op == "get_escape_sequence"
        return (escape_sequence=escape_sequence(q.style_string),converged=true)
    elseif op == "split_string"
        delim = String(q.delimiter)
        length(delim) == 1 || throw(ArgumentError("delimiter must have one character"))
        parts = split(String(q.string),only(delim);keepempty=true)
        return (substrings=String.(parts),substring_count=length(parts),converged=true)
    elseif op == "lower_case"
        return (string=lowercase(String(q.string)),converged=true)
    elseif op == "concapath"
        return (res=rstrip(String(q.sub1))*"/"*rstrip(String(q.sub2)),converged=true)
    elseif op in ("iif_integer","iif_real","iif_string","iif")
        return (value=q.expression ? q.true_value : q.false_value,converged=true)
    elseif op == "integer_to_string"
        return (string=lpad(string(q.integer_value),max(0,get(q,:string_length,0))),converged=true)
    elseif startswith(op,"real_to_string")
        v = Float64(q.real_value)
        il = Int(get(q,:integer_length,1))
        fl = Int(get(q,:fractional_length,6))
        el = Int(get(q,:exponent_length,2))
        fl >= 0 && il >= 0 && el >= 1 || throw(ArgumentError("invalid formatting widths"))
        fixed(z) = Printf.format(Printf.Format("%.$(fl)f"),z)
        if op == "real_to_string"
            text = lpad(fixed(v),il+fl+1)
        else
            exponent = isfinite(v) && v != 0 ? floor(Int,log10(abs(v))) : 0
            coefficient = isfinite(v) && v != 0 ? v/10.0^exponent : v
            text = lpad(fixed(coefficient),il+fl+1)
            if op == "real_to_string_scientific"
                text *= exponent == 0 ? repeat(" ",8+el) :
                    " x (10^"*lpad(string(exponent),el)*")"
            elseif op == "real_to_string_scientific_short"
                digits = lpad(string(abs(exponent)),max(1,el-(exponent<0)), '0')
                estr = exponent < 0 ? "-"*digits : digits
                text = exponent == 0 ? repeat(" ",1+el)*text : text*"E"*estr
            else
                throw(ArgumentError("unknown real formatting operation"))
            end
        end
        return (string=text,converged=true)
    elseif op in ("get_time","start_timer","stop_timer","reset_timer","get_timer_count")
        now = time_ns()/1e9
        op == "get_time" && return (time=now,converged=true)
        i = timer_id(q)
        if op == "start_timer" && !TIMER_RUNNING[i]
            TIMER_RUNNING[i] = true
            TIMER_START[i] = now
        elseif op == "stop_timer" && TIMER_RUNNING[i]
            TIMER_COUNT[i] += now-TIMER_START[i]
            TIMER_RUNNING[i] = false
        elseif op == "reset_timer"
            # Fix the source bug that resets every timer regardless of timer_id.
            TIMER_RUNNING[i] = false
            TIMER_START[i] = 0
            TIMER_COUNT[i] = 0
        end
        count = TIMER_COUNT[i] + (TIMER_RUNNING[i] ? now-TIMER_START[i] : 0)
        return (timer_count=count,converged=true)
    elseif op == "alloc_error"
        q.nstat == 0 || throw(ArgumentError("allocation failed for $(q.tab) in $(q.sub)"))
        return (converged=true,)
    elseif op == "display_compil_numpres"
        return (julia_version=string(VERSION),epsilon=eps(Float64),
                huge=floatmax(Float64),precision_bits=53,
                gradual_underflow=true,converged=true)
    elseif op in ("write_formatted","start_section","end_section","set_formatting","clear_formatting")
        io = get(q,:io,stdout)
        use_escape = get(q,:use_escape_codes,true)
        width = Int(get(q,:section_width,60))
        width >= 0 || throw(ArgumentError("negative section width"))
        style = get(q,:style,"normal")
        text = get(q,:text,"")
        if op == "write_formatted"
            texts = get(q,:texts,[text])
            styles = get(q,:styles,fill(style,length(texts)))
            length(texts) == length(styles) || throw(ArgumentError("text/style lengths differ"))
            text = join([use_escape ? escape_sequence(styles[i])*String(texts[i]) :
                         String(texts[i]) for i in eachindex(texts)])
            use_escape && (text *= "\e[m")
            println(io,text)
        elseif op == "set_formatting"
            text = use_escape ? escape_sequence(get(q,:style_string,style)) : ""
            print(io,text)
        elseif op == "clear_formatting"
            text = use_escape ? "\e[m" : ""
            print(io,text)
        elseif op == "start_section"
            text = use_escape ? escape_sequence(style)*rpad(String(text),width)*"\e[m\n" :
                                String(text)*"\n"*repeat("-",width)*"\n"
            println(io,text)
        else
            text = "\n"*repeat("-",width)*"\n"*lpad(String(text),width)
            use_escape && (text = escape_sequence(style)*text*"\e[m")
            println(io,text)
        end
        return (text=text,converged=true)
    end
    throw(ArgumentError("unknown utility operation $op"))
end