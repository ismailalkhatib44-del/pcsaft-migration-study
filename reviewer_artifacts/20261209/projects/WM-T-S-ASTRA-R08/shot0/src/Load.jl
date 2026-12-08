# Alternative loader for the frozen project. SourceAPI's initial database
# reader is excluded as text; DatabaseReader.jl is the sole evaluated reader.
# No scientific expressions or returned results are modified by this loader.
module TitanPCSAFTLoader
function load_into(parent::Module)
    source = read(joinpath(@__DIR__,"TitanPCSAFT.jl"),String)
    source = replace(source,
        "include(\"SourceAPI.jl\")" =>
        "include(\"DatabaseReader.jl\")\ninclude_string(@__MODULE__, split(read(joinpath(@__DIR__, \"SourceAPI.jl\"), String), \"function selected(q)\"; limit=2)[2] |> s -> \"function selected(q)\" * s, joinpath(@__DIR__, \"SourceAPI.jl\"))")
    Base.include_string(parent,source,joinpath(@__DIR__,"TitanPCSAFT.jl"))
end
end
TitanPCSAFTLoader.load_into(@__MODULE__)