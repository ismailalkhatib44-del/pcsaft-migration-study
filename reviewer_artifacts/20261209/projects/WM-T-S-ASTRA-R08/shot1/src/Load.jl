# Compatibility entry point. Load exactly the module named by submission.toml.
# DatabaseReader.jl is included normally by that module; no source rewriting.
include(joinpath(@__DIR__, "TitanPCSAFT.jl"))