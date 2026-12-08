module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError
export read_database_pcsaft, extract_species_prop, paper_titan_database
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho, alphaV, cpcv_ssound
export cp_solid, cp0_idealgas_joback, univ_cst, intext_linear, resol_sys2x2
export native_bubble_point, binary_N2CH4_demo, pcsaft_demo, alkane_parameters

const R = 8.31446261815324
const Navo = 6.0221413e23
const kB_source = 1.3806488e-23
const R_source = 8.3144621
const angstrom_meter = 1.0e-10
const onebar_in_Pa = 1.0e5
const ETA_MAX = pi / (3 * sqrt(2.0))

struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

option(q::NamedTuple, key::Symbol, default) =
    haskey(q, key) ? getproperty(q, key) : default

include("Core.jl")
include("Correlations.jl")
include("Native.jl")

end