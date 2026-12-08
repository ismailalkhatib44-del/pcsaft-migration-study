module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho
export read_database_pcsaft, extract_species_prop, univ_cst
export alphaV, cp_solid, cp0_idealgas_joback
export cpcv_ssound, cpcv_ssound_corrected
export binary_N2CH4_demo, binary_diagram, pcsaft_demo
export intext_linear, resol_sys2x2, concapath, numerical_properties
export paper_parameters, protocol_parameters, titan_study_parameters, alkane_correlation
export ConvergenceError

const R = 8.31446261815324
const Navo = 6.0221413e23
const ANGSTROM_M = 1e-10
const NUMBER_PER_A3_PER_MOL_M3 = Navo * ANGSTROM_M^3
const PACKING_LIMIT = pi / (3 * sqrt(2.0))
const SOURCE_R = 8.3144621
const SOURCE_KB = 1.3806488e-23
const ROOTDIR = normpath(joinpath(@__DIR__, ".."))

struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

include("Differentiation.jl")
include("Parameters.jl")
include("Equation.jl")
include("Solvers.jl")
include("Correlations.jl")
include("SourceInterfaces.jl")

end