"""
Interpretive power-balance analysis of tokamak discharges with FUSE: for every equilibrium time slice of a
shot, the heating, particle and current sources and the current profile that follow from the measured profiles
and equilibrium, written as IMAS data.
"""
module PowerBalance

import FUSE
import IMAS
import EFIT
import DelimitedFiles
import Logging
using Printf

export analyze_shot, options

include("options.jl")
include("inputs.jl")
include("sources.jl")
include("current.jl")
include("run.jl")

end
