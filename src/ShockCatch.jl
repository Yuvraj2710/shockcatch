"""
Nodal discontinuous Galerkin solver for one-dimensional hyperbolic conservation laws, built to
compare shock-capturing methods on one discretisation.
"""
module ShockCatch

using LinearAlgebra

include("basis.jl")
include("equations.jl")
include("shock_capturing.jl")
include("dgsem.jl")
include("analysis.jl")
include("stability.jl")
include("time_integration.jl")
include("sine_wave.jl")
include("sine_pair.jl")

end
