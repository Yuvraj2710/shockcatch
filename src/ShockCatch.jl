"""
Nodal discontinuous Galerkin solver for hyperbolic conservation laws in one and two dimensions, built
to compare shock-capturing methods on one discretisation.
"""
module ShockCatch

using LinearAlgebra
using StaticArrays

include("basis.jl")
include("equations.jl")
include("euler.jl")
include("boundaries.jl")
include("shock_capturing.jl")
include("positivity.jl")
include("dgsem.jl")
include("boundaries2d.jl")
include("dgsem2d.jl")
include("shock_capturing2d.jl")
include("analysis.jl")
include("stability.jl")
include("time_integration.jl")
include("sine_wave.jl")
include("sine_pair.jl")
include("riemann.jl")
include("vortex.jl")

end
