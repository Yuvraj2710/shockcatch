using Test
using ShockCatch

@testset "ShockCatch" begin
    include("project_file.jl")
    include("basis.jl")
    include("operator.jl")
    include("time_integration.jl")
    include("sine_wave.jl")
    include("sine_pair.jl")
    include("analysis.jl")
    include("burgers.jl")
    include("shock_capturing.jl")
    include("euler.jl")
    include("riemann.jl")
    include("positivity.jl")
    include("euler2d.jl")
    include("shock_capturing2d.jl")
    include("vortex.jl")
    include("results.jl")
    include("documents.jl")
end
