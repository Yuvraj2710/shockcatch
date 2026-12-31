using Test
using ShockCatch

@testset "ShockCatch" begin
    include("project_file.jl")
    include("basis.jl")
    include("operator.jl")
    include("time_integration.jl")
    include("sine_wave.jl")
    include("burgers.jl")
end
