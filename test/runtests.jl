using Test
using ShockCatch

@testset "ShockCatch" begin
    include("project_file.jl")
    include("basis.jl")
    include("operator.jl")
end
