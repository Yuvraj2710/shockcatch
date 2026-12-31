using TOML

# Packages without a [compat] entry get whatever version is newest on the day of installation, so
# the same commit could give different numbers later.
function missing_compat(project)
    bounded = keys(get(project, "compat", Dict()))
    return sort!([name for name in ["julia"; collect(keys(get(project, "deps", Dict())))] if name ∉ bounded])
end

@testset "Project file" begin
    path = joinpath(pkgdir(ShockCatch), "Project.toml")
    project = TOML.parsefile(path)

    @test project["name"] == "ShockCatch"
    @test pkgversion(ShockCatch) == VersionNumber(project["version"])
    @test count(line -> strip(line) == "[compat]", eachline(path)) == 1
    @test missing_compat(project) == String[]

    # The check itself has to notice a missing entry.
    @test missing_compat(Dict("deps" => Dict("A" => "", "B" => ""), "compat" => Dict("A" => "1"))) == ["B", "julia"]
end
