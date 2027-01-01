using SHA
using TOML

# In a module of its own, since the script defines short names that other tests may use.
module Tables
include(joinpath(pkgdir(Main.ShockCatch), "validation", "tables.jl"))
end

@testset "Published results" begin
    root = pkgdir(ShockCatch)
    files = filter(endswith(".toml"), readdir(joinpath(root, "results"); join = true))
    @test !isempty(files)
    for file in files
        data = TOML.parsefile(file)
        @test data["provenance"]["uncommitted_changes"] == false
        @test issubset(["src_hash", "script_hash", "manifest_hash", "random_seed", "date"], keys(data["provenance"]))
        @test issubset(["julia", "packages", "processor", "system"], keys(data["environment"]))
    end

    parts = Tables.generated_parts(root)
    for document in Tables.DOCUMENTS
        text = replace(read(joinpath(root, document), String), "\r\n" => "\n")
        @test occursin("<!-- generated: ", text)
        @test Tables.fill_in(text, parts) == text
        @test !occursin("NaN", text)
    end

    figures = joinpath(root, "docs", "figures")
    sources = TOML.parsefile(joinpath(figures, "sources.toml"))
    @test Set(keys(sources)) == Set(filter(endswith(".png"), readdir(figures)))
    for (figure, source) in sources
        @test source["sha256"] == bytes2hex(open(sha256, joinpath(root, "results", source["results"])))
    end
end
