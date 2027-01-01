# The code in the README has to run, and links within the repository have to lead somewhere.

module Example end

# The anchor that GitHub gives to a heading
anchor(heading) = replace(lowercase(replace(heading, r"[^\p{L}\p{N} _-]" => "")), " " => "-")
anchors(file) = [anchor(m[1]) for m in eachmatch(r"^#+ +(.*?) *$"m, replace(read(file, String), "\r\n" => "\n"))]

@testset "Documents" begin
    root = pkgdir(ShockCatch)
    readme = replace(read(joinpath(root, "README.md"), String), "\r\n" => "\n")
    examples = [m[1] for m in eachmatch(r"```julia\n(.*?)```"s, readme)]
    @test length(examples) == 1
    redirect_stdout(devnull) do
        Base.include_string(Example, only(examples))
    end
    @test Example.outcome.time == 0.2
    @test !Example.outcome.inadmissible
    @test Example.deviation < 0.01

    folders = [root; joinpath.(root, ["docs", "results", "validation"])]
    documents = [joinpath(folder, name) for folder in folders for name in readdir(folder) if endswith(name, ".md")]
    for document in documents, m in eachmatch(r"\]\(([^)\s]+)\)", read(document, String))
        startswith(m[1], "http") && continue
        path, heading = (split(m[1], "#")..., "")
        target = isempty(path) ? document : normpath(joinpath(dirname(document), path))
        @test ispath(target)
        isempty(heading) || @test heading in anchors(target)
    end
end
