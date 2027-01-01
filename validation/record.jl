# Writes results together with what is needed to repeat them.

using Dates
using LinearAlgebra
using Pkg
using ShockCatch
using TOML

const ROOT = pkgdir(ShockCatch)

git(args...) = readchomp(Cmd(`git $(collect(args))`; dir = ROOT))

# Content hashes and not a commit, because rebasing a branch gives its commits new names while the
# content keeps its hash. `git rev-parse <commit>:src` gives the hash of src/ at any commit.
function provenance(script, seed)
    name = relpath(script, ROOT)
    return Dict(
        "date" => string(today()),
        "script" => name,
        "script_hash" => git("rev-parse", "HEAD:$name"),
        "src_hash" => git("rev-parse", "HEAD:src"),
        "manifest_hash" => git("rev-parse", "HEAD:validation/Manifest.toml"),
        "uncommitted_changes" => !isempty(git("status", "--porcelain", "--", "src", "validation")),
        "random_seed" => seed === nothing ? "none, the run uses no random numbers" : string(seed),
    )
end

# No host or user name, since the files are public.
function environment()
    direct = filter(p -> p.is_direct_dep && p.version !== nothing, collect(values(Pkg.dependencies())))
    return Dict(
        "julia" => string(VERSION),
        "packages" => Dict(p.name => string(p.version) for p in direct),
        "blas" => [basename(library.libname) for library in BLAS.get_config().loaded_libs],
        "processor" => Sys.cpu_info()[1].model,
        "logical_cores" => Sys.CPU_THREADS,
        "threads_used" => Threads.nthreads(),
        "memory_GiB" => round(Int, Sys.total_memory() / 2^30),
        "system" => Sys.MACHINE,
    )
end

function write_result(script, name, settings, series; seed = nothing)
    data = Dict("provenance" => provenance(script, seed), "environment" => environment(),
                "settings" => settings, "series" => series)
    data["provenance"]["uncommitted_changes"] && @warn "src/ or validation/ has uncommitted changes, so this result cannot be published"
    path = joinpath(ROOT, "results", name)
    open(io -> TOML.print(io, data; sorted = true), path, "w")
    println("wrote ", relpath(path, ROOT))
end

# Evaluate f on every item. The runs are independent, so the thread count only affects the wait.
function map_threads(f, items)
    tasks = [Threads.@spawn f(item) for item in items]
    return fetch.(tasks)
end
