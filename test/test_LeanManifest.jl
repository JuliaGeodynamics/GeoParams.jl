using Test, SHA, GeoParams

# Checks the Lean specification's bookkeeping without Lean: source pins, coverage, reviews and
# reproducers of refuted properties. Each testset compares its list of problems with an empty list.

const ROOT = pkgdir(GeoParams)
const EXEMPT = ("Scalar", "Registry", "GoldenFormat")

squash(s) = strip(replace(s, r"\s+" => " "))
readtext(parts...) = read(joinpath(ROOT, parts...), String)
rows(text) = [split(l, '\t') for l in split(replace(text, "\r\n" => "\n"), '\n'; keepempty = false)]

leanpath(m) = joinpath("lean", "GeoParamsSpec", split(m, '.')...) * ".lean"

function lean_modules()
    dir = joinpath(ROOT, "lean", "GeoParamsSpec")
    files = [relpath(joinpath(d, f), dir) for (d, _, fs) in walkdir(dir) for f in fs if endswith(f, ".lean")]
    return sort!([replace(splitext(f)[1], r"[/\\]" => ".") for f in files if splitext(f)[1] ∉ EXEMPT])
end

# Blocks `### <path> => <defs>` followed by verbatim source, up to the next `### ` line.
function pin_blocks(m)
    blocks = Tuple{String, String}[]
    for chunk in split("\n" * replace(readtext("lean", "pins", m * ".txt"), "\r\n" => "\n"), "\n### ")[2:end]
        header, body = split(chunk, '\n'; limit = 2)
        path, _ = split(header, " => ")
        push!(blocks, (String(path), squash(body)))
    end
    return blocks
end

function imports!(seen, m)
    m in seen && return seen
    push!(seen, m)
    for x in eachmatch(r"^public import GeoParamsSpec\.(\S+)"m, readtext(leanpath(m)))
        x[1] in ("Registry", "GoldenFormat") || imports!(seen, String(x[1]))
    end
    return seen
end

# Covers the Lean source of `m` and of the modules it imports, directly or not, and the pin files of all of them.
function review_key(m)
    seen = sort!(collect(imports!(Set{String}(), m)))
    parts = [squash(readtext(leanpath(x))) for x in seen]
    append!(parts, squash(readtext("lean", "pins", x * ".txt")) for x in seen if x ∉ EXEMPT)
    return bytes2hex(sha256(join(parts, '\0')))
end

const MODULES = lean_modules()
const REGISTRY = rows(readtext("lean", "registry.tsv"))[2:end]

@testset "Lean manifest" begin
    @testset "pins" begin
        problems = String[]
        for m in MODULES
            isfile(joinpath(ROOT, "lean", "pins", m * ".txt")) || (push!(problems, "missing pin file: $m"); continue)
            blocks = pin_blocks(m)
            isempty(blocks) && push!(problems, "no blocks: $m")
            for (path, body) in blocks
                n = isempty(body) ? 0 : length(findall(body, squash(readtext(path))))
                n == 1 || push!(problems, "stale pin: $m, $path ($n matches): $(first(body, 60))")
            end
        end
        for f in readdir(joinpath(ROOT, "lean", "pins"))
            splitext(f)[1] in MODULES || push!(problems, "pin file without module: $f")
        end
        @test problems == String[]
    end

    @testset "coverage" begin
        problems = String[]
        data = ("src/ChemicalDiffusion/Data/", "src/CreepLaw/Data/")
        src = [replace(relpath(joinpath(d, f), ROOT), '\\' => '/') for (d, _, fs) in walkdir(joinpath(ROOT, "src")) for f in fs if endswith(f, ".jl")]
        expected = [filter(f -> !any(p -> startswith(f, p), data), src); data...]
        table = rows(readtext("lean", "coverage.tsv"))[2:end]
        listed = first.(table)
        append!(problems, "missing: " .* setdiff(expected, listed))
        append!(problems, "unknown: " .* setdiff(listed, expected))
        allunique(listed) || push!(problems, "duplicate rows")
        modeled = Set{Tuple{String, String}}()
        for (file, status, detail) in table
            if status == "modeled"
                for m in split(first(split(detail, ';')), ',')
                    m = strip(m)
                    push!(modeled, (file, m))
                    m in MODULES && any(b -> b[1] == file, pin_blocks(m)) || push!(problems, "$file: $m does not pin it")
                end
            elseif !startswith(status, "excluded: ")
                push!(problems, "$file: bad status $status")
            end
        end
        pinned = Set((path, m) for m in MODULES for (path, _) in pin_blocks(m))
        append!(problems, ["$file: pinned by $m, but not in a modeled row" for (file, m) in setdiff(pinned, modeled)])
        @test problems == String[]
    end

    @testset "reviews" begin
        problems = String[]
        for m in unique(getindex.(REGISTRY, 2))
            isfile(joinpath(ROOT, "lean", "pins", m * ".txt")) || continue  # reported by "pins"
            ids = [r[1] for r in REGISTRY if r[2] == m]
            file = joinpath(ROOT, "lean", "reviews", m * ".tsv")
            table = isfile(file) ? rows(read(file, String)) : [["key", ""], ["id", "verdict", "reason"]]
            verdicts = Dict(r[1] => r[2] for r in table[3:end])
            append!(problems, "missing review: " .* setdiff(ids, keys(verdicts)))
            append!(problems, "review of unknown id: " .* setdiff(keys(verdicts), ids))
            append!(problems, ["HOLLOW: $id" for (id, v) in verdicts if v == "HOLLOW"])
            append!(problems, ["bad verdict: $id" for (id, v) in verdicts if v ∉ ("HOLLOW", "FAITHFUL")])
            key = review_key(m)
            table[1] == ["key", key] || push!(problems, "stale review: $m, current key $key")
        end
        @test problems == String[]
    end

    @testset "refutations" begin
        problems = String[]
        tests = join(readtext("test", f) for f in readdir(joinpath(ROOT, "test")) if startswith(f, "test_") && f != "test_LeanManifest.jl")
        found = [String(x[1]) for x in eachmatch(r"@testset \"refuted: ([a-z0-9-]+)\"", tests)]
        allunique(found) || push!(problems, "duplicate refuted testset")
        append!(problems, "no reproducer: " .* setdiff([r[1] for r in REGISTRY if r[3] == "refuted"], found))
        append!(problems, "unknown id: " .* setdiff(found, first.(REGISTRY)))
        @test problems == String[]
    end
end
