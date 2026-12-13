# Generate shared VitePress includes from the checkout and public docstrings.
using OpathRealSpace
using Markdown, REPL

root = joinpath(@__DIR__, "shared", "realspace")
mkpath(root)
for path in readdir(joinpath(@__DIR__, "..", "examples"); join=true)
    endswith(path, ".jl") && cp(path, joinpath(root, basename(path)); force=true)
end

function entry(io, name)
    binding = Base.Docs.Binding(OpathRealSpace, name)
    haskey(Base.Docs.meta(OpathRealSpace), binding) || error("Missing documentation for $name")
    doc = Base.Docs.doc(binding)
    value = getfield(OpathRealSpace, name)
    kind = value isa Module ? "Module" : value isa Type ? "Type" : "Function"
    id = "OpathRealSpace.$name"
    println(io, """<details class="entry" id="$id">
<summary><code>$id</code> <small>$kind</small></summary>
<div v-pre>""")
    show(io, MIME"text/html"(), doc)
    println(io, """
</div>
<a class="permalink" href="#$id" aria-label="Permalink"># $id</a>
</details>
""")
end

open(joinpath(root, "api.inc"), "w") do io
    for name in names(OpathRealSpace)
        entry(io, name)
    end
end
