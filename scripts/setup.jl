# Develop both unregistered packages in the same resolution step.
using Pkg, TOML

length(ARGS) in (0, 2) || error("Usage: julia scripts/setup.jl [Opath.jl OpathFrontend.jl]")
project = dirname(@__DIR__)
dependencies = TOML.parsefile(joinpath(project, "Project.toml"))["deps"]
packages = Pkg.PackageSpec[]
for (i, name) in enumerate(("Opath", "OpathFrontend"))
    path = isempty(ARGS) ? joinpath(dirname(project), name * ".jl") : abspath(ARGS[i])
    file = joinpath(path, "Project.toml")
    isfile(file) || error("Missing $file. Supply both standalone checkouts.")
    metadata = TOML.parsefile(file)
    get(metadata, "uuid", nothing) == dependencies[name] ||
        error("Expected standalone $name UUID $(dependencies[name]) at $path")
    push!(packages, Pkg.PackageSpec(; path))
end
Pkg.activate(project)
Pkg.develop(packages)
Pkg.instantiate()
