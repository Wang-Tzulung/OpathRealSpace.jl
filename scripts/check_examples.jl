for file in sort(readdir(joinpath(@__DIR__, "..", "examples"); join=true))
    endswith(file, ".jl") || continue
    @info "Example" file=basename(file)
    Base.include(Module(), file)
end
