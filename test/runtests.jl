using Test, OpathRealSpace

profile = get(ENV, "OPATH_REALSPACE_TEST_PROFILE", "full")
profile in ("fast", "full") || error("Choose fast or full for OPATH_REALSPACE_TEST_PROFILE")

@testset verbose=true "OpathRealSpace" begin
    include("integration.jl")
    include("driver.jl")
    include("dual_representation.jl")
    if profile == "full"
        include("interfaces.jl")
        include("bridges.jl")
        include("forces.jl")
        include("estimators.jl")
        include("numerical_limits.jl")
    end
end
