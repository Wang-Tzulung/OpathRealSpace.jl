cd OpathRealSpace.jl
julia --startup-file=no --project=. scripts/setup.jl ../Opath.jl ../OpathFrontend.jl
julia --startup-file=no --project=. examples/h2.jl
