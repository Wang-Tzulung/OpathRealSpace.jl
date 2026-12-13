using OpathRealSpace

x = [0.5, 0.0, 0.0]
u = [1.0, 0.0, 0.0]
warp = rigid_collar_warp(x, zeros(3), u)
@show warp.v warp.div_v
a = [2.0, 4.0, 6.0]
da = [1.0, 1.0, 1.0]
w = ones(3)
z = zeros(3)
estimate = estimate_fragment_normalized_force(a, da, w, z, z, z)
@assert estimate.F ≈ 4.0
@assert estimate.dF ≈ 1.0
@show estimate.dF estimate.se
