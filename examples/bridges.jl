using LinearAlgebra, Random, OpathFrontend, OpathRealSpace

mol = molecule_h_atom()
X = reshape([0.4, 0.0, 0.0], 3, 1)
Y = reshape([0.5, 0.0, 0.0], 3, 1)
dt = 0.002
b = eval_sr_bridge_surrogate(X, Y, mol, dt)
draw = sample_sr_bridge_unbiased(X, Y, mol, dt; rng=Xoshiro(42))
fit = build_erf_nystrom(hcat(X, Y))
pair = eval_nystrom_pair(fit, vec(X), vec(Y))
@assert isapprox(pair, v_coulomb_lr(norm(X - Y), 1.0); atol=1e-8)
@show b draw pair

nodes = hcat(X, Y)
link = build_lrfep_cloud_transfer(nodes, [0.01, 0.01], 1, 0, mol, dt; box_omega=0.0)
loop = run_lrfep_cloud_loop_sampler(link.K, 4; n_samples=64, seed=42)
@assert loop.Z_exact ≈ tr(link.K^4)
@show link.Phi_ex loop.Z_est loop.Z_se
