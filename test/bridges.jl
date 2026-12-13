using OpathFrontend, OpathRealSpace
using LinearAlgebra
using Opath
using Random
using Statistics
using Test

function lrfep_reference_bridge(X, Y, t, kappa, rc, rng; n_slices=256)
    B = copy(X)
    time = 0.0
    action = 0.0
    for j in 1:n_slices
        next_time = (j - 0.5) * t / n_slices
        ds = next_time - time
        fraction = ds / (t - time)
        sigma = sqrt(2 * kappa * ds * (1 - fraction))
        B .= (1 - fraction) .* B .+ fraction .* Y .+ sigma .* randn(rng, size(B))
        action += OpathRealSpace.v_coulomb_sr(norm(B[:, 1] - B[:, 2]), rc)
        time = next_time
    end
    return exp(-action * t / n_slices)
end

function lrfep_nodal_loss(x)
    r = norm(x)
    s = r > 0 ? 1 + x[3] / r : 0.0
    return s > 0 ? (16 / 5) * (2 / (1 + r^2)) / s^4 : 0.0
end

function lrfep_nodal_mark(x, rng)
    Q = Matrix{Float64}(undef, 3, 3)
    OpathRealSpace._random_so3!(Q, rng)
    # Averaging (1+u_z)^4 over the six rotated signed axes removes odd powers.
    fourth_moment = sum(abs2.(view(Q, 3, :)).^2) / 3
    return ((3 + fourth_moment) / (16 / 5)) * lrfep_nodal_loss(x)
end

@testset "LRFEP real space" begin
    @testset "3D Coulomb split and padded Nyström" begin
        b, p, rc = 0.05, 2, 1.5
        C = 2 / (sqrt(pi) * rc)
        @test OpathRealSpace.v_coulomb_lr(0, rc) ≈ C
        @test isinf(OpathRealSpace.v_coulomb_sr(0, rc))
        @test OpathRealSpace.v_coulomb_sr(-0.0, rc) == Inf
        @test OpathRealSpace.v_coulomb_sr(0.7, rc) + OpathRealSpace.v_coulomb_lr(0.7, rc) ≈ 1 / 0.7
        nys = OpathRealSpace.build_padded_erf_nystrom(b, p; r_c=rc)
        spacing = rc / (16 * sqrt(2p))
        extent = ceil(Int, b / spacing)
        @test size(nys.pivots) == (3, (2 * extent + p)^3)
        @test nys.pivots[:, 1] ≈ fill(-extent * spacing, 3)
        @test nys.pivots[:, end] ≈ fill((extent + p - 1) * spacing, 3)
        probes = [[x, y, z] for x in (-b, 0.0, b) for y in (-b, 0.0, b) for z in (-b, 0.0, b)]
        features = [OpathRealSpace.eval_nystrom_features(nys, x) for x in probes]
        max_error = maximum(abs(dot(features[i], features[j]) -
            OpathRealSpace.v_coulomb_lr(norm(probes[i] - probes[j]), rc))
            for i in eachindex(probes), j in eachindex(probes))
        @test max_error < 9 * C * 16.0^(-p)
        @test maximum(sum(abs2, v) for v in features) <= C + 10eps(C)
        @test OpathRealSpace.eval_nystrom_pair(nys, probes[1], probes[end]) ≈ dot(features[1], features[end])
        @test_throws ArgumentError OpathRealSpace.build_erf_nystrom(zeros(3, 2))
        @info "Padded Nyström" pivots=size(nys.pivots, 2) max_error bound=9 * C * 16.0^(-p)
    end

    @testset "Unbiased short-range bridges" begin
        t, kappa, rc = 0.012, 0.5, 1.0
        ns = 12_000
        for (case, X, Y) in (
            (:separated, [0.0 0.6; 0.0 0.0; 0.0 0.0], [0.1 0.65; 0.0 0.12; 0.0 0.02]),
            (:near_coalescent, [0.0 0.03; 0.0 0.0; 0.0 0.0], [0.0 0.045; 0.0 0.01; 0.0 0.0]),
        )
            rng = Xoshiro(4105)
            ref_rng = Xoshiro(2036)
            estimate = zeros(ns)
            ref = similar(estimate)
            knots = zeros(Int, ns)
            for j in 1:ns
                s = OpathRealSpace.sample_sr_bridge_unbiased(X, Y, nothing, t;
                    kappa=kappa, r_c=rc, rng=rng, return_knots=true)
                estimate[j], knots[j] = s.weight, s.n_knots
                ref[j] = lrfep_reference_bridge(X, Y, t, kappa, rc, ref_rng)
            end
            standard_error = sqrt((var(ref) + var(estimate)) / ns)
            @test abs(mean(estimate) - mean(ref)) <= 3 * standard_error
            @test 3.9 <= mean(knots) <= 4.1
            @test var(estimate) <= 2 * (pi^2 / (2 * kappa)) * t
            surrogate = OpathRealSpace.eval_sr_bridge_surrogate(X, Y, nothing, t; kappa=kappa, r_c=rc)
            @test isfinite(surrogate) && surrogate > 0
            @test surrogate ≈ OpathRealSpace.eval_sr_bridge_surrogate(Y, X, nothing, t; kappa=kappa, r_c=rc)
            @info "Short-range bridge" case estimator=mean(estimate) reference=mean(ref) standard_error mean_knots=mean(knots)
        end
        X = zeros(3, 2)
        @test isfinite(OpathRealSpace.eval_sr_bridge_surrogate(X, X, nothing, t))
        @test isfinite(OpathRealSpace.sample_sr_bridge_unbiased(X, X, nothing, t; rng=Xoshiro(331)))
        @test OpathRealSpace.sample_sr_bridge_unbiased(zeros(3), zeros(3), nothing, t; return_knots=true) ==
            (weight=1.0, n_knots=0)
        @test OpathRealSpace.sample_sr_bridge_unbiased(X, X, nothing, 0.04; rng=Xoshiro(21), return_knots=true).n_knots >= 7
    end

    @testset "Gaussian long-range field" begin
        rc, t = 1.1, 0.035
        pivots = [0.0 0.55 -0.4; 0.0 0.2 0.3; 0.0 0.1 -0.1]
        nys = OpathRealSpace.build_erf_nystrom(pivots; r_c=rc)
        X = pivots[:, 1:2]
        mol = molecule_he_atom()
        pair = OpathRealSpace.eval_nystrom_pair(nys, X[:, 1], X[:, 2])
        @test pair ≈ OpathRealSpace.v_coulomb_lr(norm(X[:, 1] - X[:, 2]), rc)
        nucleus = -2 * sum(OpathRealSpace.v_coulomb_lr(norm(x), rc) for x in eachcol(X))
        expected = exp(-t * (nucleus + pair))
        rng = Xoshiro(6218)
        weights = [OpathRealSpace.sample_lr_aux_field_factor(nys, X, mol, t, rng) for _ in 1:15_000]
        empirical = mean(weights)
        relative_m2 = mean(abs2, weights) / expected^2
        bound = exp(t * size(X, 2)^2 * nys.C_c)
        @test abs(empirical - expected) <= 3 * std(weights) / sqrt(length(weights))
        @test relative_m2 <= bound
        field = OpathRealSpace.eval_nystrom_features(nys, X[:, 1]) + OpathRealSpace.eval_nystrom_features(nys, X[:, 2])
        @test relative_m2 ≈ exp(t * sum(abs2, field))
        @info "Long-range auxiliary field" empirical expected relative_m2 bound
    end

    @testset "Stopped Poisson loss" begin
        kappa, vartheta, cap = 25 / 24, 0.7, 0.5
        x = [0.8, 0.0, -0.25]
        t = 0.07
        dt = t / 8
        rng, ref_rng = Xoshiro(7208), Xoshiro(6334)
        samples = 15_000
        paths = [OpathRealSpace.stopped_poisson_loss_step(lrfep_nodal_loss, lrfep_nodal_mark,
            x, t, kappa, vartheta, cap, rng; drift_dt=dt) for _ in 1:samples]
        function nodal_reference()
            X = copy(x)
            integral = 0.0
            for _ in 1:8
                integral += dt * lrfep_nodal_loss(X)
                X .+= sqrt(dt) .* randn(ref_rng, 3)
            end
            return exp(-integral)
        end
        ref = [nodal_reference() for _ in 1:samples]
        weights = getproperty.(paths, :W_c)
        mark_mean = mean(p.n_marks for p in paths)
        standard_error = sqrt((var(ref) + var(weights)) / samples)
        @test all(p -> 0 <= p.W_c <= 1 && (!p.killed || iszero(p.W_c)), paths)
        @test mark_mean <= kappa / vartheta
        @test abs(mean(weights) - mean(ref)) <= 3 * standard_error
        @test any(p -> p.killed, paths)
        @test any(p -> p.n_marks > 0 && !p.killed, paths)
        @info "Stopped nodal Haar loss" estimator=mean(weights) reference=mean(ref) standard_error mark_mean bound=kappa/vartheta

        # Certify the thinning path by a bounded constant-loss case with an exact mean.
        exact_rng = Xoshiro(9254)
        bounded = [OpathRealSpace.stopped_poisson_loss_step(_ -> 2.0, (_, _) -> 2.0,
            x, 0.2, kappa, vartheta, cap, exact_rng; loss_bound=2.0).W_c for _ in 1:10_000]
        @test abs(mean(bounded) - exp(-0.4)) <= 3 * std(bounded) / sqrt(length(bounded))
    end

    @testset "Cloud transfer and optimal rooted loops" begin
        nodes = [0.0 0.28 0.61; 0.0 0.06 0.0; 0.0 0.0 0.18]
        weights = [0.7, 1.0, 1.2]
        nys = OpathRealSpace.build_erf_nystrom(nodes)
        resolved = OpathRealSpace.build_lrfep_cloud_transfer(nodes, weights, 2, 0, nothing, 0.12; nys=nys, P=4)
        collapsed = OpathRealSpace.build_lrfep_cloud_transfer(nodes, weights, 2, 0, nothing, 0.12;
            nys=nys, permutation_resolved=false)
        @test size(resolved.K) == (3, 3)
        @test issymmetric(resolved.K) && issymmetric(resolved.A)
        @test resolved.K == collapsed.K
        @test collapsed.A == abs.(collapsed.K)
        @test all(resolved.A .>= abs.(resolved.K)) && any(resolved.A .> abs.(resolved.K))
        @test resolved.Phi_ex ≈ 1 - opnorm(resolved.K) / opnorm(resolved.A) atol=1e-14
        @test resolved.frustration_ok == (4 * resolved.Phi_ex <= log(4))
        @test resolved.states[1].weight ≈ weights[1] * weights[2]
        @test resolved.states[1].X == nodes[:, 1:2]

        single = OpathRealSpace.build_lrfep_cloud_transfer(nodes, weights, 1, 0, nothing, 0.12; box_omega=0)
        @test single.K[1, 2] ≈ sqrt(weights[1] * weights[2]) * (2pi * 0.12)^(-3 / 2) *
            exp(-sum(abs2, nodes[:, 1] - nodes[:, 2]) / (2 * 0.12))

        K = [1.0 0.65 -0.65; 0.65 1.0 0.65; -0.65 0.65 1.0]
        P = 5
        result = OpathRealSpace.run_lrfep_cloud_loop_sampler(K, P; n_samples=12_000, seed=253)
        @test result.Z_exact ≈ tr(K^P)
        @test result.Phi_ex ≈ 1 - 1.65 / 2.3
        @test result.rel_m2_bound ≈ (tr(abs.(K)^P) / tr(K^P))^2
        @test abs(result.Z_est - result.Z_exact) <= 3 * result.Z_se
        @test result.empirical_rel_m2 >= 1
        @info "Rooted cloud loops" result

        U = Diagonal(cis.([0.0, 0.4, -0.9]))
        gauged = OpathRealSpace.run_lrfep_cloud_loop_sampler(U * K * U', P; n_samples=12_000, seed=253)
        @test gauged.Z_exact ≈ result.Z_exact
        @test gauged.Phi_ex ≈ result.Phi_ex
        @test gauged.Z_est ≈ result.Z_est
        @test OpathRealSpace.run_lrfep_cloud_loop_sampler([0.0 1.0; 1.0 0.0], 3).Z_est == 0
    end
end
