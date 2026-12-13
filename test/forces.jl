using OpathFrontend, OpathRealSpace
using LinearAlgebra
using Opath
using Random
using Statistics
using Test

# Independent fine-grid Feynman–Kac reference. Use the same Gaussian bridge
# for both displacements of the endpoints and the active nucleus.
function lrfep_force_bridge_reference(X, Y, vX, vY, center, velocity, t, diffusion, rc, rng;
    slices=512, h=1e-4)
    B = copy(X)
    time = 0.0
    action_plus, action_minus = 0.0, 0.0
    B_plus, B_minus = similar(B), similar(B)
    for j in 1:slices
        next_time = (j - 0.5) * t / slices
        ds = next_time - time
        local_fraction = ds / (t - time)
        fraction = next_time / t
        sigma = sqrt(2 * diffusion * ds * (1 - local_fraction))
        for i in eachindex(B, Y)
            B[i] += local_fraction * (Y[i] - B[i]) + sigma * randn(rng)
            shift = h * ((1 - fraction) * vX[i] + fraction * vY[i])
            B_plus[i] = B[i] + shift
            B_minus[i] = B[i] - shift
        end
        for i in axes(B, 2)
            r_plus = hypot((B_plus[d, i] - center[d] - h * velocity[d] for d in 1:3)...)
            r_minus = hypot((B_minus[d, i] - center[d] + h * velocity[d] for d in 1:3)...)
            action_plus -= OpathRealSpace.v_coulomb_sr(r_plus, rc)
            action_minus -= OpathRealSpace.v_coulomb_sr(r_minus, rc)
            for k in 1:(i - 1)
                r_plus = hypot((B_plus[d, i] - B_plus[d, k] for d in 1:3)...)
                r_minus = hypot((B_minus[d, i] - B_minus[d, k] for d in 1:3)...)
                action_plus += OpathRealSpace.v_coulomb_sr(r_plus, rc)
                action_minus += OpathRealSpace.v_coulomb_sr(r_minus, rc)
            end
        end
        time = next_time
    end
    log_plus, log_minus = -(t / slices) * action_plus, -(t / slices) * action_minus
    return (exp(log_plus) + exp(log_minus)) / 2, exp(log_minus) * expm1(log_plus - log_minus) / (2h)
end

function neutral_dipole_cluster_force_test_data(N_spec, n_paths)
    a_rng, rng = Xoshiro(35191), Xoshiro(50192)
    active = rand(a_rng, (-1.0, 1.0), n_paths)
    a0 = 0.4 .* active
    da0 = active .+ 0.35
    w0 = 1 .+ 0.15 .* active
    dw0 = 0.1 .* active
    v, dv, raw = zeros(n_paths), zeros(n_paths), ones(n_paths)

    centers = [(1.25x, 1.25y, 1.25z) for x in -2:2 for y in -2:2 for z in -2:2
        if (x, y, z) != (0, 0, 0)]
    sort!(centers; by=c -> sum(abs2, c))
    for center in centers[1:N_spec], sample in 1:n_paths
        orientation = rand(rng, (-1.0, 1.0))
        axis = rand(rng, 1:3)
        raw[sample] *= 1 + 0.5orientation
        # Each neutral spectator has zero mean dipole. Evaluate all four Coulomb
        # terms and differentiate the active charge offsets along x.
        for i in (-1, 1), j in (-1, 1)
            r = ntuple(d -> center[d] + (d == axis ? j * 0.27 * orientation : 0.0) -
                (d == 1 ? i * 0.28 * active[sample] : 0.0), 3)
            distance = hypot(r...)
            charge_product = i * j
            v[sample] += 2 * charge_product / distance
            dv[sample] += 2 * charge_product * (i * 0.12) * r[1] / distance^3
        end
    end
    return a0, da0, w0, dw0, v, dv, raw
end

@testset "Real-space differentiable forces" begin
    @testset "Rigid collar" begin
        center = zeros(3)
        u = [0.8, -0.3, 0.2]
        for (x, expect) in ((center, u), ([0.25, 0, 0], u), ([1.0, 0, 0], zeros(3)), ([2.0, 0, 0], zeros(3)))
            field = OpathRealSpace.rigid_collar_warp(x, center, u)
            @test field.v == expect
            @test iszero(field.jac_v) && iszero(field.div_v)
        end
        x = [0.4, 0.3, -0.2]
        field = OpathRealSpace.rigid_collar_warp(x, center, u)
        h = 1e-5
        unit = Matrix{Float64}(I, 3, 3)
        fd = hcat(((OpathRealSpace.rigid_collar_warp(x + h * e, center, u).v -
            OpathRealSpace.rigid_collar_warp(x - h * e, center, u).v) / (2h) for e in eachcol(unit))...)
        @test field.jac_v ≈ fd rtol=1e-8
        @test field.div_v ≈ tr(fd) rtol=1e-8
    end

    @testset "Unbiased bridge factor and derivative" begin
        u = [0.8, -0.3, 0.2]
        center = zeros(3)
        kappa, rc = 0.5, 0.85
        n = 48_000
        for (case, X, Y, t, mol, inner, outer, seed) in (
            (:separated, reshape([0.52, 0.10, 0.02], 3, 1),
                reshape([0.57, 0.08, -0.01], 3, 1), 0.011, molecule_h_atom(), 0.25, 1.0, 1926),
            (:near_coincident, [0.04 0.041; 0.021 0.0214; 0.003 0.0032],
                [0.039 0.04; 0.022 0.0215; 0.003 0.0036], 0.00125,
                MolecularSystem("soft collar bridge", molecule_h_atom().atoms, 1, 1), 0.02, 0.12, 2985),
        )
            rng, ref_rng = Xoshiro(seed), Xoshiro(seed + 397)
            vX = hcat((OpathRealSpace.rigid_collar_warp(x, center, u; r_in=inner, r_out=outer).v for x in eachcol(X))...)
            vY = hcat((OpathRealSpace.rigid_collar_warp(y, center, u; r_in=inner, r_out=outer).v for y in eachcol(Y))...)
            values, ref_values = zeros(n), zeros(n)
            rates, ref_rates, knots = zeros(n), zeros(n), zeros(Int, n)
            for j in 1:n
                draw = OpathRealSpace.sample_sr_bridge_force_unbiased(X, Y, mol, 1, u, t;
                    kappa=kappa, r_c=rc, r_in=inner, r_out=outer, rng=rng)
                values[j], rates[j], knots[j] = draw
                ref_values[j], ref_rates[j] = lrfep_force_bridge_reference(
                    X, Y, vX, vY, center, u, t, kappa, rc, ref_rng)
            end
            weight_se = sqrt((var(values) + var(ref_values)) / n)
            derivative_se = sqrt((var(rates) + var(ref_rates)) / n)
            @test all(isfinite, values) && all(isfinite, rates)
            @test 1.94 <= mean(knots) <= 2.06
            @test abs(mean(values) - mean(ref_values)) <= 3 * weight_se
            @test abs(mean(rates) - mean(ref_rates)) <= 3 * derivative_se
            @info "Short-range bridge force" case weight=mean(values) weight_reference=mean(ref_values) weight_se derivative=mean(rates) derivative_reference=mean(ref_rates) derivative_se mean_knots=mean(knots)
        end
        X = zeros(3, 1)
        coincident = OpathRealSpace.sample_sr_bridge_force_unbiased(X, X, molecule_h_atom(), 1, u, 0.01; rng=Xoshiro(86))
        @test isfinite(coincident.b_est) && isfinite(coincident.db_dh_est)
        zero_velocity = OpathRealSpace.sample_sr_bridge_force_unbiased(X, X, molecule_h_atom(), 1, center, 0.01; rng=Xoshiro(86))
        @test isfinite(zero_velocity.b_est) && iszero(zero_velocity.db_dh_est)
        @test_throws ArgumentError OpathRealSpace.sample_sr_bridge_force_unbiased(X, X, molecule_h_atom(), 1, u, 0.1)
        @test_throws ArgumentError OpathRealSpace.sample_sr_bridge_force_unbiased(X, X, molecule_h2(0.8), 1, u, 0.001)
    end

    @testset "Fragment-local forces and canonical allocations" begin
        n_samples = 8_000
        local_variances, raw_variances = Float64[], Float64[]
        for N_spec in (1, 4, 16, 32)
            a0, da0, w0, dw0, v, dv, raw = neutral_dipole_cluster_force_test_data(N_spec, n_samples)
            result = OpathRealSpace.estimate_fragment_normalized_force(a0, da0, w0, dw0, v, dv)
            raw_result = OpathRealSpace.estimate_fragment_normalized_force(a0 .* raw, da0 .* raw, w0 .* raw, dw0 .* raw, v, dv)
            h = 1e-5
            sample_ratio(t) = sum((a0 .+ t .* da0) .* exp.(-v .- t .* dv)) /
                sum((w0 .+ t .* dw0) .* exp.(-v .- t .* dv))
            @test result.dF ≈ (sample_ratio(h) - sample_ratio(-h)) / (2h) rtol=1e-8
            @test abs(mean(result.influence)) < 1e-12
            @test result.se ≈ sqrt(var(result.influence) / n_samples)
            push!(local_variances, result.variance)
            push!(raw_variances, raw_result.variance)
            @info "Neutral dipole spectator variance" N_spec normalized=result.variance raw=raw_result.variance
        end
        @test maximum(local_variances) < 2
        @test maximum(local_variances) < 1.75 * minimum(local_variances)
        @test last(raw_variances) > 20 * last(local_variances)
        @test last(raw_variances) > 10 * first(raw_variances)

        a = [1.0, 3, 2]
        d = [0.25, 0.3, -0.2]
        w = [1.2, 1.5, 0.8]
        dw = [0.0, 0.1, 0.2]
        @test OpathRealSpace.estimate_fragment_normalized_force(a, d, w, dw, fill(1000.0, 3), zero(a)) ==
            OpathRealSpace.estimate_fragment_normalized_force(a, d, w, dw, zero(a), zero(a))
        base = OpathRealSpace.estimate_fragment_normalized_force(a, d, w, dw, zero(a), zero(a))
        sparse_paths = OpathRealSpace.estimate_fragment_normalized_force([0; a], [0; d], [0; w], [0; dw],
            [-1000, 0, 0, 0], zeros(4))
        @test sparse_paths.F ≈ base.F
        @test sparse_paths.dF ≈ base.dF
        @test iszero(sparse_paths.influence[1])
        @test sparse_paths.influence[2:end] ≈ 4 / 3 .* base.influence
        derivative_only = OpathRealSpace.estimate_fragment_normalized_force((0.0, 2.0), (1.0, 0.0),
            (0.0, 1.0), (0.0, 0.0), (0.0, log(2.0)), (0.0, 0.0))
        @test derivative_only.dF ≈ 2.0
        large = 1e308
        action = log(large)
        weighted = large * exp(-action)
        damped = OpathRealSpace.estimate_fragment_normalized_force((0.0, large), (0.0, 0.0),
            (1.0, large), (0.0, 0.0), (0.0, action), (0.0, 2.0))
        @test damped.F ≈ weighted / (1 + weighted)
        @test damped.dF ≈ -2 * weighted / (1 + weighted)^2
        @test isfinite(damped.variance)
        @test_throws DomainError OpathRealSpace.estimate_fragment_normalized_force(a, d, zero(w), dw, zero(a), zero(a))

        weights = [5 / 12, 0, 7 / 12, 0]
        result = OpathRealSpace.canonical_fragment_force_mixture([1.0, 0, 7, 4], [3.0, NaN, -2, NaN], [1.0, 3, 5], 2)
        @test result.weights ≈ weights
        @test result.dF_tot ≈ 1 / 12
        huge = OpathRealSpace.canonical_fragment_force_mixture([1e300, 1e300], [2.0, 4.0], [1e300, 1e300], 1)
        @test huge.weights ≈ [0.5, 0.5]
        @test huge.dF_tot ≈ 3.0
        @test_throws DomainError OpathRealSpace.canonical_fragment_force_mixture([1.0], [2.0], [1.0], 2)
    end
end
