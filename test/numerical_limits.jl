using OpathFrontend, OpathRealSpace
using LinearAlgebra
using Opath
import Random
using Random: Xoshiro
using Test

@testset "Loop similarity and sector limits" begin
    @testset "Small denominator contributions" begin
        for small_weight in (1e-300, -1e-300)
            result = estimate_fragment_normalized_force([1.0, 0.0], [1e308, 0.0],
                [1.0, small_weight], [1e308, 0.0], zeros(2), zeros(2))
            @test result.F == 1.0
            @test result.dF ≈ 1e308 * small_weight rtol=4eps()
            @test all(isfinite, result.influence)
            @info "Fragment force denominator regression" small_weight result.dF
        end
        @test_throws DomainError estimate_fragment_normalized_force([1.0, 0.0], [1e308, 0.0],
            [1.0, -1.0], [1e308, 0.0], zeros(2), zeros(2))
    end

    @testset "Canonical force cancellation" begin
        large = 1e308
        adjacent = nextfloat(large)
        result = canonical_fragment_force_mixture(ones(2), [large, -adjacent], ones(2), 1)
        @test result.dF_tot == (large - adjacent) / 2
        @test result.weights == [0.5, 0.5]
        @info "Canonical force cancellation regression" result.dF_tot

        unequal = canonical_fragment_force_mixture([2e300, 1e300], [large / 2, -adjacent],
            fill(1e300, 2), 1)
        @test unequal.dF_tot == (large - adjacent) / 3
        @test unequal.weights ≈ [2 / 3, 1 / 3]

        tiny = canonical_fragment_force_mixture([1.0, 1e-300, 1.0], [large, 1e300, -large],
            [1.0, 1e-50, 1.0], 2)
        @test tiny.weights == [0.5, 0.0, 0.5]
        @test tiny.dF_tot ≈ 5e-51 rtol=4eps()
    end

    @testset "Diagonal similarity of rooted loops" begin
        K = [0.0 1e200; 1e-200 0.0]
        loop = run_lrfep_cloud_loop_sampler(K, 2; n_samples=2)
        @test loop.Z_exact ≈ 2.0 rtol=8eps()
        @test loop.Z_est ≈ loop.Z_exact rtol=8eps()
        @test loop.Z_se == loop.Phi_ex == 0.0
        @test loop.rel_m2_bound == 1.0
        @test run_lrfep_cloud_loop_sampler(K, 3; n_samples=2).Z_exact == 0.0
        @info "Cloud loop balancing regression" loop.Z_exact loop.Z_est loop.Phi_ex

        # A power-of-two gauge gives the same signed cycles on three sites.
        signed = [1.0 1.0 -1.0; 1.0 1.0 1.0; -1.0 1.0 1.0]
        gauge = Diagonal([ldexp(1.0, -500), 1.0, ldexp(1.0, 500)])
        gauged = inv(gauge) * signed * gauge
        for P in 1:3
            loop = run_lrfep_cloud_loop_sampler(gauged, P; n_samples=2)
            @test loop.Z_exact ≈ tr(signed^P) rtol=1e-12
            @test loop.Phi_ex ≈ 1 / 3 rtol=1e-12
            @test loop.rel_m2_bound ≈ (tr(abs.(signed)^P) / tr(signed^P))^2 rtol=1e-12
        end

        # Finite components can have an overflowing unscaled complex modulus.
        large, small = floatmax(Float64), floatmin(Float64)
        complex_loop = run_lrfep_cloud_loop_sampler([0.0 complex(large, large); small 0.0], 2;
            n_samples=2)
        expected = 2 * (large * small) * (1 + im)
        @test complex_loop.Z_exact ≈ expected rtol=1e-13
        @test complex_loop.Z_est ≈ expected rtol=1e-13
        @test complex_loop.rel_m2_bound ≈ 1.0 rtol=1e-13

        # An oversized link between two cyclic blocks has no return path.
        a = 1e-150
        open_link = [0.0 a 1e300 0.0; a 0.0 0.0 0.0; 0.0 0.0 0.0 a; 0.0 0.0 a 0.0]
        separate = run_lrfep_cloud_loop_sampler(open_link, 2; n_samples=2)
        @test separate.Z_exact ≈ 4a^2 rtol=2e-13
        @test separate.Z_est == separate.Z_exact
        @test separate.Phi_ex == 0.0
    end

    @testset "Cloud capacity preflight" begin
        nodes(n) = vcat(reshape(Float64.(1:n), 1, n), zeros(2, n))
        @test_throws ArgumentError build_lrfep_cloud_transfer(nodes(50), ones(50), 2, 0, nothing, 0.12)
        @test_throws ArgumentError build_lrfep_cloud_transfer(nodes(8), ones(8), 8, 8, nothing, 0.12)
        @test_throws ArgumentError build_lrfep_cloud_transfer(nodes(9), ones(9), 9, 0, nothing, 0.12)
        transfer = build_lrfep_cloud_transfer(nodes(2), ones(2), 1, 1, nothing, 0.12; P=typemax(Int))
        @test size(transfer.K) == size(transfer.A) == (4, 4)
        @test length(transfer.states) == 4
    end

    @testset "Exponential ECP bridge bound" begin
        ecp = GaussianECP(0, 1.0, 1.0; screen_type=:exp)
        atom = MolecularAtom("H", 1.0, (0.0, 0.0, 0.0); ecp)
        system = MolecularSystem("H with exponential ECP", [atom], 1, 0)
        r, dt = 9e-6, 1e-6
        X = reshape([r, 0.0, 0.0], 3, 1)
        bridge = eval_sr_bridge_surrogate(X, X, system, dt)
        bound = exp(dt * sqrt(r^2 + 3dt / 4))
        @test 0.0 < bridge <= bound
        @info "Exponential ECP bridge regression" bridge bound
    end
end

@testset "Scaled powers and sharp cores" begin
    @testset "Signed fragment moments" begin
        z = zeros(3)
        @test_throws DomainError estimate_fragment_normalized_force([1.0, 0.0, 0.0], z,
            [3.0, 3.0, -6.0], z, fill(1e8, 3), z)
        result = estimate_fragment_normalized_force(z, [1e16, -1e16, 1.0], ones(3), z, z, z)
        @test result.dF == 1 / 3
        tiny = estimate_fragment_normalized_force(z, [1e300, -1e300, 1e-300], ones(3), z, z, z)
        @test tiny.dF == 1e-300 / 3

        # A subnormal action difference survives in the denominator.
        delta = nextfloat(0.0)
        near = estimate_fragment_normalized_force([0.0, -delta], zeros(2), [1.0, -1.0],
            zeros(2), [0.0, delta], zeros(2))
        @test near.F == -1.0

        # The far path sets the weighted mean after the first and last paths cancel.
        signed = [1.0, 1.0, -1.0]
        far = estimate_fragment_normalized_force(signed, z, signed, z, [0.0, 2e4, 0.0], z)
        @test far.F == 1.0
        @test far.dF == 0.0
    end

    @testset "Component masses and scaled powers" begin
        transfer = [0.0 16 0; 16 0 0; 0 0 1]
        odd = run_lrfep_cloud_loop_sampler(transfer, 301; n_samples=4)
        @test odd.Z_est == odd.Z_exact == 1.0
        @test odd.Z_se == odd.Phi_ex == 0.0
        @test odd.rel_m2_bound == odd.empirical_rel_m2 == 1.0

        # The dominant signed traces cancel across distinct components.
        cancelling = run_lrfep_cloud_loop_sampler(Diagonal([2.0^30, -2.0^30, 1.0]), 301; n_samples=4)
        @test cancelling.Z_exact == 1.0
        @test isinf(cancelling.rel_m2_bound)

        # A single weak self-edge enables the long odd loops of this block.
        weak = run_lrfep_cloud_loop_sampler([0.0 1.0; 1.0 1e-310], 301; n_samples=4)
        @test weak.Z_exact ≈ 301e-310 rtol=1e-12
        @test weak.Z_est == weak.Z_exact
        @test weak.rel_m2_bound == 1.0

        signed = run_lrfep_cloud_loop_sampler([1.0 1.0 0.0; 1.0 -1.0 0.0; 0.0 0.0 1.5],
            1; n_samples=4)
        @test signed.Phi_ex ≈ 0.25
        @test signed.Z_exact == 1.5
        @test signed.rel_m2_bound ≈ (3.5 / 1.5)^2
    end

    @testset "Cloud link range" begin
        for (weight, dt, expected) in ((1e155, 10.0, 2.0006102779780408e299),
                (1e-165, 1e-5, 4.00891e-318))
            transfer = build_lrfep_cloud_transfer(zeros(3, 1), [weight], 1, 1, nothing, dt; box_omega=0)
            @test only(transfer.K) ≈ expected rtol=1e-6
            @test transfer.K == transfer.A
        end
        @test_throws ArgumentError build_lrfep_cloud_transfer(zeros(3, 1), [1e200], 1, 1,
            nothing, 10.0; box_omega=0)
    end

    @testset "Sharp local ECP screens" begin
        X, Y, u, dt = [0.008, 0.001, 0.0], [0.012, 0.001, 0.0], [1.0, 0.0, 0.0], 1e-6
        force(mol) = sample_sr_bridge_force_unbiased(X, Y, mol, 1, u, dt;
            r_in=0.0, r_out=0.02, rng=Xoshiro(514))
        bare = molecule_h_atom()
        ref = force(bare)
        Z = [1.5, 0.0, 0.0]
        for screen in (:exp, :erf)
            ecp = GaussianECP(0, 1.0, 1e308; screen_type=screen)
            screened = MolecularSystem("Sharp local ECP",
                [MolecularAtom("H", 1.0, (0.0, 0.0, 0.0); ecp)], 1, 0)
            @test force(screened).db_dh_est ≈ ref.db_dh_est rtol=1e-12
            @test eval_sr_bridge_surrogate(Z, Z, screened, dt) ≈ eval_sr_bridge_surrogate(Z, Z, bare, dt) rtol=1e-12
        end
    end
end

struct R9FixedBridgeRNG <: Random.AbstractRNG end
Random.rand(::R9FixedBridgeRNG, ::Type{Bool}) = false
Random.rand(::R9FixedBridgeRNG) = 0.5
Random.randn(::R9FixedBridgeRNG, dims::Dims) = zeros(dims)

@testset "Trace cancellation and exchange" begin
    @testset "Exact action groups in fragment force moments" begin
        z = zeros(5)
        for k in (2, 8, 16, 32)
            @test_throws DomainError estimate_fragment_normalized_force(
                [1.0, 0, 0, 0, 0], z, [1, -1, 1, k, -(k + 1)], z,
                [0.0, -0.0, 1.0, 1.0, 1.0], z)
        end
        large = 2.0^100
        force = estimate_fragment_normalized_force([1.0, -1.0, 2.0, 0, 0],
            [10.0, -10.0, 5.0, 0, 0], [large, -large, 1.0, 2.0, -2.0],
            [3.0, -3.0, 1.0, 0, 0], [0.0, 0.0, 1.0, 1.0, 1.0], z)
        @test force.F == 2.0
        @test force.dF == 3.0
        @test force.influence[1] ≈ -5exp(1.0) * large
        @test force.influence[2] == -force.influence[1]
    end

    @testset "Signed trace cancellation inside a loop component" begin
        large = 2.0^100
        K = [large 1 0; 0 1 1; 1 0 -large]
        sampled = run_lrfep_cloud_loop_sampler(K, 1; n_samples=64, seed=54)
        @test sampled.Z_exact == 1.0
        @test sampled.rel_m2_bound == (2large)^2
        for diagonal in (1.0, 1.0 + 2im)
            scale = isreal(diagonal) ? large : large * (1 + im)
            transfer = [scale 1 0; 0 diagonal 1; 1 0 -scale]
            expected = diagonal^3 + 3
            mass = 2abs(scale)^3 + abs(diagonal)^3 + 3
            longer = run_lrfep_cloud_loop_sampler(transfer, 3; n_samples=64, seed=54)
            @test longer.Z_exact == expected
            @test longer.rel_m2_bound ≈ (mass / abs(expected))^2 rtol=1e-14
        end
    end

    @testset "Near-coincident cloud exchange and state weights" begin
        nodes = [0.0 1e-9; 0 0; 0 0]
        for (weight, expected) in ((1.0, 7.993563123914054e-22), (1e100, 7.993563123914054e178))
            resolved = build_lrfep_cloud_transfer(nodes, fill(weight, 2), 2, 0, nothing, 1.0; box_omega=0)
            collapsed = build_lrfep_cloud_transfer(nodes, fill(weight, 2), 2, 0, nothing, 1.0;
                box_omega=0, permutation_resolved=false)
            @test only(resolved.K) ≈ expected rtol=2e-12
            @test collapsed.K == resolved.K
            @test collapsed.A == abs.(resolved.K)
        end

        ecp = GaussianECP(0, 0.0, 1.0; gauss_A=[0.2], gauss_gamma=[0.0])
        atom = MolecularAtom("H", 1.0, (0.0, 0.0, 0.0); ecp)
        system = MolecularSystem("Constant local ECP", [atom], 2, 0)
        shifted = build_lrfep_cloud_transfer(nodes, ones(2), 2, 0, system, 1.0; box_omega=0)
        @test only(shifted.K) ≈ 7.993563123914054e-22 * exp(-0.4) rtol=2e-12

        separate = [0.0 1.0 2.0; 0 0 0; 0 0 0]
        for (weights, expected) in (([1e155, 1e155, 1e-165], 1e145), ([1e-165, 1e-165, 1e155], 1e-175))
            transfer = build_lrfep_cloud_transfer(separate, weights, 3, 0, nothing, 0.5; box_omega=0)
            @test only(transfer.states).weight ≈ expected rtol=4eps()
        end
    end

    @testset "Extreme local ECP material and bridge rates" begin
        alpha = 1e155
        erf_ecp = GaussianECP(0, 1.0, alpha)
        gaussian_ecp = GaussianECP(0, 0.0, 1.0; gauss_A=[1e308], gauss_gamma=[0.01])
        material = OpathRealSpace._lrfep_ecp_sr_material
        erf_rate(r) = (4 / (3sqrt(pi))) * (alpha * (alpha * r)) * alpha
        gaussian_rate = -0.02 * (1e308 * exp(-0.01))
        _, rate = material(erf_ecp, 1e-310, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0)
        @test rate ≈ erf_rate(1e-310) rtol=4eps()
        _, rate = material(gaussian_ecp, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0)
        @test rate ≈ gaussian_rate rtol=4eps()
        for (ecp, r, dt, expected) in ((erf_ecp, 1e-160, 1e-320, erf_rate(1e-160)),
                (gaussian_ecp, 1.0, 1e-310, gaussian_rate))
            atom = MolecularAtom("H", 1.0, (0.0, 0.0, 0.0); ecp)
            system = MolecularSystem("Extreme local ECP", [atom], 1, 0)
            X = [r, 0.0, 0.0]
            out = sample_sr_bridge_force_unbiased(X, X, system, 1, [1.0, 0.0, 0.0], dt;
                r_in=0.0, r_out=r / 2, rng=R9FixedBridgeRNG())
            @test out.n_knots == 1
            @test out.db_dh_est ≈ (pi * dt) * expected rtol=1e-3
        end
    end
end

@testset "fragment and short-range bridge range" begin
    @testset "Exact fragment action gaps" begin
        offset = 2^53
        for (actions, shifted) in (([0, 1], [offset, offset + 1]),
                ([0 // 1, 1 // 2], [offset // 1, (2offset + 1) // 2]),
                (BigFloat[0, 0.5], BigFloat(offset) .+ BigFloat[0, 0.5]),
                (Real[0.0, 1], Real[Float64(offset), offset + 1]),
                (Real[0.0, 1 // 2], Real[Float64(offset), (2offset + 1) // 2]))
            z = zeros(2)
            estimate(v, w) = estimate_fragment_normalized_force([1.0, 0.0], [2.0, 0.0], w, z, v, z)
            both = estimate(actions, ones(2))
            @test both.F ≈ inv(1 + exp(-float(last(actions)))) rtol=1e-14
            @test estimate(shifted, ones(2)) == both

            # Numerator and denominator have distinct origins in both orders.
            for order in (identity, reverse)
                disjoint = estimate(order(actions), [0.0, 1.0])
                @test disjoint.F ≈ exp(float(last(order(actions)) - first(order(actions)))) rtol=1e-14
                @test disjoint.dF ≈ 2 * disjoint.F rtol=1e-14
                @test estimate(order(shifted), [0.0, 1.0]) == disjoint
            end
        end
    end

    function smooth_ecp_system(a, gamma)
        ecp = GaussianECP(0, 0.0, 1.0; gauss_A=[a], gauss_gamma=[gamma])
        atom = MolecularAtom("H", 1.0, (0.0, 0.0, 0.0); ecp)
        return MolecularSystem("Gaussian short-range bridge", [atom], 1, 0)
    end

    @testset "Long bridge with a constant potential" begin
        a, t = 1e-310, 1e308
        mol = smooth_ecp_system(a, 0.0)
        x = [1.0, 0.0, 0.0]
        impulse = a * t
        p = pi * impulse
        force = sample_sr_bridge_force_unbiased(x, x, mol, 1, zeros(3), t; rng=R9FixedBridgeRNG())
        weight = sample_sr_bridge_unbiased(x, x, mol, t; rng=R9FixedBridgeRNG(), return_knots=true)
        @test force.n_knots == 1
        @test force.b_est ≈ 1 - p rtol=1e-14
        @test force.db_dh_est == 0.0
        @test weight.n_knots == 3
        @test weight.weight ≈ 1 - p / 2 + p^2 / 4 rtol=1e-14
        @test eval_sr_bridge_surrogate(x, x, mol, t) ≈ exp(-impulse) rtol=1e-14
    end

    @testset "Gaussian tail material rates" begin
        x = [1.0, 0.0, 0.0]
        a, t = 1e308, 1e-310
        for (gamma, velocity) in ((746.0, 1.0), (800.0, 1e308))
            mol = smooth_ecp_system(a, gamma)
            expected = setprecision(BigFloat, 256) do
                ab, gb, tb, vb = BigFloat.((a, gamma, t, velocity))
                Float64(-big(pi) * tb * (2 * gb * vb * ab * exp(-gb)))
            end
            force = sample_sr_bridge_force_unbiased(x, x, mol, 1, [velocity, 0.0, 0.0], t;
                r_in=0.0, r_out=0.5, rng=R9FixedBridgeRNG())
            @test force.n_knots == 1
            @test force.b_est == 1.0
            @test force.db_dh_est ≈ expected rtol=1e-10 atol=0.0
        end

        # The coefficient-weighted Gaussian also rounds to zero here.
        gamma, radius = 2.0^1000, 2.0^-497
        ecp = GaussianECP(0, 0.0, 1.0; gauss_A=[-2.0^-1000], gauss_gamma=[gamma])
        potential, rate = OpathRealSpace._lrfep_ecp_sr_material(
            ecp, radius, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0)
        @test iszero(potential)
        @test rate ≈ 2.0^-496 * exp(-64.0) rtol=1e-12

        a = -2.0^-1000
        linear_ecp = GaussianECP(0, 0.0, 1.0;
            gauss_A=[a], gauss_gamma=[53.0], gauss_powers=[1])
        potential, rate = OpathRealSpace._lrfep_ecp_sr_material(
            linear_ecp, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0)
        @test iszero(potential)
        @test rate == Float64(-105 * BigFloat(a) * exp(big"-53"))
    end
end

@testset "Frontend ECP bridge limits" begin
    ecp = GaussianECP(2, 4.0, 14.43502; screen_type=:exp)
    atom = MolecularAtom("C", 6, (0.0, 0.0, 0.0); ecp)
    mol = MolecularSystem("Exponential ECP bridge", [atom], 1, 0)
    bridge = map((1 - 1e-10, 1 + 1e-10)) do offset
        X = reshape([1e-5 * offset, 0.0, 0.0], 3, 1)
        eval_sr_bridge_surrogate(X, X, mol, 0.01)
    end
    @test 0 < bridge[1] < 1
    @test bridge[1] ≈ bridge[2] rtol=5e-12

    sharp = GaussianECP(0, 1.0, 1e308; screen_type=:exp,
        gauss_A=[2.0, 3.0], gauss_gamma=[1e308, 1e308], gauss_powers=[0, 1])
    atom = MolecularAtom("H", 1.0, (0.0, 0.0, 0.0); ecp=sharp)
    mol = MolecularSystem("Sharp exponential ECP bridge", [atom], 1, 0)
    X = reshape([1.0, 0.0, 0.0], 3, 1)
    @test isfinite(eval_sr_bridge_surrogate(X, X, mol, 0.01))
end
