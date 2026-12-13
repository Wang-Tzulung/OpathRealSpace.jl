using OpathFrontend, OpathRealSpace
using LinearAlgebra
using Opath
using Random
using Statistics
using Test

function fragment_force_reference(a0, da0, w0, dw0, actions, d_actions)
    setprecision(BigFloat, 2048) do
        q = exp.(-BigFloat.(actions))
        a, w = BigFloat.(a0) .* q, BigFloat.(w0) .* q
        da = BigFloat.(da0) .* q .- a .* BigFloat.(d_actions)
        dw = BigFloat.(dw0) .* q .- w .* BigFloat.(d_actions)
        denom, denom_rate = mean(w), mean(dw)
        F = mean(a) / denom
        dF = (mean(da) - F * denom_rate) / denom
        influence = (da .- F .* dw .- dF .* w .-
            (denom_rate / denom) .* (a .- F .* w)) ./ denom
        variance = var(influence)
        return (F=Float64(F), dF=Float64(dF), influence=Float64.(influence),
            variance=Float64(variance), se=Float64(sqrt(variance / length(a))))
    end
end

@testset "real-space and force regressions" begin
    @testset "N122 scalar ECP support" begin
        location = reshape([5.0, 0.0, 0.0], 3, 1)
        pivot = OpathRealSpace.build_erf_nystrom(location)
        ccecp = molecule_c_ccecp_atom(n_up=1, n_dn=0)
        velocity = [0.8, -0.3, 0.2]
        t = 1e-4
        for evaluate in (
            () -> OpathRealSpace.sample_lr_aux_field_factor(pivot, location, ccecp, t, Xoshiro(14)),
            () -> OpathRealSpace.eval_sr_bridge_surrogate(location, location, ccecp, t),
            () -> OpathRealSpace.sample_sr_bridge_unbiased(location, location, ccecp, t; rng=Xoshiro(14)),
            () -> OpathRealSpace.build_lrfep_cloud_transfer(location, [1.0], 1, 0, ccecp, t),
            () -> OpathRealSpace.sample_sr_bridge_force_unbiased(location, location, ccecp, 1, velocity, t;
                rng=Xoshiro(14)),
        )
            @test_throws ArgumentError evaluate()
            message = try
                evaluate()
            catch error
                sprint(showerror, error)
            end
            @test occursin("orbital BECKE/ISDF LRFEP", message)
            @test occursin("nonlocal shell dressing", message)
        end

        for screen in (:erf, :exp)
            model = GaussianECP(2, 4.0, 2.5; screen_type=screen, gauss_A=[-1.2, 0.7],
                gauss_gamma=[1.3, 2.0], gauss_powers=[0, 1])
            carbon = MolecularAtom("C", 6.0, (0.0, 0.0, 0.0); ecp=model)
            local_carbon = MolecularSystem("local C", [carbon], 1, 0)
            field = OpathRealSpace.sample_lr_aux_field_factor(pivot, location, local_carbon, 0.2, Xoshiro(14))
            self = sum(abs2, OpathRealSpace.eval_nystrom_features(pivot, vec(location)))
            nuclear = self / 2 - log(abs(field)) / 0.2
            @test nuclear ≈ -0.8 atol=2e-12
            @test nuclear ≈ -4 * OpathRealSpace.v_coulomb_lr(5.0, 1.0) atol=2e-15

            for radius in (1e-6, 0.2, 1.05, 5.0)
                X = reshape([radius, 0.0, 0.0], 3, 1)
                rc = 0.85
                v_sr, material_rate = OpathRealSpace._lrfep_sr_potential_material(
                    X, zero(X), local_carbon.atoms, 1, velocity, rc)
                potential(r) = OpathFrontend._eval_local_ecp_exact(model, r)
                residual(r) = potential(r) + 4 * OpathRealSpace.v_coulomb_lr(r, rc)
                @test v_sr - 4 * OpathRealSpace.v_coulomb_lr(radius, rc) ≈ potential(radius) atol=3e-15
                h = min(1e-5, radius / 2)
                expected_rate = -velocity[1] * (residual(radius + h) - residual(radius - h)) / (2h)
                @test material_rate ≈ expected_rate atol=2e-9 rtol=2e-8
            end
            coincident = zeros(3, 1)
            @test isfinite(OpathRealSpace.eval_sr_bridge_surrogate(coincident, coincident, local_carbon, t))
            @test isfinite(OpathRealSpace.sample_sr_bridge_unbiased(coincident, coincident, local_carbon, t;
                rng=Xoshiro(41)))
            force = OpathRealSpace.sample_sr_bridge_force_unbiased(coincident, coincident, local_carbon, 1,
                velocity, t; rng=Xoshiro(41))
            @test isfinite(force.b_est) && isfinite(force.db_dh_est)
        end

        # This short-range local interaction is present even at zero effective charge.
        constant = GaussianECP(0, 0.0, 1.0; gauss_A=[2.0], gauss_gamma=[0.0])
        atom = MolecularAtom("test ECP", 0.0, (0.0, 0.0, 0.0); ecp=constant)
        mol = MolecularSystem("constant potential", [atom], 1, 0)
        @test OpathRealSpace.eval_sr_bridge_surrogate(location, location, mol, 0.1) ≈ exp(-0.2) atol=1e-15
        bridge = OpathRealSpace.sample_sr_bridge_unbiased(location, location, mol, t;
            rng=Xoshiro(64), return_knots=true)
        @test bridge.n_knots > 0
    end

    @testset "N125 Nyström capacity and kernel error" begin
        capacity_message = try
            OpathRealSpace.build_padded_erf_nystrom(1.0, 2)
        catch error
            @test error isa ArgumentError
            sprint(showerror, error)
        end
        @test occursin("rank 287496", capacity_message)
        @test occursin("615.", capacity_message) || occursin("616", capacity_message)
        @test occursin("GiB", capacity_message)
        @test_throws ArgumentError OpathRealSpace.build_padded_erf_nystrom(1.0, typemax(Int))
        @test_throws ArgumentError OpathRealSpace.build_padded_erf_nystrom(floatmax(Float64), 2)
        @test_throws ArgumentError OpathRealSpace.build_erf_nystrom(zeros(3, 2); max_gram_bytes=31)
        points = [0.0 1.0; 0.0 0.0; 0.0 0.0]
        direct = OpathRealSpace.build_erf_nystrom(points; max_gram_bytes=32)
        @test OpathRealSpace.PaddedErfNystrom(direct.pivots, direct.r_c, direct.C_c, direct.L_chol).L_chol ==
            direct.L_chol
        gram = [OpathRealSpace.v_coulomb_lr(norm(x - y), direct.r_c) for x in eachcol(points), y in eachcol(points)]
        @test maximum(abs, direct.L_chol * direct.L_chol' - gram) <= direct.gram_residual

        b, p = 0.005, 12
        padded = OpathRealSpace.build_padded_erf_nystrom(b, p)
        bound = OpathRealSpace.nystrom_kernel_error_bound(padded, b, p)
        @test isfinite(bound) && bound > 0
        @test padded.reg_shift > 0 && padded.gram_residual >= padded.reg_shift
        @test_throws ArgumentError OpathRealSpace.nystrom_kernel_error_bound(padded, 2b, p)
        @test_throws ArgumentError OpathRealSpace.nystrom_kernel_error_bound(padded, b, p - 1)
        probes = [[x, y, z] for x in (-b, 0.0, b) for y in (-b, 0.0, b) for z in (-b, 0.0, b)]
        features = [OpathRealSpace.eval_nystrom_features(padded, x) for x in probes]
        max_error = maximum(abs(dot(features[i], features[j]) -
            OpathRealSpace.v_coulomb_lr(norm(probes[i] - probes[j]), padded.r_c))
            for i in eachindex(probes), j in eachindex(probes))
        @test max_error <= bound
        @info "Nyström certificate" rank=size(padded.pivots, 2) padded.reg_shift padded.gram_residual max_error bound
    end

    @testset "N126 signed fragment moments" begin
        samples = (
            ([0.0, 1e300], [0.0, 1e300], [1e-300, 1e300], zeros(2), [0.0, 800.0], zeros(2)),
            ([0.0, 1e300], zeros(2), [1.0, 1e300], zeros(2), [0.0, 800.0], [0.0, 1e300]),
            ([-1.0, 2.0, -3.0], [2.0, -3.0, 4.0], [2.0, 3.0, 4.0], [-1.0, 1.0, -2.0],
                [0.2, 1.1, -0.4], [1.5, -0.2, 0.8]),
        )
        for sample in samples
            actual = OpathRealSpace.estimate_fragment_normalized_force(sample...)
            reference = fragment_force_reference(sample...)
            @test actual.F ≈ reference.F rtol=1e-13
            @test actual.dF ≈ reference.dF rtol=1e-13
            @test all(isapprox.(actual.influence, reference.influence; rtol=2e-13))
            @test actual.variance == reference.variance || isapprox(actual.variance, reference.variance; rtol=2e-13)
            @test actual.se ≈ reference.se rtol=2e-13
        end
        witness = OpathRealSpace.estimate_fragment_normalized_force(first(samples)...)
        @test witness.F == witness.dF == 1.0
        @test witness.se > 0
        @info "fragment-force witness" witness.F witness.dF witness.se

        lost_primal = ([1e-250, 2e-250], [1e260, -1e260], [1e-250, 1e-250],
            zeros(2), zeros(2), zeros(2))
        @test OpathRealSpace.estimate_fragment_normalized_force(lost_primal...).F ≈ 1.5
        cancelled = ([1e284, 0.0], zeros(2), [nextfloat(1e300), -1e300], zeros(2), zeros(2), zeros(2))
        @test OpathRealSpace.estimate_fragment_normalized_force(cancelled...).F ≈
            fragment_force_reference(cancelled...).F rtol=1e-13
    end

    @testset "Numerical boundary regressions" begin
        mixture = OpathRealSpace.canonical_fragment_force_mixture([1.0, 1e-300], [0.0, 1e300],
            [1e-50, 1.0], 1)
        @test mixture.weights == [1.0, 0.0]
        @test mixture.dF_tot ≈ 1e-50 rtol=2e-13

        outer = 1e-310
        narrow = OpathRealSpace.rigid_collar_warp([outer / 2, 0.0, 0.0], zeros(3),
            [outer, 0.0, 0.0]; r_in=0.0, r_out=outer)
        @test all(isfinite, narrow.jac_v)
        @test narrow.div_v ≈ -15 / 8 rtol=1e-12

        K = [1e-150 1e300; 0.0 1e-150]
        rooted = OpathRealSpace.run_lrfep_cloud_loop_sampler(K, 2; n_samples=16)
        @test rooted.Z_exact ≈ 2e-300 rtol=1e-13
        @test rooted.Z_est == rooted.Z_exact
        @test rooted.Z_se == 0.0
        @test rooted.rel_m2_bound == 1.0

        X = zeros(3, 1)
        @test OpathRealSpace.eval_sr_bridge_surrogate(X, X, molecule_h_atom(), floatmin(Float64)) == 1.0
    end
end
