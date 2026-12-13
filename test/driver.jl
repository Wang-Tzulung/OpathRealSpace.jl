using OpathFrontend, OpathRealSpace
using LinearAlgebra
using Opath
using Test

@testset "driver regressions" begin
    @testset "continuous cloud and ECP routing" begin
        h2 = molecule_h2(1.4)
        for temperature in (0.0, 0.5)
            sol = lrfep_solve(LRFEPProblem(h2; temperature, rep=:realspace, level=0))
            d = sol.details
            @test sol.rep_used === :realspace
            @test d.backend === :continuous_cloud
            @test 6 <= d.cloud_sites <= 20 && d.cloud_states == d.cloud_sites^2
            @test isfinite(d.r_c) && d.r_c > 0
            @test isfinite(d.loop.logZ) && d.loop.sampled.Z_est > 0
            @test d.Phi_ex == sol.frustration_phi == 0.0
            @test all(isfinite, (sol.energy, sol.energy_se, sol.interval...))
            @test sol.energy_se == 0.0
            if iszero(temperature)
                @test d.estimator === :cloud_transfer_ground
                @test sol.energy ≈ h2.E_nuc - log(d.leading) / d.dt
                @test sol.logZ === nothing && sol.beta == Inf
            else
                @test d.estimator === :cloud_loop_sampler
                @test d.P * d.dt ≈ sol.beta
                @test sol.beta == inv(temperature)
                @test sol.logZ ≈ d.loop.logZ - sol.beta * h2.E_nuc
                @test sol.free_energy ≈ -sol.logZ / sol.beta
            end
        end
        carbon = LRFEPProblem(molecule_c_ccecp_atom(n_up=3, n_dn=1); level=0)
        @test diagnose_regime(carbon).recommended_strategy === :orbital
        @test opath_solve(carbon).solution.rep_used === :orbital
        @test_throws ArgumentError opath_solve(carbon; strategy=:realspace)

        atom = MolecularAtom("H", 1.0, (0.0, 0.0, 0.0); ecp=GaussianECP(0, 1.0, 1.0))
        local_problem = LRFEPProblem(MolecularSystem("local ECP", [atom], 1, 0); level=0)
        @test diagnose_regime(local_problem).recommended_strategy === :realspace
        local_sol = lrfep_solve(local_problem)
        @test local_sol.details.backend === :continuous_cloud
        @test all(isfinite, (local_sol.energy, local_sol.interval...))

        he = lrfep_solve(LRFEPProblem(molecule_he_atom(); rep=:realspace, level=1))
        @test he.details.cloud_sites == 9
        @test he.details.backend === :continuous_cloud
        @test all(isfinite, (he.energy, he.interval...))
    end
end
