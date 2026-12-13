using OpathFrontend, OpathRealSpace
using Test
using LinearAlgebra
using Opath

@testset "Integrated LRFEP" begin
    @testset "Molecular dispatch" begin
        h2 = molecule_h2()
        orbital_problem = OpathFrontend.LRFEPProblem(h2; level=0, temperature=0.5)
        orbital = OpathFrontend.lrfep_solve(orbital_problem)
        @test diagnose_regime(orbital_problem).recommended_strategy === :orbital
        @test orbital.rep_used === :orbital && orbital.beta == 2.0
        @test all(isfinite, (orbital.energy, orbital.free_energy, orbital.logZ, orbital.energy_se))
        @test orbital.free_energy ≈ -orbital.logZ / orbital.beta
        @test orbital.details.estimator === :adaptive_thermal
        @test orbital.details.box_omega == 0.5
        @test orbital.interval[1] <= orbital.energy <= orbital.interval[2]
        ref = orbital.details.exact_reference
        @test orbital.details.fitted_interval[1] <= ref.energy <= orbital.details.fitted_interval[2]
        @test abs(orbital.energy - ref.energy) < 0.1 + 3 * orbital.energy_se

        h2_both = OpathFrontend.LRFEPProblem(h2; level=0, rep=:both)
        solved = opath_solve(h2_both)
        @test solved.strategy === solved.solution.rep_used === :both
        @test solved.result === solved.solution
        @test solved.solution.details.orbital.details.estimator === :schur_ground
        @test solved.solution.details.orbital.details.repair.min_eig > 0
        h2_space = solved.solution.details.realspace
        @test h2_space.rep_used === :realspace && isinf(h2_space.beta)
        @test h2_space.details.backend === :continuous_cloud
        @test h2_space.details.estimator === :cloud_transfer_ground
        @test h2_space.details.target === :molecular_ground
        @test h2_space.details.leading > 0
        @test h2_space.free_energy == h2_space.energy
        ground_ref = solved.solution.details.orbital.details.exact_reference.energy
        for s in (solved.solution.details.orbital, h2_space)
            @test all(isfinite, s.interval)
            @test s.interval[1] <= ground_ref <= s.interval[2]
        end
        @test h2_space.logZ === nothing && h2_space.frustration_phi == 0
        @test isfinite(h2_space.energy) && h2_space.energy < 0
        @test h2_space.interval[1] <= h2_space.energy <= h2_space.interval[2]
        # Sims and Hagstrom, J. Chem. Phys. 124, 094101 (2006), R = 1.4 bohr.
        continuum_ground = -1.174475714220
        @test h2_space.interval[1] <= continuum_ground <= h2_space.interval[2]
        @test abs(h2_space.energy - continuum_ground) < 0.15
        @test solved.solution.details.certified_intervals_overlap
        @test solved.solution.details.energy_difference ≈ solved.solution.details.orbital.energy - h2_space.energy
        @test solved.solution.details.agrees isa Bool

        thermal_both = opath_solve(orbital_problem; strategy=:both)
        @test thermal_both.solution.rep_used === :both
        orbital_thermal, realspace_thermal = thermal_both.solution.details.orbital, thermal_both.solution.details.realspace
        @test orbital_thermal.details.box_omega == realspace_thermal.details.box_omega == 0.5
        @test orbital_thermal.details.estimator === :adaptive_thermal
        @test realspace_thermal.details.backend === :continuous_cloud
        @test realspace_thermal.details.estimator === :cloud_loop_sampler
        @test realspace_thermal.details.target === :confined_molecular_thermal
        @test all(isfinite, (realspace_thermal.energy, realspace_thermal.energy_se,
            realspace_thermal.free_energy, realspace_thermal.logZ, realspace_thermal.interval...))
        @test realspace_thermal.free_energy ≈ -realspace_thermal.logZ / realspace_thermal.beta
        @test realspace_thermal.interval[1] <= ref.energy <= realspace_thermal.interval[2]
        @test abs(realspace_thermal.energy - ref.energy) < 0.15 + 3 * realspace_thermal.energy_se
        @info "Continuous cloud H₂" ground=h2_space.energy orbital_ground=ground_ref thermal=realspace_thermal.energy orbital_thermal=ref.energy

        carbon = OpathFrontend.LRFEPProblem(molecule_c_ccecp_atom(n_up=3, n_dn=1); level=0)
        @test diagnose_regime(carbon).recommended_strategy === :orbital
        csol = OpathFrontend.lrfep_solve(carbon)
        @test csol.details.ks_converged
        @test csol.rep_used === :orbital && csol.details.estimator === :schur_ground
        @test csol.details.repair.min_eig > 0
        @test csol.details.fitted_interval[1] <= csol.energy <= csol.details.fitted_interval[2]
        @test all(isfinite, (csol.energy, csol.energy_se, csol.interval...))
        @test csol.interval[1] <= csol.energy <= csol.interval[2]
        @test_throws ArgumentError opath_solve(carbon; strategy=:realspace)
        @test_throws ArgumentError opath_solve(carbon; strategy=:both)
        @info "Molecular LRFEP" orbital=orbital.energy orbital_fci=ref.energy h2_realspace=h2_space.energy carbon=csol.energy
    end
end
