using OpathFrontend, OpathRealSpace
using Test
using LinearAlgebra
using Opath

@testset "Input and output interfaces" begin
    @testset "Molecular hooks" begin
        p = LRFEPProblem(molecule_h_atom(); rep=:realspace, level=0)
        @test parentmodule(typeof(p)) === OpathFrontend
        @test which(OpathFrontend._lrfep_solve_realspace, (typeof(p),)).module === OpathRealSpace
    end

    @testset "Real-space split and diagnose_regime wording" begin
        h2 = molecule_h2()
        d_rs = diagnose_regime(LRFEPProblem(h2; level=0, rep=:realspace))
        d_orb = diagnose_regime(LRFEPProblem(h2; level=0, rep=:orbital))
        d_both = diagnose_regime(LRFEPProblem(h2; level=0, rep=:both))
        @test d_rs.recommended_strategy === :realspace
        @test occursin("Gaussian cloud", d_rs.rationale)
        @test occursin("1024", d_rs.rationale)
        @test occursin("four-center Gaussian integrals", d_rs.rationale)
        @test d_orb.recommended_strategy === :orbital
        @test d_both.recommended_strategy === :both
    end

    @testset "Average phase diagnostic (CPU)" begin
        @test Opath.Core._lrfep_avg_phase(Float64[]) === 0.0
        @test Opath.Core._lrfep_avg_phase([0.0, 0.0]) === 0.0
        @test Opath.Core._lrfep_avg_phase([1.0, -1.0]) === 0.0
        @test Opath.Core._lrfep_avg_phase([-2.0, -4.0]) ≈ 1.0
        @test Opath.Core._lrfep_avg_phase([1.0, 1.0, -1.0]) ≈ 1 / 3
        @test Opath.Core._lrfep_avg_phase([1e308, 1e308]) ≈ 1.0
        @test Opath.Core._lrfep_avg_phase([1.0, NaN]) === 0.0

        # Noninteracting rank-0 exact trace reports avg_phase === 1.0
        H1_free = [-0.8 0.1; 0.1 0.3]
        ham_free = ISDFHamiltonian(2, H1_free, Float64[], Matrix{Float64}[], 0.25, Int[], 0.0, 0)
        for est in (:analytic, :fd)
            sol_free = lrfep_solve_adaptive(ham_free, 1, 1, 1.0; energy_estimator=est)
            @test sol_free.converged
            @test sol_free.n_paths_used == 0
            @test sol_free.ess == Inf
            @test sol_free.details.avg_phase === 1.0
        end

        # Bounded interacting smoke test across both estimators
        mol_c = molecule_c_ccecp_atom(n_up=3, n_dn=1)
        for est in (:analytic, :fd)
            sol_c = lrfep_solve_adaptive(mol_c, 1.0; tol=:medium, energy_estimator=est,
                basis_level=:sz, n_rad=24, n_theta=10, n_phi=20, lmax=4,
                batch_paths=32, min_paths=32, max_paths=32, P_init=4, P_min=4, P_max=8, seed=42)
            p = sol_c.details.avg_phase
            @test isfinite(p) && 0.0 <= p <= 1.0
        end
    end

    @testset "Single-frame XYZ I/O" begin
        h2o_xyz = """
        3
        Water molecule
        O  0.000000  0.000000  0.117300
        h  0.000000  0.757200 -0.469200
        H  0.000000 -0.757200 -0.469200
        """
        h2o = OpathFrontend.molecule_from_xyz(h2o_xyz)
        @test h2o.name == "xyz_molecule"
        @test length(h2o.atoms) == 3
        @test (h2o.n_up, h2o.n_dn) == (5, 5)
        @test h2o.atoms[1].Z == 8.0 && h2o.atoms[2].symbol == "H"
        @test h2o.atoms[2].center[2] ≈ 0.7572 / 0.529177210903 atol=1e-12

        # File path read/write round-trip in Bohr
        mktempdir() do dir
            p = joinpath(dir, "water.xyz")
            OpathFrontend.write_xyz(p, h2o; unit=:bohr, comment="Water Bohr")
            h2o_rt = read_xyz(p; unit=:bohr)
            @test h2o_rt.name == "Water Bohr"
            @test h2o_rt.atoms == h2o.atoms
            @test (h2o_rt.n_up, h2o_rt.n_dn) == (5, 5)
        end

        # CH4 ccECP electron count and geometry match built-in molecule_ch4
        ch4_ref = molecule_ch4(; use_ccecp=true)
        ch4_xyz_str = sprint(io -> OpathFrontend.write_xyz(io, ch4_ref; unit=:bohr, comment=""))
        ch4_rt = OpathFrontend.molecule_from_xyz(ch4_xyz_str; unit=:bohr, ecp=:ccecp)
        @test (ch4_rt.n_up, ch4_rt.n_dn) == (4, 4)
        @test OpathFrontend.total_electrons(ch4_rt) == 8
        @test all(i -> ch4_rt.atoms[i].center == ch4_ref.atoms[i].center, 1:5)
        @test ch4_rt.atoms[1].nonlocal_ecp !== nothing

        # Benzene from XYZ (bare vs ccECP)
        benz_ref = molecule_benzene(; use_ccecp=true)
        benz_xyz_str = sprint(io -> OpathFrontend.write_xyz(io, benz_ref; unit=:bohr))
        benz_ccecp = OpathFrontend.molecule_from_xyz(benz_xyz_str; unit=:bohr, ecp=:ccecp)
        @test (benz_ccecp.n_up, benz_ccecp.n_dn) == (15, 15)
        benz_ae = OpathFrontend.molecule_from_xyz(benz_xyz_str; unit=:bohr, ecp=:none)
        @test (benz_ae.n_up, benz_ae.n_dn) == (21, 21)

        # Charge and multiplicity validation
        ch4_cat = OpathFrontend.molecule_from_xyz(ch4_xyz_str; unit=:bohr, charge=1)
        @test (ch4_cat.n_up, ch4_cat.n_dn) == (5, 4)
        @test_throws ArgumentError OpathFrontend.molecule_from_xyz(h2o_xyz; charge=0, multiplicity=2)
        h2o_ccecp = OpathFrontend.molecule_from_xyz(h2o_xyz; ecp=:ccecp)
        @test (h2o_ccecp.n_up, h2o_ccecp.n_dn) == (4, 4)
        @test h2o_ccecp.atoms[1].nonlocal_ecp !== nothing
        @test_throws ArgumentError OpathFrontend.molecule_from_xyz("1\nXe\nXe 0 0 0\n"; ecp=:ccecp)
        @test_throws ArgumentError OpathFrontend.molecule_from_xyz("1\nbad\nXx 0 0 0\n")
    end

    @testset "Plain-text Base.show displays" begin
        h2 = molecule_h2()
        s_mol = sprint(show, MIME"text/plain"(), h2)
        @test occursin("MolecularSystem", s_mol) && occursin("spin populations=(1, 1)", s_mol)

        cfg = LRFEPConfig(level=0)
        s_cfg = sprint(show, MIME"text/plain"(), cfg)
        @test occursin("LRFEPConfig", s_cfg) && occursin("basis=sz", s_cfg)

        sol_orb = lrfep_solve(LRFEPProblem(h2; level=0, rep=:orbital))
        s_sol = sprint(show, MIME"text/plain"(), sol_orb)
        @test occursin("LRFEPSolution", s_sol) && occursin("representation=orbital", s_sol)

        sol_ad = lrfep_solve_adaptive(h2, 1.0; tol=:loose, basis_level=:sz,
            n_rad=24, n_theta=10, n_phi=20, lmax=4, batch_paths=32, min_paths=32, max_paths=64)
        s_ad = sprint(show, MIME"text/plain"(), sol_ad)
        @test occursin("LRFEPAdaptiveSolution", s_ad) && occursin("average phase=", s_ad)

        # Guard against optional scalars / Inf / NaN / large details arrays
        sol_edge = Opath.Core.LRFEPAdaptiveSolution(NaN, Inf, NaN, Inf, NaN, Inf, Inf, 5e-3,
            false, :max_time_fuse, 8, 16, 0, 0, 0.0, 1.0, 0.1, (; payload=ones(1000)))
        s_edge = sprint(show, MIME"text/plain"(), sol_edge)
        @test occursin("stopped (max_time_fuse)", s_edge) && length(s_edge) < 400
    end

    @testset "Native :qzp (l=3 f-shell) NAO basis" begin
        h2 = molecule_h2()
        ks_dz = solve_becke_poisson_ks(h2; basis_level=:dz, n_rad=36, n_theta=12, n_phi=24, lmax=6)
        ks_dzp = solve_becke_poisson_ks(h2; basis_level=:dzp, n_rad=44, n_theta=14, n_phi=28, lmax=6)
        ks_qzp = solve_becke_poisson_ks(h2; basis_level=:qzp, n_rad=52, n_theta=16, n_phi=32, lmax=8)
        @test ks_qzp.converged
        @test size(ks_qzp.C, 2) == 28
        @test eigmin(Symmetric(ks_qzp.S)) > 1e-4

        ham_dz = build_isdf_hamiltonian(ks_dz.grid, ks_dz.chi * ks_dz.C, transpose(ks_dz.C) * ks_dz.H_core * ks_dz.C, ks_dz.E_nn; lmax=6)
        ham_dzp = build_isdf_hamiltonian(ks_dzp.grid, ks_dzp.chi * ks_dzp.C, transpose(ks_dzp.C) * ks_dzp.H_core * ks_dzp.C, ks_dzp.E_nn; lmax=6)
        ham_qzp = build_isdf_hamiltonian(ks_qzp.grid, ks_qzp.chi * ks_qzp.C, transpose(ks_qzp.C) * ks_qzp.H_core * ks_qzp.C, ks_qzp.E_nn; lmax=8)
        e_dz = solve_fci_isdf(ham_dz, 1, 1).energy
        e_dzp = solve_fci_isdf(ham_dzp, 1, 1).energy
        e_qzp = solve_fci_isdf(ham_qzp, 1, 1).energy
        @test e_qzp < e_dzp < e_dz
        @test abs(e_qzp - (-1.174475714220)) < 0.006

        # Carbon ccECP explicitly generates l=3 (f) radial shells cleanly
        mol_c = molecule_c_ccecp_atom()
        ks_c = solve_becke_poisson_ks(mol_c; basis_level=:qzp, n_rad=52, n_theta=16, n_phi=32, lmax=8, maxit=20)
        @test count(phi -> phi.l == 3, ks_c.naos) == 7
        @test size(ks_c.C, 2) == 29
        @test eigmin(Symmetric(ks_c.S)) > 0.1
        ham_c = build_isdf_hamiltonian(ks_c.grid, ks_c.chi * ks_c.C, transpose(ks_c.C) * ks_c.H_core * ks_c.C, ks_c.E_nn; lmax=8)
        @test ham_c.M == 29 && length(ham_c.lambdas) > 0
    end

    @testset "Optional pure-stdlib FCIDUMP round-trip bridge" begin
        for mol in (molecule_h2(), molecule_lih(; use_ecp=true), molecule_c_ccecp_atom(n_up=3, n_dn=1))
            # A small level shift stabilizes the minimal LiH reference across BLAS builds.
            ks = solve_becke_poisson_ks(mol; basis_level=:sz, n_rad=24, n_theta=10, n_phi=20,
                lmax=4, damping=0.4, level_shift=0.1, maxit=160, strict_scf=true)
            @test ks.converged
            Phi = ks.chi * ks.C
            H1 = transpose(ks.C) * ks.H_core * ks.C
            ham = build_isdf_hamiltonian(ks.grid, Phi, H1, ks.E_nn; lmax=4)

            io = IOBuffer()
            write_fcidump(io, ham, mol.n_up, mol.n_dn)
            seekstart(io)
            parsed = read_fcidump(io; tol_chol=1e-12)
            @test parsed.ham.M == ham.M
            @test (parsed.n_up, parsed.n_dn) == (mol.n_up, mol.n_dn)
            @test parsed.discarded_frobenius < 1e-11
            @test parsed.ham.H1 ≈ ham.H1 atol=1e-12
            @test parsed.ham.E_nn ≈ ham.E_nn atol=1e-12
            @test abs(Opath.Core.isdf_eri(parsed.ham, 1, 1, 1, 1) - Opath.Core.isdf_eri(ham, 1, 1, 1, 1)) < 1e-11

            fci0 = solve_fci_isdf(ham, mol.n_up, mol.n_dn).energy
            fci1 = solve_fci_isdf(parsed.ham, parsed.n_up, parsed.n_dn).energy
            @test abs(fci0 - fci1) < 1e-9

            th0 = solve_isdf_thermal_fci(ham, mol.n_up, mol.n_dn, 5.0).energy
            th1 = solve_isdf_thermal_fci(parsed.ham, parsed.n_up, parsed.n_dn, 5.0).energy
            @test abs(th0 - th1) < 1e-9

            sol_rt = lrfep_solve(LRFEPProblem(parsed.ham, parsed.n_up, parsed.n_dn; level=0, temperature=0.5))
            @test isfinite(sol_rt.energy) && sol_rt.rep_used === :orbital
        end

        # Explicit 4-tensor writer path with 8-fold symmetry check
        H1 = [-0.5 0.1; 0.1 -0.2]
        ERI = zeros(2, 2, 2, 2)
        ERI[1, 1, 1, 1] = 0.7
        ERI[2, 2, 2, 2] = 0.6
        ERI[1, 1, 2, 2] = ERI[2, 2, 1, 1] = 0.3
        io = IOBuffer()
        write_fcidump(io, H1, ERI, 0.4, 1, 1)
        seekstart(io)
        rt = read_fcidump(io)
        @test rt.ham.H1 ≈ H1 atol=1e-12
        @test Opath.Core.isdf_eri(rt.ham, 1, 1, 2, 2) ≈ 0.3 atol=1e-12
    end
end
