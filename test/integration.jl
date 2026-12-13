using Test, LinearAlgebra
using Opath, OpathFrontend, OpathRealSpace

@testset "Standalone packages and dual representation" begin
    @test Opath.opath_solve === OpathFrontend.opath_solve
    @test string(Base.PkgId(Opath).uuid) == "e483b4e8-5d7e-497c-9a7c-a2ce4e882a06"
    @test string(Base.PkgId(OpathFrontend).uuid) == "db7c8796-cdcc-4dfe-98b5-8c01f6e75a9d"

    for (R, expected) in ((1.4, -1.151816789939), (2.8, -1.050387142909))
        mol = molecule_from_xyz("2\nH2\nH 0 0 $(-R/2)\nH 0 0 $(R/2)\n"; unit=:bohr)
        p = LRFEPProblem(mol; level=0)
        @test diagnose_regime(p).recommended_strategy === :orbital
        both = Opath.opath_solve(p; strategy=:both).solution
        (; orbital, realspace, energy_difference) = both.details
        @test both.rep_used === :both
        @test both.energy == orbital.energy
        @test energy_difference ≈ orbital.energy - realspace.energy
        spectrum = cloud_spectrum(mol)
        @test (spectrum.n_sites, spectrum.k_orbs, spectrum.n_states) == (14, 14, 196)
        @test issorted(spectrum.energies)
        @test realspace.energy ≈ first(spectrum.energies) atol=2e-10
        @test realspace.energy ≈ expected atol=2e-8
        # Use the matched standalone finite model for the orbital FCI check.
        ham = build_isdf_hamiltonian(mol; basis_level=:sz)
        ref = Opath.opath_solve(ham, mol.n_up, mol.n_dn; tier=:fci)
        @test orbital.details.exact_reference.energy ≈ ref.energy atol=2e-10
        @test abs(orbital.energy - ref.energy) < 5e-5
        @test_throws ArgumentError opath_solve(LRFEPProblem(ham, 1, 1); strategy=:realspace)
    end
end

@testset "Confined thermal trace" begin
    mol = molecule_h2(1.4)
    levels = cloud_spectrum(mol; box_omega=0.5).energies
    for T in (0.5, 1.0)
        x = lrfep_solve(LRFEPProblem(mol; level=0, rep=:realspace, temperature=T))
        w = exp.(-levels / T)
        @test x.logZ ≈ log(sum(w)) atol=1e-10
        @test x.free_energy ≈ -T * log(sum(w)) atol=1e-10
        @test x.energy ≈ dot(w, levels) / sum(w) atol=5e-6
        @test x.energy_se == 0.0
    end
    @test_throws ArgumentError cloud_spectrum(mol; level=-1)
    @test_throws ArgumentError cloud_spectrum(mol; box_omega=NaN)
    @test_throws ArgumentError cloud_spectrum(molecule_c_ccecp_atom())
    @test_throws ArgumentError cloud_spectrum(molecule_h3_triangle())
    @test cloud_spectrum(molecule_h_atom()).n_states == 7
end

@testset "Four-index rotation with overlap rank loss" begin
    X = [1.0 0.3; 0.5 -0.4; -0.2 0.7]
    eri = reshape(sin.(1:81), 3, 3, 3, 3)
    result = OpathRealSpace._cloud_rotate_eri(eri, X)
    for I in CartesianIndices(result)
        p, q, r, s = Tuple(I)
        reference = sum(eri[a,b,c,d] * X[a,p] * X[b,q] * X[c,r] * X[d,s]
            for a in 1:3, b in 1:3, c in 1:3, d in 1:3)
        @test result[I] ≈ reference atol=1e-13
    end
end

@testset "Exchange symmetry and very low temperature" begin
    atom = molecule_he_atom()
    alpha = MolecularSystem("He alpha", atom.atoms, 2, 0)
    beta = MolecularSystem("He beta", atom.atoms, 0, 2)
    a, b = cloud_spectrum(alpha), cloud_spectrum(beta)
    @test a.n_states == binomial(7, 2)
    @test a.energies ≈ b.energies
    # The time slice ratio is larger than typemax(Int) before capping.
    p = LRFEPProblem(molecule_h_atom(); temperature=1e-22, rep=:realspace, level=0)
    x = lrfep_solve(p)
    @test 1 <= x.details.P <= p.config.P
    @test x.energy ≈ first(cloud_spectrum(p.system; box_omega=0.5).energies) atol=1e-9
end
