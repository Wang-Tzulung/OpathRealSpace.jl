using Opath, OpathFrontend, OpathRealSpace

mol = molecule_h2(1.4)
problem = LRFEPProblem(mol; level=0, rep=:both)
result = opath_solve(problem)
(; orbital, realspace, energy_difference) = result.solution.details
@show orbital.energy realspace.energy energy_difference
@assert energy_difference ≈ orbital.energy - realspace.energy
@assert isapprox(realspace.energy, -1.151816790; atol=2e-8)
