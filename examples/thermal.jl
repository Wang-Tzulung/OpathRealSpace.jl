using OpathFrontend, OpathRealSpace

mol = molecule_h2(1.4)
T = 0.5
p = LRFEPProblem(mol; level=0, rep=:realspace, temperature=T)
x = lrfep_solve(p)
E = cloud_spectrum(mol; box_omega=0.5).energies
weights = exp.(-(E .- first(E)) / T)
U = sum(weights .* E) / sum(weights)
F = first(E) - T * log(sum(weights))
@show U x.energy F x.free_energy
@assert isapprox(x.energy, U; atol=5e-6)
@assert isapprox(x.free_energy, F; atol=1e-10)
