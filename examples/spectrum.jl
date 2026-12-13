using OpathFrontend, OpathRealSpace

for R in (1.4, 2.8), level in 0:2
    s = cloud_spectrum(molecule_h2(R); level)
    @assert length(s.energies) == s.n_states == s.k_orbs^2
    println((R, level, s.n_sites, s.k_orbs, s.n_states, first(s.energies)))
end
