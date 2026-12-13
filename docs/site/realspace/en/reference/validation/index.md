# Basis size and H₂ energies {#reference-validation-1}

## Compare two separations {#reference-validation-2}

Use bare protons, spin counts (1,1), no confining potential and distances in bohr. M is the number of independent orbitals and D the number of determinants. Ground energies in Ha include 1/R.

| level | M | D | R = 1.4 | R = 2.8 |
|--:|--:|--:|--:|--:|
| 0 | 14 | 196 | −1.151816790 | −1.050387143 |
| 1 | 18 | 324 | −1.154060845 | −1.061482704 |
| 2 | 30 | 900 | −1.154781808 | −1.062221048 |

<<< ../../../../../shared/realspace/spectrum.jl

The change from level 0 to level 2 is −2.965 mHa near 1.4 bohr and −11.834 mHa at 2.8 bohr. The same change of basis affects the stretched molecule more. Higher level numbers reuse the level 2 cloud geometry. The table alone cannot establish convergence to the continuum.

## Integration checks and limits {#reference-validation-3}

The level 0 orbital driver at 1.4 bohr yields −1.061224379 Ha. Direct FCI with the matched frontend `:sz` Hamiltonian gives −1.061237978 Ha. These two calculations share a model. The cloud energy in the first row belongs to another projection.

The driver checks the sector size before integral construction. It limits each spin population to 8, the predicted determinant count to 1024 and the weighted link count to 2²⁰. A separate 256 MiB estimate limits dense transfer powers. This estimate excludes integral arrays and other process memory. For a rejected sector select `:orbital` or reduce the basis.
