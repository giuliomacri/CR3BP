# Families of periodic orbits

One CSV file per family, `<system>/<family>.csv`, with one row per orbit in the order of the continuation:

| Column | Meaning |
|---|---|
| `orbit` | Number of the orbit along the family, from 1 |
| `x0`, `y0`, `z0`, `vx0`, `vy0`, `vz0` | Initial state in the barycentric rotating frame |
| `jacobi` | Jacobi constant C |
| `period` | Full period T |
| `stab1`, `stab2`, `stab3` | Stability indices ½(λ + 1/λ), sorted, as computed by `stab_index.m`; one of them is the trivial index 1. Real part only: they are complex in the region of complex instability of the L1 halo family |
| `alpha`, `beta` | Broucke's α = 2 − tr M and β = (α² + 2 − tr M²)/2 of the monodromy matrix M |

Units are non-dimensional: lengths in units of the distance between the primaries, times in units of 1/n, so that the primaries go round once in 2π. The larger primary is at x = −μ and the smaller one at x = 1 − μ.

| System | μ | Distance | Time unit |
|---|---|---|---|
| `moon`: Earth–Moon | 0.0121505856 | 384,400 km | 375,190.26 s (4.3425 days) |
| `ganymede`: Jupiter–Ganymede | 7.804 × 10⁻⁵ | 1,070,000 km | 98,119.02 s (1.1356 days) |

Families: Lyapunov (`lyapunov-l1`, `-l2`, `-l3`), northern halo (`halo-l1`, `-l2`, `-l3`), axial (`axial-l1`, `-l2`, `-l3`) and vertical (`vertical-l1`, `-l2`, `-l3`) orbits of the collinear Lagrange points; distant retrograde (`dro`), distant prograde (`dpo`) and western and eastern low prograde (`lpo-west`, `lpo-east`) orbits around the Moon. The Jupiter–Ganymede system has the Lyapunov, halo and axial families of L1 and L2. The values are those of the thesis `.mat` files, written by `docs/tools/make_gui_data.py`; see the main README for how well each orbit closes.

A few orbits of the `.mat` files are left out: the last ones of the Lyapunov L1 and L3, halo L3 and axial L1 families, which are not periodic to 10⁻⁶, and those where the continuation had jumped to another family (Lyapunov L2 from orbit 592, Lyapunov L3 from 1975, DPO from 934, DRO orbits 1154 and 1155). `EXCLUDE` in `docs/tools/make_gui_data.py` lists them by their number in the `.mat` file. The `orbit` column counts the orbits that are kept, so after a gap it no longer matches that number (in the DRO table, orbit 1154 is orbit 1156 of the `.mat` file).
