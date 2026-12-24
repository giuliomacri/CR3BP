# CR3BP: Families of periodic orbits in the restricted three-body problem

Code, data and browser explorer of my MSc thesis

> Macrì, G. *Periodic Orbits in the Circular Restricted Three-Body Problem and Transfers from the Lunar Gateway to Lunar Repeating Ground Track Orbits.* MSc thesis in Mathematical Engineering, Università di Padova, academic year 2022–2023. Supervisor: Prof. Stefano Casotto; co-supervisor: Dr. Nicola Baresi (University of Surrey).

The thesis computes families of periodic orbits of the circular restricted three-body problem (CR3BP) by differential correction and continuation: the Lyapunov, halo, axial and vertical families of the collinear Lagrange points in the Earth–Moon and Jupiter–Ganymede systems, and the distant retrograde (DRO), distant prograde (DPO) and low prograde (LPO) orbits around the Moon, with their stability, their bifurcations and the invariant manifolds of the unstable ones. A second part designs transfers from the near-rectilinear halo orbit of the Lunar Gateway to lunar repeating ground track (RGT) orbits, in a CR3BP with the GRAIL lunar gravity field.

**[Open the orbit explorer](https://giuliomacri.github.io/CR3BP/)**: any of the 32,130 orbits it shows from the 22 families in 3D (the northern L1 halo family stops at orbit 283, the last that stays above the lunar surface; its table has all 739), with the forbidden region of its Jacobi constant, its period, stability indices and place in the Broucke diagram, its stable and unstable manifolds, the homoclinic connections of the Lyapunov orbits and its initial conditions, all propagated in the browser.

## The thesis in brief

<p align="center">
  <img src="images/zero_velocity_curves.png" width="480" alt="Zero-velocity curves of the Earth–Moon system on the xy plane, coloured by Jacobi constant, with the five Lagrange points">
  <br>
  <em>Zero-velocity curves of the Earth–Moon system on the xy plane for different values of the Jacobi constant.</em>
</p>

In the frame that rotates with the primaries, the CR3BP has one integral of motion, the Jacobi constant C. For a given C the spacecraft cannot enter the region where the effective potential is too low: the zero-velocity curves bound it and close the necks around the Lagrange points as C grows. Periodic orbits are not isolated but form one-parameter families along which C changes.

<p align="center">
  <img src="images/lyapunov_l1.png" width="49%" alt="Family of planar Lyapunov orbits around L1 in the Earth–Moon system, coloured by Jacobi constant">
  <img src="images/halo_l1.png" width="49%" alt="Family of northern halo orbits around L1, with the Lyapunov and vertical orbits from which it bifurcates">
  <br>
  <em>Lyapunov orbits around L<sub>1</sub> (left) and the northern halo family that bifurcates from them (right), Earth–Moon system.</em>
</p>

Each family starts from a guess on the centre manifold of a Lagrange point or, around the Moon, from a nearly circular orbit or from initial conditions of the JPL Solar System Dynamics periodic orbits. The differential correction propagates the orbit with its state transition matrix to the next crossing of its plane or axis of symmetry and corrects the initial conditions until that crossing is perpendicular; the next orbit starts a small step further along the family. Halo and axial families branch off the Lyapunov family, and vertical families off the axial ones, at the bifurcations found along the way.

<p align="center">
  <img src="images/vertical_l1.png" width="49%" alt="Family of vertical orbits around L1, with its projections">
  <img src="images/dro.png" width="49%" alt="Family of distant retrograde orbits around the Moon, coloured by Jacobi constant">
  <br>
  <em>Vertical orbits around L<sub>1</sub> (left) and distant retrograde orbits around the Moon (right).</em>
</p>

<p align="center">
  <img src="images/broucke_lyapunov_l1.png" width="49%" alt="Broucke diagram of the L1 Lyapunov family with the lines of tangent, period-multiplying and secondary Hopf bifurcations">
  <img src="images/halo_manifolds.png" width="49%" alt="Stable and unstable manifolds of L1 and L2 northern halo orbits at C = 3.1 in the Earth–Moon system">
  <br>
  <em>Broucke diagram of the L<sub>1</sub> Lyapunov family (left) and the stable (red) and unstable (blue) manifolds of L<sub>1</sub> and L<sub>2</sub> halo orbits at C = 3.1 (right).</em>
</p>

The monodromy matrix of each orbit gives its stability indices and Broucke's α and β. A family bifurcates where its curve in the Broucke diagram crosses one of the lines on which a multiplier is a root of unity. The unstable orbits have stable and unstable manifolds, tubes of trajectories that leave or approach the orbit and connect the regions around the primaries.

## Contents

| Path | What it is |
|---|---|
| `matlab/DC_Lyapunov_family.m`, `DC_Halo_family.m`, `DC_Axial_family.m`, `DC_Vertical_family.m`, `DC_DRO_family.m`, `DC_DPO_family.m`, `DC_LPO_family.m` | Differential correction and continuation of each family |
| `matlab/STM.m`, `CR3BP_eom.m`, `diff_corrector.m`, `tf_finder.m`, `stab_index.m`, `symmetries_CR3BP.m` | State transition matrix, equations of motion, corrector, crossing finder, stability indices, symmetries |
| `matlab/Plot_*_family.m`, `Plot_*_manifolds_new.m`, `Broucke_diagram.m`, `ZVC_plot.m`, `ZVS_plot.m`, ... | Figures of the families, their periods, stability, Broucke diagrams, manifolds and zero-velocity curves |
| `matlab/DC_RGT*.m`, `Plot_RGT_*.m`, `load_LGM.m`, `load_sha.m`, `legendre_Pnm.m` | Repeating ground track orbits and Gateway–RGT transfers in the CR3BP with the GRAIL gravity field |
| `matlab/load_config.m` | Mass parameter, radii and distance of the two systems |
| `data/` | The 22 families as CSV tables (see `data/README.md`) |
| `images/` | Figures of the thesis shown in this README |
| `docs/` | The browser page, served by GitHub Pages |
| `docs/connections.js` | Homoclinic connections of the Lyapunov orbits, for the page |
| `docs/tools/make_gui_data.py` | Builds `docs/data` and `data/` from the `.mat` files of the families |
| `docs/tools/make_textures.py` | Builds the surface maps of the primaries in `docs/assets/textures` |
| `docs/tools/verify_orbits.mjs` | Propagates every stored orbit with the page's code and compares it with the thesis data |

## Requirements

- MATLAB R2021b or later (the code uses `ode89`).
- For the RGT scripts only, the GRAIL gravity field GL0660B, `jggrx_0660b_sha.tab`, from the [PDS Geosciences Node](https://pds-geosciences.wustl.edu/grail/grail-l-lgrs-5-rdr-v1/grail_1001/shadr/), in `matlab/Moon_gravity_models/GL0660B/`, and a lunar surface map in `matlab/Moon_image/` for `Moon_plotter.m`.
- Two small helpers from the MATLAB File Exchange are not included: `yscale_symlog` (symmetric logarithmic axis of the stability plots, skipped when missing) and `table2LaTeX` by Victor Martinez Cagigal (LaTeX tables of `LaTeX_table_maker.m` and `Plot_RGT_trasfers.m`).

## Usage

```matlab
cd matlab
setenv('CR3BP_SYSTEM', 'GANYMEDE')   % or 'MOON', the default
DC_Lyapunov_family
```

The system is read from the environment variable `CR3BP_SYSTEM` by `load_config.m`, so it survives the `clear all` at the top of the scripts. The DRO, DPO, LPO and vertical families, and the RGT scripts, are for the Earth–Moon system only. The options of each run (the Lagrange point `L`, the number of orbits, the continuation step) are set at the top of each `DC_*` script.

The scripts leave the family in the workspace (`Lyapunov_family`, `Lyapunov_period`, `Lyapunov_Jacobi`, `Lyapunov_stab`, `Lyapunov_alpha_beta`, and so on). The plotting scripts read them from `matlab/MOON/` and `matlab/GANYMEDE/`, under the names used in the thesis, so save them there, for example

```matlab
save(fullfile(config.folder, 'Lyapunov_family_L1.mat'), '-regexp', '^Lyapunov_')
```

Initial conditions are `[x0 y0 z0 vx0 vy0 vz0]` in the barycentric rotating frame, with the larger primary at x = −μ and the smaller one at x = 1 − μ, lengths in units of the distance between the primaries and times in units of 1/n, so that the primaries go round once in 2π. μ = 0.0121505856 for Earth–Moon and 7.804 × 10⁻⁵ for Jupiter–Ganymede.

## Browser page

The page in `docs/` loads the families from `docs/data` and, for the selected orbit,

- propagates it over one period with its state transition matrix (42 equations) with a Dormand–Prince 8(5,3) integrator, relative tolerance 10⁻¹²;
- builds the monodromy matrix, from the state transition matrix at half period for the orbits symmetric about the xz plane (Breakwell & Brown, 1979), as in `stab_index.m`, and from the full period for the axial and vertical orbits, and from it the stability indices and Broucke's α and β;
- draws the forbidden region of the xy plane for its Jacobi constant and the zero-velocity curve that bounds it;
- for an unstable orbit, starts its unstable manifold 10⁻⁶ away from 30 points of the orbit, on both sides, along the eigenvector of the real multiplier of largest modulus carried along by the state transition matrix, and draws the stable manifold as its mirror image through the symmetry of the orbit;
- on request, for a Lyapunov orbit of L1 or L2, finds its homoclinic connections as in chapter 4 of the thesis (`docs/connections.js`): it cuts 200 trajectories of the unstable manifold with the plane x = 1 − μ through the smaller primary (first and second crossing) and with the plane y = 0 at x < 0 (first crossing, in the interior region for L1 and the exterior region for L2), takes the cuts of the stable manifold as their mirror image, refines each crossing of the two curves by Newton's method on the two starting points along the orbit, and draws the connections and the two Poincaré maps. For the thesis examples it finds the two (1,2)-connections of the L1 orbit at C = 3.182 and the four (1,1)-connections in the interior region at C = 3.12, at the same points of the maps.

The period, stability and Broucke plots show the values stored by the thesis code. To open the page locally, serve the `docs` folder, for example with `python -m http.server -d docs`, and open http://localhost:8000. To rebuild its data from the `.mat` files of the families (Python 3 with `numpy` and `h5py`):

```
python docs/tools/make_gui_data.py --mat-root matlab
```

## Verification

Every stored orbit was propagated over one period with the page's code (`node docs/tools/verify_orbits.mjs`) and, independently, with SciPy's DOP853 at the same tolerance; in every family the two give the same largest miss to within 15%, and they find the same 18 orbits that miss by more than 10⁻³. The miss is |X(T) − X₀| after one period, in non-dimensional units; α is recomputed as on the page and compared with the value stored by the thesis code.

| Family | Orbits | Within 1e-6 | Median miss | Largest miss | Largest drift of C | Median rel. diff. of α |
|---|---:|---:|---:|---:|---:|---:|
| **Earth–Moon** | | | | | | |
| Lyapunov L1 | 611 | 611 | 2.8e-10 | 4.1e-7 | 3.1e-13 | 1.2e-9 |
| Lyapunov L2 | 591 | 536 | 2.7e-10 | 3.0e-5 | 3.0e-12 | 4.0e-10 |
| Lyapunov L3 | 1,968 | 1,960 | 1.2e-11 | 5.6e-5 | 1.8e-11 | 6.2e-11 |
| Halo L1 (northern) | 739 | 467 | 2.5e-7 | 8.7e-6 | 4.5e-13 | 1.7e-8 |
| Halo L2 (northern) | 300 | 300 | 2.9e-11 | 5.0e-9 | 2.3e-13 | 1.1e-10 |
| Halo L3 (northern) | 298 | 290 | 6.8e-11 | 1.6e-5 | 1.0e-11 | 5.6e-10 |
| Axial L1 | 1,112 | 1,112 | 4.5e-11 | 4.3e-10 | 7.3e-14 | 6.2e-11 |
| Axial L2 | 469 | 469 | 7.0e-11 | 5.6e-10 | 1.6e-14 | 8.3e-11 |
| Axial L3 | 996 | 996 | 6.5e-11 | 7.6e-10 | 1.1e-12 | 7.4e-11 |
| Vertical L1 | 2,283 | 2,283 | 6.2e-11 | 2.2e-9 | 9.6e-13 | 1.0e-10 |
| Vertical L2 | 2,218 | 2,218 | 1.7e-10 | 3.5e-8 | 1.6e-12 | 1.3e-10 |
| Vertical L3 | 2,117 | 2,117 | 4.5e-11 | 4.5e-10 | 6.4e-13 | 5.6e-11 |
| Distant retrograde (DRO) | 1,175 | 1,159 | 1.5e-10 | 4.4e-5 | 2.0e-12 | 1.2e-10 |
| Distant prograde (DPO) | 933 | 544 | 3.4e-7 | 9.4e-4 | 1.4e-13 | 2.8e-8 |
| Low prograde, western (LPO) | 834 | 834 | 1.1e-10 | 2.5e-8 | 2.3e-13 | 1.4e-8 |
| Low prograde, eastern (LPO) | 4,349 | 3,668 | 4.3e-10 | 1.2e-3 | 4.1e-13 | 1.3e-9 |
| **Jupiter–Ganymede** | | | | | | |
| Lyapunov L1 | 5,000 | 5,000 | 5.0e-10 | 1.4e-8 | 3.6e-14 | 1.2e-7 |
| Lyapunov L2 | 3,769 | 3,769 | 3.4e-10 | 9.3e-9 | 5.5e-14 | 7.8e-8 |
| Halo L1 (northern) | 500 | 500 | 3.2e-11 | 5.3e-10 | 6.7e-15 | 6.9e-10 |
| Halo L2 (northern) | 500 | 500 | 2.7e-11 | 5.7e-10 | 4.4e-15 | 7.0e-10 |
| Axial L1 | 1,000 | 1,000 | 7.0e-11 | 5.4e-10 | 1.8e-15 | 6.6e-11 |
| Axial L2 | 824 | 824 | 8.1e-11 | 5.7e-10 | 3.1e-15 | 7.0e-11 |

Four orbits in five come back to within 10⁻⁹ (26,045 of 32,586). The larger misses belong to strongly unstable orbits (1,383 of the 1,411 orbits that miss by between 10⁻⁶ and 10⁻³ have a multiplier larger than 10), where the last digits of the stored state grow by that multiplier over one period. The 18 orbits that miss by more than 10⁻³ are the last ones of the eastern LPO family, whose largest multiplier is above 75; they still cross their plane of symmetry at half period to within 3 × 10⁻⁷, so they are periodic orbits whose miss comes from that growth. The stored stability indices of the L1 halo family are complex in its region of complex instability; the CSV tables and the plots keep their real part, as the thesis figures do.

441 orbits of the thesis files are left out of the tables and the page. Every orbit was propagated to half its period, where a symmetric periodic orbit crosses its plane (y = ẋ = ż = 0) or axis (y = z = ẋ = 0) of symmetry, and each family was checked for jumps in the initial state, C and T. The last orbits of the Lyapunov L1 (from 612) and L3 (from 1969), halo L3 (299–300) and axial L1 (1113) families miss that condition by more than 10⁻⁶, up to 0.47: the continuation was no longer converging. Elsewhere the corrector had jumped to a different family: Lyapunov L2 from orbit 592 on (large retrograde orbits around the Moon), Lyapunov L3 from 1975, DPO from 934, and DRO orbits 1154 and 1155. The list, with the reasons, is in `docs/tools/make_gui_data.py`; orbit numbers in the CSV tables and on the page count the orbits that are kept.

## License

MIT, see `LICENSE`. The surface maps in `docs/assets/textures`: Earth and Moon from the maps of my MATLAB figures, Ganymede from the USGS Astrogeology Voyager–Galileo global mosaic (public domain), Jupiter built from the colours of a photograph of the disc. three.js (`docs/vendor`) is under the MIT license.
