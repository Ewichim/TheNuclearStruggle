# Tokamak geometry inspection report

Source STEP files are unchanged; hashes are recorded in step_inspection.json.

## Current results

- Verified topology copy: True.
- Full CAD conversion: True.
- DAGMC geometry checks passed: True.
- Full OpenMC cross-section plots: True.
- Small neutron transport test completed: True.

## Components and materials

| Original filename | Solids | Shells | Faces | CAD volume (m³) | DAGMC tag |
|---|---:|---:|---:|---:|---|
| Blanket.step | 1 | 2 | 12 | 208.46496 | shielding |
| CS Magnet.step | 5 | 5 | 20 | 4.9740189 | cs_magnet |
| first_wall.step | 1 | 2 | 20 | 6.2302404 | first_wall |
| PF coils.step | 8 | 8 | 32 | 50.907153 | pf_coils |
| Plamsa.step | 1 | 1 | 2 | 26.33569 | Vacuum |
| Toroidal.step | 18 | 18 | 180 | 45.964823 | tf_coils |
| Vaccume Vessel.step | 1 | 2 | 4 | 9.2900851 | vacuum_vessel |

Materials are provisional: Fe-Cr-Ni steel for shielding and vessel (7.8 g/cm³), tungsten for the first wall (19.3 g/cm³), and a Cu/steel magnet proxy (8.4 g/cm³). These are not detailed SPARC specifications. `mat:Vacuum` is void and has no OpenMC material definition.

## Units, alignment, and layer checks

All seven STEP exports declare metres. CadQuery imports them into millimetres; the conversion applies **0.1 cm/mm**, once, to the complete assembly. In terms of original metre coordinates this is a factor of 100. No component is translated, rotated, or resized independently.

Overall original bounds (mm): `{'min': [-6100.0, -6100.0, -4270.0], 'max': [6100.0, 6100.0, 4270.0], 'size': [12200.0, 12200.0, 8540.0]}`. The CAD spans 12.2 m in X and Y and 8.54 m in Z. This checks unit consistency; it does not verify dimensions against an engineering SPARC drawing.

The axisymmetric components pass 72-point full-turn interior probes about the global Z axis. The 18 TF bodies are distributed around the full torus; their angular probe includes the gaps between coils. The JSON records analytic surface axes, every bounding-box collision candidate, and a 2 mm radial layer scan at z=0.

The first-wall cylindrical radii differ by 30 mm (3 cm). The mesh profiles use 3 cm and 1 cm surface edge targets for that component. Edge size is not a thickness or sag tolerance; volume agreement and zoomed plots are checked separately. A finer mesh study is still needed for quantitative results.

### Component global positions

| Component | Minimum xyz (cm) | Maximum xyz (cm) | Center of mass xyz (cm) |
|---|---|---|---|
| Blanket.step | [-502.0, -502.0, -297.13871] | [502.0, 502.0, 296.83098] | [-0.19673, -0.0, -0.15387] |
| CS Magnet.step | [-75.0, -75.0, -287.2] | [75.0, 75.0, 287.2] | [0.0, -0.0, -0.0] |
| first_wall.step | [-395.76305, -395.76305, -212.65387] | [395.76305, 395.76305, 212.34613] | [-0.0, 0.0, -0.15387] |
| PF coils.step | [-610.0, -610.0, -427.0] | [610.0, 610.0, 427.0] | [0.0, -0.0, 0.0] |
| Plamsa.step | [-341.92499, -341.92499, -113.74359] | [341.92499, 341.92499, 111.61064] | [-0.0, 0.0, -1.27407] |
| Toroidal.step | [-602.0, -595.89311, -370.16991] | [602.0, 595.89311, 369.83009] | [-0.0, 0.0, -0.16975] |
| Vaccume Vessel.step | [-505.0, -505.0, -300.15387] | [505.0, 505.0, 299.84613] | [-0.11972, -0.0, -0.15387] |

### Equatorial layer transitions

Transitions are sampled, with at most 2 mm spatial resolution. Empty lists are void gaps.

| Radius from Z axis (cm) | Bodies present just after transition |
|---:|---|
| 0.0 | void |
| 44.6 | CS Magnet.step:1 |
| 75.2 | void |
| 112.0 | Toroidal.step:1 |
| 150.2 | void |
| 205.0 | Vaccume Vessel.step:1 |
| 208.0 | Blanket.step:1, Vaccume Vessel.step:1 |
| 208.2 | Blanket.step:1 |
| 238.0 | Blanket.step:1, first_wall.step:1 |
| 238.2 | first_wall.step:1 |
| 241.2 | void |
| 252.0 | Plamsa.step:1 |
| 342.0 | void |
| 392.8 | first_wall.step:1 |
| 395.8 | Blanket.step:1 |
| 502.0 | Vaccume Vessel.step:1 |
| 505.0 | void |
| 564.0 | Toroidal.step:1 |
| 602.0 | void |

## Original interface failure and separate repair

- Original precheck: Intersection unresolved: Blanket.step:1 / first_wall.step:1.

The original blanket/first-wall intersection returned invalid solids, including negative signed volumes. Its reported volume was rejected as unphysical. Changing numerical tolerance and an independent Gmsh fragment calculation did not fix that result.

The blanket inner shell matches the first-wall outer shell; the blanket outer shell matches the vessel inner shell. In a separate BREP assembly, the blanket reuses those existing shells with the opposite orientation. This shares topology without moving the analytic CAD surfaces. Matching checks include face types, areas, bounds, centers, and bidirectional trim-edge samples within 1e-05 mm. No Boolean cut removes material.

Blanket relative volume change: 1.17e-15. Maximum relative change of any body in the full imprint: 0. The full repaired imprint contains 35 valid solids, each with exactly one original-body assignment. Both repaired interface intersections return valid zero volume.

Copies: `../repaired/assembly_shared_interfaces_mm.brep` and `../repaired/Blanket_shared_interfaces_mm.brep`. Full comparisons and hashes are in topology_repair.json. No physical CAD redesign is currently required by these checks. For future exports, retaining shared interfaces in a single assembly STEP may avoid the kernel failure; this has not been tested here.

Ordinary topology checks found no invalid original solids or faces, unattached shells, or flagged small faces/edges. No valid Boolean intersection showed positive overlap at the stated tolerances. The original unresolved intersection is retained in the inspection record rather than silently discarded.

## DAGMC checks

Cells including implicit complement: 36. Surfaces: 258. Maximum bounding-box difference: 0.0 cm.

Watertightness and mesh overlap logs are `watertight.log` and `mesh_overlap.log`. Per-volume edge counts, degenerate triangles, signed volumes, and material memberships are in dagmc_validation.json. CAD-to-mesh material volume differences must stay below 2%.


The pinned H5M writer emits `FACETING_TOLERANCE`; DAGMC reads sparse `FACETING_TOL` on a meshset. The converter adds the expected tag on the file meshset, keeping the writer's original extent-based estimate. This changes metadata only. `tokamak.metadata.json` records it; the estimate is not a measured maximum surface deviation.

## Visual inspection

Original CAD outline sections and `original_cad_surfaces.vtk` are in `../plots/`. OpenMC images are `tokamak_xy.png`, `tokamak_xz.png`, `tokamak_yz.png`, three offset sections, and `poloidal_zoom.png`. `tokamak_surfaces.vtk` contains the actual H5M triangle surfaces in cm, colored by volume ID in ParaView. Shared interfaces appear in both adjacent display volumes.

## Source and transport

The source proposal is a cylinder derived from the plasma CAD bounds, sampled with r dr dφ dz and rejected outside the actual void plasma cell. Accepted sites therefore fill the toroidal plasma uniformly in volume. Neutrons are isotropic at 14.1 MeV. Uniform emissivity is an assumption. The external CSG box has a padded vacuum boundary. Mesh flux is per source neutron; no fusion power is assumed.

Existing data check: `{'OPENMC_CROSS_SECTIONS': None, 'selected_existing_index': '/home/youeric/nuclear_data/endfb-viii.1/endfb-viii.1-hdf5/cross_sections.xml', 'missing': []}`.

Transport result: `{'completed': True, 'case_directory': '/home/youeric/openmc-projects/ZachClass/OPENMC/tokamak_dagmc/outputs/simulation/cases/test_20261018T084902114851Z', 'particles_per_batch': 1000, 'batches': 3, 'geometry_debug': False, 'statepoint': '/home/youeric/openmc-projects/ZachClass/OPENMC/tokamak_dagmc/outputs/simulation/cases/test_20261018T084902114851Z/statepoint.3.h5', 'lost_particle_warnings': [], 'h5m_sha256': '9501ab76aaacb562f0883f537f74c6ab5257326b390146fef5dfa34f7b74e889'}`.

Initial geometry-debug attempt: `{'completed': False, 'case_directory': '/home/youeric/openmc-projects/ZachClass/OPENMC/tokamak_dagmc/outputs/simulation/cases/test_20261018T084650067430Z', 'reason': 'Overlapping cells detected: 16, 36 on universe 1', 'geometry_debug': True, 'known_issue': 'https://github.com/openmc-dev/openmc/issues/3023'}`. This failed at the plasma/implicit-complement boundary. [OpenMC issue #3023](https://github.com/openmc-dev/openmc/issues/3023) documents false overlap reports at DAGMC surface crossings. The normal test therefore uses geometry_debug=False while retaining the independent CAD and DAGMC checks. The failed case is preserved; it is not counted as a successful validation run.

A small run and geometry-debug diagnostics do not demonstrate production transport accuracy. DAGMC checks are separate from CSG geometry-debug coverage. Material assumptions, CAD dimensions, source profiles, statistical convergence, and mesh convergence need review before drawing physics conclusions.

## Per-solid inspection details

Full global bounds, center of mass, and geometric diagnostics are in step_inspection.json. The following table gives individual volumes and bounding-box dimensions.

| Body | CAD volume (cm³) | Bounding dimensions (cm) | Center of mass (cm) | Valid / closed |
|---|---:|---|---|---|
| Blanket.step:1 | 2.0846496e+08 | [1004.0, 1004.0, 593.9697] | [-0.19673, -0.0, -0.15387] | True / True |
| CS Magnet.step:1 | 2175560.8 | [150.0, 150.0, 190.0] | [0.0, -0.0, -0.0] | True / True |
| CS Magnet.step:2 | 858773.99 | [150.0, 150.0, 75.0] | [0.0, -0.0, 167.5] | True / True |
| CS Magnet.step:3 | 540455.1 | [150.0, 150.0, 47.2] | [0.0, -0.0, 263.6] | True / True |
| CS Magnet.step:4 | 858773.99 | [150.0, 150.0, 75.0] | [0.0, -0.0, -167.5] | True / True |
| CS Magnet.step:5 | 540455.1 | [150.0, 150.0, 47.2] | [0.0, -0.0, -263.6] | True / True |
| first_wall.step:1 | 6230240.4 | [791.52611, 791.52611, 425.0] | [-0.0, 0.0, -0.15387] | True / True |
| PF coils.step:1 | 4838052.7 | [510.0, 510.0, 50.0] | [0.0, 0.0, 402.0] | True / True |
| PF coils.step:2 | 7037167.5 | [870.0, 870.0, 40.0] | [0.0, 0.0, 369.0] | True / True |
| PF coils.step:3 | 2506990.9 | [250.0, 250.0, 70.0] | [0.0, 0.0, 390.0] | True / True |
| PF coils.step:4 | 11071365 | [1220.0, 1220.0, 55.0] | [0.0, -0.0, 221.5] | True / True |
| PF coils.step:5 | 4838052.7 | [510.0, 510.0, 50.0] | [0.0, 0.0, -402.0] | True / True |
| PF coils.step:6 | 7037167.5 | [870.0, 870.0, 40.0] | [0.0, 0.0, -369.0] | True / True |
| PF coils.step:7 | 2506990.9 | [250.0, 250.0, 70.0] | [0.0, 0.0, -390.0] | True / True |
| PF coils.step:8 | 11071365 | [1220.0, 1220.0, 55.0] | [0.0, -0.0, -221.5] | True / True |
| Plamsa.step:1 | 26335690 | [683.84998, 683.84998, 225.35424] | [-0.0, 0.0, -1.27407] | True / True |
| Toroidal.step:1 | 2553601.3 | [490.0, 35.0, 740.0] | [323.40611, 0.0, -0.16975] | True / True |
| Toroidal.step:2 | 2553601.3 | [472.42009, 200.47911, 740.0] | [303.90234, 110.61141, -0.16975] | True / True |
| Toroidal.step:3 | 2553601.3 | [397.85934, 341.77748, 740.0] | [247.74346, 207.88144, -0.16975] | True / True |
| Toroidal.step:4 | 2553601.3 | [275.31089, 441.85245, 740.0] | [161.70306, 280.07791, -0.16975] | True / True |
| Toroidal.step:5 | 2553601.3 | [119.55588, 488.63349, 740.0] | [56.15888, 318.49285, -0.16975] | True / True |
| Toroidal.step:6 | 2553601.3 | [119.55588, 488.63349, 740.0] | [-56.15888, 318.49285, -0.16975] | True / True |
| Toroidal.step:7 | 2553601.3 | [275.31089, 441.85245, 740.0] | [-161.70306, 280.07791, -0.16975] | True / True |
| Toroidal.step:8 | 2553601.3 | [397.85934, 341.77748, 740.0] | [-247.74346, 207.88144, -0.16975] | True / True |
| Toroidal.step:9 | 2553601.3 | [472.42009, 200.47911, 740.0] | [-303.90234, 110.61141, -0.16975] | True / True |
| Toroidal.step:10 | 2553601.3 | [490.0, 35.0, 740.0] | [-323.40611, 0.0, -0.16975] | True / True |
| Toroidal.step:11 | 2553601.3 | [472.42009, 200.47911, 740.0] | [-303.90234, -110.61141, -0.16975] | True / True |
| Toroidal.step:12 | 2553601.3 | [397.85934, 341.77748, 740.0] | [-247.74346, -207.88144, -0.16975] | True / True |
| Toroidal.step:13 | 2553601.3 | [275.31089, 441.85245, 740.0] | [-161.70306, -280.07791, -0.16975] | True / True |
| Toroidal.step:14 | 2553601.3 | [119.55588, 488.63349, 740.0] | [-56.15888, -318.49285, -0.16975] | True / True |
| Toroidal.step:15 | 2553601.3 | [119.55588, 488.63349, 740.0] | [56.15888, -318.49285, -0.16975] | True / True |
| Toroidal.step:16 | 2553601.3 | [275.31089, 441.85245, 740.0] | [161.70306, -280.07791, -0.16975] | True / True |
| Toroidal.step:17 | 2553601.3 | [397.85934, 341.77748, 740.0] | [247.74346, -207.88144, -0.16975] | True / True |
| Toroidal.step:18 | 2553601.3 | [472.42009, 200.47911, 740.0] | [303.90234, -110.61141, -0.16975] | True / True |
| Vaccume Vessel.step:1 | 9290085.1 | [1010.0, 1010.0, 600.0] | [-0.11972, -0.0, -0.15387] | True / True |

## Reproduction

See `../../README.md` for the exact command sequence and environment setup. Original reports and earlier outputs are preserved under `../previous/` when stages are rerun.
