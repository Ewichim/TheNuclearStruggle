# ZachClass: MIT 22.S906 Fusion Engineering

Code for the two class projects in MIT 22.S906 Fusion Engineering:

- **Neutronics (OpenMC):** neutron transport through a 3D CAD tokamak model
  with a 10 keV D–T plasma source. Part 1 finds the neutron flux and spectrum
  in the first wall. Part 2 finds helium production in the vacuum vessel,
  first-wall damage, TF magnet heating, and the tritium breeding ratio. Part 2
  is also repeated on a simpler extruded-slab model for comparison.
- **POPCON:** plasma operating contour (POPCON) plots, made with a local
  interactive web app and compared with CFS POPCON for the FIRE design.

The assignment handouts are `NeutronicsProject (2).pdf` and `POPCONProject.pdf`.

## Folders

| Folder | Contents |
| --- | --- |
| `OPENMC/step_files/` | CAD (STEP) files for each tokamak part: plasma, first wall, blanket, vacuum vessel, and TF, CS and PF coils. |
| `OPENMC/tokamak_dagmc/` | Turns the STEP files into the DAGMC mesh OpenMC uses: `inspect_step` → `repair_step` → `convert_to_dagmc` → `validate_dagmc` → `plot_geometry`. `config.yaml`, `workflow.py` and `materials.py` are shared with the studies below. `outputs/` holds the checked mesh, reports and plots. |
| `OPENMC/first_wall_flux/` | Part 1c: neutron flux and energy spectrum in the tungsten first wall. |
| `OPENMC/part_2/` | Part 2 on the 3D model (`part_2.py`) and on the slab model (`part_2_slab.py`). `compare_part_2.py` plots the two side by side. `tf_spectrum.py` tallies the neutron spectrum entering the TF magnet. |
| `OPENMC/part_2_slab_comparison/` | Builds the extruded-slab model from the y = 0 slice of the DAGMC geometry, and compares its first-wall flux with the full 3D model. |
| `OPENMC/data/` | Nuclear data. Not in git; see below. |
| `interactive_popcon/` | Local Flask website for interactive POPCON plots, with a comparison page against CFS POPCON for FIRE. Start it with `python app.py` in that folder. |
| `Figuring_out_Popcon/` | Ungraded notebooks used to learn CFSPOPCON and OpenPOPCON. |

Each OpenMC study saves its runs in its own `outputs/<run>/` folder, which is
not in git.

## Setup

```bash
conda env create -f environment.yml
conda activate ZClass
```

Rebuilding the DAGMC geometry also needs CAD tools (CadQuery, Gmsh,
cad_to_dagmc). These go in a separate environment so that `ZClass` stays
unchanged. The checked geometry is already in
`OPENMC/tokamak_dagmc/outputs/`, so you only need this to rebuild it:

```bash
cd OPENMC/tokamak_dagmc
conda create --prefix .conda-env --clone ZClass -y
conda activate ./.conda-env
python -m pip install -r requirements-cad.txt
```

## Nuclear data (needed for the OpenMC scripts)

The OpenMC scripts use the ENDF/B-VIII.1 HDF5 library from the
[OpenMC data page](https://openmc.org/data/). It contains neutron data at
250, 293.6, 600, 900, 1200 and 2500 K, plus photon and thermal-scattering
data. The download is 9.7 GB, and it unpacks to 43 GB, which is too large
for GitHub, so `OPENMC/data/` is in `.gitignore`. Download it once, into
this repository:

```bash
cd ZachClass                     # the top folder of this repository
mkdir -p OPENMC/data
curl -L -o OPENMC/data/endfb-viii.1-hdf5.tar.xz \
    https://anl.box.com/shared/static/6qr7jezzihkj9p9esl5jn19qgpujyjyz.xz
tar -xJf OPENMC/data/endfb-viii.1-hdf5.tar.xz -C OPENMC/data
ls OPENMC/data/endfb-viii.1-hdf5/cross_sections.xml    # check
```

Optional: the archive used for this project had the SHA-256 checksum below.
Run the check before deleting the archive. After extracting, you can delete
the archive to free 9.7 GB.

```bash
sha256sum OPENMC/data/endfb-viii.1-hdf5.tar.xz
# b7ad59cb4a3d76d8a291326093a98507f8d24b6e6af629116d3f7dc85f83c4cb
rm OPENMC/data/endfb-viii.1-hdf5.tar.xz
```

`OPENMC/tokamak_dagmc/config.yaml` gives the library's location relative to
that folder (`cross_sections: ../data/endfb-viii.1-hdf5/cross_sections.xml`).
`nuclear_data_path()` in `workflow.py` turns that into an absolute path, and
each study passes it to OpenMC. The `OPENMC_CROSS_SECTIONS` environment
variable is not used. To use a library stored somewhere else, change
`cross_sections` in `config.yaml`.
