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
| `Figuring_out_Popcon/` | Untracked notebook for learning POPCON tools|

Each OpenMC study saves its runs in its own `outputs/<run>/` folder, which is not in git.

## Setup and running

### 1. Install Conda

Skip this if `conda --version` already works. Otherwise install Miniforge
(a small Conda that uses conda-forge by default). On Linux or WSL:

```bash
curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash Miniforge3-$(uname)-$(uname -m).sh
```

Accept the defaults, then close and reopen the terminal.

### 2. Create the `ZClass` environment

From the top folder of this repository:

```bash
conda env create -f environment.yml
conda activate ZClass
```

This installs OpenMC 0.16 (with DAGMC), CFSPOPCON, OpenPOPCON, Jupyter,
Jupytext, and Flask/Plotly for the POPCON website. It takes several minutes.
Run `conda activate ZClass` in every new terminal before using the project.

To check it:

```bash
python -c "import openmc, cfspopcon, flask, plotly; print(openmc.__version__)"
```

If `environment.yml` changes later, update the environment with
`conda env update -f environment.yml --prune`.

### 3. Run the interactive POPCON website

```bash
conda activate ZClass
cd interactive_popcon
python app.py
```

Then open <http://127.0.0.1:5000> in a browser. Stop the server with
`Ctrl+C` in the terminal.

- `/` is the POPCON explorer. Pick a machine preset or enter your own
  parameters and press **Calculate POPCON**.
- `/fire-comparison` (the **Compare FIRE physics** link) compares the
  explorer with a saved CFS POPCON run for FIRE.

The site runs only on your own computer and needs no internet connection.
The saved CFS results are already in `interactive_popcon/cfs_comparison/results/`.
To regenerate them, run `python generate_results.py` (FIRE) or
`python generate_custom_tokamak.py` (Custom Tokamak) from
`interactive_popcon/cfs_comparison/`.

### 4. Download the nuclear data (OpenMC scripts only)

The POPCON website does not need this step.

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

### 5. Optional: CAD environment for rebuilding the geometry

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
