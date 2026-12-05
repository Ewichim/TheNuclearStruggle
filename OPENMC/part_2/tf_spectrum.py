"""Tally and plot the neutron spectrum entering the TF material."""

import csv

import h5py
import matplotlib.pyplot as plt
import numpy as np
import openmc


def dagmc_tf_surface_ids(h5m_path, tf_cell_ids):
    """Find mesh interfaces that have a TF volume on one side."""
    with h5py.File(h5m_path, "r") as mesh:
        tags = mesh["tstt/tags"]
        ids = dict(zip(tags["GLOBAL_ID/id_list"][:], tags["GLOBAL_ID/values"][:]))
        dimensions = dict(zip(tags["GEOM_DIMENSION/id_list"][:], tags["GEOM_DIMENSION/values"][:]))
        tf_handles = {handle for handle, dim in dimensions.items() if dim == 3 and ids[handle] in tf_cell_ids}
        return [int(ids[face]) for face, neighbors in zip(tags["GEOM_SENSE_2/id_list"][:],
                                                         tags["GEOM_SENSE_2/values"][:])
                if sum(handle in tf_handles for handle in neighbors) == 1]


def slab_tf_surface_ids(geometry):
    # The TF frame has x and z faces. Include the coincident copies of the
    # planes in its neighboring cells, which a neutron can cross on entry.
    return [surface.id for surface in geometry.get_all_surfaces().values()
            if isinstance(surface, (openmc.XPlane, openmc.ZPlane)) and surface.boundary_type == "transmission"]


def tf_entry_tally(tf_material, outside_cell_ids, surface_ids):
    """Count crossings from outside cells into the TF material."""
    energy_edges_eV = np.unique(np.r_[0.0, np.geomspace(1e-3, 2e7, 100), 0.625, 1e3, 1e5, 1e6, 1e7])
    tally = openmc.Tally(name="tf_neutron_entry_spectrum")
    tally.filters = [openmc.MaterialFilter([tf_material]), openmc.CellFromFilter(outside_cell_ids),
                     openmc.SurfaceFilter(surface_ids), openmc.ParticleFilter(["neutron"]),
                     openmc.EnergyFilter(energy_edges_eV)]
    tally.scores = ["current"]
    return tally


def read_tf_spectrum(statepoint):
    """Return energy edges and entries per source neutron, summed over the outside cells."""
    tally = statepoint.get_tally(name="tf_neutron_entry_spectrum")
    edges = tally.find_filter(openmc.EnergyFilter).values
    # Each entry through a face has the same sign. Take the magnitude of
    # the signed current through each face before adding them together.
    entries = np.abs(tally.mean.reshape(-1, len(edges) - 1)).sum(axis=0)
    return edges, entries


def write_tf_spectra(path, spectra):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["case", "energy_low_eV", "energy_high_eV", "entries_per_source_neutron"])
        for label, (edges, entries) in spectra.items():
            for low, high, value in zip(edges[:-1], edges[1:], entries):
                writer.writerow([label, low, high, value])


def plot_tf_spectra(spectra, subtitle):
    figure, axis = plt.subplots(figsize=(8, 4.6), layout="constrained")
    for label, (edges, entries) in spectra.items():
        # Keep the underflow bin in the CSV. A bin starting at zero has no log width.
        per_decade = entries[1:] / np.diff(np.log10(edges[1:]))
        axis.stairs(np.where(per_decade > 0, per_decade, np.nan), edges[1:], label=label)
    axis.axvspan(1e3, 1e5, color="0.4", alpha=0.10, label="1–100 keV capture band")
    axis.set(xscale="log", yscale="log", xlabel="Neutron energy at TF entry [eV]",
             ylabel="TF entries per source neutron per energy decade",
             title=f"Neutron spectrum entering the TF coils\n{subtitle}")
    axis.grid(which="major", alpha=0.25)
    axis.legend(fontsize=8)
    return figure
