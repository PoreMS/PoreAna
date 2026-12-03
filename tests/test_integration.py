"""Tests that run against the trajectories sampled by the session fixture."""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import porems as pms

import poreana as pa


##########
# Sample #
##########
def test_sample(sample_output):
    mol = pms.Molecule("benzene", "BEN", inp="data/benzene.gro")
    mol2 = pms.Molecule("benzene", "BEN", inp="data/benzene.gro")
    mol2.add("H", [0, 0, 0])
    mol3 = pms.Molecule("water", "SOL", inp="data/spc216.gro")

    # Inconsistent atom and mass counts, and a wrong shift dimension
    pa.Sample("data/pore_system_cylinder_new.yml", "data/traj_cylinder.xtc", mol2)
    pa.Sample(
        "data/pore_system_cylinder_new.yml",
        "data/traj_cylinder.xtc",
        mol,
        atoms=["C1"],
        masses=[1, 1],
    )
    pa.Sample(
        "data/pore_system_cylinder_new.yml", "data/traj_cylinder.xtc", mol
    ).sample(shift=[1])

    sample = pa.Sample(
        "data/pore_system_cylinder_new.yml", "data/traj_cylinder.xtc", mol, atoms=["C1"]
    )
    sample.init_diffusion_bin("output/diff_np_s.obj", len_obs=3e-12)

    sample = pa.Sample([0, 0, 1], "data/traj_cylinder.xtc", mol, atoms=["C1"])
    sample.init_diffusion_bin("output/diff_box_test.obj", len_obs=3e-12)

    # Bin and MC diffusion exclude each other, in both orders
    sample = pa.Sample(
        "data/pore_system_cylinder_new.yml", "data/traj_cylinder.xtc", mol
    )
    sample.init_diffusion_bin("output/test.obj")
    sample.init_diffusion_mc("output/test.obj", len_step=[1, 2, 5, 10])
    assert not sample._is_diffusion_mc

    sample = pa.Sample(
        "data/pore_system_cylinder_new.yml", "data/traj_cylinder.xtc", mol
    )
    sample.init_diffusion_mc("output/test.obj", len_step=[1, 2, 5, 10])
    sample.init_diffusion_bin("output/test.obj")
    assert not sample._is_diffusion_bin

    # Wrong direction
    sample = pa.Sample(
        "data/pore_system_cylinder_new.yml", "data/traj_cylinder.xtc", mol
    )
    sample.init_diffusion_mc("output/test.obj", len_step=[1, 2, 5, 10], direction=4)
    assert not sample._is_diffusion_mc

    # Angle cannot be parallelized
    sample = pa.Sample(
        "data/pore_system_cylinder_new.yml", "data/traj_cylinder.xtc", mol
    )
    sample.init_angle("output/angle_cyl.obj", [0, 3])
    sample.sample(is_parallel=True, is_pbc=False)

    # Shape without a predefined normal
    sample = pa.Sample("data/pore_system_slit_new.yml", "data/traj_slit.xtc", mol3)
    sample.init_angle("output/angle_cyl.obj", [0, 3])


def test_sample_partial_atom_selection(sample_output):
    """A subset of a molecule's atoms must be sampleable.

    _sample_helper reshapes the whole frame to (num_res, len(self._atoms), 3),
    but a frame holds every atom of every residue, so any partial selection
    gives a reshape of the wrong size.
    """
    mol = pms.Molecule("benzene", "BEN", inp="data/benzene.gro")
    sample = pa.Sample(
        "data/pore_system_cylinder_new.yml",
        "data/traj_cylinder.xtc",
        mol,
        atoms=["C1"],
        masses=[1],
    )
    sample.init_density("output/dens_partial.obj")
    sample.sample(is_parallel=False)
    assert os.path.isfile("output/dens_partial.obj")


def test_sample_numpy_positions_only(sample_output):
    """Sampling positions alone must not touch the velocities.

    _sample_helper read frame.velocities for every numpy run regardless of
    the velocities flag, so a positions-only run against an xtc raised
    ChemfilesError: velocity data is not defined in this frame.
    """
    mol = pms.Molecule("benzene", "BEN", inp="data/benzene.gro")
    sample = pa.Sample(
        "data/pore_system_cylinder_new.yml", "data/traj_cylinder.xtc", mol
    )
    sample.init_numpy_file("output/numpy_pos.npz", positions=True, velocities=False)
    sample.sample(is_parallel=False, is_pbc=False)

    data = np.load("output/numpy_pos.npz")
    assert list(data.keys()) == ["positions"]
    assert data["positions"].shape == (sample._num_frame, sample.num_res, 3)


###########
# Density #
###########
def test_density(sample_output):
    dens_s = pa.density.bins("output/dens_cyl_s.obj", target_dens=16)
    dens_p = pa.density.bins("output/dens_cyl_p.obj", target_dens=16)
    dens_no_remove = pa.density.bins("output/dens_cyl_no_remove.obj")
    dens_slit = pa.density.bins("output/dens_slit.obj", target_dens=997)
    dens_box = pa.density.bins("output/dens_box.obj")
    pa.density.bins("output/dens_cyl_s_const_a.obj")

    plt.figure()
    pa.density.bins_plot(dens_s, target_dens=0.146, pore_id="shape_00")
    pa.density.bins_plot(dens_s, target_dens=0.146, pore_id="shape_00", is_mean=True)
    plt.savefig("output/density.pdf", format="pdf", dpi=100)
    plt.figure()
    pa.density.bins_plot(dens_no_remove, pore_id="shape_00")
    plt.savefig("output/density_no_remove.pdf", format="pdf", dpi=100)
    plt.figure()
    pa.density.bins_plot(dens_slit, is_mean=True, pore_id="shape_00")
    plt.savefig("output/density_slit.pdf", format="pdf", dpi=100)
    plt.figure()
    pa.density.bins_plot(dens_s, intent="in", pore_id="shape_00")
    pa.density.bins_plot(dens_p, intent="in", pore_id="shape_00")
    plt.savefig("output/density_in.pdf", format="pdf", dpi=100)
    plt.figure()
    pa.density.bins_plot(dens_s, intent="ex", pore_id="shape_00")
    pa.density.bins_plot(dens_p, intent="ex", pore_id="shape_00")
    plt.savefig("output/density_ex.pdf", format="pdf", dpi=100)
    plt.figure()
    pa.density.bins_plot(dens_box, intent="ex", pore_id="shape_00")
    plt.savefig("output/density_box.pdf", format="pdf", dpi=100)
    assert pa.density.bins_plot(dens_s, intent="DOTA") is None
    plt.close("all")

    assert round(dens_s["dens"]["shape_00"]["in"], 3) == 13.01
    assert round(dens_s["dens"]["ex"], 3) == 15.707
    assert round(dens_p["dens"]["shape_00"]["in"], 3) == 13.01
    assert round(dens_p["dens"]["ex"], 3) == 15.707

    # Serial and parallel sampling must agree
    assert dens_s["num_dens"]["shape_00"]["in"] == dens_p["num_dens"]["shape_00"]["in"]


def test_density_legacy_sample_without_direction(sample_output):
    """A sample written before inp["direction"] existed must still load.

    bins() falls back to box[0]*box[1] for the bin surface. Every bundled
    fixture carries a direction, so the fallback is otherwise never reached.
    """
    legacy = pa.utils.load("output/dens_box.obj")
    del legacy["inp"]["direction"]
    pa.utils.save(legacy, "output/dens_box_legacy.obj")

    modern = pa.density.bins("output/dens_box.obj", is_print=False)
    old = pa.density.bins("output/dens_box_legacy.obj", is_print=False)

    # The box is discretized along z, so the fallback surface is the same one
    assert old["mean"]["ex"] == modern["mean"]["ex"]


def test_density_mean(sample_output):
    dens_s = pa.density.bins("output/dens_cyl_s.obj", is_print=False)
    mean = pa.density.mean(dens_s)
    assert set(mean) == {"num_dens", "dens"}
    assert round(mean["num_dens"]["shape_00"], 6) == 0.127489
    assert round(mean["dens"]["shape_00"], 3) == 16.537


##############
# Adsorption #
##############
def test_adsorption(sample_output):
    ads_s = pa.adsorption.calculate("output/dens_cyl_s.obj")
    ads_p = pa.adsorption.calculate("output/dens_cyl_p.obj")

    assert round(ads_s["conc"]["shape_00"]["mumol_m2"], 4) == 0.1514
    assert round(ads_s["conc"]["mmol_l"], 2) == 212.97
    assert round(ads_s["num"]["shape_00"]["in"], 4) == 10.5912
    assert round(ads_s["num"]["ex"], 4) == 28.6817
    assert round(ads_p["num"]["shape_00"]["in"], 4) == 10.5912


def test_adsorption_does_not_mutate_the_loaded_sample(sample_output, monkeypatch):
    """Repeated calculations over one loaded sample must agree.

    calculate subtracted the two reservoirs from pore["box"]["dimensions"]
    in place. It reloads the file on every call, so the damage was invisible
    from the outside, but any caller or loader that hands it the same
    dictionary twice saw the box shrink on each call.
    """
    sample = pa.utils.load("output/dens_cyl_s.obj")
    box_before = list(sample["pore"]["box"]["dimensions"])
    monkeypatch.setattr(pa.adsorption.utils, "load", lambda *args, **kwargs: sample)

    first = pa.adsorption.calculate("output/dens_cyl_s.obj")
    second = pa.adsorption.calculate("output/dens_cyl_s.obj")

    assert list(sample["pore"]["box"]["dimensions"]) == box_before
    assert (
        first["conc"]["shape_00"]["mumol_m2"] == second["conc"]["shape_00"]["mumol_m2"]
    )
    assert round(first["conc"]["shape_00"]["mumol_m2"], 4) == 0.1514


############
# Gyration #
############
def test_gyration(sample_output):
    plt.figure()
    mean_s = pa.gyration.bins_plot(
        "output/gyr_cyl_s.obj", "output/dens_cyl_s.obj", is_mean=True
    )
    plt.savefig("output/gyration_s.pdf", format="pdf", dpi=100)
    plt.figure()
    mean_p = pa.gyration.bins_plot("output/gyr_cyl_p.obj", "output/dens_cyl_p.obj")
    plt.savefig("output/gyration_p.pdf", format="pdf", dpi=100)
    plt.figure()
    pa.gyration.bins_plot("output/gyr_cyl_s.obj", "output/dens_cyl_s.obj", intent="in")
    pa.gyration.bins_plot("output/gyr_cyl_p.obj", "output/dens_cyl_p.obj", intent="in")
    plt.savefig("output/gyration_in.pdf", format="pdf", dpi=100)
    plt.figure()
    pa.gyration.bins_plot("output/gyr_cyl_s.obj", "output/dens_cyl_s.obj", intent="ex")
    pa.gyration.bins_plot("output/gyr_box.obj", "output/dens_box.obj", intent="ex")
    plt.savefig("output/gyration_ex.pdf", format="pdf", dpi=100)
    plt.figure()
    pa.gyration.bins_plot(
        "output/gyr_cyl_s.obj", "output/dens_cyl_s.obj", intent="in", is_norm=True
    )
    pa.gyration.bins_plot(
        "output/gyr_cyl_s.obj", "output/dens_cyl_s.obj", intent="ex", is_norm=True
    )
    plt.savefig("output/gyration_norm.pdf", format="pdf", dpi=100)
    assert (
        pa.gyration.bins_plot(
            "output/gyr_cyl_s.obj", "output/dens_cyl_s.obj", intent="DOTA"
        )
        is None
    )
    plt.close("all")

    assert round(mean_s["in"], 2) == 0.13
    assert round(mean_s["ex"], 2) == 0.15
    assert round(mean_p["in"], 2) == 0.13
    assert round(mean_p["ex"], 2) == 0.15


#########
# Angle #
#########
def test_angle(sample_output):
    plt.figure()
    mean_a = pa.angle.bins_plot(
        "output/angle_cyl.obj", "output/dens_cyl_s.obj", is_mean=True
    )
    plt.savefig("output/angle.pdf", format="pdf", dpi=100)
    plt.figure()
    pa.angle.bins_plot(
        "output/angle_cyl.obj", "output/dens_cyl_s.obj", intent="in", is_norm=True
    )
    pa.angle.bins_plot(
        "output/angle_cyl.obj", "output/dens_cyl_s.obj", intent="ex", is_norm=True
    )
    plt.savefig("output/angle_norm.pdf", format="pdf", dpi=100)
    assert (
        pa.angle.bins_plot(
            "output/angle_cyl.obj", "output/dens_cyl_s.obj", intent="DOTA"
        )
        is None
    )
    plt.close("all")

    assert "in" in mean_a
    assert "ex" in mean_a


def test_angle_gyration_box_system(sample_output):
    """angle and gyration must plot a box system, which has no interior.

    width["in"] is an empty list for a box system, and both functions index
    it; angle also reads data[pore_id]["in"] before checking for a pore.
    """
    plt.figure()
    mean_g = pa.gyration.bins_plot("output/gyr_box.obj", "output/dens_box.obj")
    mean_a = pa.angle.bins_plot("output/angle_box.obj", "output/dens_box.obj")
    plt.close("all")

    assert set(mean_g) == {"ex"}
    assert set(mean_a) == {"ex"}

    plt.figure()
    pa.gyration.bins_plot("output/gyr_box.obj", "output/dens_box.obj", is_norm=True)
    pa.angle.bins_plot("output/angle_box.obj", "output/dens_box.obj", is_norm=True)
    plt.close("all")


########
# VACF #
########
VACF_BOX_Z = 9.9651  # box length along z, as written in traj_oxy.trr
VACF_NUM_RES = 40  # O2 molecules in the trajectory
VACF_EMPTY_BINS = 4  # lower 2 nm of the box holds no oxygen
VACF_WINDOW = (2e-12, 4e-12)  # the running integral is flat over this window

# The z resolved diffusion profile in 10^-9 m^2/s, per bin and in x, y and z.
# Sampling the same trajectory is deterministic, so these are exact down to the
# two decimals they are rounded to; the pore run that masks nothing away has to
# reproduce them bin for bin.
VACF_BOX_DIFF = np.array(
    [
        [0.00, 0.00, 0.00],
        [0.00, 0.00, 0.00],
        [0.00, 0.00, 0.00],
        [0.00, 0.00, 0.00],
        [5.05, 7.33, 2.24],
        [2.75, 5.47, 3.83],
        [3.73, 3.79, 3.72],
        [3.51, 5.65, 4.26],
        [2.78, 3.92, 3.67],
        [3.71, 3.55, 3.55],
        [4.22, 2.61, 4.67],
        [4.96, 3.40, 4.22],
        [4.18, 4.10, 4.70],
        [2.83, 2.70, 4.61],
        [4.36, 4.43, 4.46],
        [7.14, 5.91, 3.75],
        [1.35, 2.71, 3.90],
        [4.80, 2.72, 2.54],
        [4.09, 2.36, 4.34],
        [3.53, 3.63, 0.42],
    ]
)


def test_sample_vacf_box(sample_output):
    """Sampling a box system from a trr, with the box taken from the frame."""
    sample = pa.utils.load("output/vacf_oxy.obj")

    assert sample["type"] == "diff_vacf"
    assert "pore" not in sample
    assert round(float(sample["box"]["length"][2]), 4) == VACF_BOX_Z
    assert sample["inp"]["num_res"] == VACF_NUM_RES
    assert sample["inp"]["direction"] == 2

    # bins x correlation steps x residues x directions
    corr_steps = sample["inp"]["corr_steps"]
    assert sample["data"]["vacf_data"].shape == (20, corr_steps, 1, 3)
    assert sample["data"]["density"].shape == (20, 1)

    # A frame is 20 fs, so a 4 ps correlation window is 200 steps
    assert (
        round(sample["inp"]["len_frame"] * sample["inp"]["sample_step"] * 1e15, 6)
        == 20.0
    )
    assert corr_steps == 200


def test_density_from_vacf(sample_output):
    """The per bin occupancy must account for every molecule."""
    dens = pa.density.density_from_vacf("output/vacf_oxy.obj")

    assert dens.shape == (20,)
    # density_from_vacf counts residues per bin, so the bins hold every molecule
    assert round(float(dens.sum()), 6) == VACF_NUM_RES
    # The oxygen free region of the box
    assert list(dens[:VACF_EMPTY_BINS]) == [0] * VACF_EMPTY_BINS
    assert all(dens[VACF_EMPTY_BINS:] > 0)


def test_diffusion_vacf_profile(sample_output):
    """The z resolved diffusion profile of a two phase box.

    Pins the profile per bin and the density weighted mean as regression
    anchors. The per bin values are noisy at 40 molecules, so they say little
    about the physics, but they are reproducible to the decimals pinned.
    """
    plt.figure()
    diff, mean = pa.diffusion.diffusion_per_bin(
        "output/vacf_oxy.obj", mean_over_time=VACF_WINDOW, plot_axis=plt.gca()
    )
    plt.savefig("output/vacf_diffusion_z.pdf", format="pdf", dpi=100)
    plt.close("all")

    assert diff.shape == (20, 3)
    assert np.all(np.isfinite(diff))

    # The empty bins integrate to zero rather than poisoning the profile
    assert not np.any(diff[:VACF_EMPTY_BINS])

    # Every occupied bin has a positive, liquid like diffusion coefficient
    occupied = diff[VACF_EMPTY_BINS:, 2]
    assert np.all(occupied > 0)
    assert np.all(occupied < 20)

    # Diffusion in a box is isotropic, so the three directions must agree
    assert max(mean) / min(mean) < 1.2

    assert np.array_equal(np.round(diff, 2), VACF_BOX_DIFF)
    assert [round(float(x), 2) for x in mean] == [3.82, 4.19, 3.95]


def test_diffusion_vacf_parallel(sample_output):
    """Splitting the trajectory over workers must not change the VACF."""
    data_s = pa.utils.load("output/vacf_oxy.obj")["data"]
    data_p = pa.utils.load("output/vacf_oxy_p.obj")["data"]

    assert np.array_equal(data_s["density"], data_p["density"])
    assert np.allclose(data_s["vacf_data"], data_p["vacf_data"])

    _, mean_s = pa.diffusion.diffusion_per_bin(
        "output/vacf_oxy.obj", mean_over_time=VACF_WINDOW
    )
    _, mean_p = pa.diffusion.diffusion_per_bin(
        "output/vacf_oxy_p.obj", mean_over_time=VACF_WINDOW
    )
    assert np.allclose(mean_s, mean_p)


def test_diffusion_vacf_per_residue(sample_output):
    """Per residue sampling must sum back to the aggregate.

    sample_each_residue=True accumulates into vacf_data[bin, :, residue, :],
    which needs the index applied after the slice because advanced indexing
    would otherwise transpose the correlation and residue axes.
    """
    agg = pa.utils.load("output/vacf_oxy.obj")["data"]
    per = pa.utils.load("output/vacf_oxy_res.obj")["data"]

    corr_steps = pa.utils.load("output/vacf_oxy.obj")["inp"]["corr_steps"]
    assert per["vacf_data"].shape == (20, corr_steps, VACF_NUM_RES, 3)
    assert per["density"].shape == (20, VACF_NUM_RES)

    assert np.array_equal(per["density"].sum(axis=1), agg["density"][:, 0])
    assert np.allclose(per["vacf_data"].sum(axis=2), agg["vacf_data"][:, :, 0, :])


def test_plot_correlation_per_bin(sample_output):
    """The per bin correlation plot must accept a box system."""
    plt.figure()
    pa.diffusion.plot_correlation_per_bin(
        "output/vacf_oxy.obj",
        plot_axis=plt.gca(),
        direction="z",
        bin_selection=[6, 10, 14],
    )
    plt.savefig("output/vacf_correlation.pdf", format="pdf", dpi=100)
    plt.close("all")

    # A direction that does not exist is reported, not raised
    assert (
        pa.diffusion.plot_correlation_per_bin("output/vacf_oxy.obj", direction="q")
        is None
    )
    assert (
        pa.diffusion.plot_correlation_per_bin("output/vacf_oxy.obj", bin_selection=3)
        is None
    )
    plt.close("all")


##################
# VACF in a pore #
##################
# Two synthetic geometries over the box of traj_oxy.trr. pore_oxy_enclosing.yml
# is a cylinder that encloses the whole box, sampled with entry=0, so nothing is
# masked away and the z resolved run is comparable to the box run. pore_oxy.yml
# is a 3 nm cylinder with a reservoir on either side, so it has a wall and an
# entry region and keeps only the molecules inside the pore.
VACF_PORE_RADIUS = 1.5  # diam/2 of the pore, the last radial bin edge
VACF_PORE_BINS = 8  # radial bins of the pore run
VACF_PORE_POINTS = 4035  # molecules summed over all time origins, inside the pore
VACF_BOX_POINTS = 19240  # the same count for the box run, where nothing is dropped
VACF_ORIGINS = 481  # time origins of every run over this trajectory

# The radial diffusion profile of the pore run in 10^-9 m^2/s, per bin and in
# radial, tangential and axial direction. The innermost shells hold next to no
# molecules, which is what their outliers are
VACF_PORE_DIFF = np.array(
    [
        [-7.42, -0.43, 4.54],
        [2.64, 10.80, 3.55],
        [0.62, 1.39, 5.17],
        [2.67, 1.78, 3.34],
        [3.31, 6.04, 3.57],
        [5.06, 3.66, 5.25],
        [4.65, 5.30, 2.70],
        [4.95, 3.28, 3.99],
    ]
)


def test_sample_vacf_pore(sample_output):
    """Sampling the same trr as a pore system, binned in z and radially."""
    z = pa.utils.load("output/vacf_pore_z.obj")
    r = pa.utils.load("output/vacf_pore_r.obj")

    for sample, bin_num in [(z, 20), (r, VACF_PORE_BINS)]:
        assert sample["type"] == "diff_vacf"
        assert "pore" in sample
        assert "box" not in sample
        # Pore data is keyed by shape, one entry per pore of the system
        assert list(sample["data"].keys()) == ["shape_00"]
        corr_steps = sample["inp"]["corr_steps"]
        assert sample["data"]["shape_00"]["vacf_data"].shape == (
            bin_num,
            corr_steps,
            1,
            3,
        )
        assert sample["data"]["shape_00"]["density"].shape == (bin_num, 1)

    # A cartesian direction keeps the flat bin list of the box
    assert z["inp"]["direction"] == 2
    assert isinstance(z["inp"]["bins"], list)
    assert round(z["inp"]["bins"][-1], 4) == VACF_BOX_Z

    # "radial" is resolved to the pore shape and bins per pore, from the pore
    # axis out to the pore wall
    assert r["inp"]["direction"] == "radial_cylindrical"
    assert list(r["inp"]["bins"].keys()) == ["shape_00"]
    assert len(r["inp"]["bins"]["shape_00"]) == VACF_PORE_BINS + 1
    assert round(float(r["inp"]["bins"]["shape_00"][-1]), 4) == VACF_PORE_RADIUS


def test_sample_vacf_pore_z_matches_box(sample_output):
    """A pore that masks nothing away must sample exactly like the box.

    Same trajectory, same z bins, same molecules - the only difference is the
    pore bookkeeping, which must not touch the sampled values.
    """
    box = pa.utils.load("output/vacf_oxy.obj")["data"]
    pore = pa.utils.load("output/vacf_pore_z.obj")["data"]["shape_00"]

    assert np.array_equal(box["density"], pore["density"])
    assert np.array_equal(box["vacf_data"], pore["vacf_data"])


def test_sample_vacf_pore_drops_wall_and_reservoir(sample_output):
    """The pore wall and the entry region must keep molecules out of the VACF.

    Both runs see the same 40 molecules; the 3 nm cylinder only counts the ones
    that are inside it and away from the entry, which is a small fraction.
    """
    pore = pa.utils.load("output/vacf_pore_r.obj")["data"]["shape_00"]
    box = pa.utils.load("output/vacf_oxy.obj")["data"]

    assert int(box["density"].sum()) == VACF_BOX_POINTS
    assert int(pore["density"].sum()) == VACF_PORE_POINTS

    # The innermost bin is a thin cylinder around the axis and nearly empty,
    # the outer bins carry the bulk of the statistics
    assert pore["density"][0, 0] < pore["density"][-1, 0]


def test_density_from_vacf_pore(sample_output):
    """The radial occupancy profile of the pore run."""
    dens = pa.density.density_from_vacf("output/vacf_pore_r.obj", pore_id="shape_00")

    assert dens.shape == (VACF_PORE_BINS,)
    assert np.all(dens > 0)
    assert dens[0] == min(dens)

    # Converting to a concentration divides by the volume of the bin shell
    dens_vol = pa.density.density_from_vacf(
        "output/vacf_pore_r.obj", convert="molecules/nm^3", pore_id="shape_00"
    )
    sample = pa.utils.load("output/vacf_pore_r.obj")
    bins = sample["inp"]["bins"]["shape_00"]
    shell = np.pi * (bins[1] ** 2 - bins[0] ** 2) * sample["pore"]["shape_00"]["length"]
    assert np.isclose(dens_vol[0], dens[0] / shell)


def test_diffusion_vacf_pore_radial_profile(sample_output):
    """The radial, tangential and axial diffusion profile of the pore run.

    The geometry is synthetic, the trajectory is a plain box, so the axial
    coefficient still has to be the bulk one of the box run. The radial and
    tangential coefficients are a rotation of x and y per molecule; the profile
    and its density weighted mean are pinned as regression anchors.
    """
    plt.figure()
    diff, mean = pa.diffusion.diffusion_per_bin(
        "output/vacf_pore_r.obj",
        mean_over_time=VACF_WINDOW,
        pore_id="shape_00",
        plot_axis=plt.gca(),
        plot_selection="rta",
    )
    plt.savefig("output/vacf_pore_diffusion_radial.pdf", format="pdf", dpi=100)
    plt.close("all")

    assert diff.shape == (VACF_PORE_BINS, 3)
    assert np.all(np.isfinite(diff))

    _, mean_box = pa.diffusion.diffusion_per_bin(
        "output/vacf_oxy.obj", mean_over_time=VACF_WINDOW
    )
    assert abs(mean[2] - mean_box[2]) / mean_box[2] < 0.05

    assert np.array_equal(np.round(diff, 2), VACF_PORE_DIFF)
    assert [round(float(x), 2) for x in mean] == [3.42, 3.71, 3.92]

    # The two innermost bins are thin shells around the pore axis and hold on
    # average a quarter of a molecule or less, which is what
    # remove_low_density_bins is for: they drop out as NaN
    diff_cut, _ = pa.diffusion.diffusion_per_bin(
        "output/vacf_pore_r.obj",
        mean_over_time=VACF_WINDOW,
        pore_id="shape_00",
        remove_low_density_bins=0.5,
    )
    assert list(np.where(np.isnan(diff_cut[:, 0]))[0]) == [0, 1]

    # Every bin that is left has a positive, liquid like coefficient
    occupied = diff_cut[~np.isnan(diff_cut[:, 0])]
    assert np.all(occupied > 0)
    assert np.all(occupied < 20)


def test_plot_correlation_per_bin_pore(sample_output):
    """The per bin correlation plot must accept a pore system."""
    plt.figure()
    pa.diffusion.plot_correlation_per_bin(
        "output/vacf_pore_r.obj",
        plot_axis=plt.gca(),
        direction="a",
        bin_selection=[3, 5, 7],
        remove_low_density_bins=0.5,
        pore_id="shape_00",
    )
    plt.savefig("output/vacf_pore_correlation.pdf", format="pdf", dpi=100)
    plt.close("all")


def test_density_from_vacf_pore_occupancy(sample_output):
    """A pore that drops molecules cannot hold all of them on average.

    The occupancy is the sampled count over the number of time origins, which
    the sampling counts, so a molecule dropped at the wall or in the entry
    region lowers it instead of being normalised away.
    """
    pore = pa.utils.load("output/vacf_pore_r.obj")["data"]["shape_00"]
    dens = pa.density.density_from_vacf("output/vacf_pore_r.obj", pore_id="shape_00")

    assert pore["num_origins"] == VACF_ORIGINS
    assert np.allclose(dens, pore["density"][:, 0] / VACF_ORIGINS)
    assert round(float(dens.sum()), 2) == round(VACF_PORE_POINTS / VACF_ORIGINS, 2)
    assert dens.sum() < VACF_NUM_RES


def test_density_from_vacf_pore_cartesian(sample_output):
    """A pore sampled in a cartesian direction must be readable, too."""
    dens = pa.density.density_from_vacf("output/vacf_pore_z.obj", pore_id="shape_00")

    assert dens.shape == (20,)
    assert round(float(dens.sum()), 6) == VACF_NUM_RES


def test_diffusion_vacf_pore_cartesian_profile(sample_output):
    """The z profile of the pore run has to match the one of the box run."""
    diff, mean = pa.diffusion.diffusion_per_bin(
        "output/vacf_pore_z.obj", mean_over_time=VACF_WINDOW, pore_id="shape_00"
    )
    diff_box, mean_box = pa.diffusion.diffusion_per_bin(
        "output/vacf_oxy.obj", mean_over_time=VACF_WINDOW
    )

    assert np.array_equal(np.round(diff, 2), VACF_BOX_DIFF)
    assert [round(float(x), 2) for x in mean] == [3.82, 4.19, 3.95]

    # Not just the same values: the same floats, bin for bin
    assert np.array_equal(diff, diff_box)
    assert np.array_equal(mean, mean_box)


#################
# Bin diffusion #
#################
def test_diffusion_bin(sample_output):
    plt.figure()
    bins_s = pa.diffusion.bins("output/diff_cyl_s.obj")
    pa.diffusion.bins_plot(bins_s)
    pa.diffusion.bins_plot(pa.diffusion.bins("output/diff_cyl_s.obj", is_norm=True))
    plt.savefig("output/diffusion_bins.pdf", format="pdf", dpi=100)
    plt.close("all")

    assert set(bins_s) >= {"diff", "width", "is_norm"}
    assert "shape_00" in bins_s["diff"]
    assert len(bins_s["diff"]["shape_00"]) > 0

    plt.figure()
    mean_s = pa.diffusion.mean(
        pa.diffusion.bins("output/diff_cyl_s.obj"),
        pa.density.bins("output/dens_cyl_s.obj"),
    )
    mean_p = pa.diffusion.mean(
        pa.diffusion.bins("output/diff_cyl_p.obj"),
        pa.density.bins("output/dens_cyl_p.obj"),
    )
    plt.savefig("output/diff_mean_check.pdf", format="pdf", dpi=100)
    plt.close("all")
    assert round(mean_s["shape_00"], 2) == 1.13
    assert round(mean_p["shape_00"], 2) == 1.13


def test_diffusion_bin_parallel_outermost_bin(sample_output):
    """The parallel merge must collect every bin, including the last one.

    The bin lists are bin_num+1 long: _diffusion_bin accepts idx_ref == bin_num,
    which is the tolerance shell between the nominal radius and the 1.01*radius
    the wall mask still admits. The merge loop ran over range(bin_num), so that
    last bin kept only the first worker's contribution.

    traj_cylinder.xtc never reaches it - the benzene com stays below 0.81 of the
    radius - so the diameter is narrowed here until the shell is populated.
    """
    mol = pms.Molecule("benzene", "BEN", inp="data/benzene.gro")

    def run(is_parallel):
        sample = pa.Sample(
            "data/pore_system_cylinder_new.yml", "data/traj_cylinder.xtc", mol
        )
        sample._pore_props["shape_00"]["diam"] = 2.7403
        link = f"output/diff_shell_{is_parallel}.obj"
        sample.init_diffusion_bin(link)
        sample._num_frame = 400
        sample.sample(is_parallel=is_parallel, is_pbc=True, num_cores=4)
        return pa.utils.load(link)

    data_s = run(False)["data"]["shape_00"]
    out_p = run(True)
    data_p = out_p["data"]["shape_00"]

    bin_num = out_p["inp"]["bin_num"]
    assert len(data_s["n_tot"]) == bin_num + 1

    # The shell has to carry something, or the test cannot fail
    assert sum(data_s["n_tot"][bin_num]) > 0

    for bin in ["z", "r", "n", "z_tot", "r_tot", "n_tot"]:
        assert np.allclose(data_s[bin], data_p[bin]), bin


def test_diffusion_cui_axial(sample_output):
    plt.figure()
    pa.diffusion.cui("output/diff_cyl_s.obj", intent="axial", is_fit=True)
    plt.savefig("output/diffusion_cui.pdf", format="pdf", dpi=100)
    plt.close("all")


def test_diffusion_cui_radial(sample_output):
    """The radial fit must read the nested pore data model.

    It takes the starting radius from pore["diam"], which moved to
    pore[shape_id]["diam"], so the tutorial example in
    docs/source/diffusion_bin.md raises KeyError: 'diam'.
    """
    plt.figure()
    pa.diffusion.cui("output/diff_cyl_s.obj", is_fit=True)
    plt.close("all")


################
# MC diffusion #
################
def test_diffusion_mc_model(sample_output):
    model = pa.CosineModel("output/diff_mc_cyl_s.obj", 6, 10)
    assert np.array_equal(
        np.round(model._diff_bin, 3), np.array([-3.702] * model._bin_num)
    )
    assert np.array_equal(model._df_bin, np.array([0] * model._bin_num))

    model = pa.StepModel("output/diff_mc_cyl_s.obj", 6, 10)
    assert np.array_equal(
        np.round(model._diff_bin, 3), np.array([-3.702] * model._bin_num)
    )
    assert np.array_equal(model._df_bin, np.array([0] * model._bin_num))


def test_diffusion_mc_likelihood(sample_output):
    model = pa.CosineModel("output/diff_mc_cyl_s.obj", 6, 10)
    for len_step, expected in ((1, -149411.12), (2, -169616.56), (10, -234093.97)):
        pa.MC._len_step = len_step
        assert round(pa.MC()._log_likelihood_z(model), 2) == expected


# nmc_eq=1000 is the shortest equilibration that keeps the 0.3 tolerance
# meaningful. Over five repeats the fitted coefficient strays by at most 0.1;
# halving the steps again triples that spread.
MC_EQ = 1000
MC_PROD = 2000


def test_diffusion_mc_run_serial(sample_output):
    model = pa.CosineModel("output/diff_mc_cyl_s.obj", 6, 10)
    model._len_step = [10, 20, 40]
    pa.MC().run(
        model,
        "output/diff_test_mc.yml",
        nmc_eq=MC_EQ,
        nmc=MC_PROD,
        is_print=False,
        is_parallel=False,
    )

    plt.figure()
    diff = pa.diffusion.mc_fit("output/diff_test_mc.yml")
    plt.savefig("output/mc_fit.pdf", format="pdf", dpi=100)
    plt.figure()
    diff_pore = pa.diffusion.mc_fit("output/diff_test_mc.yml", section="pore")
    plt.savefig("output/mc_fit_pore.pdf", format="pdf", dpi=100)
    plt.close("all")

    assert abs(diff[0] - 1.6) < 0.3
    assert abs(diff_pore[0] - 1.2) < 0.3


def test_diffusion_mc_run_parallel(sample_output):
    model = pa.CosineModel("output/diff_mc_cyl_s.obj", 6, 10)
    model._len_step = [10, 20, 40]
    pa.MC().run(
        model,
        "output/diff_test_mc.obj",
        nmc_eq=MC_EQ,
        nmc=MC_PROD,
        is_print=False,
        is_parallel=True,
    )

    plt.figure()
    diff = pa.diffusion.mc_fit("output/diff_test_mc.obj")
    plt.figure()
    diff_pore = pa.diffusion.mc_fit("output/diff_test_mc.obj", section="pore")
    plt.close("all")

    assert abs(diff[0] - 1.6) < 0.3
    assert abs(diff_pore[0] - 1.2) < 0.3


def test_diffusion_mc_print_output(sample_output):
    """Cover the console output of both models and of a single lag time."""
    pa.StepModel("output/diff_mc_cyl_s.obj", 6, 10, is_print=True)
    model = pa.CosineModel("output/diff_mc_cyl_s.obj", 6, 10, is_print=True)
    model._len_step = [10]
    pa.MC().run(
        model,
        "output/diff_test_mc_spline.obj",
        nmc_eq=50,
        nmc=100,
        is_print=True,
        is_parallel=False,
    )


def test_diffusion_mc_box(sample_output):
    model = pa.CosineModel("output/diff_mc_box.obj", 6, 10)
    model._len_step = [10, 20, 30, 40, 50]
    pa.MC().run(
        model,
        "output/diff_test_mc_box.obj",
        nmc_eq=100,
        nmc=300,
        is_print=False,
        is_parallel=False,
    )
    plt.figure()
    diff = pa.diffusion.mc_fit("output/diff_test_mc_box.obj")
    plt.savefig("output/diffusion_fit_box.pdf", format="pdf", dpi=100)
    plt.close("all")
    assert abs(diff[0] - 1.3) < 0.3


def test_diffusion_mc_returns_coefficients(sample_output):
    """list_diff_coeff / list_df_coeff must hold the model coefficients.

    The output dictionary assigns list_diff_profile to both keys, so the
    per-step coefficient dictionaries that were built are thrown away.
    """
    model = pa.CosineModel("output/diff_mc_cyl_s.obj", 6, 10)
    model._len_step = [10]
    pa.MC().run(
        model,
        "output/mc_coeff.obj",
        nmc_eq=100,
        nmc=100,
        is_print=False,
        is_parallel=False,
    )

    out = pa.utils.load("output/mc_coeff.obj")["output"]
    # 6 cosine terms for the diffusion profile, 10 for the free energy
    assert len(out["list_diff_coeff"][10]) == 6
    assert len(out["list_df_coeff"][10]) == 10
    assert len(out["diff_profile"][10]) == model._bin_num


def test_diffusion_mc_parallel_fluctuations(sample_output):
    """Parallel MC must collect fluc_diff_bin / fluc_df_bin from every worker.

    The merge loop copies ten output keys from the workers but not these two,
    so the result only carries the lag times that landed on worker 0.
    """
    model = pa.CosineModel("output/diff_mc_cyl_s.obj", 6, 10)
    model._len_step = [10, 20, 40]
    pa.MC().run(
        model,
        "output/mc_parallel.obj",
        nmc_eq=200,
        nmc=400,
        is_print=False,
        is_parallel=True,
        n_proc=3,
    )

    out = pa.utils.load("output/mc_parallel.obj")["output"]
    assert set(out["fluc_diff_bin"]) == {10, 20, 40}
    assert set(out["fluc_df_bin"]) == {10, 20, 40}


#####################
# Transition matrix #
#####################
def test_parallel_sample(sample_output):
    """Splitting the trajectory over workers must not change the result."""
    data_s = pa.utils.load("output/diff_mc_cyl_s.obj")["data"]
    data_p = pa.utils.load("output/diff_mc_cyl_p.obj")["data"]

    assert set(data_s) == set(data_p)
    for step in data_s:
        assert np.array_equal(data_s[step], data_p[step]), step

    # Anchor both against a committed serial reference, so a change that moves
    # serial and parallel together is caught as well
    reference = pa.utils.load("data/check_output_sample.obj")
    pore = pa.utils.load("data/pore_system_cylinder_new.yml", file_type="yml")
    assert reference["inp"]["bins"][-1] == pore["system"]["dimensions"][2]
    for step in reference["data"]:
        assert np.array_equal(reference["data"][step], data_s[step]), step
        assert np.array_equal(reference["data"][step], data_p[step]), step


###############
# Free energy #
###############
def test_freeenergy_mc(sample_output):
    plt.figure()
    pa.freeenergy.mc_profile("output/diff_test_mc.obj", is_plot=True)
    plt.savefig("output/energy_profile.pdf", format="pdf", dpi=100)
    plt.close("all")


##########
# Tables #
##########
def test_tables(sample_output):
    assert pa.tables.mc_model("output/mc_fixture.obj", print_con=True) is not None
    assert pa.tables.mc_inputs("output/mc_fixture.obj", print_con=True) is not None


def test_tables_mc_results(sample_output):
    """mc_results must read the nested pore data model.

    It still indexes data["pore"]["box"][2] and data["pore"]["res"], but box
    became a dictionary and res moved inside it.
    """
    results = pa.tables.mc_results("output/mc_fixture.obj", print_con=True)
    assert "pore" in results.index
    assert pa.tables.mc_results("output/mc_fixture.obj", sections={"DOTA": []}) is None


################
# Text export  #
################
def test_file_to_text(sample_output):
    """All four export branches must read the nested pore data model.

    Each one still reads pore["res"], pore["diam"], pore["box"] as a list and
    pore["type"], so every branch raises KeyError: 'res'.
    """
    pa.utils.file_to_text("output/dens_cyl_s.obj", "output/dens_cyl_s.txt")
    with open("output/dens_cyl_s.txt") as f:
        content = f.read()
    assert "[System]" in content
    assert "[Density]" in content
    assert "[Adsorption]" in content

    pa.utils.file_to_text("output/dens_box.obj", "output/dens_box.txt")
    with open("output/dens_box.txt") as f:
        content_box = f.read()
    assert "[Density]" in content_box
    assert "[Adsorption]" not in content_box

    pa.utils.file_to_text(
        "output/diff_cyl_s.obj",
        "output/diff_cyl_s.txt",
        link_dens="output/dens_cyl_s.obj",
    )
    with open("output/diff_cyl_s.txt") as f:
        assert "[Diffusion]" in f.read()

    # A missing density link is reported, not raised
    pa.utils.file_to_text("output/diff_cyl_s.obj", "output/diff_missing_dens.txt")
    assert not os.path.isfile("output/diff_missing_dens.txt")

    pa.utils.file_to_text(
        "output/gyr_cyl_s.obj",
        "output/gyr_cyl_s.txt",
        link_dens="output/dens_cyl_s.obj",
    )
    with open("output/gyr_cyl_s.txt") as f:
        assert "[Gyration]" in f.read()

    pa.utils.file_to_text("output/mc_fixture.obj", "output/mc_fixture.txt")
    with open("output/mc_fixture.txt") as f:
        assert "[Profiles]" in f.read()
