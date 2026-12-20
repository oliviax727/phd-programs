#!.venv/bin/python


def pcol(s):
    return "\x1b[1;32m" + s + "\x1b[0m"


print("Running power spectra analysis pipeline ...")

# ===

import json

from matplotlib import pyplot as plt, colors
import numpy as np
import sys
import h5py
from astropy import units as u, constants as c

# ===

# sys.path.append("/home/ohrf/Desktop/Curtin/phd-programs/")
sys.path.append("/scratch/mwaeor/ohrw/phd-programs")
from oskareor.reformatter import SimulationReformatter as simref
from oskareor.power_spectra_analysis import ChipsManager as chipsm, PSTools as pst, Chunker as chunker
from chips_wrappers.ps_methods.chips_data import ChipsDataProducts as ChipsDataProducts
from chips_wrappers.setup.make_args import get_args, FakeArgs
from oskareor.skalow_calc import FileManager as ofmg, SKAMath as omath

# ===

print(pcol("[5%]"), "Imported modules and paths.")

# ===

path = ofmg.expand_path("/scratch/mwaeor/ohrw/oskareor.data/simulations/project1/fiducial_lightcone_simulation.h5")

h5_old, z_ref, _, voxels_old, cosmology = simref.extract_h5_data(path)

print(pcol("[10%]"), "Imported HDF5 data.")

# ===

# Regrid the idealised cube using equal-frequency bins
h5, voxels, fvox = simref.regrid_datacube_endomorphism(h5_old, voxels_old, z_ref, cosmology)

print(pcol("[20%]"), "Regridded HDF5 Data.")

# ===

# Test the regrid

print(fvox[0, 0, :])

plt.plot(np.cumsum(np.mean(voxels_old[:, :, :, 2], axis=(0, 1))), np.median(h5_old, axis=(0, 1)), label="Original")
plt.plot(np.cumsum(np.mean(voxels[:, :, :, 2], axis=(0, 1))), np.median(h5, axis=(0, 1)), label="Regridded")
plt.xlabel("Distance from Refrence Redshift (cMpc)")
plt.ylabel("Median Channel Brightness Temperature (mK)")
plt.legend()
plt.savefig("img/regrid-test.png")

# ===

print(pcol("[25%]"), "Plotted HDF5 Data regrid test.")

# ===

# Import the FITS data

fits = ofmg.read_fits_to_array("/scratch/mwaeor/ohrw/oskareor.data/oskar.data/fiducial/fiducial_datacube.fits")
old_fits = np.copy(fits)

# ===

# Calculate BT's from stokes I data provided by fits file

h5_mean_K = h5.mean() / 1000

for i in range(fits.shape[2]):
    fits[:, :, i] = omath.beam_flux_to_brightness_temperature(
        fits[:, :, i], np.mean(fvox[:, :, i]), 1000, True, h5_mean_K
    )

fits = fits * 1000

# ===

# Test the renormalisation

fig, ax = plt.subplots(layout="constrained")

ax.set_title("Renormalised Temperature Distribution")
ax.set_xlabel(r"$T_b$ (mK)")
ax.set_ylabel(r"Frequency")

ax.hist(h5.flatten(), histtype="step", label="Pre-OSKAR", bins=128)
ax.hist(old_fits.flatten(), histtype="step", label="Post-OSKAR", bins=128)
ax.hist(fits.flatten(), histtype="step", label="Bilinear Renorm.", bins=128)

ax.set_xscale("symlog")
ax.set_yscale("log")

fig.legend()

plt.savefig("img/renorm-test.png")

# ===

print(pcol("[30%]"), "Imported and renormalised FITS image data.")

# ===

# Plot the lightcone

# EoR colour map
EoR_colour = colors.LinearSegmentedColormap.from_list(
    "mycmap",
    [(0, "white"), (0.125, "yellow"), (0.25, "orange"), (0.325, "red"), (0.5, "black"), (0.75, "blue"), (1, "cyan")],
)

eor_cmap = {
    "map": EoR_colour,
    "norm": colors.TwoSlopeNorm(0, -160, 40),
    "ticks": np.arange(-160, 41, 10),
    "bounds": np.linspace(-160, 40, 257),
    "dist": "uniform",
}

# Calculate redshifts
btzs = cosmology.f_to_z(u.Hz * np.mean(fvox, axis=(0, 1)))

# Snapshots

channels = 126 + np.arange(8) * 128

fig = plt.figure(layout="constrained", figsize=(12, 12))
gs = fig.add_gridspec(nrows=4, ncols=4)
ax = [fig.add_subplot(gs[r, c]) for r in range(2) for c in range(4)]

fig.suptitle("Single-Channel Slices for the Fiducial Simulation Cube")

for i, chn in enumerate(channels):
    im = ax[i].imshow(fits[:, :, chn], cmap=eor_cmap["map"], norm=eor_cmap["norm"])
    ax[i].set_xticks([])
    ax[i].set_yticks([])
    ax[i].set_title(f"Ch. #{chn+1} (z = {btzs[chn]:3.2f})")

# Lightcone


def custom_image_ticks(values, labels, scaling=None):
    if scaling is None:
        scaling = lambda x: x
    values = scaling(values)
    labels = scaling(labels)
    scales = np.interp(labels, values, np.arange(values.shape[0]))
    return scales, labels


axl = fig.add_subplot(gs[2:, :])

axl.set_title(r"Lightcone of the Fiducial Model at $0^{\circ}\,\mathrm{RA}$")

im = axl.imshow(fits[255, :, :], cmap=eor_cmap["map"], norm=eor_cmap["norm"])

axl.set_xticks(*custom_image_ticks(btzs, np.arange(6, 14, 1)))
axl.set_yticks(*custom_image_ticks(np.arange(512) * 2, np.arange(0, 1025, 128), scaling=(lambda x: x - 512)))

nrows, ncols = im.get_size()
aspect_ratio = ncols / nrows

axl.set_ylabel(r"Physical Distance from Zenith $\sim -27^{\circ}\,\mathrm{Dec}$ ($\mathrm{cMpc}$)")
axl.set_xlabel("Redshift")

cbar = fig.colorbar(
    im,
    ax=[*ax, axl],
    label="Brightness Temperature (mK)",
    aspect=40,
    boundaries=eor_cmap["bounds"],
    spacing=eor_cmap["dist"],
    ticks=eor_cmap["ticks"],
)

cbar.ax.yaxis.set_ticks_position("left")
cbar.ax.yaxis.set_label_position("left")

plt.savefig("img/bta_fits_cube.png")

# ===

print(pcol("[35%]"), "Plotted the FITS lightcone.")

# ===

# Print channel centres, widths, and start/end points and append to an accumulator list

chunk_values_pre, chunk_voxels, chunk_z_bins = chunker.chunk_array(
    data=h5, voxels=voxels, show_chunks=True, z_ref=z_ref
)
chunk_values_pst, _, _ = chunker.chunk_array(data=fits, voxels=voxels, show_chunks=True, z_ref=z_ref)

# ===

print(pcol("[45%]"), "Chunked the data.")

# ===


def blackman_harris_window(n, N):
    """Three-term Blackman-Harris Windowing function."""
    a0 = 0.4243801
    a1 = 0.4973406
    a2 = 0.0782793

    return a0 - a1 * np.cos(2 * np.pi * n / N) + a2 * np.cos(4 * np.pi * n / N)


def foreground_wedge_gradient(cosmo, z_centre=5.5):
    """Evaluates the gradient of the foreground wedge."""
    dz = cosmo.z_to_dz(z_centre)
    fov = cosmo.fov_at_z(z_centre)
    Hz = cosmo.cosmo.efunc(z_centre) * cosmo.h0

    mz = (np.sin(fov) * dz * Hz / (c.c * (1 + z_centre))).to_value(u.dimensionless_unscaled)

    return mz


def foreground_wedge(k_perp, k_para, cosmo, z_centre=5.5):
    """Filter for discriminating out k-modes in the foreground. Assumes units of cMpc."""

    mz = foreground_wedge_gradient(cosmo=cosmo, z_centre=z_centre)
    k_compare = mz * k_perp

    return (k_para >= k_compare).astype(int), mz


# ===


def plot_2dps_axis(ax, k_perp, k_para, ps2d, z_bin, cosmo=None, plot_extras=True):
    img = ax.pcolormesh(k_perp, k_para, ps2d.T, cmap="viridis", norm="log")

    ax.set_xscale("log")
    ax.set_yscale("log")

    ax.tick_params(which="minor", length=3)
    ax.set_title(r"$z = " + f"{z_bin[1]:.2f}" + r"\pm" + f"{(z_bin[2] - z_bin[0])/2:.2f}" + r"$")

    if cosmo is not None:
        mz = foreground_wedge_gradient(cosmo=cosmology, z_centre=z_bin[1])
        plot_line_on_image(ax, x=k_perp, m=mz, b=0, label="Wedge Boundary")

    if plot_extras:
        ax.set_title(
            r"Pre-OSKAR Two-Dimensional Power Spectra for "
            + r"$z = "
            + f"{z_bin[1]:.2f}"
            + r"\pm"
            + f"{(z_bin[2] - z_bin[0])/2:.2f}"
            + r"$"
        )
        ax.set_xlabel(r"$k_{\perp}$ ($\mathrm{h\,Mpc}^{-1}$)")
        ax.set_ylabel(r"$k_{\parallel}$ ($\mathrm{h\,Mpc}^{-1}$)")

    return img


def plot_line_on_image(ax, x=None, m=0, b=0, label="", wedge=True):
    """Plots a line with formula y=mx+b ontop of an image."""

    xlim, ylim = ax.get_xlim(), ax.get_ylim()

    if x is None:
        x = np.linspace(0, 100, 100)
    x = np.asarray(x)

    y = m * x + b

    ax.plot(x, y, "k-", label=label)

    # If wedge is true shade the region below the line
    if wedge:
        ax.fill_between(x, ylim[0], y, color="black", alpha=0.4, label=label)

    ax.set_xlim(xlim)
    ax.set_ylim(ylim)


def plot_1dps_axis(ax, k, ps1d, z_bin, color=(0.0, 0.0, 0.0)):
    """Plots a 1-dimensional power spectrum onto a given axis."""

    ax.plot(
        omath.mean_bins(k),
        ps1d,
        label=r"$z = " + f"{z_bin[1]:.2f}" + r"\pm" + f"{(z_bin[2] - z_bin[0])/2:.2f}" + r"$",
        color=color,
    )


# ===


# Define a class for keeping/holding chunk data
class ChunkData(object):
    ps2d: np.typing.NDArray[np.float64]
    ps1d: np.typing.NDArray[np.float64]
    k_perp: np.typing.NDArray[np.float64]
    k_para: np.typing.NDArray[np.float64]
    k_norm: np.typing.NDArray[np.float64]
    z_bin: np.typing.NDArray[np.float64]
    index: int

    def __init__(indict: dict):
        self.ps2d = indict["ps2d"]
        self.ps1d = indict["ps1d"]

        self.k_perp = indict["k_perp"]
        self.k_para = indict["k_para"]
        self.k_norm = indict["k_norm"]

        self.z_bin = indict["z_bin"]
        self.index = indict["index"]


primary_data = np.empty((3, 8), dtype=ChunkData)

# Get PS for specific chunks
for i in range(8):
    # Output
    pstr = f"[{int(np.round(45 + 45 * i/8))}%]"
    print(pcol(pstr), "Extracting power spectra data ...")

    # Select chunks
    chunk_sel = int(i * chunk_values_pre.shape[0] / 8) + 2
    czbn = chunk_z_bins[chunk_sel]

    chunk_pre = chunk_values_pre[chunk_sel, :, :, :]
    chunk_pst = chunk_values_pst[chunk_sel, :, :, :]
    cvox = chunk_voxels[chunk_sel, :, :, :]

    # Pre Ideal
    ps2d, k_perp, k_para = pst.cylindrical_power_spectrum(*pst.cubic_power_spectra(chunk_pre, cvox))
    ps1d, k = pst.dimensionless_power_spectrum(ps2d, k_perp, k_para)

    primary_data[0, i] = ChunkData({"ps2d": ps2d, "ps1d": ps1d, "k_perp": k_perp, "k_para": k_para, "k_norm": k, "z_bin": czbn, "index": i})

    # Post Image
    ps2d, k_perp, k_para = pst.cylindrical_power_spectrum(*pst.cubic_power_spectra(chunk_pst, cvox))
    ps1d, k = pst.dimensionless_power_spectrum(ps2d, k_perp, k_para)

    primary_data[1, i] = ChunkData({"ps2d": ps2d, "ps1d": ps1d, "k_perp": k_perp, "k_para": k_para, "k_norm": k, "z_bin": czbn, "index": i})

    # Post PS2D
    ps2d, k_perp, k_para = chipsm.extract_and_load_2dps(
        f"/scratch/mwaeor/ohrw/oskareor.data/oskar.data/fiducial/ps2ds/fiducial_ps2d_data_chunk_{chunk_sel}.npz"
    )
    ps1d, k = pst.dimensionless_power_spectrum(ps2d, k_perp, k_para)

    primary_data[2, i] = ChunkData({"ps2d": ps2d, "ps1d": ps1d, "k_perp": k_perp, "k_para": k_para, "k_norm": k, "z_bin": czbn, "index": i})

print(pcol("[90%]"), "Extracted power spectra data.")

# ===

fig, ax = plt.subplots(nrows=1, ncols=3, layout="constrained")

tol_color = [
    "#332288",
    "#117733",
    "#44aa99",
    "#88ccee",
    "#ddcc77",
    "#cc6677",
    "#aa4499",
    "#882255",
]

for i in range(8):
    # Pre Ideal
    plot_1dps_axis(ax[0], primary_data[0, i].k_norm, primary_data[0, i].ps1d, primary_data[0, i].czbn, tol_color[i])

    # Post Image
    plot_1dps_axis(ax[1], primary_data[1, i].k_norm, primary_data[1, i].ps1d, primary_data[1, i].czbn, tol_color[i])

    # Post PS2D
    plot_1dps_axis(ax[2], primary_data[2, i].k_norm, primary_data[2, i].ps1d, czbn, primary_data[3, i].tol_color[i])


fig.supxlabel(r"$|\mathbf{k}|$ ($\mathrm{h} \mathrm{Mpc}^{-1}$)")
fig.supylabel(r"$\Delta_{21}^2 (k)$ ($\mathrm{mK}^2$)")
fig.suptitle(r"1D Dimensionless Power Spectrum")

subtitles = (
    r"Pre-OSKAR Ideal",
    r"Pos-OSKAR Image-Derived",
    r"Pos-OSKAR CHIPS-Derived",
)

for x, s in zip(ax, subtitles):
    x.set_xscale("log")
    x.set_yscale("log")
    x.tick_params(which="minor", length=3)
    x.set_title(s)

fig.set_size_inches((18, 6))

handles, labels = ax[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="outside lower center", ncols=4)

plt.savefig("img/chips_1dps.png")

# ===

print(pcol("[90%]"), "Plotted 1D Power Spectra.")

# ===

fig = plt.figure(figsize=(12, 18), layout="constrained")
grid = fig.add_gridspec(5, 4, height_ratios=[1, 1, 0.12, 1, 1])
ax = np.array([fig.add_subplot(grid[row, col]) for row in (1, 2, 4, 5, 7, 8) for col in range(4)])
tax = np.array([fig.add_subplot(grid[trow, :]) for trow in (0, 3, 6)])
for t in tax:
    t.set_axis_off()

for i in range(8):
    # Pre-OSKAR
    img = plot_2dps_axis(
        ax[i],
        primary_data[0, i].k_perp,
        primary_data[0, i].k_para,
        primary_data[0, i].ps2d,
        primary_data[0, i].czbn,
        cosmology,
        False,
    )

    # Post-OSKAR Ideal
    img = plot_2dps_axis(
        ax[i + 8],
        primary_data[1, i].k_perp,
        primary_data[1, i].k_para,
        primary_data[1, i].ps2d,
        primary_data[1, i].czbn,
        None,
        False,
    )

    # Post-OSKAR CHIPS
    img = plot_2dps_axis(
        ax[i + 16],
        primary_data[2, i].k_perp,
        primary_data[2, i].k_para,
        primary_data[2, i].ps2d,
        primary_data[2, i].czbn,
        None,
        False,
    )

    ax[i + 8].set_xlim(right=1)
    ax[i + 16].set_xlim(right=1)

# Add colorbar common to both sections
cb = fig.colorbar(
    img, ax=ax.tolist(), label=r"$P_{21}(k)$ ($\mathrm{mK}^2 \mathrm{h}^3 \mathrm{Mpc}^{-3}$)", extend="both"
)

title = fig.suptitle(r"Two-Dimensional Power Spectra")

subtitles = (
    r"Pre-OSKAR Ideal",
    r"Pos-OSKAR Image-Derived",
    r"Pos-OSKAR CHIPS-Derived",
)

for t, s in zip(tax, subtitles):
    t.text(
        0.5,
        0.5,
        s,
        ha="center",
        va="center",
        fontproperties=title.get_fontproperties(),
    )

fig.supxlabel(r"$k_{\perp}$ ($\mathrm{h\,Mpc}^{-1}$)")
fig.supylabel(r"$k_{\parallel}$ ($\mathrm{h\,Mpc}^{-1}$)")

plt.savefig("img/chips_2dps.png")

# ===

print(pcol("[100%]"), "Plotted 2D Power Spectra.")

print("Process complete.")
