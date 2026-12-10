#!.venv/bin/python
# SBATCH --job-name=ohrw_chips_plotting
# SBATCH --output=/scratch/mwaeor/ohrw/python.out
# SBATCH --nodes=1
# SBATCH --ntasks-per-node=1
# SBATCH --time=1:00:00
# SBATCH --partition=mwa
# SBATCH --account=mwaeor
# SBATCH --export=NONE

print("Running power spectra analysis pipeline ...")

# FIXME: Get this file working!

# FIXME: Add Spline Interpolation

# FIXME: Add Renormalisation

# ===

from matplotlib import pyplot as plt, colors as plc
import numpy as np
import sys
import h5py
from astropy import units as u, constants as c

# ===

# sys.path.append("/home/ohrf/Desktop/Curtin/phd-programs/")
sys.path.append("/scratch/mwaeor/ohrw/phd-programs")
from oskareor.reformatter import SimulationReformatter as simref
from oskareor.power_spectra_analysis import ChipsManager as chipsm, PSTools as pst
from chips_wrappers.ps_methods.chips_data import ChipsDataProducts as ChipsDataProducts
from chips_wrappers.setup.make_args import get_args, FakeArgs
from oskareor.skalow_calc import FileManager as ofmg, SKAMath as omath

# ===

print("[5%] Imported modules and paths.")

# ===

path = ofmg.expand_path("/scratch/mwaeor/ohrw/oskareor.data/simulations/project1/fiducial_lightcone_simulation.h5")

h5, z_ref, v, voxels, cosmology = simref.extract_h5_data(path)
data = h5

cosmology.h0 = 67.66 * u.km / u.s / u.Mpc

# ===

# Import the h5 File Data
file = h5py.File(path)
data = np.array(file["lightcones"]["brightness_temp"])
dist = np.array(file["lightcone_distances"])
inpd = file["InputParameters"]

# ===

# Cosmology data
cosmo = cosmology
btzs = cosmology.dz_to_z(dist * u.Mpc)
print(btzs)

frqs = 1.420e9 / (btzs + 1)
print(frqs)

strs = np.arctan(2 / dist)
print(strs)

# ===

print("[10%] Imported raw simulation HDF5 data.")

# ===

# Import the FITS data

from astropy.io import fits

print(data.shape)

with fits.open("/scratch/mwaeor/ohrw/oskareor.data/oskar.data/fiducial/fiducial_datacube.fits") as hdul:
    data = np.flip(np.moveaxis(hdul[0].data, 0, -1), -1)

print(data.shape)

# ===

# Calculate BT's from stokes I data provided by fits file
for i, (f, s) in enumerate(zip(frqs, strs)):
    data[:, :, i] = (omath.flux_to_brightness_temperature(fv=data[:, :, i], fxy=f, dphi=s, dtheta=s) * 1000) - 27

print(data.max(), data.min())

# ===

print("[15%] Imported renormalised FITS image Data.")

# ===

# Print channel centres, widths, and start/end points and append to an accumulator list


def chunk_array(data, voxels, n_chunks=32, show_chunks=False, z_ref=5.5, cosmo=cosmology):
    """Split a large 3-dimensional datacube into a series of overlapping, evenly distributed, and fixed-size chunks for analysis in a power spectra.

    :param data: The 3-dimensional array to divide into chunks.
    :param voxels: The 4-dimensional voxel array to divide into chunks.
    :param n_chunks: The number of chunks to split the data in.
    :param show_chunks: Whether to show the chunk boundaries, defaults to False
    :param z_ref: The starting redshift of the box.
    :param cosmo: The EoRCosmology object for the box.

    :return (chunks, voxels, z_bins): Two 4-dimensional arrays containing each 3-dimensional chunk, one containing temperature values in Kelvin and the other voxel dimensions in cMpc. The third argument describes the start, middle, and end z-values for each chunk.
    """

    print("Dividing array into chunks ...")

    b = 2 * int(data.shape[2] / n_chunks)  # Chunk size
    dz_inc = np.mean(voxels[:, :, :, 2]) * u.Mpc  # Average voxel depth
    dz_ref = cosmo.z_to_dz(z_ref) + dz_inc

    chunk_values = []
    chunk_voxels = []
    chunk_z_bins = []

    if show_chunks:
        print("Chunk data:")
        print("+" + "—" * 86 + "+")
        print("| Chunk No.        Range ([start, end])    Centre      Length    Redshift Bins         |")
        print("+" + "—" * 86 + "+")

    for k in range(n_chunks - 1):
        c = int(b / 2 * (k + 1))
        i = int(c - b / 2)
        f = int(c + b / 2)

        z = np.array(
            [
                cosmo.dz_to_z(dz_ref + i * dz_inc),
                cosmo.dz_to_z(dz_ref + c * dz_inc),
                cosmo.dz_to_z(dz_ref + f * dz_inc),
            ]
        )

        if show_chunks:
            print(
                f"| {k}"
                + " " * (4 - len(str(k)))
                + " " * 19
                + f"[{i: 5d}, {f: 5d}]"
                + " " * 5
                + f"{c: 5d}"
                + " " * 9
                + f"{b:3d}    "
                + f"[{z[0]:-5.2f}, {z[1]:-5.2f}, {z[2]:-5.2f}] |"
            )

        chunk_values.append(data[:, :, i:f])
        chunk_voxels.append(voxels[:, :, i:f])
        chunk_z_bins.append(z)

    chunk_values = np.array(chunk_values)
    chunk_voxels = np.array(chunk_voxels)
    chunk_z_bins = np.array(chunk_z_bins)

    if show_chunks:
        print("+" + "—" * 86 + "+")

    print(f"Final post-chunk shape: {chunk_values.shape}")

    return chunk_values, chunk_voxels, chunk_z_bins


chunk_values_pre, chunk_voxels, chunk_z_bins = chunk_array(data=h5, voxels=voxels, show_chunks=True, z_ref=z_ref)
chunk_values_pst, _, _ = chunk_array(data=data, voxels=voxels, show_chunks=True, z_ref=z_ref)

# ===

print("[30%] Chunked array data.")

# ===


def mean_bins(arr):
    """Calculate the arithmetic mean between each point in an array."""
    return (arr[1:] + arr[:-1]) / 2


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
        mean_bins(k),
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


primary_data = np.empty((3, 8), dtype=ChunkData)

# Get PS for specific chunks
for i in range(8):
    # Output
    print(f"[{int(np.round(30 + 45 * i/8))}%] Extracting power spectra data ...")

    # Select chunks
    chunk_sel = int(i * chunk_values_pre.shape[0] / 8) + 2
    czbn = chunk_z_bins[chunk_sel]

    chunk_pre = chunk_values_pre[chunk_sel, :, :, :]
    chunk_pst = chunk_values_pst[chunk_sel, :, :, :]
    cvox = chunk_voxels[chunk_sel, :, :, :]

    # Pre Ideal
    ps2d, k_perp, k_para = pst.cylindrical_power_spectrum(*pst.cubic_power_spectra(chunk_pre, cvox))
    ps1d, k = pst.dimensionless_power_spectrum(ps2d, k_perp, k_para)

    primary_data[0, i] = {"ps2d": ps2d, "k_perp": k_perp, "k_para": k_para, "k_norm": k, "z_bin": czbn, "index": int}

    # Post Image
    ps2d, k_perp, k_para = pst.cylindrical_power_spectrum(*pst.cubic_power_spectra(chunk_pst, cvox))
    ps1d, k = pst.dimensionless_power_spectrum(ps2d, k_perp, k_para)

    primary_data[1, i] = {"ps2d": ps2d, "k_perp": k_perp, "k_para": k_para, "k_norm": k, "z_bin": czbn, "index": int}

    # Post PS2D
    ps2d, k_perp, k_para = chipsm.extract_and_load_2dps(
        f"/scratch/mwaeor/ohrw/oskareor.data/oskar.data/fiducial/ps2ds/fiducial_ps2d_data_chunk_{chunk_sel}.npz"
    )
    ps1d, k = pst.dimensionless_power_spectrum(ps2d, k_perp, k_para)

    primary_data[2, i] = {"ps2d": ps2d, "k_perp": k_perp, "k_para": k_para, "k_norm": k, "z_bin": czbn, "index": int}

print("[75%] Extracted power spectra data.")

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

print("[80%] Plotted 1D Power Spectra.")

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

print("[85%] Plotted 2D Power Spectra.")

# ===

print("[100%] (Extra Stuff).")
