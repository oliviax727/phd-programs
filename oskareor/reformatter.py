"""The reformatter module contains functions relating to translating simulation data to OSKAR output data."""

# System imports
import csv
import warnings
from typing import Callable

# Mathematics and calculations
import astropy.constants as c
import astropy.units as u
import h5py
import numpy as np

# Data handling and statistics
import pandas as pd

# Astropy extras
from astropy.coordinates import SkyCoord
from scipy.interpolate import make_interp_spline as misp

from oskareor.oskar_helpers import FunctionTimer as FT
from oskareor.oskar_helpers import OSKARHelper as ohelp

# Local imports
from oskareor.skalow_calc import EoRCosmology as eorcosmo
from oskareor.skalow_calc import FileManager as ofmg
from oskareor.skalow_calc import SKAMath as omath
from oskareor.skalow_calc import SKAString as ostr

# Proprietary software
from pyuvdata import UVData


class SimulationReformatter:
    """The reformatter class contains functions relating to translating simulation data to OSKAR output data.

    NB: all units are assumed SI unless explicitly stated as an astropy quantity. Exceptions to this rule include:
    - Flux (in Jansky)
    - Distance (in Mpc)

    Sky coordinate locations are given in Degrees, whereas angular diameters are given in radians.
    """

    class ReformatterOptionValue(ohelp.OptionDictValue):
        """Reformatter option dict value."""

        generator: Callable[[dict], float]
        d: tuple[int, int, int]
        scale: int
        z_ref: float
        v: tuple[float, float, float]

    ReformatterOptions = ohelp.OptionDict[ReformatterOptionValue]

    TEMPLATE_PRESETS: ReformatterOptions = {
        "gaussian": {
            "aliases": {"normal", "gauss", "bell", "n", "g", "b"},
            "description": ("Rotationally symmetric centered gaussian plane with FWHM = " + "d(t)/3."),
            "generator": lambda p: omath.gaussian(p["r"], var=omath.STDEV(p["d"][2] / 3) ** 2, amp=p["T_max"]),
            "d": (100, 100, 100),
            "scale": 20,
            "z_ref": 5,
            "v": (1, 1, 1),
        },
        "flat": {
            "aliases": {"plane", "constant", "const", "c", "f"},
            "description": "Constant temperature for every pixel.",
            "generator": lambda p: p["T_max"],
            "d": (100, 100, 100),
            "scale": 20,
            "z_ref": 5,
            "v": (1, 1, 1),
        },
        "random": {
            "aliases": {"rand", "r"},
            "description": ("Random values for every cell from 0 to the defined scale " + "(T_max)."),
            "generator": lambda p: p["T_max"] * np.random.rand(),
            "d": (100, 100, 100),
            "scale": 20,
            "z_ref": 5,
            "v": (1, 1, 1),
        },
        "sinusoid": {
            "aliases": {"sinc", "interference", "fringe", "i", "intf", "s"},
            "description": ("Rotationally symmetric centered sinc function with freq = " + "1/d(t)."),
            "generator": lambda p: np.abs(omath.sinc(p["r"], f=1 / p["d"][2], amp=p["T_max"])),
            "d": (100, 100, 100),
            "scale": 20,
            "z_ref": 5,
            "v": (1, 1, 1),
        },
        "point": {
            "aliases": {"delta", "source", "p"},
            "description": "A point source in the direct centre of the field.",
            "generator": lambda p: (p["T_max"] if p["i"] == p["d"][0] // 2 and p["j"] == p["d"][1] // 2 else 0),
            "d": (100, 100, 100),
            "scale": 20,
            "z_ref": 5,
            "v": (1, 1, 1),
        },
        "dark": {
            "aliases": {"clear", "empty", "d"},
            "description": "A completely clear sky.",
            "generator": lambda p: 0,
            "d": (100, 100, 100),
            "scale": 20,
            "z_ref": 5,
            "v": (1, 1, 1),
        },
        "coeval1": {
            "aliases": {"coeval 1", "1", "yuxiang1", "yuxiang 1", "y1", "c1"},
            "description": (
                "One of two simulation boxes, cocentric with the desired values box, "
                "the original model has d = (400, 400, 400).\n"
                "If d(a) < 400 then the box outer edges will be cropped, "
                "and if d(a) > 400 "
                "the box will repeat beyond 400 px from the centre."
            ),
            "generator": lambda p: p["data"][*p["central"]],
            "d": (400, 400, 400),
            "scale": 1,
            "z_ref": 6.9169,
            "v": (1.5, 1.5, 1.5),
        },
        "coeval2": {
            "aliases": {"coeval 2", "2", "yuxiang2", "yuxiang 2", "y2", "c2"},
            "description": (
                "The second of two simulation boxes, cocentric with the "
                "desired values box, "
                "the original model has d = (400, 400, 400).\n"
                "If d(a) < 400 then the box outer edges will be cropped, "
                "and if d(a) > 400 "
                "the box will repeat beyond 400 px from the centre."
            ),
            "generator": lambda p: p["data"][*p["central"]],
            "d": (400, 400, 400),
            "scale": 1,
            "z_ref": 7.9157,
            "v": (1.5, 1.5, 1.5),
        },
        "flat400": {
            "aliases": {
                "coeval flat",
                "flat coeval",
                "flat_coeval",
                "coeval_flat",
                "fc",
                "cf",
                "f400",
            },
            "description": (
                "A flat field box preselected to match the dimensions of both template "
                "coeval boxes d = (400, 400, 400).\n"
            ),
            "generator": lambda p: p["T_max"],
            "d": (400, 400, 400),
            "scale": 1,
            "z_ref": 6.9169,
            "v": (1.5, 1.5, 1.5),
        },
        "flat512": {
            "aliases": {
                "large flat",
                "flat large",
                "flat_large",
                "large_flat",
                "fl",
                "lf",
                "f512",
            },
            "description": (
                "A flat field box preselected to match the dimensions of a box that is "
                "512 x 512 x 1024 voxels (i.e. the flat field correction "
                "used for the science).\n"
            ),
            "generator": lambda p: p["T_max"],
            "d": (512, 512, 1024),
            "scale": 1,
            "z_ref": 5.5,
            "v": (2, 2, 2),
        },
        "column": {
            "aliases": {
                "col",
                "small",
                "coeval small",
                "small coeval",
                "los",
                "small field",
            },
            "description": (
                "A small field section of a sky model but with a comparatively " + "large frequency dimension."
            ),
            "generator": lambda p: p["data"][*p["central"]],
            "d": (10, 10, 100),
            "scale": 1,
            "z_ref": 6.9169,
            "v": (1.5, 1.5, 1.5),
        },
        "slice": {
            "aliases": {
                "single",
                "channel",
                "single channel",
                "snapshot",
                "ch",
                "coeval single",
                "single coeval",
                "mono",
                "monochromatic",
            },
            "description": "A large field but with no depth or evolution in frequency.",
            "generator": lambda p: p["data"][*p["central"]],
            "d": (400, 400, 1),
            "scale": 1,
            "z_ref": 6.9169,
            "v": (1.5, 1.5, 1.5),
        },
    }

    @staticmethod
    def display_template_presets(print_presets: bool = True, filter_preset: str = "") -> ReformatterOptions:
        """Return and/or display all available templates, their names, and their descriptions. All templates except random, coeval1, and coeval2 are identical in all t-dimension voxels.

        :param print_presets: If true print the templates to console and return the dictionary. If false only return the dictionary.
        :param filter_preset: If true print/return the information for only one specific template entry, according to the given string.

        :return template_options: The dictionary containing all available templates or a dictionary of the specific desired template.
        """

        return ohelp.display_options(
            SimulationReformatter.TEMPLATE_PRESETS,
            print_options=print_presets,
            selection=filter_preset,
        )

    @staticmethod
    def mock_values(
        preset: str,
        scale: float = None,
        d: tuple = None,
        special=None,
        oskar_parent_dir: str = "~",
    ):
        """Create an array of mock simulation values.

        :param preset: Mock brightness temperature array format. Run SimulationReformatter.display_template_presets for more information.
        :param scale: a.k.a. `T_max`. The maximum Kelvin value for the whole array, acts as a normalisation factor.
        :param d: The (override) size of the values datacube.
        :param special: A custom lambda function that takes the dictionary of parameters (`d`, `i`, `j`, `x`, `y`, `t`, `r`, `T_max`) and returns a float, treat the preset parameter as a custom name.
        :param oskar_parent_dir: The directory containing the oskareor.data folder (default is the home folder).

        .. Note that `x` and `y` are positioned so that the centermost pixel is (0, 0), whereas `i` and `j` are the standard array indicies. Only `d`, `i`, and `j` are indicies; the others should be treated as floats.

        :return values: Mock brightness temperature values.
        """

        # Select specific template
        if special is None:
            selection = SimulationReformatter.display_template_presets(False, preset)
            preset = list(selection.keys())[0]
            func = selection[preset]["generator"]

            if d is None:
                d = selection[preset]["d"]

            if scale is None:
                scale = selection[preset]["scale"]

        else:
            func = special

        # Create initial array
        print("Creating mock brightness temperatures for the template: " + preset)

        values = np.zeros(d).astype(np.float64)

        # Load coeval data if needed
        data = None
        if preset in {"coeval1", "column", "slice"}:
            data = ohelp.load_coeval_templates(True, oskar_parent_dir)
        elif preset in {"coeval2"}:
            data = ohelp.load_coeval_templates(False, oskar_parent_dir)

        # Iterate through all elements of the dictionary
        for t in range(d[2]):
            for i in range(d[0]):
                for j in range(d[1]):
                    # Define the iteration dictionary
                    params = {
                        "d": d,
                        "i": i,
                        "j": j,
                        "t": t,
                        "x": i - d[0] / 2,
                        "y": j - d[1] / 2,
                        "r": np.sqrt((i - d[0] / 2) ** 2 + (j - d[1] / 2) ** 2),
                        "T_max": scale,
                        "central": ((200 + ((np.array([i, j, t]) - (np.array(d) // 2)))) % 400),
                        "data": data,
                    }

                    # Populate array cell
                    values[i, j, t] = func(params)

            print("\rCreating values for t-dim slice #", t, "of", d[2], end="")

        print("\nValues created!")

        return values.astype(np.float64)

    mock_values_timed = FT(mock_values, "Generated mock simulation values.").execute

    @staticmethod
    def extract_h5_coeval_data(h5_location):
        """Extract h5 data from 21cmFastv4 coeval simulations.

        :param h5_location: The file location of the h5 data.

        :return (values, d, z_ref, vox, cosmo): The numpy values array in Kelvin, the shape of the array, the refrence redshift, the voxel size in Mpc, the voxel sizes as an array, and the simulation box cosmology.
        """

        file = h5py.File(ofmg.expand_path(h5_location), "r")

        # Get BT data, convert mK to K
        bt_data = np.array(file.get("BrightnessTemp")["brightness_temp"]) / 1000

        # Get Box and Voxel dimensions
        box_len = file.get("user_params").attrs["BOX_LEN"]  # * file.get('cosmo_params').attrs['hlittle']
        vox = np.array(np.ones(3) * box_len / bt_data.shape[0])

        # Define cosmology with H0=100h
        cosmology = eorcosmo(
            omega_m_0=file.get("cosmo_params").attrs["OMm"],
            omega_b_0=file.get("cosmo_params").attrs["OMb"],
        )

        # Transform intitial redshift
        z_mid = file.attrs["redshift"]
        z_ref = cosmology.dz_to_z(cosmology.z_to_dz(z_mid) - u.Mpc * box_len / 2)

        # Set default voxel array according to v
        voxels = np.full((*bt_data.shape, 3), vox, dtype=np.float64)

        return bt_data, z_ref, vox, voxels, cosmology

    @staticmethod
    def extract_h5_lightcone_data(h5_location):
        """Extract h5 data from 21cmFastv4 lightcone simulations.

        :param h5_location: The file location of the h5 data.
        :return (values, d, z_ref, vox, cosmo): The numpy values array in Kelvin, the shape of the array, the refrence redshift, the voxel size in Mpc, the voxel sizes as an array, and the simulation box cosmology.
        """

        file = h5py.File(ofmg.expand_path(h5_location), "r")

        # Get BT data, convert mK to K
        bt_data = np.array(file["lightcones"]["brightness_temp"]) / 1000

        # Define cosmology with H0=100h
        cosmology = eorcosmo(
            h0=file["InputParameters"]["cosmo_params"].attrs["hlittle"] * 100 * u.km / u.s / u.Mpc,
            omega_m_0=file["InputParameters"]["cosmo_params"].attrs["OMm"],
            omega_b_0=file["InputParameters"]["cosmo_params"].attrs["OMb"],
        )

        # Get Box and Voxel dimensions
        vox_len = file["InputParameters"]["simulation_options"].attrs["LOWRES_CELL_SIZE_MPC"]
        dzs = np.array(file["lightcone_distances"])

        vox = (vox_len, vox_len, abs(dzs[0] - dzs[-1]) / bt_data.shape[2])

        # Transform intitial redshift
        z_ref = cosmology.dz_to_z(np.min(dzs) * u.Mpc)

        # Set default voxel array according to v
        voxels = np.full((*bt_data.shape, 3), vox, dtype=np.float64)

        return bt_data, z_ref, vox, voxels, cosmology

    @staticmethod
    def extract_h5_data(
        h5_location: str,
        coeval: bool = False,
    ):
        """Extract h5 data from 21cmFastv4 simulations.

        :param h5_location: The file location of the h5 data.
        :param coeval: whether or not the box is coeval or lightcone.
        :return (values, d, z_ref, vox, cosmo): The numpy values array in Kelvin, the shape of the array, the refrence redshift, the voxel size in Mpc, the voxel sizes as an array, and the simulation box cosmology.
        """

        if coeval:
            print("H5 data is a coeval box.")
            return SimulationReformatter.extract_h5_coeval_data(h5_location)

        print("H5 data is a lightcone box.")
        return SimulationReformatter.extract_h5_lightcone_data(h5_location)

    @staticmethod
    def transform_datacube_units(
        values,
        voxels,
        z_ref=5.5,
        require_regrid=True,
        max_freq_res=100 * u.MHz,
        cosmology=eorcosmo(),
    ):
        """Transform a datacube with dimensions x, y, t (cMpc x cMpc x cMpc) to ⍺, δ, f (rad x rad x Hz),

        :param values: The simulation datacube in units of Kelvin.
        :param voxels: An array describing a series of voxel dimensions corresponding to each simulation datacube voxel element in units of (cMpc, cMpc, cMps).
        :param z_ref: Refrence redshift, the ending redshift of the simulation.
        :param require_regrid: If true then always reformat frequency bins, if false, reformat only when max frequency resolution is met.
        :param max_freq_res: Maximum allowable voxel frequency resolution.
        :param v: If all voxels are the same, provides the initial voxel dimensions in cMpc in dimensions (x, y, t), and auto-generates the voxel configuration array.
        :param osm_output: The relative path to save the osm file to.
        :param cosmology: The specific cosmology parameters in the form of a custom eorcosmo object.
        """

        # Configure d variable
        d = np.shape(values)

        # Set regrid flag
        regrid_flag = require_regrid

        # Calculate refrence comoving dist.
        dz_ref = cosmology.z_to_dz(z_ref)
        f_ref = cosmology.z_to_f(z_ref)

        # Set cosmological redshift parameters
        dz = dz_ref
        z_prev = z_ref
        fq = f_ref.to_value(u.Hz)
        dz_val = dz_ref.to_value(u.Mpc)

        # Set maximum frequency resolution
        max_freq_res_hz = max_freq_res.to_value(u.Hz)

        print("Transforming coordinates ...")
        # Main loop of creation
        for t in range(d[2]):
            for x in range(d[0]):
                for y in range(d[1]):

                    # Retreive voxel values
                    dx = voxels[x, y, t, 0]
                    dy = voxels[x, y, t, 1]
                    dt = voxels[x, y, t, 2]
                    tb = values[x, y, t]

                    # STEP 1 - Convert transverse comoving distances to flat angular resolution
                    dz_pix = dz_val + dt / 2  # Alter it by the CENTRAL pixel value

                    # Calculate transformed dimensions
                    dtheta = np.arctan(dx / dz_pix)
                    dphi = np.arctan(dy / dz_pix)

                    # STEPS 2 & 3 - Convert line-of-sight comoving distance to frequency
                    df = 0

                    if x == y == 0:
                        # Determine corresponding redshifts
                        z_bot = z_prev
                        z_top = cosmology.dz_to_z(dz + dt * u.Mpc)

                        # Convert to frequency
                        f_bot = cosmology.z_to_f(z_bot)
                        f_top = cosmology.z_to_f(z_top)

                        # Store altered frequency bandwidth
                        df = np.abs((f_bot - f_top).to_value(u.Hz))

                        # STEP 7.1 - Check if Regridding is needed
                        if df > max_freq_res_hz:
                            regrid_flag = regrid_flag or True

                    else:
                        df = voxels[0, 0, t, 2]

                    # STEP 4 - Convert brightness temperature to pixel flux
                    fxy = fq + df / 2

                    # Calculate pixelated luminosity
                    fv = omath.brightness_temperature_to_flux(tb=tb, fxy=fxy, dtheta=dtheta, dphi=dphi)

                    # Save values
                    voxels[x, y, t, 0] = dtheta
                    voxels[x, y, t, 1] = dphi
                    voxels[x, y, t, 2] = df
                    values[x, y, t] = fv

            # Increment distance and frequency parameters
            dz = dz + dt * u.Mpc  # Increment the value of dz by voxel dimension
            z_prev = z_top  # Top z in current box = bottom z in next box
            dz_val = dz_val + dt  # Increment the value of dz by voxel dimension
            fq = fq + df  # Increment cumulative frequency

            print("\rTransforming t-dim slice #", t, "of", d[2], end="")

        print("\nTransforming complete.")

        return values, voxels, f_ref, regrid_flag

    @staticmethod
    def regrid_datacube(values, voxels, d=None, max_freq_res=100 * u.MHz):
        """Regrids each spaxel of a sky model given a maximum frequency resolution.

        :param values: The simulation datacube.
        :param voxels: An array describing a series of voxel dimensions corresponding to each simulation datacube voxel element in units of (rad, rad, Hz).
        :param max_freq_res: Maximum allowable voxel frequency resolution.
        """

        print("Performing regrid ...")

        # Set maximum frequency resolution
        max_freq_res_hz = max_freq_res.to_value(u.Hz)

        # Configure d variable
        if d is None:
            d = np.shape(values)

        for x in range(d[0]):
            for y in range(d[1]):

                print("\rRegridding spaxel # (", x, ",", y, ")", "of", "(", d[0], ",", d[1], ")", end="")

                # Set the values as being in the middle of each bin
                freq_values = np.cumsum(voxels[x, y, :, 2]) - voxels[x, y, :, 2] / 2

                # Create interpolation B-spline
                bspline = misp(freq_values, values[x, y, :])

                # Check maximum frequency resolution
                if np.abs(freq_values[0] - freq_values[-1]) / d[2] > max_freq_res_hz:
                    # Resize d[2] to match maximum resolution
                    d[2] = np.abs(freq_values[0] - freq_values[-1]) / max_freq_res_hz

                # Generate evenly-distributed frequency array
                new_freq, freq_bandw = np.linspace(freq_values[0], freq_values[-1], d[2], retstep=True)

                # Perform Regrid
                new_flux = bspline(new_freq)

                # Create array of uniform bin sizes
                freq_bins = np.ones(d[2]) * freq_bandw

                # Save variables
                voxels[x, y, :, 2] = freq_bins
                values[x, y, :] = new_flux

        print("\nRegrid complete.")

        return values, voxels

    @staticmethod
    def regrid_datacube_endomorphism(values, voxels, z_ref=5.5, cosmology=eorcosmo()):
        """Regrids a datacube of brightness temperature values according to their corresponding fluxes, ensures the output array is of the same units and coordinates as the original cube (i.e. comoving distance and temperature).

        :param values: The simulation datacube in units of Kelvin.
        :param voxels: An array describing a series of voxel dimensions corresponding to each simulation datacube voxel element in units of (cMpc, cMpc, cMps).
        :param z_ref: Refrence redshift, the ending redshift of the simulation.
        :param require_regrid: If true then always reformat frequency bins, if false, reformat only when max frequency resolution is met.
        :param max_freq_res: Maximum allowable voxel frequency resolution.
        :param cosmology: The specific cosmology parameters in the form of a custom eorcosmo object.
        """

        print("Performing regrid ...")

        f_ref = cosmology.z_to_f(z_ref)
        dz_ref = cosmology.z_to_dz(z_ref)
        d = values.shape
        fvox = np.copy(values)

        for x in range(d[0]):
            for y in range(d[1]):

                print("\rRegridding spaxel # (", x, ",", y, ")", "of", "(", d[0], ",", d[1], ")", end="")

                # Set the values as being in the middle of each bin
                freq_values = (
                    f_ref
                    - cosmology.z_to_f(
                        cosmology.dz_to_z(dz_ref + (np.cumsum(voxels[x, y, :, 2]) - voxels[x, y, :, 2] / 2) * u.Mpc)
                    )
                ).to_value(u.Hz)

                # Create interpolation B-spline
                bspline = misp(freq_values, values[x, y, :])

                # Generate evenly-distributed frequency array
                new_freq, freq_bandw = np.linspace(freq_values[0], freq_values[-1], d[2], retstep=True)

                # Perform Regrid
                new_temp = bspline(new_freq)

                # Create array of uniform bin sizes
                freq_bins = f_ref.to_value(u.Hz) - new_freq

                # Calculate new voxel dimensions
                dz_bins = cosmology.z_to_dz(cosmology.f_to_z(freq_bins * u.Hz)).to_value(u.Mpc)

                # Save variables
                fvox[x, y, :] = freq_bins - freq_bandw / 2
                voxels[x, y, :, 2] = np.diff(dz_bins, prepend=dz_ref.to_value(u.Mpc))
                values[x, y, :] = new_temp

        print("\nRegrid complete.")

        return values, voxels, fvox

    @staticmethod
    def calculate_cumulative_voxels(voxels, f_ref=200 * u.MHz, phase_ref_point=omath.ZENITH_530):
        """Calculate the cumulative voxel sum and centre with a refrence point and frequency.

        :param voxels: An array describing a series of voxel dimensions corresponding to each sky model datacube voxel element in units of (rad, rad, Hz).
        :param f_ref: Refrence frequency, the ending frequency of the model.
        :param phase_ref_point: An astropy.coordinates.SkyCoord object stating the central sky refrence point.

        :return (rasum, decsum, freqsum): An array determining the specific central value of each voxel in its corresponding values array in units of (deg, deg, Hz).
        """

        # RA, Dec centering function and freq shift function
        def centering(x):
            """Add half the total and half the spaxel widths to centre the main point."""
            return x - np.max(x, axis=(0, 1), keepdims=True) / 2 - np.min(x, axis=(0, 1), keepdims=True) / 2

        def shifting(x):
            """Add only half the cell bandwidth, do not center."""
            return x - np.min(x, axis=2, keepdims=True) / 2

        # Centre the cumulative RA and Dec sums so that the zero value is in the centre
        rasum = centering(np.cumsum(voxels[:, :, :, 0], axis=0))
        decsum = centering(np.cumsum(voxels[:, :, :, 1], axis=1))

        # Centre the frequency
        freqsum = f_ref.to_value(u.Hz) - shifting(np.cumsum(voxels[:, :, :, 2], axis=2))

        # Calculate phase centre offsets
        source_pos = phase_ref_point.spherical_offsets_by(rasum * u.rad, decsum * u.rad)
        ras = source_pos.ra.to_value(u.deg)
        dcs = source_pos.dec.to_value(u.deg)

        return (ras, dcs, freqsum)

    @staticmethod
    # TODO: Gaussian source?
    def save_datacube_to_osm(
        values,
        voxels=None,
        cumulative_voxels=None,
        f_ref=200 * u.MHz,
        phase_ref_point=omath.ZENITH_530,
        osm_output="reformat/osm_output/osm_output.osm",
    ):
        """Saves a given datacube of flux values and voxel dimensions (RA, Dec, Freq.) to a master OSM file.

        :param values: The sky model datacube.
        :param voxels: An array describing a series of voxel dimensions corresponding to each sky model datacube voxel element (rad, rad, Hz).
        :param cumulative_voxels: A jagged array consisting of the cumulative summation of components from the voxel array (deg, deg, Hz).
        :param f_ref: Refrence frequency, the ending frequency of the model.
        :param phase_ref_point: An astropy.coordinates.SkyCoord object stating the central sky refrence point.
        :param require_regrid: If true then always reformat frequency bins, if false, reformat only when max frequency resolution is met.
        :param osm_output: The relative path to save the osm file to.
        """

        print("Configuring datacube for OSKAR file format ...")

        # Configure OSM path
        osm_output_exp = ofmg.expand_path(osm_output)

        # Cumulative sums are more important than voxel bins now
        ras, dcs, freqsum = (None, None, None)  # Keep Pylint Happy
        if cumulative_voxels is None and voxels is None:
            raise ValueError("Either an array of voxels or cumulative voxes must be provided!")
        elif voxels is None:
            ras, dcs, freqsum = cumulative_voxels
        elif cumulative_voxels is None:
            ras, dcs, freqsum = SimulationReformatter.calculate_cumulative_voxels(
                voxels=voxels, f_ref=f_ref, phase_ref_point=phase_ref_point
            )

        # Record data to file
        print("\rRecording data to .osm file ... 10%", end="")

        # Calculate the mean of the RAs, Decs, and Voxels in the freq. dimension
        csv_raw_mean = np.array([ras, dcs, voxels[:, :, :, 2]]).mean(-1)
        print("\rRecording data to .osm file ... 20%", end="")

        # Stringify averaged data
        csv_raw_mean_2 = np.array(
            [
                np.vectorize(lambda x: np.char.zfill(np.format_float_positional(x, 6, False), 10))(
                    csv_raw_mean[0, :, :]
                ),
                np.vectorize(lambda x: np.char.zfill(np.format_float_positional(x, 6, False, sign=True), 10))(
                    csv_raw_mean[1, :, :]
                ),
                np.vectorize(lambda x: np.format_float_positional(x / 1e3, 3, False) + "e3")(csv_raw_mean[2, :, :]),
            ]
        )
        print("\rRecording data to .osm file ... 30%", end="")

        # Find minimum (Refrence Frequency) Values
        csv_raw_minm = np.vectorize(lambda x: np.format_float_positional(x / 1e6, 3, False) + "e6")(
            np.array([freqsum[:, :, -1]])
        )
        print("\rRecording data to .osm file ... 40%", end="")

        # Convert Stokes I values to stringified array
        csv_raw_conc = np.expand_dims(
            np.array(
                [
                    [
                        np.array2string(
                            spectrum,
                            separator=",",
                            formatter={"float": (lambda x: np.format_float_scientific(x, 4, False))},
                            max_line_width=np.iinfo(int).max,
                            threshold=np.iinfo(int).max,
                        )
                        for spectrum in row
                    ]
                    for row in values
                ]
            ),
            axis=0,
        )
        print("\rRecording data to .osm file ... 50%", end="")

        # Concatenate all data
        csv_raw = np.concatenate((csv_raw_mean_2, csv_raw_minm, csv_raw_conc), axis=0)
        print("\rRecording data to .osm file ... 60%", end="")

        # Reshape and configure for Pandas
        csv_cond = csv_raw.reshape(5, -1).swapaxes(0, 1)
        print("\rRecording data to .osm file ... 70%", end="")

        # Create pandas dataframe
        csv_data = pd.DataFrame(
            data=csv_cond,
            columns=["RA", "Dec", "Freq+", "Freq0", "Stokes I"],
            index=None,
        )
        print("\rRecording data to .osm file ... 80%", end="")

        # Write data to CSV
        csv_data.to_csv(
            osm_output_exp,
            sep=" ",
            index=False,
            header=False,
            quoting=csv.QUOTE_NONE,
            quotechar="",
            escapechar="\\",
        )
        print("\rRecording data to .osm file ... 90%", end="")

        # Write Header Lines
        with open(osm_output_exp, "r+", encoding="utf-8") as osm:

            # Clear file contents
            data = osm.read()
            osm.seek(0)

            # Add header lines
            osm.write("Format = RaD DecD FrequencyIncrement ReferenceFrequency StokesI\n")
            osm.write("# Entries Key:\n")
            osm.write("#00.000000 +00.000000 000.000e3 000.000e6 [0.0000+e00,...]\n")
            osm.write("# RA       Dec        Freq+     Freq0      Stokes I\n")

            osm.write(data)
        print("\rRecording data to .osm file ... Done!", end="")

        print("\nProcess complete, data saved to " + osm_output)

    # TODO: Automatically find ideal UTC time of observation
    # pylint: disable=unused-argument
    @staticmethod
    def calculate_observation_time_from_date(
        phase_ref_point=omath.ZENITH_530,
        ref_time=omath.REF_TIME,
        ref_location=omath.SKA_REF_LOC,
        observation_length=omath.OBS_LEN_4HR,
    ):
        """Calculates the closest ideal observation time from a given UTC date and telescope lattitude.

        :param phase_ref_point: An astropy.coordinates.SkyCoord object stating the central sky refrence point.
        :param ref_time: An astropy.time.Time object stating the desired mid-observation time.
        :param ref_location: An astropy.coordinates.EarthLocation object stating the location of the telescope on Earth.
        :param observation_length: An astropy.time.TimeDelta object that gives the length of the observation.

        :returns: The ideal UTC refrence date for the observation, and if the object goes below the horizon due to the length of observation.
        """

        obs_length_flag = False

        if obs_length_flag:
            warnings.warn(
                "The provided observation time is too long! "
                "The object will not be in the sky for the entire duration of time."
            )

        return ref_time, obs_length_flag

    # pylint: enable=unused-argument

    @staticmethod
    def generate_dynamic_settings(
        values,
        voxels=None,
        cumulative_voxels=None,
        phase_ref_point=omath.ZENITH_530,
        f_ref=200 * u.MHz,
        ref_time=omath.REF_TIME,
        ref_location=omath.SKA_REF_LOC,
        observation_length=omath.OBS_LEN_4HR,
        save_dynamic_settings="",
    ):
        """Generates a set of dynamically-set ini settings for OSKAR to utilise.

        :param values: The simulation datacube.
        :param voxels: An array describing a series of voxel dimensions corresponding to each sky model datacube voxel element (rad, rad, Hz).
        :param cumulative_voxels: A jagged array consisting of the cumulative summation of components from the voxel array (deg, deg, Hz).
        :param phase_ref_point: An astropy.coordinates.SkyCoord object stating the central sky refrence point.
        :param f_ref: Refrence frequency, the ending frequency of the model.
        :param ref_time: An astropy.time.Time object stating the desired mid-observation time.
        :param ref_location: An astropy.coordinates.EarthLocation object stating the location of the telescope on Earth.
        :param observation_length: An astropy.time.TimeDelta object that gives the length of the observation.
        :param save_dynamic_settings: If non-empty, save the dynamic settings to an .ini file given by the path entered.

        :return dynamic_settings: The dynamically defined settings dictionary.

        .. Calculated settings: [observation] start_frequency_hz, num_channels, frequency_inc_hz, phase_centre_ra_deg, phase_centre_dec_deg, length, start_time_utc
        .. Calculated settings: [image] fov_deg, size
        """

        # SETUP
        # Cumulative sums are more important than voxel bins now
        ras, dcs, freqsum = (None, None, None)  # Keep Pylint Happy
        if cumulative_voxels is None and voxels is None:
            raise ValueError("Either an array of voxels or cumulative voxes must be provided!")
        elif cumulative_voxels is None:
            cumulative_voxels = SimulationReformatter.calculate_cumulative_voxels(
                voxels=voxels, f_ref=f_ref, phase_ref_point=phase_ref_point
            )

        # Get data from cumulative voxels
        ras, dcs, freqsum = cumulative_voxels

        # Configure d variable
        d = np.shape(values)

        # Create deep copy of union/logical or settings set
        dynamic_settings = dict(ohelp.DEFAULT_GENERAL_SETTINGS)

        # BASIC CONFIG
        # Set starting frequency NB: The last channel has the lowest frequency!
        if freqsum is not None:
            dynamic_settings["observation"]["start_frequency_hz"] = np.mean(freqsum[:, :, -1])
        else:
            dynamic_settings["observation"]["start_frequency_hz"] = f_ref

        # Set number of channels and image size
        dynamic_settings["observation"]["num_channels"] = d[2]
        dynamic_settings["image"]["size"] = max(d[0], d[1])

        # Set the frequency increment
        if voxels is not None:
            dynamic_settings["observation"]["frequency_inc_hz"] = np.mean(voxels[:, :, :, 2])
        elif freqsum is not None:
            dynamic_settings["observation"]["frequency_inc_hz"] = np.mean(
                cumulative_voxels[:, :, 1:, 2] - cumulative_voxels[:, :, :-1, 2]
            )
        else:
            dynamic_settings["observation"]["frequency_inc_hz"] = 0

        # Set phase centre RA and Dec
        dynamic_settings["observation"]["phase_centre_ra_deg"] = phase_ref_point.ra.deg
        dynamic_settings["observation"]["phase_centre_dec_deg"] = phase_ref_point.dec.deg

        # COORDINATE CONFIG
        # Set image field of view and size
        ref_time, _ = SimulationReformatter.calculate_observation_time_from_date(
            phase_ref_point=phase_ref_point,
            ref_time=ref_time,
            ref_location=ref_location,
            observation_length=observation_length,
        )

        # Calculate RA dimension - use circular mean for angular averages
        rac = omath.diff(omath.circmean(ras[-1, :, :]), omath.circmean(ras[0, :, :]))

        # Calculate Dec dimension - use circular mean for angular averages
        decc = omath.diff(
            omath.circmean(dcs[-1, :, :], (-180, 180)),
            omath.circmean(dcs[0, :, :], (-180, 180)),
        )

        # Set the field of view
        dynamic_settings["image"]["fov_deg"] = max(rac, decc)

        # Set the observation time and length
        dynamic_settings["observation"]["start_time_utc"] = (ref_time - observation_length / 2).utc.value
        dynamic_settings["observation"]["length"] = str(observation_length.to_value(format="datetime"))

        # Save the dynamic settings
        if save_dynamic_settings != "":

            ofmg.save_settings_from_dictionary(save_dynamic_settings, dynamic_settings)

            print("Saved dynamic and default settings to ini file: " + save_dynamic_settings)

        return dynamic_settings

    @staticmethod
    def generate_osm_from_simulation(
        values,
        voxels=None,
        z_ref=5.5,
        phase_ref_point=omath.ZENITH_530,
        require_regrid=True,
        max_freq_res=100 * u.MHz,
        v=(1.5, 1.5, 1.5),
        osm_output="reformat/osm_output/osm_output.osm",
        cosmology=eorcosmo(),
        save_dynamic_settings="reformat/osm_output/settings.ini",
        ref_time=omath.REF_TIME,
        ref_location=omath.SKA_REF_LOC,
        observation_length=omath.OBS_LEN_4HR,
        template=None,
    ):
        """Generate a set of .osm files for an OSKAR sky model based on a Mpc**3 simulation output.

        :param values: The simulation datacube.
        :param z_ref: Refrence redshift, the ending redshift of the simulation.
        :param phase_ref_point: An astropy.coordinates.SkyCoord object stating the central sky refrence point.
        :param require_regrid: If true then always reformat frequency bins, if false, reformat only when max frequency resolution is met.
        :param max_freq_res: Maximum allowable voxel frequency resolution.
        :param v: If all voxels are the same, provides the initial voxel dimensions in cMpc in dimensions (x, y, t), and auto-generates the voxel configuration array.
        :param osm_output: The relative path to save the osm file to.
        :param cosmology: The specific cosmology parameters in the form of a custom eorcosmo object.
        :param save_dynamic_settings: If non-empty, save the dynamic settings to an .ini file given by the path entered.
        :param ref_time: An astropy.time.Time object stating the desired mid-observation time.
        :param ref_location: An astropy.coordinates.EarthLocation object stating the location of the telescope on Earth.
        :param observation_length: An astropy.time.TimeDelta object that gives the length of the observation.
        :param template: If not none, override the z_ref and v parameters with the corresponding template values.

        :return: The dynamically defined settings dictionary.
        """

        print("Initialising ...")

        # Set template parameters
        if template is not None:
            selection = SimulationReformatter.display_template_presets(False, template)
            preset = list(selection.keys())[0]
            z_ref = selection[preset]["z_ref"]
            v = selection[preset]["v"]

        # Configure d variable
        d = np.shape(values)

        # Set default voxel array according to v
        if voxels is None:
            print(f"No pre-defined voxel array exists. Creating voxels using v = {v} ...")
            voxels = np.full((*d, 3), v, dtype=np.float64)

        # Transform datacube
        values, voxels, f_ref, regrid_flag = SimulationReformatter.transform_datacube_units(
            values=values,
            voxels=voxels,
            z_ref=z_ref,
            require_regrid=require_regrid,
            max_freq_res=max_freq_res,
            cosmology=cosmology,
        )

        regrid_flag = regrid_flag and (d[2] > 1)

        # STEP 7 - Regrid frequency-dimension data if needed
        if regrid_flag:
            values, voxels = SimulationReformatter.regrid_datacube(
                values=values, voxels=voxels, max_freq_res=max_freq_res
            )
        else:
            print("No Regrid required!")

        # STEP 8 - Write data to OSM file
        if osm_output != "":
            SimulationReformatter.save_datacube_to_osm(
                values=values,
                voxels=voxels,
                f_ref=f_ref,
                phase_ref_point=phase_ref_point,
                osm_output=osm_output,
            )

        # Output dynamic settings file
        dynamic_settings = SimulationReformatter.generate_dynamic_settings(
            values=values,
            voxels=voxels,
            f_ref=f_ref,
            phase_ref_point=phase_ref_point,
            ref_time=ref_time,
            ref_location=ref_location,
            observation_length=observation_length,
            save_dynamic_settings=save_dynamic_settings,
        )

        return dynamic_settings

    generate_osm_from_simulation_timed = FT(
        generate_osm_from_simulation, "Generated OSM from a simulation template."
    ).execute

    @staticmethod
    def generate_osm_from_h5(
        file,
        phase_ref_point=omath.ZENITH_530,
        require_regrid=True,
        max_freq_res=100 * u.MHz,
        osm_output="reformat/osm_output/osm_output.osm",
        coeval=False,
        ref_time=omath.REF_TIME,
        ref_location=omath.SKA_REF_LOC,
        observation_length=omath.OBS_LEN_4HR,
        save_dynamic_settings="",
    ):
        """Combines both the extract_h5_data and generate_osm_from_simulation functions.

        :param file: Location of the h5 file.
        :param phase_ref_point: An astropy.coordinates.SkyCoord object stating the central sky refrence point.
        :param require_regrid: If true then always reformat frequency bins, if false, reformat only when max frequency resolution is met.
        :param max_freq_res: Maximum allowable voxel frequency resolution in Hz.
        :param osm_output: The directory to output the osm file.
        :param ref_time: An astropy.time.Time object stating the desired mid-observation time.
        :param ref_location: An astropy.coordinates.EarthLocation object stating the location of the telescope on Earth.
        :param observation_length: An astropy.time.TimeDelta object that gives the length of the observation.
        :param save_dynamic_settings: If non-empty, save the dynamic settings to an .ini file given by the path entered.
        :param coeval: If the h5 box is coeval or lightcone based.

        :return dynamic_settings: The dynamically defined settings dictionary.
        """

        print("Extracting H5 data ...")
        values, z_ref, v, voxels, cosmology = SimulationReformatter.extract_h5_data(file, coeval=coeval)

        if osm_output == "":
            osm_output = file.split("/")[-1][:-3] + "_osm.osm"

        print("Generating from simulated data ...")
        return SimulationReformatter.generate_osm_from_simulation(
            values,
            z_ref=z_ref,
            require_regrid=require_regrid,
            max_freq_res=max_freq_res,
            v=v,
            voxels=voxels,
            osm_output=osm_output,
            cosmology=cosmology,
            phase_ref_point=phase_ref_point,
            ref_time=ref_time,
            ref_location=ref_location,
            observation_length=observation_length,
            save_dynamic_settings=save_dynamic_settings,
        )

    generate_osm_from_h5_timed = FT(generate_osm_from_h5, "Generated OSM from a h5 file.").execute

    @staticmethod
    def convert_osm_file_to_arrays(
        osm_file,
        generate_dynamic_settings=True,
        phase_ref_point_override=None,
        ref_time=omath.REF_TIME,
        ref_location=omath.SKA_REF_LOC,
        observation_length=omath.OBS_LEN_4HR,
        save_dynamic_settings="",
        d=None,
    ):
        """Reverse-engineer an osm file to retreive its values, voxels, f_ref, phase_ref_point, and dynamic settings.

        .. NB: The OSM file must be sorted according to the same order that it would've been constructed in i.e. frequency (descending), declination (ascending), right ascension (ascending). With frequency coming in the form of a list delimited by commas, and columns delimited by spaces.

        Example entry of OSM file (first six lines are shown):

        ```
        Format = RaD DecD I ReferenceFrequency LineWidth
        # Entries Key:
        #00.000000 +00.000000 000.000e6 000.000e3 [0.0000+e00,...]
        # RA       Dec        Freq0     Freq+      Stokes I
        359.929040 -27.063173 175.233e6 075.096e3 [1.4669e+03,1.5097e+03,1.5869e+03]
        359.929040 -27.049131 177.431e6 077.294e3 [1.3042e+03,1.7997e+03,1.5813e+03]
        ```

        (this file would represent a datacube of shape (1,2,3))

        :param osm_file: The OSM file to analyse.
        :param generate_dynamic_settings: Whether or not to reverse-engineer the dynamic settings as well.
        :param phase_ref_point_override: If the phase refrence point is already known, override what the calculated phase refrence point would be.
        :param ref_time: An astropy.time.Time object stating the desired mid-observation time.
        :param ref_location: An astropy.coordinates.EarthLocation object stating the location of the telescope on Earth.
        :param observation_length: An astropy.time.TimeDelta object that gives the length of the observation.
        :param save_dynamic_settings: If non-empty, save the dynamic settings to an .ini file given by the path entered.
        :param d: The dimensions of the array, if none, the program will assume a cubic values array with side-lengths equal to the floor of the cube root of the number of entries in the OSM file.

        :return output_data: The values, voxels, cumulative voxels, f_ref, and phase_ref_point contained in a dictionary.

        .. If generate_dynamic_settings is set to True, additionally return an updated dictionary of settings to provide to OSKAR.
        """

        split_params = ["Stokes I"]

        df = pd.read_csv(
            osm_file,
            delimiter=" ",
            skiprows=4,
            index_col=False,
            names=["RA", "Dec", "Freq0", "Freq+", "Stokes I"],
            converters={key: ostr.split_arr_np for key in split_params},
        ).explode(split_params)

        # values, voxels = None, cumulative_voxels = None, phase_ref_point = omath.ZENITH_530, f_ref = 200 * u.MHz
        output_data = {
            "values": None,
            "voxels": None,
            "cumulative_voxels": None,
            "phase_ref_point": None,
            "f_ref": None,
        }

        # Get dimensions, assumes cubic data shape
        if d is None:
            d = tuple((np.ones(3, dtype=np.int32) * int(np.floor(np.cbrt(df.shape[0])))).tolist())

        # Extract values
        output_data["values"] = np.array(df["Stokes I"]).reshape(d)

        # Extract cumulative voxels
        output_data["cumulative_voxels"] = (
            np.array(df["RA"]).reshape(d),
            np.array(df["Dec"]).reshape(d),
            np.array(df["Freq0"]).reshape(d),
        )

        # Create temporary values from the cumulative voxels
        temp_values = np.moveaxis(np.array(output_data["cumulative_voxels"]), 0, -1)

        # If the phase refrence point is given, override the calculation of the phase refrence point
        if phase_ref_point_override is None:
            output_data["phase_ref_point"] = SkyCoord(
                ra=omath.denorm(omath.circmean(temp_values[:, :, :, 0])) * u.deg,
                dec=omath.norm(omath.circmean(temp_values[:, :, :, 1], (-180, 180))) * u.deg,
                frame="icrs",
            )
        else:
            output_data["phase_ref_point"] = phase_ref_point_override

        # Calculate the frequency bin step
        if temp_values.shape[2] >= 2:
            step = np.mean(temp_values[:, :, 0, 2] - temp_values[:, :, 1, 2]) / 2
        else:
            step = 0

        # Calculate the refrence frequency
        output_data["f_ref"] = np.mean(temp_values[:, :, 0, 2]) + step

        # Begin mutating temp_values

        # Shift values based on refrence points
        temp_values[:, :, :, 0] = omath.diff_sgn(temp_values[:, :, :, 0], output_data["phase_ref_point"].ra.deg)
        temp_values[:, :, :, 1] = omath.diff_sgn(temp_values[:, :, :, 1], output_data["phase_ref_point"].dec.deg)
        temp_values[:, :, :, 2] = output_data["f_ref"] - temp_values[:, :, :, 2]

        # Calculate the inverse cumulative sum
        temp_values[:, :, :, 0] = np.diff(temp_values[:, :, :, 0], prepend=0, axis=0)
        temp_values[:, :, :, 1] = np.diff(temp_values[:, :, :, 1], prepend=0, axis=1)
        temp_values[:, :, :, 2] = np.diff(temp_values[:, :, :, 2], prepend=-step, axis=2)

        # Extract voxels
        output_data["voxels"] = temp_values

        # Generate the dynamic settings
        if generate_dynamic_settings:
            dynamic_settings = SimulationReformatter.generate_dynamic_settings(
                values=output_data["values"],
                voxels=output_data["voxels"],
                cumulative_voxels=output_data["cumulative_voxels"],
                phase_ref_point=output_data["phase_ref_point"],
                f_ref=output_data["f_ref"] * u.Hz,
                ref_time=ref_time,
                ref_location=ref_location,
                observation_length=observation_length,
                save_dynamic_settings=save_dynamic_settings,
            )

            return output_data, dynamic_settings

        return output_data

    convert_osm_file_to_arrays_timed = FT(convert_osm_file_to_arrays, "Converted OSM to arrays.").execute

    @staticmethod
    def convert_values_to_visibilities(
        values,
        baselines,
        voxels=None,
        cumulative_voxels=None,
        phase_ref_point=omath.ZENITH_530,
        f_ref=200 * u.MHz,
    ):
        """Convert stokes I flux values to visibility data using a discrete fourier transform.

        :param values: The simulation datacube, in units of Jy.
        :param baselines: The array of pre-existing UV baselines.
        :param values: The simulation datacube.
        :param voxels: An array describing a series of voxel dimensions corresponding to each sky model datacube voxel element (rad, rad, Hz).
        :param cumulative_voxels: A jagged array consisting of the cumulative summation of components from the voxel array (deg, deg, Hz).
        :param phase_ref_point: An astropy.coordinates.SkyCoord object stating the central sky refrence point.
        :param f_ref: Refrence frequency, the ending frequency of the model.

        :return vis_data: The visibility data array per baseline and frequency.
        """

        return baselines

    @staticmethod
    def extract_baseline_data(uv_data):
        """Extracts baseline information out of a UVData object.

        :param uv_data: A UVData object containing baseline data.
        :return: A list of baselines corresponding to the u and v directions.
        """

        return []

    @staticmethod
    def inject_visibility_data(uv_data, vis_data):
        """Injects an existing UVData object with new visibility data.

        :param uv_data: A UVData object containing baseline data.
        :param vis_data: Visibility data corresponding to each baseline and frequency.
        :return uv_data: A clone of the input UVData object but with visibilities replaced with new data.
        """
        return uv_data

    @staticmethod
    def save_to_uvfits(
        uvfits_file,
        base_file,
        values,
        voxels=None,
        cumulative_voxels=None,
        phase_ref_point=omath.ZENITH_530,
        f_ref=200 * u.MHz,
    ):
        """Saves the reformatted data to a UVFits file.

        :param uvfits_file: The UVFits file to save to.
        :param base_file: The UVFits file to pull already existing telescope information from.
        :param values: The simulation datacube, in units of Jy.
        :param voxels: An array describing a series of voxel dimensions corresponding to each sky model datacube voxel element (rad, rad, Hz).
        :param cumulative_voxels: A jagged array consisting of the cumulative summation of components from the voxel array (deg, deg, Hz).
        :param phase_ref_point: An astropy.coordinates.SkyCoord object stating the central sky refrence point.
        :param f_ref: Refrence frequency, the ending frequency of the model.
        """

        # SETUP
        # Cumulative sums are more important than voxel bins now
        ras, dcs, freqsum = (None, None, None)  # Keep Pylint Happy
        if cumulative_voxels is None and voxels is None:
            raise ValueError("Either an array of voxels or cumulative voxes must be provided!")
        elif cumulative_voxels is None:
            cumulative_voxels = SimulationReformatter.calculate_cumulative_voxels(
                voxels=voxels, f_ref=f_ref, phase_ref_point=phase_ref_point
            )

        # Read base data
        uv_data = UVData()
        uv_data.read_uvfits(base_file)

        # Extract baselines
        baselines = SimulationReformatter.extract_baseline_data(uv_data=uv_data)

        # Calculate the complex visibilities
        visibilities = SimulationReformatter.convert_values_to_visibilities(
            values, baselines, cumulative_voxels=cumulative_voxels
        )

        # Inject the new visibility data
        new_uv_data = SimulationReformatter.inject_visibility_data(uv_data, visibilities)

        # Save new object to destination
        new_uv_data.write_uvfits(uvfits_file)

    save_to_uvfits_timed = FT(convert_osm_file_to_arrays, "Converted data to a UVFits file.").execute
