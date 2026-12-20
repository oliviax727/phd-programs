"""The oskar_helpers module contains a series of helper functions that handle the basic mathematical and computer methods involved in the oskareor.data module."""

# System imports
import os
import configparser as cfp
from typing import Iterable

# Mathematics and calculations
import astropy.constants as c
import astropy.units as u
import numpy as np

# Astropy extras
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.coordinates.errors import UnknownSiteException as USE
from astropy.cosmology import FlatLambdaCDM as fmodel
from astropy.cosmology import z_at_value as getz
from astropy.time import Time, TimeDelta
from astropy.units import Quantity
from astropy.io import fits

# Data handling and statistics
from scipy.stats import circmean as circmean_radians

# Proprietary software
from pyuvdata import UVData


class SKAMath:
    """Mathematical helper functions for various calculations used throughout the document. All angle units are in radians unless if otherwise specified."""

    # Retreive SKA Location from astropy server, if it fails, return the default Earth Location
    @staticmethod
    def get_ska_location() -> EarthLocation:
        """Gets the EarthLocation object for the SKA (or MWA)."""

        ska_location = None

        try:
            ska_location = EarthLocation.of_site("SKA-LOW")
        except USE:
            try:
                ska_location = EarthLocation.of_site("MWA")
            except USE:
                ska_location = EarthLocation.from_geodetic(lon=-117 * u.deg, lat=-27 * u.deg)

        return ska_location

    # Astropy time/location/coordinate locations
    SKA_REF_LOC: EarthLocation = get_ska_location()
    OBS_LEN_4HR: TimeDelta = TimeDelta(4 * u.hr)
    REF_TIME: Time = Time(val="2025-03-03T05:30:00.00", format="isot", scale="utc")
    ZENITH_530: SkyCoord = SkyCoord(ra=0 * u.deg, dec=-27 * u.deg, frame="icrs")  # SKA-Low Zenith at 5:30 am 2025-03-03
    ZERO_RADEC: SkyCoord = SkyCoord(ra=0 * u.deg, dec=0 * u.deg, frame="icrs")  # Centre RA/dec

    # Astropy unit constants
    FREQ_21CM: Quantity = 1.420405751768e9 * u.Hz
    WLEN_21CM: Quantity = (c.c / FREQ_21CM).to(u.cm)
    SIGMA_F: Quantity = (np.sqrt(c.k_B / (1.008 * c.u * WLEN_21CM**2))).to(u.Hz * u.K**-0.5)
    STATION_DIAMETER_SKA: Quantity = 38 * u.m

    # Unitless quantities
    SIGMA_F_FLOAT: float = SIGMA_F.to_value(u.Hz * u.K ** (-1 / 2))

    # Angular distance calculations in degrees
    @staticmethod
    def normalise_angle(t: float) -> float:
        """Calculate the normalised angle"""
        return (t % 360 + 180) % 360 - 180

    normalise = normalise_angle
    norm = normalise_angle

    @staticmethod
    def denormalise_angle(t: float) -> float:
        """Denormalise an angle i.e. convert to [0, 360)."""
        return (t % 360 + 360) % 360

    denormalise = denormalise_angle
    denorm = denormalise_angle

    @staticmethod
    def angle_delta(a: float, b: float) -> float:
        """Calculate the unnormalised difference between two angles."""
        return SKAMath.norm(a) - SKAMath.norm(b)

    delta = angle_delta

    @staticmethod
    def angle_difference(a: float, b: float) -> float:
        """Calculate the true difference between two angles."""
        return min(abs(SKAMath.delta(a, b)), 360 - abs(SKAMath.delta(a, b)))

    angle_difference = np.vectorize(angle_difference)
    diff = angle_difference

    @staticmethod
    def signed_angle_difference(a: float, b: float) -> float:
        """Calculate the signed difference between two angles."""
        return (
            SKAMath.norm(SKAMath.delta(a, b) - 360)
            if (SKAMath.delta(a, b)) > 180
            else ((SKAMath.delta(a, b) + 360) if SKAMath.delta(a, b) < -180 else SKAMath.delta(a, b))
        )

    signed_angle_difference = np.vectorize(signed_angle_difference)
    diff_sgn = signed_angle_difference

    # Scipy circmean function for degrees
    @staticmethod
    def circmean_deg(angles: float, bounds: tuple[float] = (0, 360)) -> float:
        """Calculate the mean using modular arithmetic, a modified version of scipy.stats.circmean."""
        return np.rad2deg(
            circmean_radians(
                np.deg2rad(angles),
                high=np.deg2rad(bounds[1]),
                low=np.deg2rad(bounds[0]),
            )
        )

    circmean = circmean_deg

    # Normal, sinusoid, and sinc functions for convenience
    @staticmethod
    def normal(x: float, mean: float = 0, var: float = 1, amp: float = np.sqrt(2 * np.pi)) -> float:
        """A simple normal distribution function."""
        return amp * np.exp(-((x - mean) ** 2) / (2 * var)) / np.sqrt(2 * np.pi * var)

    gaussian = normal

    @staticmethod
    def sinusoid(x: float, f: float = 1, ph: float = 0, amp: float = 1) -> float:
        """A simple sinusoid function."""
        return amp * np.cos(2 * np.pi * f * x + ph)

    @staticmethod
    def sinc(x: float, f: float = 1, ph: float = 0, amp: float = 1) -> float:
        """A simple sinc function."""
        return amp * np.nan_to_num(
            np.sin(2 * np.pi * f * x + ph) / (2 * np.pi * f * x + ph),
            nan=1,
            posinf=1,
            neginf=1,
        )

    # Convert FWHM to Variance and vice versa
    @staticmethod
    def full_width_at_half_maximum(x: float) -> float:
        """Calculate the FWHM from the standard deviation. Distribution is assumed as gaussian."""
        return x * 2 * np.sqrt(2 * np.log(2))

    FWHM = full_width_at_half_maximum

    @staticmethod
    def standard_deviation(x: float) -> float:
        """Calculate the standard deviation from the FWHM. Distribution is assumed as gaussian."""
        return x / (2 * np.sqrt(2 * np.log(2)))

    STDEV = standard_deviation

    # l, m, n to RA, dec
    @staticmethod
    def lm_to_radec(l: float, m: float, phase_centre: SkyCoord = ZERO_RADEC) -> list[float]:
        """Convert the l, m plane coordinates to RA and dec."""

        d0 = phase_centre.dec.to_value(u.rad)
        a0 = phase_centre.ra.to_value(u.rad)
        n = np.sqrt(1 - l**2 - m**2)

        dec = np.arcsin(m * np.cos(d0) + n * np.sin(d0))
        ra = a0 + np.arctan(l / (n * np.cos(d0) - m * np.sin(d0)))

        return (ra, dec)

    @staticmethod
    def blackman_harris_window(n: float | int, N: float | int) -> float:
        """Three-term Blackman-Harris Windowing function."""
        a0 = 0.4243801
        a1 = 0.4973406
        a2 = 0.0782793

        return a0 - a1 * np.cos(2 * np.pi * n / N) + a2 * np.cos(4 * np.pi * n / N)

    @staticmethod
    def inner_product(f: np.ndarray, g: np.ndarray, x: np.ndarray = None) -> float:
        """Calculates the inner product of two discrete real-valued functions. Assumes that the array of f(x) and g(x) values lie on the same basis."""
        return np.trapz(f * g, x)

    @staticmethod
    def function_inner_product(fx: np.ndarray, gx: np.ndarray, fy: np.ndarray, gy: np.ndarray) -> float:
        """Calculates the inner product of any two discrete real-valued functions."""

        f_dot_g = float("NaN")

        # If fx and gx are the same then this becomes trivial, if not then combine x and interpolate y first
        if np.array_equal(fx, gx):
            f_dot_g = SKAMath.inner_product(fy, gy, fx)
        else:
            lo, hi = max(fx.min(), gx.min()), min(fx.max(), gx.max())
            x = np.union1d(fx, gx)
            x = x[(x >= lo) & (x <= hi)]  # Isolate to within overap of both functions

            f = np.interp(x, fx, fy)
            g = np.interp(x, gx, gy)

            f_dot_g = SKAMath.inner_product(f, g, x)

        return f_dot_g

    @staticmethod
    def brightness_temperature_to_flux(tb: float, fxy: float, dtheta: float, dphi: float) -> float:
        """Given the temperature, frequency, and angular size in both sky directions, calculate the luminosity in Jy.

        :param tb: The brightness temperature. Must be provided in Kelvin.
        :param fxy: The frequency of emission. Must be provided in units of Hertz.
        :param dtheta: The first specified angular diameter. Perpendicular to the first. Must be provided in units of Radians.
        :param dphi: The second specified angular diameter. Perpendicular to the first. Must be provided in units of Radians.

        :return fv: The flux corresponding to the brightness temperature. In units of Jansky.
        """

        # Calculate pixelated luminosity
        fv = 2 * c.k_B.si.value * fxy**2 * tb * (dtheta * dphi) / c.c.si.value**2

        return fv * 1e26  # Converts to Jansky

    @staticmethod
    def flux_to_brightness_temperature(fv: float, fxy: float, dtheta: float, dphi: float) -> float:
        """Given the stokes I flux in Jansky, frequency, and angular size in both sky directions, calculate the brightness temperature in Kelvin.

        :param fv: The flux corresponding to the brightness temperature. In units of Jansky.
        :param fxy: The frequency of emission. Must be provided in units of Hertz.
        :param dtheta: The first specified angular diameter. Perpendicular to the first. Must be provided in units of Radians.
        :param dphi: The second specified angular diameter. Perpendicular to the first. Must be provided in units of Radians.

        :return tb: The brightness temperature. Must be provided in Kelvin.
        """

        # Calculate pixelated luminosity
        Iv = fv / 1e26  # Converts from Jansky
        tb = c.c.si.value**2 * Iv / (2 * c.k_B.si.value * fxy**2 * (dtheta * dphi))

        return tb

    @staticmethod
    def baseline_meters(d: float, f: float) -> float:
        """Convert a distance in units of wavelength to metres. Assumes SI units."""
        return d * c.c.si.value / f

    @staticmethod
    def baseline_wavelengths(d: float, f: float) -> float:
        """Convert a distance in units of metres to wavelengths. Assumes SI units."""
        return d * f / c.c.si.value

    @staticmethod
    def beam_flux_to_brightness_temperature(
        Fv: np.ndarray[float], fxy: float, Dmax: float, is_metres: bool = True, true_mean: float = None
    ) -> np.ndarray[float]:
        """Given the stokes I fluxes of a channel in Jansky per beam, frequency, array size, and intended means, calculate the offset brightness temperature in Kelvin.

        :param Fv: The channel of observed flux values. In units of Jansky per beam.
        :param fxy: The frequency of the channel. Must be provided in units of Hertz.
        :param Dmax: The size of the telescope array. Must be provided in units of Metres or Wavelengths.
        :param is_metres: Whether the provided Dmax value is in units of wavelengths or metres.
        :param true_mean: The true mean of the channel in Kelvin, if None then don't offset values.

        :return tb: The brightness temperature. Must be provided in Kelvin.
        """
        
        # Convert antenna array size to beam radius
        if is_metres:
            Dmax = SKAMath.baseline_wavelengths(Dmax, fxy)
        R_beam = np.arcsin(1.22 / Dmax) / 2

        # Calculate solid angle per beam
        sigma_beam = np.pi * R_beam**2

        # Convert Fv to brightness temperatures
        Tb = (lambda fv: SKAMath.flux_to_brightness_temperature(fv=fv, fxy=fxy, dtheta=sigma_beam, dphi=1.0))(Fv)

        # Offset data by required amount and return
        return Tb - (Tb.mean() - true_mean)

    @staticmethod
    def brightness_temperature_to_linewidth(tb: float) -> float:
        """Takes the brightness temperature emission. Assumes that the kinetic gas temperature is coupled with the spin temperature and the brightness temperature (generally correct for z < 25).

        :param tb: The brightness temperature. Must be provided in Kelvin.

        :return linewidth: The flux corresponding to the brightness temperature. In units of Jansky.
        """

        # Calculate linewidth in Hz
        return (tb**0.5) * SKAMath.SIGMA_F_FLOAT


class EoRCosmology:
    """Defines a specific cosmological model for other classes to refer to. Assumes a flat universe.

    :param h0 (Quantity): The Hubble constant.
    :param omega_m_0 (float): The dimensionless matter density.
    :param omega_b_0 (float): The dimensionless baryonic matter density.
    :param cosmo (EoRCosmology): The cosmological ΛCDM model.
    """

    def __init__(self, h0: Quantity = 67.66 * u.km / u.s / u.Mpc, omega_m_0: float = 0.31, omega_b_0: float = 0.048):
        self.h0 = h0.to(u.km / u.s / u.Mpc)  # Set Hubble Constant to 100 h, with h being dimensionless hubble parameter
        self.omega_m_0 = omega_m_0
        self.omega_b_0 = omega_b_0
        self.cosmo = fmodel(H0=h0, Om0=omega_m_0, Ob0=omega_b_0)  # Flat ΛCDM model
        self.little_h = self.h0.to_value(u.km / u.s / u.Mpc) / 100

    # Redshift to comoving distance
    def z_to_dz(self, z: float) -> Quantity:
        """Convert redshift to comoving distance."""
        return self.cosmo.comoving_distance(z)

    # Comoving distance to redshift
    def dz_to_z(self, dz: Quantity) -> float:
        """Convert comoving distance to redshift."""
        return getz(self.cosmo.comoving_distance, dz).value

    # Redshift to frequency in GHz
    @staticmethod
    def z_to_f(z: Quantity, f0: Quantity = SKAMath.FREQ_21CM) -> Quantity:
        """Convert redshift to frequency. By default it assumes that the start frequency is the 21 cm line."""
        return f0 / (z + 1)

    # Frequency in GHz to redshift
    @staticmethod
    def f_to_z(f: Quantity, f0: Quantity = SKAMath.FREQ_21CM) -> Quantity:
        """Convert frequency to redshift. By default it assumes that the start frequency is the 21 cm line."""
        return (f0 / f) - 1

    # FoV at z
    @staticmethod
    def fov_at_z(z: float) -> Quantity:
        """Calculates the field of view at a redshift z using the Airy Disk 1st minimum."""
        return (u.rad * 1.22 * c.c / EoRCosmology.z_to_f(z) / SKAMath.STATION_DIAMETER_SKA).to(u.deg)

    # Foreground wedge gradient at z
    def foreground_wedge_gradient(self, z: float = 5.5) -> Quantity:
        """Evaluates the gradient of the foreground wedge."""
        dz = self.z_to_dz(z)
        fov = self.fov_at_z(z)
        Hz = self.cosmo.efunc(z) * self.h0

        mz = (np.sin(fov) * dz * Hz / (c.c * (1 + z))).to(u.dimensionless_unscaled)

        return mz

    # Foreground wedge at z
    def foreground_wedge(self, k_perp: np.ndarray, k_para: np.ndarray, z: float = 5.5) -> tuple[np.ndarray, Quantity]:
        """Filter for discriminating out k-modes in the foreground. Assumes units of cMpc."""

        mz = self.foreground_wedge_gradient(z).value
        k_compare = mz * k_perp

        return (k_para >= k_compare).astype(int), mz

    @staticmethod
    def baseline_meters(d: float, z: float) -> Quantity:
        """Convert a distance in units of wavelength to metres."""
        return SKAMath.baseline_meters(d, EoRCosmology.z_to_f(z).to_value(u.Hz)) * u.m

    @staticmethod
    def baseline_wavelengths(d: Quantity, z: float) -> float:
        """Convert a distance in units of metres to wavelengths."""
        return SKAMath.baseline_wavelengths(d.to_value(u.m), EoRCosmology.z_to_f(z).to_value(u.Hz))


class FileManager:
    """The FileManager class contains helper functions specifically relating to directory and file management, as well as the conversion of files."""

    @staticmethod
    def read_fits_to_array(file):
        """Reads a FITS observation image file (outputted by OSKAR) and produces an array of pixel values.

        :param file: The location of the FITS image file.

        :return data: The fits image as a 3-dimensional numpy array.
        """

        data = np.zeros((512, 512, 1024))

        with fits.open(file) as hdul:
            data = np.flip(np.moveaxis(hdul[0].data, 0, -1), -1)

        return data

    @staticmethod
    def convert_ms_to_uvfits(ms_dir, uvfits_file):
        """Converts a CASA Measurement Set outputted from OSKAR into a uvfits file for CHIPS to analyse unadulterated.

        :param ms_dir: The CASA measurement set directory to convert.
        :param uvfits_file: The output target uvfits file.
        """

        uv = UVData()
        uv.read_ms(ms_dir, ignore_single_chan=False)
        uv.write_uvfits(uvfits_file)

    @staticmethod
    def expand_path(path: str, allow_empty: bool = True) -> str:
        """Expands a filepath to produce an absolute path."""
        if path != "":
            return os.path.abspath(os.path.expanduser(os.path.expandvars(path)))

        if allow_empty:
            return ""

        raise ValueError("Cannot expand an empty path string.")

    @staticmethod
    def dir_list_sorted(dir_: str) -> str:
        """Retreives a frequency-sorted list of OSM or FITS file names from a given directory."""

        files = np.array(os.listdir(dir_))

        for file in files:
            if "_osm.fits" in file:
                files = files[files != file]

        sort_type = [("file", "O"), ("num", int)]

        sorted_files, _ = zip(
            *np.sort(
                np.array(
                    list(map(lambda x: (x, int(x.split(".")[1].split("_")[0])), files)),
                    dtype=sort_type,
                ),
                order="num",
            )
        )

        return sorted_files

    @staticmethod
    def find_replace_line(file_name: str, find_line: str, replace_line: str):
        """Replace a given line in a settings.ini file given the line is equal to a special string.

        :param file (str): The file to perform the find-and-replace.
        :param find_line (str): The special keyword to trigger a replace.
        :param replace_line (str): The line to replace the preset.
        """

        with open(FileManager.expand_path(file_name), "r", encoding="utf-8") as file:
            lines = file.readlines()

        with open(FileManager.expand_path(file_name), "w", encoding="utf-8") as file:
            for line in lines:
                if line.startswith(find_line):
                    file.write(replace_line + "\n")
                else:
                    file.write(line)

    @staticmethod
    def read_settings_to_dictionary(file: str) -> dict:
        """Convert a settings ini file into a dictionary using configparser.

        :param file (str): The specific ini file to read.

        :return settings_dict (dict): The settings in the form of a dictionary.
        """

        config = cfp.ConfigParser()
        with open(FileManager.expand_path(file), encoding="utf-8") as filestream:
            config.read_file(filestream)

        return {s: dict(config.items(s)) for s in config.sections()}

    @staticmethod
    def save_settings_from_dictionary(file: str, settings_dict: dict):
        """Save a dictionary contents as an ini file using configparser.

        :param file (str): The specific ini file to save the data to.
        :param settings_dict (dict): The settings in the form of a dictionary.
        """

        config = cfp.ConfigParser()
        config.read_dict(settings_dict)

        with open(FileManager.expand_path(file), "w", encoding="utf-8") as settings_file:
            config.write(settings_file, space_around_delimiters=False)


class SKAString:
    """The SKAString class handles string and list manipulation."""

    @staticmethod
    def recase_iterable(iterable: Iterable[str], lower: bool = True) -> Iterable[str]:
        """Makes every string in an iterable lower case then turns it back into the iterable object."""

        iter_type = type(iterable)
        map_obj = map(lambda s: s.lower() if lower else s.upper(), iterable)

        return iter_type(map_obj)

    @staticmethod
    def print_list(arr: Iterable, seperator: str = ", ", buffer: str = " ") -> str:
        """Prints a stringified and beautified version of a list."""
        return "[" + buffer + seperator.join(str(arr)) + buffer + "]"

    @staticmethod
    def split_arr(arrstr: str, delimiter: str = ",", padding: int = 1) -> list:
        """Parses a string into a list."""
        return arrstr[padding:-padding].split(delimiter)

    @staticmethod
    def split_arr_np(
        arrstr: str,
        delimiter: str = ",",
        padding: int = 1,
        dtype: np.dtype | str = np.object_,
    ) -> np.ndarray:
        """Parses a string into a numpy array."""
        return np.array(SKAString.split_arr(arrstr, delimiter, padding), dtype=dtype)

    @staticmethod
    def generate(start: np.number = 0, step: np.number = 1, num: int = 1) -> np.ndarray:
        """Create an array of linearly-increasing consecutive entries with a defined start, step size, and step count. Similar to np.linspace and np.arrange."""
        return start + np.arange(0, num) * step

    @staticmethod
    def mean_bins(arr: np.ndarray, axis: int = 0) -> np.ndarray:
        """Calculate the arithmetic mean between each point along an array axis. Reduces the array dimension by 1 in the specified axis."""
        return np.apply_along_axis(func1d=(lambda ax: (ax[1:] + ax[:-1]) / 2), arr=arr, axis=axis)


# TODO: Type-guard everything
