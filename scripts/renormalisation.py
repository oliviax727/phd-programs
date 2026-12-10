#!.venv/bin/python

# Import python modules
import os
import sys
import numpy as np
from matplotlib import pyplot as plt, colors
from astropy import units as u, constants as c
from astropy.cosmology import FlatLambdaCDM as fmodel, z_at_value as getz
import h5py

# import py21cmfast as p21c
import json
from astropy.io import fits

from scipy import stats

# Import local oskareor models
sys.path.append("..")
from oskareor.skalow_calc import SKAMath as omath, EoRCosmology as Cosmo, FileManager as ofmg

# Import the h5 File Data
path = ofmg.expand_path("~/oskareor.data/simulations/project1/fiducial_lightcone_simulation.h5")
file = h5py.File(path)
h5py_data = np.array(file["lightcones"]["brightness_temp"])
dist = np.array(file["lightcone_distances"])
inpd = file["InputParameters"]

# Import the fits file data
fits_data = h5py_data
with fits.open("~/oskareor.data/oskar.data/fiducial/fiducial_datacube.fits") as hdul:
    fits_data = np.flip(np.moveaxis(hdul[0].data, 0, -1), -1)


# Convert hdf5 inputs to dict
def hdf5_to_dict(grp):
    """Load all data from an HDF5 Group into a dict.

    Essentially the same as toml.load() but for HDF5.
    """
    out = dict(grp.attrs)

    for k, v in grp.items():
        if isinstance(v, h5py.Group):
            out[k] = hdf5_to_dict(v)
        else:
            out[k] = v[()]

    return out


inpd = hdf5_to_dict(inpd)

# Get cosmology data and use to convert temps, assumes realignment to frequency bins

# FIXME: Decide on renormalisation method

cosmo = Cosmo(
    inpd["cosmo_params"]["hlittle"] * 100 * u.km / u.s / u.Mpc, inpd["cosmo_params"]["OMm"], inpd["cosmo_params"]["OMb"]
).cosmo
btzs = getz(cosmo.comoving_distance, dist * u.Mpc).to_value()

frqs = 1.420e9 / (btzs + 1)

strs = np.arctan(2 / dist)
