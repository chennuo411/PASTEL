"""Importable BAGPIPES worker functions for PASTEL multiprocessing.

These functions live in a normal Python module so ProcessPoolExecutor can
pickle/import them when PASTEL is run from the command line package.
"""

from __future__ import annotations

import contextlib
import os
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.table import Table
from astropy.cosmology import Planck18 as cosmo



def get_bagpipes_age_upper(z):
    """
    Return BAGPIPES maximum age in Gyr.
    The maximum age is set by the age of the Universe at redshift z.
    The value is floored to one decimal place:
        3.12 -> 3.1
        5.98 -> 5.9
    This avoids allowing stellar ages older than the Universe.
    """
    age_universe = cosmo.age(float(z)).value  # Gyr
    age_upper = np.floor(age_universe * 10.0) / 10.0
    if age_upper <= 0.003:
        age_upper = 0.0031
    return float(age_upper)


def build_bagpipes_fit_dict(z, model_type):
    age_upper = get_bagpipes_age_upper(z)
    if model_type == "csfh":
        const = {
            "age_min": 0.,
            "age_max": (0.003, age_upper),
            "age_max_prior": "log_10",
            "massformed": (1.0, 12.0),
            "metallicity": 0.2
        }
        dust = {"type": "Calzetti", "Av": (0.0, 4.0)}
        nebular = {"logU": (-4.0, -0.5)}
        return {
            "redshift": float(z),
            "constant": const,
            "dust": dust,
            "nebular": nebular
        }

    elif model_type == "delayed":
        delayed = {
            "age": (0.003, age_upper),
            "tau": (0.01, 10.0),
            "age_prior": "log_10",
            "tau_prior": "log_10",
            "massformed": (1.0, 12.0),
            "metallicity": 0.2
        }
        dust = {"type": "Calzetti", "Av": (0.0, 4.0)}
        nebular = {"logU": (-4.0, -0.5)}
        return {
            "redshift": float(z),
            "delayed": delayed,
            "dust": dust,
            "nebular": nebular
        }

    else:
        raise ValueError(f"Unknown BAGPIPES model_type: {model_type}")


def make_bagpipe_catalog_from_cigale(cigale_input, bagpipe_input):
    with open(cigale_input, "r") as f:
        comment = f.readline().lstrip("# ").strip()
    colnames = comment.split()

    df = pd.read_csv(
        cigale_input,
        sep=r"\s+",
        comment="#",
        header=None,
        names=colnames,
        engine="python",
    )

    cols_to_convert = df.columns[4:]
    df[cols_to_convert] = df[cols_to_convert] * 1e3

    with open(bagpipe_input, "w") as f:
        f.write("# " + " ".join(colnames) + "\n")
        df.to_csv(
            f,
            sep=" ",
            index=False,
            header=False,
            float_format="%.6e",
            na_rep="-99",
        )


def get_filters_from_bagpipe_catalog(catfile):
    with open(catfile, "r") as f:
        comment = f.readline().lstrip("# ").strip()

    colnames = comment.split()
    phot_cols = colnames[4:]
    flux_cols = [c for c in phot_cols if not c.endswith("_err")]

    filter_names = []
    for c in flux_cols:
        if c.startswith("jwst.nircam."):
            filter_names.append(c.replace("jwst.nircam.", ""))
        elif c in [
            "hst.acs.wfc.F435W",
            "hst.acs.wfc.F606W",
            "hst.acs.wfc.F814W",
        ]:
            filter_names.append(c.replace("hst.acs.wfc.", ""))
        else:
            print(f"WARNING: cannot map BAGPIPE filter column: {c}")

    return filter_names


def write_bagpipes_filter_list(filter_names, outfile, bagpipes_filter_root):
    missing = []
    lines = []

    for f in filter_names:
        filtfile = os.path.join(bagpipes_filter_root, f"{f}.dat")
        if os.path.exists(filtfile):
            lines.append(filtfile)
        else:
            missing.append(f)

    if len(missing) > 0:
        raise FileNotFoundError(f"Missing Bagpipes filter files for: {missing}")

    with open(outfile, "w") as fh:
        for line in lines:
            fh.write(line + "\n")


def make_bagpipe_loader(catfile, bagpipes_snr_cap):
    def load_obj(ID):
        arr = np.loadtxt(catfile, skiprows=1, ndmin=2)
        row = int(ID)

        phot_arr = arr[row, 4:]
        fluxes = phot_arr[0::2]
        fluxerrs = phot_arr[1::2]
        phot = np.vstack([fluxes, fluxerrs]).T

        bad = (
            (phot[:, 0] <= 0)
            | (phot[:, 1] <= 0)
            | np.isnan(phot[:, 0])
            | np.isnan(phot[:, 1])
        )
        phot[bad] = [0.0, 9.9e99]

        snr = phot[:, 0] / phot[:, 1]
        high = snr > bagpipes_snr_cap
        phot[high, 1] = phot[high, 0] / bagpipes_snr_cap

        return phot

    return load_obj


def fit_one_bagpipe_worker(args):
    """Run BAGPIPES for one galaxy.

    This function is importable as ``pastel.bagpipe_worker.fit_one_bagpipe_worker``
    and therefore works with ProcessPoolExecutor.
    """

    galid = args["galid"]
    zobj = args["zobj"]
    obj_prefix = args["obj_prefix"]
    subfolder = args["subfolder"]
    cigalerundir = args["cigalerundir"]
    bagpiperundir = args["bagpiperundir"]
    bag_model_type = args["bag_model_type"]
    bagpipes_filter_root = args["bagpipes_filter_root"]
    bagpipes_snr_cap = args["bagpipes_snr_cap"]
    make_bagpipe_catalog = args["make_bagpipe_catalog"]
    quiet_mode = args["quiet_mode"]

    obj_folder = obj_prefix + "_" + str(galid)

    cigale_workdir = Path(cigalerundir) / subfolder / obj_folder
    bagpipe_workdir = Path(bagpiperundir) / subfolder / obj_folder
    bagpipe_workdir.mkdir(parents=True, exist_ok=True)

    cigale_input = cigale_workdir / f"{obj_prefix}_{galid}_pastel.dat"
    bagpipe_input = bagpipe_workdir / f"{obj_prefix}_{galid}_pastel.dat"

    if make_bagpipe_catalog:
        if not cigale_input.exists():
            raise FileNotFoundError(f"Missing CIGALE catalog: {cigale_input}")
        make_bagpipe_catalog_from_cigale(cigale_input, bagpipe_input)

    if not bagpipe_input.exists():
        raise FileNotFoundError(f"Missing BAGPIPE input catalog: {bagpipe_input}")

    filter_names = get_filters_from_bagpipe_catalog(bagpipe_input)
    filter_list_file = bagpipe_workdir / "bagpipes_filter_list.txt"
    write_bagpipes_filter_list(filter_names, filter_list_file, bagpipes_filter_root)

    bagpipes_filt_list = np.loadtxt(filter_list_file, dtype=str)
    bagpipes_filt_list = np.atleast_1d(bagpipes_filt_list)

    galtable = Table.read(bagpipe_input, format="ascii")
    IDs = np.arange(len(galtable))

    fit_dict = build_bagpipes_fit_dict(zobj, bag_model_type)
    load_fn = make_bagpipe_loader(str(bagpipe_input), bagpipes_snr_cap)

    bagpipe_root = Path(bagpiperundir) / subfolder
    run_name = f"{subfolder}_{obj_folder}"

    old_cwd = os.getcwd()
    os.chdir(str(bagpipe_root))
    try:
        import bagpipes as pipes
        os.makedirs("pipes", exist_ok=True)
        os.makedirs("pipes/posterior", exist_ok=True)
        os.makedirs("pipes/cats", exist_ok=True)
        os.makedirs("pipes/plots", exist_ok=True)

        fit_cat = pipes.fit_catalogue(
            IDs,
            fit_dict,
            load_fn,
            spectrum_exists=False,
            cat_filt_list=bagpipes_filt_list,
            run=run_name,
        )

        if quiet_mode:
            with open(os.devnull, "w") as fnull:
                with contextlib.redirect_stdout(fnull), contextlib.redirect_stderr(fnull):
                    fit_cat.fit(verbose=False)
        else:
            fit_cat.fit(verbose=False)

    finally:
        os.chdir(old_cwd)

    return galid
