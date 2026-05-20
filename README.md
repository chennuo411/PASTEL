# PASTEL v1.00

PASTEL is a pixel-resolved SED-fitting workflow.

Each pipeline step is executed in one shared namespace, so the behavior stays close to the tested notebook.

## Recommended installation

From the package folder:

```
cd PASTEL_v1.00
pip install -e .
```
```
pip uninstall pastel-sed
```


## Create a config file

```
pastel-init pastel_config.py
```

Then edit only `pastel_config.py`, especially:

```python
catname = "..."
homedir = "..."
imagedir = "..."
user_filternum = [...]
rgbfilter = [...]
pixel_scale = ...
sn_thresh = ...
min_pix = ...
sfh_mode = "CSFH"/"delayed"
projectname = []
```

## Run steps

List available steps:

```
pastel --list-steps
```

Run one step:

```
pastel pastel_config.py cutout
```

Run several steps:

```
pastel pastel_config.py cutout make_kernels psf_convolution rgb pixel_selection
```

Run the main photometry/preparation workflow:

```
pastel pastel_config.py prepare_photometry
```

`prepare_photometry` means:

```text
cutout -> make_kernels -> psf_convolution -> rgb -> pixel_selection -> prepare_cigale -> prepare_bagpipe
```

Run the SED-fitting/output workflow:

```
pastel pastel_config.py run_sed_all
```

`run_sed_all` means:

```text
run_cigale -> -> sed_output  -> emline_filter -> emline_output -> plot_emline
```

Note: Bagpipe running is isolated from `run_sed_all`
You can still run fitting/output steps separately:

```
pastel pastel_config.py run_cigale
pastel pastel_config.py run_bagpipe
pastel pastel_config.py sed_output
pastel pastel_config.py emline_output
pastel pastel_config.py plot_emline
```


## Bundled resources

The package includes these resources inside `pastel/resources/`:

```text
bagpipes_filter/
kernels/
nebular/
psf_library/
```

## The cutout stamp
The default size of cutout stamp is 3"x3".

## Important FITS note
For large mosaics, use uncompressed `.fits` files.

## Notes about optional software
CIGALE and BAGPIPES are not installed automatically by this package. They should be installed in your preferred environment if you run those steps.

For CIGALE, the current run block can still call an external conda environment, for example:
```
use_conda_env_for_cigale = True
cigale_env_name = "cigale2025"
```
(Default: use_conda_env_for_cigale = False in /PASTEL_v1.00/src/pastel/steps/run_cigale.py)

For BAGPIPES, run it in an environment where `import bagpipes` works.


