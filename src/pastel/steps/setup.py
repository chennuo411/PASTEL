"Work/Imaging Folder (black-box run: normally no need to edit below)"

# =========================================================
# Locate PASTEL code/package folder
# =========================================================
def find_pastel_code_dir():
    """
    Return the PASTEL resource folder.

    In the installable package, resources are stored inside:
        pastel/resources/

    In notebook/source-folder use, this function can still find a local
    PASTEL folder containing:
        kernels/
        nebular/line_wavelengths.dat
        bagpipes_filter/
    """

    # 0. Installed-package resource folder, supplied by pastel.runner.
    try:
        resource_dir = os.path.abspath(PASTEL_RESOURCE_DIR)
        has_kernels = os.path.isdir(os.path.join(resource_dir, "kernels"))
        has_nebular = os.path.exists(os.path.join(resource_dir, "nebular", "line_wavelengths.dat"))
        has_bagpipes = os.path.isdir(os.path.join(resource_dir, "bagpipes_filter"))
        if has_kernels and has_nebular and has_bagpipes:
            return resource_dir
    except Exception:
        pass

    candidates = []

    # 1. If catname is inside the PASTEL source folder, use its directory.
    #    This works for sample_BEACON.cat, sample_PRIMER_uds.cat, etc.
    try:
        candidates.append(os.path.dirname(os.path.abspath(catname)))
    except Exception:
        pass

    # 2. If running as a .py file/package, use the file location.
    try:
        candidates.append(os.path.dirname(os.path.abspath(__file__)))
    except NameError:
        pass

    # 3. Current working directory and parents.
    cwd = os.path.abspath(os.getcwd())
    candidates.append(cwd)

    parent = cwd
    for _ in range(5):
        parent = os.path.dirname(parent)
        candidates.append(parent)

    # 4. Search one level below likely parents, useful if notebook is in jpfile
    #    and PASTEL is a sibling folder under /Users/.../research/.
    for base in list(candidates):
        try:
            candidates.append(os.path.join(base, "PASTEL"))
        except Exception:
            pass

    checked = []
    for cand in candidates:
        if cand is None:
            continue

        cand = os.path.abspath(cand)
        if cand in checked:
            continue
        checked.append(cand)

        has_kernels = os.path.isdir(os.path.join(cand, "kernels"))
        has_nebular = os.path.exists(os.path.join(cand, "nebular", "line_wavelengths.dat"))
        has_bagpipes = os.path.isdir(os.path.join(cand, "bagpipes_filter"))

        # Require all package resources to avoid accidentally choosing jpfile.
        if has_kernels and has_nebular and has_bagpipes:
            return cand

    raise FileNotFoundError(
        "Cannot find the PASTEL code/package folder.\n"
        "Expected a folder containing all of these resources:\n"
        "  kernels/\n"
        "  nebular/line_wavelengths.dat\n"
        "  bagpipes_filter/\n\n"
        "Please run from the PASTEL folder or make sure catname points to a sample catalog inside PASTEL."
    )


pastel_code_dir = find_pastel_code_dir()
print("pastel_code_dir =", pastel_code_dir)



# =========================================================
# Skip / overwrite controls
# =========================================================
# If True, skip an object/step when the expected output already exists.
# If False, recompute and overwrite/remake existing outputs.
skip_existing_cutouts = False
skip_existing_convolved = False
skip_existing_rgb = False
skip_existing_pixel_catalog = False

skip_existing_cigale_prepare = False
skip_existing_bagpipe_prepare = False

skip_existing_cigale_run = True
skip_existing_bagpipe_run = True

skip_existing_sed_output = False
skip_existing_emline_output = True
skip_existing_emline_plot = False

# =========================================================
# Convert cutout size from arcsec to odd integer pixels
# =========================================================
cutout_arcsec = 3.0  # arcsec
cutoutsize = int(round(cutout_arcsec / pixel_scale))

# force odd integer to keep a unique central pixel
if cutoutsize % 2 == 0:
    cutoutsize += 1

print("cutout_arcsec =", cutout_arcsec, "arcsec")
print("pixel_scale   =", pixel_scale, "arcsec/pixel")
print("cutoutsize    =", cutoutsize, "pixels")

# =========================================================
# Resolve projectname from catalog first, then fallback to manual input
# =========================================================
catcheck = Table.read(catname, format='ascii')

manual_project = None
manual_tile = ""

if 'projectname' in globals() and projectname is not None:
    if len(projectname) > 0:
        manual_project = projectname[0]
    if len(projectname) > 1:
        manual_tile = projectname[1]

catalog_project = None
catalog_tile = ""

# ---- project from catalog: priority ----
for pcol in ['project', 'proposal']:
    if pcol in catcheck.colnames:
        vals = np.array(catcheck[pcol]).astype(str)
        vals = [
            v.strip() for v in vals
            if str(v).strip() not in ['', 'nan', 'None', '--']
        ]
        uniq = list(dict.fromkeys(vals))

        if len(uniq) > 0:
            if len(uniq) > 1:
                print(f"WARNING: multiple values found in catalog column '{pcol}':", uniq)
                print("Use the first one as global project:", uniq[0])
                print("If needed, object-level tile/field will still be used later.")
            catalog_project = uniq[0]
            break

# ---- tile / field from catalog: optional ----
for tcol in ['tile', 'field']:
    if tcol in catcheck.colnames:
        vals = np.array(catcheck[tcol]).astype(str)
        vals = [
            v.strip() for v in vals
            if str(v).strip() not in ['', 'nan', 'None', '--']
        ]
        uniq = list(dict.fromkeys(vals))

        if len(uniq) > 0:
            if len(uniq) > 1:
                print(f"WARNING: multiple values found in catalog column '{tcol}':", uniq)
                print("Object-level tile/field will be used later when needed.")
            catalog_tile = uniq[0]
            break

# ---- final project ----
final_project = catalog_project if catalog_project is not None else manual_project

if final_project is None:
    raise ValueError(
        "No project name found. Please either:\n"
        "1) add column 'project' or 'projectname' in the catalog, or\n"
        "2) set projectname[0] by hand."
    )

# ---- final tile / field: optional, can be blank ----
final_tile = catalog_tile if catalog_tile not in ["", None] else manual_tile
if final_tile is None:
    final_tile = ""

projectname = [str(final_project), str(final_tile)]

if projectname[1] == "":
    print("Final projectname =", projectname[0])
else:
    print("Final projectname =", projectname)

# =========================================================
# General object-level prefix helper
# =========================================================
def get_object_field_tag(projectname, cat, i):
    """
    Return object-level field/tile name.

    Priority:
    1. catalog column 'tile'
    2. catalog column 'field'
    3. projectname[1]
    4. blank string
    """
    for col in ['tile', 'field']:
        if col in cat.colnames:
            val = str(cat[col][i]).strip()
            if val not in ['', 'nan', 'None', '--']:
                return val

    if len(projectname) > 1:
        val = str(projectname[1]).strip()
        if val not in ['', 'nan', 'None', '--']:
            return val

    return ""


def get_object_prefix(projectname, cat, i):
    """
    Return object-level prefix.

    Examples:
        JADES_ZF-CDFS
        PRIMER_uds
        COSMOSWEB_A4
        BEACON_1420+5253
        UNCOVER
    """
    field_tag = get_object_field_tag(projectname, cat, i)

    if field_tag == "":
        return str(projectname[0])
    else:
        return str(projectname[0]) + "_" + field_tag


def get_object_folder(projectname, cat, i):
    """
    Return object-level folder/file root.

    Examples:
        PRIMER_uds_753289
        COSMOSWEB_A4_753289
        UNCOVER_753289
    """
    galid = cat['id'][i]
    return get_object_prefix(projectname, cat, i) + "_" + str(galid)

# =========================================================
# Project helpers
# =========================================================
def is_known_project(projectname):
    known = ["JADES", "PRIMER", "COSMOSWEB", "BEACON"]
    return str(projectname[0]).upper() in known


def get_validation_field_key(projectname):
    """
    Field key only for survey_filters validation.

    For PRIMER:
        accepts 'uds', 'ZF-UDS', 'PRIMER_UDS'
        accepts 'cosmos', 'ZF-COSMOS', 'PRIMER_COSMOS'
    """
    project_key = str(projectname[0]).upper()

    if len(projectname) > 1:
        field_raw = str(projectname[1]).lower()
    else:
        field_raw = ""

    if project_key == "PRIMER":
        if "uds" in field_raw:
            return "uds"
        if "cosmos" in field_raw:
            return "cosmos"
        raise ValueError(
            f"Cannot understand PRIMER field from projectname[1]={projectname[1]}. "
            "Please use a value containing 'uds' or 'cosmos'."
        )

    return None


def get_primer_field(projectname):
    """
    Normalized PRIMER field name for image loading.
    """
    field = str(projectname[1]).lower()

    if "uds" in field:
        return "uds"
    if "cosmos" in field:
        return "cosmos"

    raise ValueError(
        f"Cannot understand PRIMER field from projectname[1]={projectname[1]}. "
        "Please use something containing 'uds' or 'cosmos'."
    )

# =========================================================
# Work / folder setting
# =========================================================
# IMPORTANT:
# homedir is USER-DEFINED in the configuration block.
# It is NOT automatically generated from projectname.
# projectname is only used for naming files/folders and survey logic.
if 'homedir' not in globals():
    raise ValueError(
        "homedir is not defined. Please define homedir in the Configuration File block."
    )

sample_tag = projectname[0] if projectname[1] == "" else projectname[0] + "_" + projectname[1]

cigalerundir = homedir + '/cigale_run/'
bagpiperundir = homedir + '/bagpipe_run/'

# PSF kernels are saved inside homedir
kernerdir = homedir + '/psf_kernels/'

print("Sample tag =", sample_tag)
print("homedir    =", homedir)
print("cigalerundir  =", cigalerundir)
print("bagpiperundir =", bagpiperundir)
print("kernerdir     =", kernerdir)


def get_final_sedfitting_path():
    return os.path.join(homedir, f"Final_{sample_tag}_sedfitting.cat")

# =========================================================
# Custom / other-field image auto-search
# =========================================================
def find_custom_image_file(filt, kind="sci"):
    """
    Automatically search an image file for custom/other fields.

    kind = "sci":
        search filenames containing filter name and sci/science/drz/drc

    kind = "err":
        search filenames containing filter name and err/rms/wht/weight

    This is used only when projectname[0] is not:
        JADES / PRIMER / COSMOSWEB / BEACON

    Examples it can find:
        abell2744clu-grizli-v7.2-f335m-clear_drc_sci.fits
        abell2744clu-grizli-v7.2-f335m-clear_drc_wht.fits
        f335m_sci.fits
        F335M_err.fits
    """
    filt_upper = str(filt).upper()
    filt_lower = str(filt).lower()

    all_files = []
    for ext in ["*.fits", "*.fit", "*.fits.gz"]:
        all_files.extend(glob.glob(os.path.join(imagedir, ext)))

    if len(all_files) == 0:
        raise FileNotFoundError(f"No FITS files found in imagedir: {imagedir}")

    # Must contain filter name
    filter_matches = []
    for fpath in all_files:
        base = os.path.basename(fpath)
        base_low = base.lower()

        if (filt_lower in base_low) or (filt_upper.lower() in base_low):
            filter_matches.append(fpath)

    if len(filter_matches) == 0:
        raise FileNotFoundError(
            f"No FITS file found for filter {filt} in {imagedir}. "
            f"Filename must contain {filt}."
        )

    if kind == "sci":
        # prefer explicit science files
        keywords_priority = [
            ["sci"],
            ["science"],
            ["drz"],
            ["drc"],
        ]
        reject_words = ["err", "rms", "wht", "weight", "var", "ivar"]
    elif kind == "err":
        keywords_priority = [
            ["err"],
            ["rms"],
            ["wht"],
            ["weight"],
            ["var"],
        ]
        reject_words = []
    else:
        raise ValueError("kind must be 'sci' or 'err'.")

    candidates = []

    for key_group in keywords_priority:
        this_group = []

        for fpath in filter_matches:
            base_low = os.path.basename(fpath).lower()

            has_key = all(k in base_low for k in key_group)
            has_reject = any(r in base_low for r in reject_words)

            if has_key and not has_reject:
                this_group.append(fpath)

        if len(this_group) > 0:
            candidates = sorted(this_group)
            break

    if len(candidates) == 0:
        raise FileNotFoundError(
            f"No {kind} file found for filter {filt} in {imagedir}. "
            f"Matched filter files were:\n" +
            "\n".join([os.path.basename(x) for x in filter_matches[:20]])
        )

    if len(candidates) > 1:
        print(f"[{filt}] multiple custom {kind} files found. Use first:")
        for c in candidates:
            print("   ", os.path.basename(c))

    return candidates[0]


def read_fits_image_auto(fits_file):
    """
    Read image data/header from a FITS file.

    Try extension 0 first. If no data, try extensions 1, 2, 3.
    """
    with fits.open(fits_file, memmap=True) as hdul:
        for ext in [0, 1, 2, 3]:
            if ext < len(hdul) and hdul[ext].data is not None:
                data = hdul[ext].data
                header = hdul[ext].header
                return data, header, ext

    raise ValueError(f"No image data found in {fits_file}")


def wht_to_err(wht):
    """
    Convert weight map to error map safely.
    Bad or zero-weight pixels become inf error.
    """
    err = np.full_like(wht, np.inf, dtype=float)
    good = np.isfinite(wht) & (wht > 0)
    err[good] = 1.0 / np.sqrt(wht[good])
    return err


def load_custom_field_image(filt):
    """
    Generic image loader for custom/other fields.

    Logic:
    1. Search science image by filename containing:
         filter + sci/science/drz/drc
    2. Search error image by filename containing:
         filter + err/rms/wht/weight/var
    3. If error file is wht/weight, convert to error.
    """
    sci_file = find_custom_image_file(filt, kind="sci")
    data_sci, header_sci, sci_ext = read_fits_image_auto(sci_file)

    try:
        err_file = find_custom_image_file(filt, kind="err")
        data_err_raw, header_err, err_ext = read_fits_image_auto(err_file)

        err_base = os.path.basename(err_file).lower()
        if ("wht" in err_base) or ("weight" in err_base):
            data_err = wht_to_err(np.array(data_err_raw, dtype=float))
        elif "var" in err_base:
            data_err = np.sqrt(np.array(data_err_raw, dtype=float))
        else:
            data_err = np.array(data_err_raw, dtype=float)

        print(f"[{filt}] custom sci = {os.path.basename(sci_file)} [ext={sci_ext}]")
        print(f"[{filt}] custom err = {os.path.basename(err_file)} [ext={err_ext}]")

    except Exception as e:
        print(f"[{filt}] custom error image not found/readable: {e}")
        print(f"[{filt}] create dummy error map of ones.")
        data_err = np.ones_like(data_sci, dtype=float)
        header_err = header_sci.copy()

    return data_sci, data_err, header_sci, header_err

# =========================================================
# User-defined filters
# =========================================================
user_filternum = user_filternum
user_kernelnum = user_filternum.copy()

# =========================================================
# Single survey filter-information section
# =========================================================
survey_filters = {
    ('JADES', None): {
        'filternum': ['F090W','F115W','F150W','F182M','F200W','F210M',
                      'F277W','F335M','F356W','F410M','F430M','F444W','F460M','F480M'],
        'kernelnum': ['F090W','F115W','F150W','F182M','F200W','F210M',
                      'F277W','F335M','F356W','F410M','F430M','F444W','F460M','F480M'],
    },
    ('PRIMER', 'uds'): {
        'filternum': ['F090W','F115W','F140M','F150W','F200W',
                      'F277W','F356W','F410M','F430M','F444W','F460M'],
        'kernelnum': ['F090W','F115W','F140M','F150W','F200W',
                      'F277W','F356W','F410M','F430M','F444W','F460M'],
    },
    ('PRIMER', 'cosmos'): {
        'filternum': ['F090W','F115W','F150W','F200W',
                      'F277W','F356W','F410M','F444W'],
        'kernelnum': ['F090W','F115W','F150W','F200W',
                      'F277W','F356W','F410M','F444W'],
    },
    ('COSMOSWEB', None): {
        'filternum': ['F814W','F115W','F150W','F277W','F444W','F770W'],
        'kernelnum': ['F814W','F115W','F150W','F277W','F444W','F770W'],
    },
    ('BEACON', None): {
        'filternum': ['F070W','F090W','F115W','F140M','F150W','F182M',
                      'F200W','F277W','F335M','F356W','F360M','F410M',
                      'F430M','F444W','F460M','F480M'],
        'kernelnum': ['F070W','F090W','F115W','F140M','F150W','F182M',
                      'F200W','F277W','F335M','F356W','F360M','F410M',
                      'F430M','F444W','F460M','F480M'],
    },
}


def get_sed_filter_name(filt):
    filt = str(filt).upper()
    if filt in ["F435W", "F606W", "F814W"]:
        return "hst.acs.wfc." + filt
    return "jwst.nircam." + filt



# =========================================================
# Validate requested filters
# =========================================================
project_key = str(projectname[0]).upper()

if is_known_project(projectname):

    field_key = get_validation_field_key(projectname)

    if (project_key, field_key) in survey_filters:
        survey_info = survey_filters[(project_key, field_key)]
    elif (project_key, None) in survey_filters:
        survey_info = survey_filters[(project_key, None)]
    else:
        raise ValueError(
            f"Survey filter information not available for project={projectname[0]}, field={projectname[1]}"
        )

    available_filternum = survey_info['filternum']
    available_kernelnum = survey_info['kernelnum']

    bad_filters = [f for f in user_filternum if f not in available_filternum]
    bad_kernels = [f for f in user_kernelnum if f not in available_kernelnum]
    bad_rgb = [f for f in rgbfilter if f not in available_filternum]

    if len(bad_filters) > 0:
        print("WARNING: these requested filternum are not available in this survey:")
        print(bad_filters)

    if len(bad_kernels) > 0:
        print("WARNING: these requested kernelnum are not available in this survey:")
        print(bad_kernels)

    if len(bad_rgb) > 0:
        print("WARNING: these requested rgbfilter are not available in this survey:")
        print(bad_rgb)

    if (len(bad_filters) > 0) or (len(bad_kernels) > 0) or (len(bad_rgb) > 0):
        raise ValueError(
            "Some requested filters do not exist in this survey. "
            "Please fix user_filternum or rgbfilter."
        )

else:
    print("Other fields:", projectname[0])
    print("Skip survey filter validation.")
    print("Use user input filters directly.")
    print("For custom fields, image files will be auto-searched by:")
    print("  filter name + sci/science/drz/drc")
    print("  filter name + err/rms/wht/weight/var")

    available_filternum = user_filternum.copy()
    available_kernelnum = user_kernelnum.copy()

    bad_rgb = [f for f in rgbfilter if f not in user_filternum]
    if len(bad_rgb) > 0:
        print("WARNING: these rgbfilter entries are not in user_filternum:")
        print(bad_rgb)
        raise ValueError("Please make rgbfilter a subset of user_filternum for custom fields.")

filternum = user_filternum.copy()
kernelnum = user_kernelnum.copy()

print("Filternum =", filternum)
print("RGB filter =", rgbfilter)

# =========================================================
# Read catalog
# =========================================================
cigdata = Table.read(catname, format='ascii')
print("The catalog contains " + str(len(cigdata)) + " objects")


# =========================================================
# Output folders
# =========================================================
outdir = homedir + '/cutout_stamp_' + str(cutoutsize) + '/'
outdir_conv = outdir

pixelcatalog = homedir + '/pixel_selection_catalog/'
resultdir = homedir + '/SED_result/'
emlineresultdir = homedir + '/emline_result/'

os.makedirs(homedir, exist_ok=True)
os.makedirs(cigalerundir, exist_ok=True)
os.makedirs(bagpiperundir, exist_ok=True)
os.makedirs(kernerdir, exist_ok=True)

os.makedirs(outdir, exist_ok=True)
os.makedirs(outdir_conv, exist_ok=True)
os.makedirs(pixelcatalog, exist_ok=True)
os.makedirs(resultdir, exist_ok=True)
os.makedirs(emlineresultdir, exist_ok=True)

print("Output folders ready.")
