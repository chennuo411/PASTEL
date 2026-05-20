"Multipleobj_Pixel selection"

# =========================================================
# Flux-unit conversion helper for other/custom fields
# =========================================================
def get_flux_scale_to_mjy_from_header(header, pixel_scale):
    """
    Return scale factor converting FITS pixel value to mJy.

    Supported examples:
        BUNIT = 'MJy/sr'           -> use input pixel_scale
        BUNIT = '10.0*nanoJansky'  -> 10 nJy to mJy
        BUNIT = 'nJy'
        BUNIT = 'uJy'
        BUNIT = 'mJy'
        BUNIT = 'Jy'

    If BUNIT is missing/unknown, use old PASTEL fallback for 30 mas:
        21.16 / 1e6
    """
    fallback_scale = 21.16 / 1e6

    if header is None:
        print("WARNING: header is None. Use fallback flux scale =", fallback_scale)
        return fallback_scale

    bunit = str(header.get("BUNIT", "")).strip()
    bunit_low = bunit.lower().replace(" ", "")

    if bunit_low == "":
        print("WARNING: BUNIT missing. Use fallback flux scale =", fallback_scale)
        return fallback_scale

    # --------------------------------------------
    # MJy/sr -> mJy/pixel
    # scale = 1e9 mJy/sr * pixel_area_sr
    # pixel_area_sr = (pixel_scale / 206265)^2
    # --------------------------------------------
    if bunit_low in ["mjy/sr", "mjysr"]:
        return 1e9 * (pixel_scale / 206265.0)**2

    # --------------------------------------------
    # Parse forms like:
    #   10.0*nanoJansky
    #   10*nJy
    #   0.001*uJy
    # --------------------------------------------
    factor = 1.0
    unit = bunit_low

    if "*" in bunit_low:
        parts = bunit_low.split("*")
        try:
            factor = float(parts[0])
            unit = "*".join(parts[1:])
        except Exception:
            factor = 1.0
            unit = bunit_low

    # --------------------------------------------
    # Flux-density units -> mJy
    # --------------------------------------------
    if unit in ["nanojansky", "nanojy", "njy"]:
        return factor * 1e-6

    if unit in ["microjansky", "microjy", "ujy", "µjy"]:
        return factor * 1e-3

    if unit in ["millijansky", "millijy", "mjy"]:
        return factor

    if unit in ["jansky", "jy"]:
        return factor * 1e3

    print(f"WARNING: unknown BUNIT='{bunit}'. Use fallback flux scale = {fallback_scale}")
    return fallback_scale


cigdata = Table.read(catname, format='ascii')

# Columns to track per-object pixel counts and mask
if 'snr_npix' not in cigdata.colnames:
    cigdata['snr_npix'] = np.zeros(len(cigdata), dtype=int)
if 'snr_ge50' not in cigdata.colnames:
    cigdata['snr_ge50'] = np.zeros(len(cigdata), dtype=bool)

# Require at least this many valid filters at a pixel
min_valid_bands = 3


# Original (non-convolved) image directory
outdir_raw = outdir

instrument = {get_sed_filter_name(f): f for f in filternum}

for i in range(len(cigdata)):
    galid = cigdata['id'][i]
    zobj = cigdata['redshift'][i]
    obj_prefix = get_object_prefix(projectname, cigdata, i)
    outpath = os.path.join(pixelcatalog, f"{obj_prefix}_{galid}_pastel.dat")

    if skip_existing_pixel_catalog and os.path.exists(outpath):
        try:
            oldpix = Table.read(outpath, format='ascii')
            n_pix_old = int(np.sum(np.array(oldpix['id']) != 9999)) if 'id' in oldpix.colnames else len(oldpix)
        except Exception:
            n_pix_old = 0
        cigdata['snr_npix'][i] = n_pix_old
        cigdata['snr_ge50'][i] = (n_pix_old >= min_pix)
        print(f"[{galid}] skip existing pixel catalog: {outpath} (n_pix={n_pix_old})")
        continue

    print(galid, zobj)

    imgs_conv = []
    errs_conv = []
    errs_raw  = []

    used_filters = []

    for j in range(len(filternum)):
        filt = filternum[j]

        # ----------------------------
        # convolved image + error
        # ----------------------------
        directory_conv = outdir_conv + filt + '_conv/'
        keyword1_conv = str(galid) + '.fits'
        keyword2_conv = str(galid) + '_err.fits'

        imgfits_conv = [f for f in os.listdir(directory_conv) if keyword1_conv in f]
        errfits_conv = [f for f in os.listdir(directory_conv) if keyword2_conv in f]

        # ----------------------------
        # original error image
        # ----------------------------
        directory_raw = outdir_raw + filt + '/'
        keyword2_raw = str(galid) + '_err.fits'
 
        errfits_raw = [f for f in os.listdir(directory_raw) if keyword2_raw in f]

        try:
            imgdata_conv = fits.getdata(os.path.join(directory_conv, imgfits_conv[0]))
            errdata_conv = fits.getdata(os.path.join(directory_conv, errfits_conv[0]))
            errdata_raw  = fits.getdata(os.path.join(directory_raw, errfits_raw[0]))

            imgs_conv.append(imgdata_conv)
            errs_conv.append(errdata_conv)
            errs_raw.append(errdata_raw)
            used_filters.append(filt)

        except Exception:
            print("no this filter data", filt)

    # guard: no bands loaded
    if len(imgs_conv) == 0:
        cigdata['snr_npix'][i] = 0
        cigdata['snr_ge50'][i] = False
        print(f"[{galid}] no bands loaded; skip")
        continue

    # -------------------------------------------------
    # Stack arrays
    # -------------------------------------------------
    imgs_conv = np.stack(imgs_conv, axis=0)
    errs_conv = np.stack(errs_conv, axis=0)
    errs_raw  = np.stack(errs_raw,  axis=0)

    vars_conv = errs_conv**2

    # -------------------------------------------------
    # VALIDITY RULE
    # default: finite and raw/convolved error > 0
    # BEACON only: also exclude pixels within expanded
    # bad regions from the raw error maps
    # -------------------------------------------------
    valid = (
        np.isfinite(imgs_conv) &
        np.isfinite(errs_conv) &
        np.isfinite(errs_raw) &
        (errs_conv > 0) &
        (errs_raw > 0)
    )

    if projectname[0] == "BEACON":
        from scipy.ndimage import label, binary_dilation
        # For BEACON only: expand bad raw-error regions by this many pixels
        beacon_bad_dilate_iter = 3
        for b in range(errs_raw.shape[0]):
            bad0 = (~np.isfinite(errs_raw[b])) | (errs_raw[b] <= 0)
            bad_expand = binary_dilation(bad0, iterations=beacon_bad_dilate_iter)
            valid[b] &= (~bad_expand)

    # require pixel to be valid in enough filters
    enough_bands = (np.sum(valid, axis=0) >= min_valid_bands)

    with np.errstate(divide='ignore', invalid='ignore'):
        w = 1.0 / vars_conv

    w = np.where(valid, w, 0.0)
    v = np.where(valid, imgs_conv, 0.0)

    # -------------------------------------------------
    # IVW stack
    # -------------------------------------------------
    wsum = np.sum(w, axis=0)
    num  = np.sum(w * v, axis=0)

    stack = np.divide(num, wsum, out=np.full_like(num, np.nan), where=wsum > 0)
    var_stack = np.divide(1.0, wsum, out=np.full_like(wsum, np.nan), where=wsum > 0)
    err_stack = np.sqrt(var_stack)

    snr = np.divide(stack, err_stack, out=np.full_like(stack, np.nan), where=err_stack > 0)

    # final mask
    final_mask = (snr >= sn_thresh) & enough_bands

    # -------------------------------------------------
    # keep only central connected component
    # -------------------------------------------------
    cy = (cutoutsize - 1) // 2
    cx = (cutoutsize - 1) // 2

    structure = np.ones((3, 3), dtype=int)
    labels, nlab = label(final_mask.astype(bool), structure=structure)

    # -------------------------------------------------
    # keep only component overlapping central region
    # reject object if no component is sufficiently central
    # -------------------------------------------------
    center_keep_radius = 8.0

    yy_grid, xx_grid = np.indices(final_mask.shape)
    rr_grid = np.sqrt((xx_grid - cx)**2 + (yy_grid - cy)**2)
    center_region = (rr_grid <= center_keep_radius)

    if nlab == 0:
        keep = np.zeros_like(final_mask, dtype=bool)
    else:
        best_label = 0
        best_overlap = 0

        for lab in range(1, nlab + 1):
            comp = (labels == lab)
            overlap = np.sum(comp & center_region)
            if overlap > best_overlap:
                best_overlap = overlap
                best_label = lab

        # if no component touches the central region, reject all
        if best_overlap == 0:
            keep = np.zeros_like(final_mask, dtype=bool)
            print(f"[{galid}] reject: no selected component reaches central region")
        else:
            keep = (labels == best_label)
            
    final_mask = final_mask & keep
    final_mask_int = final_mask.astype(int)

    y_idx, x_idx = np.where(final_mask)
    positions = list(zip(y_idx, x_idx))
    n_pix = len(positions)

    cigdata['snr_npix'][i] = n_pix
    cigdata['snr_ge50'][i] = (n_pix >= min_pix)

    print(f"[{galid}] S/N≥{sn_thresh:.0f} pixels = {n_pix}  → keep={bool(cigdata['snr_ge50'][i])}")

    # -------------------------------------------------
    # require at least min_pix pixels
    # -------------------------------------------------
    if n_pix < min_pix:
        print(f"[{galid}] only {n_pix} pixels >= S/N {sn_thresh} (need ≥ {min_pix}); skip catalog")
        continue

    # -------------------------------------------------
    # write pixel catalog
    # -------------------------------------------------
    with open(outpath, 'w+') as fh:
        header = 'id redshift x_pixel y_pixel'
        for b_cigale, _b in instrument.items():
            header += f' {b_cigale} {b_cigale}_err'
        fh.write('# ' + header + '\n')

        for k, (yy, xx) in enumerate(positions, start=1):
            row = [f"{k}", f"{zobj:.4f}", f"{xx}", f"{yy}"]

            for b_cigale, b_cosmos in instrument.items():
                # convolved files for output flux/error
                directory_conv = outdir_conv + b_cosmos + '_conv/'
                key1_conv = str(galid) + '.fits'
                key2_conv = str(galid) + '_err.fits'

                # original error file to decide if this band is valid
                directory_raw = outdir_raw + b_cosmos + '/'
                key2_raw = str(galid) + '_err.fits'

                imgfits_conv = [f for f in os.listdir(directory_conv) if key1_conv in f]
                errfits_conv = [f for f in os.listdir(directory_conv) if key2_conv in f]
                errfits_raw  = [f for f in os.listdir(directory_raw) if key2_raw in f]

                try:
                    imgpath_conv = os.path.join(directory_conv, imgfits_conv[0])
                    errpath_conv = os.path.join(directory_conv, errfits_conv[0])
                    errpath_raw  = os.path.join(directory_raw, errfits_raw[0])

                    imgdata_conv = fits.getdata(imgpath_conv)
                    errdata_conv = fits.getdata(errpath_conv)
                    errdata_raw  = fits.getdata(errpath_raw)

                    header_conv = fits.getheader(imgpath_conv)

                    flux25     = float(imgdata_conv[yy, xx])
                    flux25_err = float(errdata_conv[yy, xx])
                    raw_err    = float(errdata_raw[yy, xx])

                except Exception:
                    flux25, flux25_err, raw_err = np.nan, np.nan, np.nan
                    header_conv = None

                # scale
                if projectname[0] == "JADES":
                    flux     = flux25     * 21.16 / 1e6
                    flux_err = flux25_err * 21.16 / 1e6
                elif projectname[0] == "PRIMER":
                    flux     = flux25     / 1e5
                    flux_err = flux25_err / 1e5
                elif projectname[0] == "COSMOSWEB":
                    flux     = flux25     * 84.64 / 1e6   # for 60 mas mosaics
                    flux_err = flux25_err * 84.64 / 1e6
                elif projectname[0] == "BEACON":
                    flux     = flux25     * 23.3 / 1e6 # for 31.5 mas mosaics
                    flux_err = flux25_err * 23.3 / 1e6
                else:
                    flux_scale = get_flux_scale_to_mjy_from_header(header_conv, pixel_scale)
                    flux     = flux25     * flux_scale
                    flux_err = flux25_err * flux_scale


                # IMPORTANT:
                # if ORIGINAL err == 0 (or bad), mark this filter as missing
                # and for BEACON also exclude the expanded bad region
                bad_raw = (not np.isfinite(raw_err)) or (raw_err <= 0)

                if (not bad_raw) and (projectname[0] == "BEACON"):
                    try:
                        bad0 = (~np.isfinite(errdata_raw)) | (errdata_raw <= 0)
                        bad_expand = binary_dilation(bad0, iterations=beacon_bad_dilate_iter)
                        if bad_expand[yy, xx]:
                            bad_raw = True
                    except Exception:
                        bad_raw = True

                if bad_raw:
                    flux = -99.0
                    flux_err = -99.0
                else:
                    if (not np.isfinite(flux_err)) or (flux_err <= 0):
                        flux = -99.0
                        flux_err = -99.0
                    elif not np.isfinite(flux):
                        flux = -99.0

                row += [f"{flux:.6E}", f"{flux_err:.6E}"]

            fh.write(" ".join(row) + "\n")

    print(f"[{galid}] wrote: {outpath}")

mask = cigdata['snr_ge50']
print("Objects with ≥" + str(min_pix) + " pixels at S/N≥" + str(sn_thresh) + ":", np.count_nonzero(mask), "of", len(cigdata))

# Replace cigdata with masked version for all subsequent steps
cigdata_all = cigdata
cigdata = cigdata[mask]
print(len(cigdata))

# Optional: save the masked catalog
cigdata.write(
    get_final_sedfitting_path(),
    format='ascii.commented_header',
    overwrite=True
)

