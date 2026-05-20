"Multipleobj_rgb"

os.makedirs(outdir_conv + 'rgb_' + str(cutoutsize), exist_ok=True)

# =========================================================
# RGB display setting
# =========================================================
def get_rgb_lupton_setting(projectname):
    """
    Return stretch and Q for RGB image.
    For custom/other fields, use a safe default.
    """
    if projectname[0] == "JADES":
        return 0.15, 3
    elif projectname[0] == "PRIMER":
        return 1.0, 3
    elif projectname[0] == "COSMOSWEB":
        return 0.15, 3
    elif projectname[0] == "BEACON":
        return 0.15, 3
    else:
        print(f"Other fields: {projectname[0]} — use default RGB stretch/Q.")
        return 0.15, 3


def find_rgb_cutout_file(outdir_conv, filt, obj_prefix, galid):
    """
    Find convolved cutout FITS file for RGB.

    Expected filename:
        {obj_prefix}_{filt}_{galid}.fits

    Examples:
        COSMOSWEB_A4_F150W_12345.fits
        UNCOVER_F150W_12345.fits
    """
    rgb_dir = os.path.join(outdir_conv, filt + '_conv')

    if not os.path.exists(rgb_dir):
        return None

    target_name = obj_prefix + '_' + filt + '_' + str(galid) + '.fits'

    file_list = [
        f for f in os.listdir(rgb_dir)
        if f == target_name
    ]

    # fallback: allow partial match, useful if there are small naming differences
    if len(file_list) == 0:
        file_list = [
            f for f in os.listdir(rgb_dir)
            if target_name in f
        ]

    if len(file_list) == 0:
        return None

    return os.path.join(rgb_dir, file_list[0])


for i in range(len(cigdata)):
    galid = cigdata['id'][i]

    try:
        obj_prefix = get_object_prefix(projectname, cigdata, i)

        outfile = os.path.join(
            outdir_conv,
            'rgb_' + str(cutoutsize),
            obj_prefix + '_' + str(galid) + '_rgb.png'
        )

        if skip_existing_rgb and os.path.exists(outfile):
            print(f"[{galid}] skip existing RGB: {outfile}")
            continue

        # -------------------------------------------------
        # RGB convention:
        # rgbfilter = [blue, green, red]
        # -------------------------------------------------
        blue_filt  = rgbfilter[0]
        green_filt = rgbfilter[1]
        red_filt   = rgbfilter[2]

        red_file = find_rgb_cutout_file(outdir_conv, red_filt, obj_prefix, galid)
        if red_file is None:
            print(f"[{galid}] no red RGB file: {obj_prefix}_{red_filt}_{galid}.fits")
            continue
        red_data = fits.getdata(red_file)

        green_file = find_rgb_cutout_file(outdir_conv, green_filt, obj_prefix, galid)
        if green_file is None:
            print(f"[{galid}] no green RGB file: {obj_prefix}_{green_filt}_{galid}.fits")
            continue
        green_data = fits.getdata(green_file)

        blue_file = find_rgb_cutout_file(outdir_conv, blue_filt, obj_prefix, galid)
        if blue_file is None:
            print(f"[{galid}] no blue RGB file: {obj_prefix}_{blue_filt}_{galid}.fits")
            continue
        blue_data = fits.getdata(blue_file)

        # clean bad values
        red_data = np.array(red_data, dtype=float)
        green_data = np.array(green_data, dtype=float)
        blue_data = np.array(blue_data, dtype=float)

        red_data[~np.isfinite(red_data)] = 0.0
        green_data[~np.isfinite(green_data)] = 0.0
        blue_data[~np.isfinite(blue_data)] = 0.0

        stretch, Q = get_rgb_lupton_setting(projectname)

        rgb_image = make_lupton_rgb(
            red_data,
            green_data,
            blue_data,
            stretch=stretch,
            Q=Q
        )

        plt.imsave(outfile, rgb_image, origin="lower")
        print(f"[{galid}] wrote RGB: {outfile}")

    except Exception as e:
        print(f"[{galid}] RGB failed: {e}")
        
