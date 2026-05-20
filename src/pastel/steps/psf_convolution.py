"Multipleobj_PSF_convolution"

# =========================================================
# PSF convolution
# Previous PASTEL behavior:
#   science image: convolve(data, kernel)
#   error image:   convolve(error, kernel)
# =========================================================

for j, filt in enumerate(filternum):

    filt = str(filt).upper()

    # -----------------------------------------------------
    # Define input/output folders
    # -----------------------------------------------------
    indir = os.path.join(outdir, filt + '/')
    outsubdir = os.path.join(outdir_conv, filt + '_conv/')
    os.makedirs(outsubdir, exist_ok=True)

    if not os.path.exists(indir):
        print(f"[{filt}] input cutout folder does not exist, skip: {indir}")
        continue

    # -----------------------------------------------------
    # Read kernel
    # New kernel block writes:
    #   F090W_kernel.fits
    #   F115W_kernel.fits
    #   ...
    # -----------------------------------------------------
    kernel_file = os.path.join(kernerdir, filt + '_kernel.fits')

    if not os.path.exists(kernel_file):
        print(f"[{filt}] missing PSF kernel, skip convolution: {kernel_file}")
        continue

    try:
        kernel = fits.getdata(kernel_file)
        kernel = np.array(kernel, dtype=float)
        kernel[~np.isfinite(kernel)] = 0.0

        ksum = np.sum(kernel)
        if ksum != 0:
            kernel = kernel / ksum

    except Exception as e:
        print(f"[{filt}] failed to read kernel, skip: {e}")
        continue

    # -----------------------------------------------------
    # Collect science + error cutout files
    # This follows the old behavior: both are convolved.
    # -----------------------------------------------------
    file_list = [
        f for f in os.listdir(indir)
        if f.endswith(".fits") and (filt in f)
    ]

    print(f"[{filt}] Number of files:", len(file_list))

    if len(file_list) == 0:
        print(f"[{filt}] no cutout files found, skip")
        continue

    # -----------------------------------------------------
    # Convolve each file
    # -----------------------------------------------------
    for fname in file_list:

        inpath = os.path.join(indir, fname)
        outpath = os.path.join(outsubdir, fname)

        if skip_existing_convolved and os.path.exists(outpath):
            print(f"[{filt}] skip existing convolved file: {fname}")
            continue

        try:
            image = fits.open(inpath)
            data = np.array(image[0].data, dtype=float)
            header = image[0].header.copy()
            image.close()

            data[~np.isfinite(data)] = 0.0

            # -------------------------------------------------
            # Previous PASTEL setting:
            # apply the same direct convolution to science and error.
            # -------------------------------------------------
            data_conv = conv.convolve(
                data,
                kernel,
                boundary='extend',
                normalize_kernel=False,
                preserve_nan=False
            )


            fits.HDUList([
                fits.PrimaryHDU(data_conv, header)
            ]).writeto(outpath, overwrite=True)

        except Exception as e:
            print(f"[{filt}] failed to convolve {fname}: {e}")
            continue

