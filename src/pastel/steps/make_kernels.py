"Make PSF kernels before PSF convolution"

# =========================================================
# Kernel setting
# =========================================================

make_psf_kernels = True

target_psf_filter = "F444W"

# Input high-resolution kernel library
# Folder name requested: kernels
kernel_library_dir = os.path.join(pastel_code_dir, "kernels")

# Kernel library pixel scale
kernel_library_pixel_scale = 0.01  # arcsec / pixel

# Kernel library size
kernel_library_npix = 401
kernel_size_arcsec = kernel_library_npix * kernel_library_pixel_scale

# Output kernel folder for this run
kernel_output_dir = os.path.join(homedir, "psf_kernels")
os.makedirs(kernel_output_dir, exist_ok=True)

kernerdir = kernel_output_dir + "/"

overwrite_psf_kernels = True
skip_missing_kernel = True

# Final kernel size at user science-image pixel scale
kernel_npix = int(round(kernel_size_arcsec / pixel_scale))
if kernel_npix % 2 == 0:
    kernel_npix += 1

print("==============================================")
print("Downsample PSF kernels from 10mas kernel library")
print("target_psf_filter          =", target_psf_filter)
print("science pixel_scale        =", pixel_scale, "arcsec/pixel")
print("kernel library pixel scale =", kernel_library_pixel_scale, "arcsec/pixel")
print("kernel_size_arcsec         =", kernel_size_arcsec)
print("output kernel_npix         =", kernel_npix)
print("kernel_library_dir         =", kernel_library_dir)
print("kernel_output_dir          =", kernel_output_dir)
print("filters                    =", filternum)
print("==============================================")


# =========================================================
# Imports
# =========================================================
import os
import numpy as np
from astropy.io import fits
from scipy.ndimage import zoom


# =========================================================
# Utilities
# =========================================================
def normalize_kernel(kernel):
    """
    Normalize kernel to sum = 1.

    Negative values are preserved because PSF-matching kernels
    can have negative lobes.
    """
    kernel = np.array(kernel, dtype=float)
    kernel[~np.isfinite(kernel)] = 0.0

    ksum = np.sum(kernel)
    if ksum == 0:
        raise ValueError("Kernel sum is zero.")

    return kernel / ksum


def crop_or_pad_center(data, size):
    """
    Crop or pad a 2D array to size x size around the center.
    Do not recenter by peak for kernels.
    """
    data = np.array(data, dtype=float)

    ny, nx = data.shape
    out = np.zeros((size, size), dtype=float)

    cy_in = ny // 2
    cx_in = nx // 2
    cy_out = size // 2
    cx_out = size // 2

    y1_in = max(0, cy_in - cy_out)
    y2_in = min(ny, cy_in + (size - cy_out))
    x1_in = max(0, cx_in - cx_out)
    x2_in = min(nx, cx_in + (size - cx_out))

    y1_out = max(0, cy_out - cy_in)
    y2_out = y1_out + (y2_in - y1_in)
    x1_out = max(0, cx_out - cx_in)
    x2_out = x1_out + (x2_in - x1_in)

    out[y1_out:y2_out, x1_out:x2_out] = data[y1_in:y2_in, x1_in:x2_in]

    return out


def make_delta_kernel(size):
    if size % 2 == 0:
        size += 1

    kernel = np.zeros((size, size), dtype=float)
    c = size // 2
    kernel[c, c] = 1.0

    return kernel


def downsample_kernel_blocksum(kernel, factor):
    """
    Downsample kernel by exact integer block summing.

    Use this when:
        pixel_scale / kernel_library_pixel_scale is close to an integer.

    Examples:
        0.04 / 0.01 = 4
        401x401 cannot be exactly divided by 4, so first crop to 400x400
        then block sum to 100x100 and crop/pad to odd requested size if needed.

    Because 401 is odd, exact block sum may need center crop by 1 pixel.
    """
    kernel = normalize_kernel(kernel)

    ny, nx = kernel.shape

    # Crop to a size divisible by factor, keeping center
    new_ny = (ny // factor) * factor
    new_nx = (nx // factor) * factor

    if new_ny != ny or new_nx != nx:
        kernel = crop_or_pad_center(kernel, min(new_ny, new_nx))
        ny, nx = kernel.shape

    kernel_ds = kernel.reshape(
        ny // factor, factor,
        nx // factor, factor
    ).sum(axis=(1, 3))

    kernel_ds = normalize_kernel(kernel_ds)

    return kernel_ds


def resample_kernel_to_pixel_scale(kernel, input_pixel_scale, output_pixel_scale, output_size):
    """
    Resample high-resolution kernel to science pixel scale.

    If output/input scale ratio is nearly integer, use block-sum.
    Otherwise use zoom interpolation.

    For example:
        PRIMER 0.04 / 0.01 = 4.0  -> block-sum
        BEACON 0.0315 / 0.01 = 3.15 -> zoom
    """
    kernel = normalize_kernel(kernel)

    scale_ratio = output_pixel_scale / input_pixel_scale
    nearest_int = int(round(scale_ratio))

    use_blocksum = (
        nearest_int >= 2 and
        abs(scale_ratio - nearest_int) < 1e-6
    )

    if use_blocksum:
        kernel_out = downsample_kernel_blocksum(kernel, factor=nearest_int)
    else:
        zoom_factor = input_pixel_scale / output_pixel_scale

        kernel_out = zoom(
            kernel,
            zoom=zoom_factor,
            order=3
        )

        kernel_out = normalize_kernel(kernel_out)

    kernel_out = crop_or_pad_center(kernel_out, output_size)
    kernel_out = normalize_kernel(kernel_out)

    return kernel_out


def kernel_library_filename(filt):
    filt = str(filt).upper()

    preferred = os.path.join(kernel_library_dir, f"{filt}_kernel_10mas_to_{target_psf_filter}.fits")

    if os.path.exists(preferred):
        return preferred

    # fallback search
    filt_low = filt.lower()
    target_low = target_psf_filter.lower()

    files = [
        os.path.join(kernel_library_dir, f)
        for f in os.listdir(kernel_library_dir)
        if f.lower().endswith((".fits", ".fit", ".fits.gz"))
    ]

    candidates = []
    for fpath in files:
        base = os.path.basename(fpath).lower()
        if filt_low in base and "kernel" in base and target_low in base:
            candidates.append(fpath)

    if len(candidates) == 0:
        raise FileNotFoundError(
            f"No high-resolution kernel found for {filt} -> {target_psf_filter}.\n"
            f"Expected:\n"
            f"  {preferred}\n"
        )

    candidates = sorted(candidates)

    if len(candidates) > 1:
        print(f"[{filt}] multiple kernel-library files found. Use first:")
        for c in candidates:
            print("   ", os.path.basename(c))

    return candidates[0]


# =========================================================
# Main
# =========================================================
if make_psf_kernels:

    if not os.path.exists(kernel_library_dir):
        raise FileNotFoundError(f"Kernel library folder does not exist: {kernel_library_dir}")

    for filt in filternum:
        filt = str(filt).upper()
        out_kernel_file = os.path.join(kernel_output_dir, f"{filt}_kernel.fits")
        if os.path.exists(out_kernel_file) and not overwrite_psf_kernels:
            print(f"[{filt}] skip existing kernel: {out_kernel_file}")
            continue

        try:
            if filt == target_psf_filter:
                kernel_out = make_delta_kernel(kernel_npix)
                in_kernel_file = "DELTA"
                method = "DELTA"

            else:
                in_kernel_file = kernel_library_filename(filt)

                kernel_10mas = fits.getdata(in_kernel_file)
                kernel_10mas = normalize_kernel(kernel_10mas)

                kernel_out = resample_kernel_to_pixel_scale(
                    kernel_10mas,
                    input_pixel_scale=kernel_library_pixel_scale,
                    output_pixel_scale=pixel_scale,
                    output_size=kernel_npix
                )

                method = "DOWNSAMPLE_10MAS_KERNEL"

        except Exception as e:
            msg = f"[{filt}] kernel preparation failed: {e}"

            if skip_missing_kernel:
                print(msg)
                print(f"[{filt}] skip this filter. No kernel will be written.")
                continue
            else:
                raise RuntimeError(msg)

        hdr = fits.Header()
        hdr["SRCFILT"] = filt
        hdr["TARGFILT"] = target_psf_filter
        hdr["METHOD"] = method
        hdr["INPIXSCL"] = float(kernel_library_pixel_scale)
        hdr["PIXSCALE"] = float(pixel_scale)
        hdr["INNPIX"] = int(kernel_library_npix)
        hdr["NPIX"] = int(kernel_npix)
        hdr["INKERNEL"] = os.path.basename(in_kernel_file) if in_kernel_file != "DELTA" else "DELTA"
        hdr["COMMENT"] = "Science-scale PSF kernel made by resampling 10mas kernel library."

        fits.writeto(out_kernel_file, kernel_out, header=hdr, overwrite=True)

    print("----------------------------------------------")
    print("Done preparing science-scale kernels.")
    print("kernerdir =", kernerdir)
