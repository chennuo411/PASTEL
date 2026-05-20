"Run this if you want Emline output"
# =========================
# Emission line map: defining filter
# =========================

FILTERS = {
    'F070W': (0.705, 0.128),
    'F090W': (0.902, 0.194),
    'F115W': (1.154, 0.225),
    'F140M': (1.405, 0.142),
    'F150W': (1.501, 0.318),
    'F162M': (1.627, 0.168),
    'F182M': (1.845, 0.238),
    'F200W': (1.988, 0.461),
    'F210M': (2.096, 0.205),
    'F250M': (2.503, 0.181),
    'F277W': (2.776, 0.672),
    'F300M': (2.996, 0.318),
    'F335M': (3.362, 0.348),
    'F356W': (3.565, 0.786),
    'F360M': (3.623, 0.372),
    'F410M': (4.083, 0.436),
    'F430M': (4.281, 0.228),
    'F444W': (4.402, 1.024),
    'F460M': (4.630, 0.228),
    'F480M': (4.817, 0.303),
    'F435W': (0.436, 0.082),
    'F606W': (0.604, 0.177),
    'F814W': (0.813, 0.189),
}

def band_edges_nm(filt_name):
    """Return (lo_nm, hi_nm, center_um, center_A) for a filter."""
    if filt_name not in FILTERS:
        return None, None, None, None
    center_um, bw_um = FILTERS[filt_name]
    lo_um  = center_um - 0.5*bw_um
    hi_um  = center_um + 0.5*bw_um
    return 1e3*lo_um, 1e3*hi_um, center_um, 1e4*center_um  # nm, nm, µm, Å

def filters_containing(lam_um, filternum):
    """Return up to two filters containing lam_um, preferring any M then W."""
    hits_M, hits_W = [], []
    for f in filternum:
        lo_nm, hi_nm, _, _ = band_edges_nm(f)
        if lo_nm is None:
            continue
        if lo_nm <= lam_um*1e3 <= hi_nm:
            (hits_M if f.endswith('M') else hits_W).append(f)
    out = []
    if hits_M: out.append(hits_M[0])
    if hits_W: out.append(hits_W[0])
    return out

def add_line_from_filter(obsdata, fitdata, filt_name, line_key_prefix):
    """
    Precompute full-length *flux density in f_lambda per Å* from obsdata using filter center.
    Writes:
      fitdata[line_key_prefix]        = f_lambda (per Å)
      fitdata[line_key_prefix + '_err'] = error in f_lambda (per Å)
    Returns filt_name if successful, else None.
    """
    col     = f'jwst.nircam.{filt_name}'
    col_err = f'jwst.nircam.{filt_name}_err'
    if col not in obsdata.colnames or col_err not in obsdata.colnames:
        return None  # not available in table

    _, _, _, center_A = band_edges_nm(filt_name)
    # Convert f_nu -> f_lambda per Å (your convention)
    conv = 3e-8 / (center_A**2) * 1e19

    flux     = obsdata[col]     * conv
    flux_err = obsdata[col_err] * conv
    fitdata[line_key_prefix]          = np.array(flux)
    fitdata[line_key_prefix + '_err'] = np.array(flux_err)
    return filt_name

# =========================
# Calculate emission:
# =========================
def trapz_between(wav_nm, flux_per_A, lo_nm, hi_nm):
    """Integrate fλ (per Å) across [lo, hi] given wav in nm → multiply dx by 10."""
    i1 = np.argmin(np.abs(wav_nm - lo_nm))
    i2 = np.argmin(np.abs(wav_nm - hi_nm))
    if i1 > i2:
        i1, i2 = i2, i1
    return 10.0 * np.trapz(flux_per_A[i1:i2+1], wav_nm[i1:i2+1])

HA_REST_A = 6562.8
O3_REST_A = 5007.0
HB_REST_A = 4861.4

cosmo = cosmology.FlatLambdaCDM(H0=70, Om0=0.3)
kha = extinction.ccm89(np.array([HA_REST_A]), 3.1, 3.1)[0]
khb = extinction.ccm89(np.array([HB_REST_A]), 3.1, 3.1)[0]
ko3 = extinction.ccm89(np.array([O3_REST_A]), 3.1, 3.1)[0]

linewav = Table.read(os.path.join(pastel_code_dir, "nebular", "line_wavelengths.dat"),
                     format='ascii')


