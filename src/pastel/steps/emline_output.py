"Emission line ouput (ONLY support from CIGALE output)"

cigdata = Table.read(
    get_final_sedfitting_path(),
    format='ascii'
)

# =========================================================
# User setting
# =========================================================
run_type = "CIGALE_CSFH"
# options:
# "CIGALE_CSFH"
# "CIGALE_DELAYED"

if run_type == "CIGALE_CSFH":
    subfolder = "CSFH"
elif run_type == "CIGALE_DELAYED":
    subfolder = "delayed"
else:
    raise ValueError(f"Unknown run_type: {run_type}")

print("run_type  =", run_type)
print("subfolder =", subfolder)

for i in range(len(cigdata)):
# for i in range(2):
    galid = cigdata['id'][i]
    redshift = cigdata['redshift'][i]

    obj_prefix = get_object_prefix(projectname, cigdata, i)
    obj_folder = get_object_folder(projectname, cigdata, i)

    # =====================================================
    # Define output catalog FIRST
    # =====================================================
    outcat = os.path.join(
        emlineresultdir,
        f"{obj_prefix}_{galid}_{run_type.lower()}_emline.cat"
    )

    if skip_existing_emline_output and os.path.exists(outcat):
        print(f"[{galid}] skip existing emission-line output: {outcat}")
        continue

    # -------------------------------------------------
    # New directory format
    # -------------------------------------------------
    rundir = os.path.join(
        cigalerundir,
        subfolder,
        obj_folder
    )

    obsfile = os.path.join(
        rundir,
        f"{obj_prefix}_{galid}_pastel.dat"
    )
    fitfile = os.path.join(rundir, 'out', 'results.fits')

    if not os.path.exists(obsfile):
        print(f"[{galid}] Missing obsdata: {obsfile}")
        continue
    if not os.path.exists(fitfile):
        print(f"[{galid}] Missing CIGALE results: {fitfile}")
        continue

    obsdata = Table.read(obsfile, format='ascii')
    fitdata = Table.read(fitfile, format='fits')

    integrate_mass = np.log10(fitdata['bayes.stellar.m_star'][-1])

    lam_ha_um = HA_REST_A * (1.0 + redshift) / 1e4
    lam_o3_um = O3_REST_A * (1.0 + redshift) / 1e4

    ha_filters = filters_containing(lam_ha_um, filternum)
    o3_filters = filters_containing(lam_o3_um, filternum)

    # -------------------------------------------------
    # Precompute per-pixel flux densities (f_lambda per Å)
    # -------------------------------------------------
    have_ha0 = have_ha1 = False
    if not ha_filters:
        print(f"[{galid}] Hα: line not in provided bands.")
    else:
        used = add_line_from_filter(obsdata, fitdata, ha_filters[0], 'f_ha_obs')
        have_ha0 = (used is not None)
        if not have_ha0:
            print(f"[{galid}] Hα: missing columns for {ha_filters[0]} in obsdata.")
        if len(ha_filters) > 1:
            used2 = add_line_from_filter(obsdata, fitdata, ha_filters[1], 'f_ha_obs_2')
            have_ha1 = (used2 is not None)
            if not have_ha1:
                print(f"[{galid}] Hα (2nd): missing columns for {ha_filters[1]} in obsdata.")

    have_o30 = have_o31 = False
    if not o3_filters:
        print(f"[{galid}] [OIII]5007: line not in provided bands.")
    else:
        used = add_line_from_filter(obsdata, fitdata, o3_filters[0], 'f_o3_obs')
        have_o30 = (used is not None)
        if not have_o30:
            print(f"[{galid}] [OIII]: missing columns for {o3_filters[0]} in obsdata.")
        if len(o3_filters) > 1:
            used2 = add_line_from_filter(obsdata, fitdata, o3_filters[1], 'f_o3_obs_2')
            have_o31 = (used2 is not None)
            if not have_o31:
                print(f"[{galid}] [OIII] (2nd): missing columns for {o3_filters[1]} in obsdata.")

    # -------------------------------------------------
    # Prepare output columns
    # -------------------------------------------------
    for name in [
        'f_ha_obs', 'f_ha_obs_err', 'Ha_EW', 'Ha_EW_err',
        'f_o3_obs', 'f_o3_obs_err', 'o3_EW', 'o3_EW_err'
    ]:
        if name not in fitdata.colnames:
            fitdata[name] = np.zeros(len(fitdata))

    ha_list = ", ".join(ha_filters) if ha_filters else "none"
    o3_list = ", ".join(o3_filters) if o3_filters else "none"
    print(
        f"[{galid}] z={redshift:.4f}  "
        f"Hα @ {lam_ha_um:.3f} µm → {ha_list} ;  "
        f"[OIII] @ {lam_o3_um:.3f} µm → {o3_list}",
        flush=True
    )

    for j in range(len(fitdata)):
        bestmod = os.path.join(rundir, 'out', str(fitdata['id'][j]) + '_best_model.fits')
        if not os.path.exists(bestmod):
            print(f"[{galid}] Missing best model for id={fitdata['id'][j]}")
            continue

        datapoint = Table.read(bestmod, format='fits')
        flamcig = 3e-8 * datapoint['Fnu'] / (datapoint['wavelength'] * 10)**2 * 1e19
        wav_nm  = np.array(datapoint['wavelength'], dtype=float)

        # exclude emission lines
        for k in range(len(linewav)):
            linewav1 = linewav['col1'][k] * (1 + redshift) / 10.0  # nm
            closwavline = min(
                enumerate(datapoint['wavelength']),
                key=lambda x: abs(x[1] - linewav1)
            )
            idx = closwavline[0]
            if idx - 4 >= 0 and idx + 4 < len(flamcig):
                flamcig[idx-3:idx+4] = flamcig[idx-4]

        # -------------------------------------------------
        # Hα
        # -------------------------------------------------
        ha_best = None

        if have_ha0:
            lo_nm, hi_nm, _, _ = band_edges_nm(ha_filters[0])
            dlam_A = (hi_nm - lo_nm) * 10.0
            cont_int = trapz_between(wav_nm, flamcig, lo_nm, hi_nm)
            fden   = float(fitdata['f_ha_obs'][j])
            fden_e = float(fitdata['f_ha_obs_err'][j])
            ha0_flux = 0.7 * (fden * dlam_A - cont_int)
            ha0_err  = 0.7 * (fden_e * dlam_A)
            sn0 = ha0_flux / ha0_err if ha0_err > 0 else -np.inf
            ha_best = (sn0, ha0_flux, ha0_err, cont_int, dlam_A, ha_filters[0])

        if have_ha1:
            lo_nm2, hi_nm2, _, _ = band_edges_nm(ha_filters[1])
            dlam_A2 = (hi_nm2 - lo_nm2) * 10.0
            cont_int2 = trapz_between(wav_nm, flamcig, lo_nm2, hi_nm2)
            fden2   = float(fitdata['f_ha_obs_2'][j])
            fden2_e = float(fitdata['f_ha_obs_2_err'][j])
            ha1_flux = 0.7 * (fden2 * dlam_A2 - cont_int2)
            ha1_err  = 0.7 * (fden2_e * dlam_A2)
            sn1 = ha1_flux / ha1_err if ha1_err > 0 else -np.inf
            if (ha_best is None) or (np.nan_to_num(sn1, nan=-np.inf) > np.nan_to_num(ha_best[0], nan=-np.inf)):
                ha_best = (sn1, ha1_flux, ha1_err, cont_int2, dlam_A2, ha_filters[1])

        if ha_best is not None:
            _, ha_val, ha_err, ha_cont_best, ha_dlamA_best, ha_band = ha_best
            fitdata['f_ha_obs'][j]     = ha_val
            fitdata['f_ha_obs_err'][j] = ha_err
            if ha_cont_best != 0:
                fitdata['Ha_EW'][j]     = ha_val / ha_cont_best * ha_dlamA_best / (1 + redshift)
                fitdata['Ha_EW_err'][j] = ha_err / ha_cont_best * ha_dlamA_best / (1 + redshift)
            else:
                fitdata['Ha_EW'][j]     = 0.0
                fitdata['Ha_EW_err'][j] = 0.0
        else:
            fitdata['f_ha_obs'][j]     = 0.0
            fitdata['f_ha_obs_err'][j] = 0.0
            fitdata['Ha_EW'][j]        = 0.0
            fitdata['Ha_EW_err'][j]    = 0.0

        # -------------------------------------------------
        # Hβ contamination
        # -------------------------------------------------
        ebv_line = float(fitdata['bayes.attenuation.E_BV_lines'][j])
        scaleba  = 10**(0.4 * ebv_line * (kha - khb))
        hb_contam_j = (fitdata['f_ha_obs'][j] / 2.86) * scaleba
        if (fitdata['f_ha_obs'][j] - 2 * fitdata['f_ha_obs_err'][j] < 0) or (fitdata['f_ha_obs'][j] < 0):
            hb_contam_j = 0.0

        # -------------------------------------------------
        # [O III] 5007
        # -------------------------------------------------
        o3_best = None

        if have_o30:
            lo_nm, hi_nm, _, _ = band_edges_nm(o3_filters[0])
            dlam_A = (hi_nm - lo_nm) * 10.0
            cont_int = trapz_between(wav_nm, flamcig, lo_nm, hi_nm)
            fden   = float(fitdata['f_o3_obs'][j])
            fden_e = float(fitdata['f_o3_obs_err'][j])
            o30_line = (fden * dlam_A - cont_int) - hb_contam_j
            o30_err  = fden_e * dlam_A
            sn0 = o30_line / o30_err if o30_err > 0 else -np.inf
            o3_best = (sn0, o30_line, o30_err, cont_int, dlam_A, o3_filters[0])

        if have_o31:
            lo_nm2, hi_nm2, _, _ = band_edges_nm(o3_filters[1])
            dlam_A2 = (hi_nm2 - lo_nm2) * 10.0
            cont_int2 = trapz_between(wav_nm, flamcig, lo_nm2, hi_nm2)
            fden2   = float(fitdata['f_o3_obs_2'][j])
            fden2_e = float(fitdata['f_o3_obs_2_err'][j])
            o31_line = (fden2 * dlam_A2 - cont_int2) - hb_contam_j
            o31_err  = fden2_e * dlam_A2
            sn1 = o31_line / o31_err if o31_err > 0 else -np.inf
            if (o3_best is None) or (np.nan_to_num(sn1, nan=-np.inf) > np.nan_to_num(o3_best[0], nan=-np.inf)):
                o3_best = (sn1, o31_line, o31_err, cont_int2, dlam_A2, o3_filters[1])

        if o3_best is not None:
            _, o3_val, o3_err, o3_cont_best, o3_dlamA_best, o3_band = o3_best
            fitdata['f_o3_obs'][j]     = o3_val
            fitdata['f_o3_obs_err'][j] = o3_err
            if o3_cont_best != 0:
                fitdata['o3_EW'][j]     = o3_val / o3_cont_best * o3_dlamA_best / (1 + redshift)
                fitdata['o3_EW_err'][j] = o3_err / o3_cont_best * o3_dlamA_best / (1 + redshift)
            else:
                fitdata['o3_EW'][j]     = 0.0
                fitdata['o3_EW_err'][j] = 0.0
        else:
            fitdata['f_o3_obs'][j]     = 0.0
            fitdata['f_o3_obs_err'][j] = 0.0
            fitdata['o3_EW'][j]        = 0.0
            fitdata['o3_EW_err'][j]    = 0.0

    # -------------------------------------------------
    # Luminosities and SFR
    # -------------------------------------------------
    if 'logmass' not in fitdata.colnames:
        fitdata['logmass'] = np.log10(fitdata['bayes.stellar.m_star'])

    for name in [
        'LHa_obs[erg/s]', 'LHa_obs_err[erg/s]',
        'LO3_obs[erg/s]', 'LO3_obs_err[erg/s]',
        'A_Ha', 'A_O3', 'sfrHa'
    ]:
        if name not in fitdata.colnames:
            fitdata[name] = np.zeros(len(fitdata))

    distance = cosmo.luminosity_distance(redshift).value
    D_cm = distance * 3.08567758128e+24

    for j in range(len(fitdata)):
        fitdata['A_Ha'][j] = float(fitdata['bayes.attenuation.E_BV_lines'][j]) * kha

        if fitdata['f_ha_obs'][j] > 0 and fitdata['f_ha_obs_err'][j] > 0 and \
           (fitdata['f_ha_obs'][j] / fitdata['f_ha_obs_err'][j] > 2):
            fitdata['LHa_obs[erg/s]'][j] = fitdata['f_ha_obs'][j] * 1e-19 * (D_cm**2) * 4 * np.pi
            fitdata['LHa_obs_err[erg/s]'][j] = fitdata['f_ha_obs_err'][j] * 1e-19 * (D_cm**2) * 4 * np.pi
            halumi = fitdata['LHa_obs[erg/s]'][j] * 10**(0.4 * fitdata['A_Ha'][j])
            fitdata['sfrHa'][j] = 4.2658e-42 * halumi
        else:
            fitdata['LHa_obs[erg/s]'][j] = -99.0
            fitdata['LHa_obs_err[erg/s]'][j] = 0.0
            fitdata['sfrHa'][j] = 0.0

        fitdata['A_O3'][j] = float(fitdata['bayes.attenuation.E_BV_lines'][j]) * 1.25 * ko3
        fitdata['LO3_obs_err[erg/s]'][j] = fitdata['f_o3_obs_err'][j] * 1e-19 * (D_cm**2) * 4 * np.pi

        if fitdata['f_o3_obs'][j] > 0 and fitdata['f_o3_obs_err'][j] > 0 and \
           (fitdata['f_o3_obs'][j] / fitdata['f_o3_obs_err'][j] > 2):
            fitdata['LO3_obs[erg/s]'][j] = fitdata['f_o3_obs'][j] * 1e-19 * (D_cm**2) * 4 * np.pi
        else:
            fitdata['LO3_obs[erg/s]'][j] = -99.0

    fitdata.write(outcat, format='ascii.commented_header', overwrite=True)
    print(f"[{galid}] wrote: {outcat}")

