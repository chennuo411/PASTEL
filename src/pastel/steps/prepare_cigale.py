"Multipleobj SED fitting: Add all the pixel to get integrate, then put it into cigale/Bagpipe run"
"This is for cigale"

cigdata = Table.read(get_final_sedfitting_path(), format='ascii')

for i in range(len(cigdata)):
    galid = cigdata['id'][i]

    obj_prefix = get_object_prefix(projectname, cigdata, i)
    obj_folder = get_object_folder(projectname, cigdata, i)

    # =====================================================
    # Define CIGALE prepare output paths FIRST
    # =====================================================
    rundir = os.path.join(cigalerundir, 'CSFH', obj_folder)
    outfile = os.path.join(rundir, f"{obj_prefix}_{galid}_pastel.dat")

    rundir2 = os.path.join(cigalerundir, 'delayed', obj_folder)
    outfile2 = os.path.join(rundir2, f"{obj_prefix}_{galid}_pastel.dat")

    # Expected CIGALE prepare outputs
    if skip_existing_cigale_prepare and \
       os.path.exists(outfile) and os.path.exists(os.path.join(rundir, 'pcigale.ini')) and \
       os.path.exists(outfile2) and os.path.exists(os.path.join(rundir2, 'pcigale.ini')):
        print(f"[{galid}] skip existing CIGALE prepare: {obj_folder}")
        continue

    infile = os.path.join(pixelcatalog, obj_prefix + "_" + str(galid) + "_pastel.dat")
    if not os.path.exists(infile):
        print(f"[{galid}] missing pixel catalog: {infile}")
        continue

    catadata = Table.read(infile, format='ascii')

    # --------------------------------------------
    # remove old integrated row if already present
    # --------------------------------------------
    if 'id' in catadata.colnames:
        mask_keep = catadata['id'] != 9999
        catadata = catadata[mask_keep]

    redshift = catadata['redshift'][0]

    # --------------------------------------------
    # build per-object filter list from validated filternum
    # but only keep columns that actually exist
    # --------------------------------------------
    valid_filters_this_obj = []
    bandinfor1_list = []
    bandinfor2_list = []

    for f in filternum:
        fcol = get_sed_filter_name(f)
        ecol = f"{fcol}_err"

        if (fcol in catadata.colnames) and (ecol in catadata.colnames):
            valid_filters_this_obj.append(f)
            bandinfor1_list.extend([fcol, ecol])
            bandinfor2_list.append(fcol)
        else:
            print(f"WARNING: {galid} missing filter column {fcol} or {ecol}")

    if len(valid_filters_this_obj) == 0:
        print(f"WARNING: {galid} has no valid filters in pixel catalog, skip")
        continue

    bandinfor1 = ", ".join(bandinfor1_list)
    bandinfor2 = ", ".join(bandinfor2_list)

    print(f"[{galid}] valid filters =", valid_filters_this_obj)

    # --------------------------------------------
    # integrate all pixels
    # IMPORTANT: ignore -99 values when summing
    # --------------------------------------------
    flux_cols = [get_sed_filter_name(f) for f in valid_filters_this_obj]
    err_cols  = [f"{get_sed_filter_name(f)}_err" for f in valid_filters_this_obj]

    summed_fluxes = {}
    summed_errs   = {}

    for c in flux_cols:
        vals = np.array(catadata[c], dtype=float)
        good = np.isfinite(vals) & (vals > -90)
        summed_fluxes[c] = np.sum(vals[good]) if np.any(good) else -99.0

    for c in err_cols:
        vals = np.array(catadata[c], dtype=float)
        good = np.isfinite(vals) & (vals > -90)
        summed_errs[c] = np.sqrt(np.sum(vals[good]**2)) if np.any(good) else -99.0

    new_row = {
        'id': 9999,
        'redshift': catadata['redshift'][0],
        'x_pixel': -99,
        'y_pixel': -99,
        **summed_fluxes,
        **summed_errs
    }

    catadata.add_row(new_row)

    # =====================================================
    # CSFH folder: clear old one and remake
    # =====================================================
    if os.path.exists(rundir):
        shutil.rmtree(rundir)
    os.makedirs(rundir, exist_ok=True)

    catadata.write(outfile, format='ascii.commented_header', overwrite=True)

    # your CSFH ini_template / write pcigale.ini / write pcigale.ini.spec
    # stays unchanged below here

    # =====================================================
    # delayed folder: clear old one and remake
    # =====================================================
    # your delayed section can also stay unchanged because rundir2/outfile2
    # are now already defined above
   
    ini_template = '''# File containing the input data.
data_file = {datafile}

parameters_file = 

sed_modules = sfhperiodic, bc03, nebular, dustatt_modified_starburst, dale2014, restframe_parameters, redshifting
analysis_method = pdf_analysis
cores = 8

bands = {bandinfor1}
properties = ,
additionalerror = 0.1

[sed_modules_params]

  [[sfhperiodic]]
    type_bursts = 2
    delta_bursts = 10000
    tau_bursts = 10000
    age = "eval 10**np.arange(6.7, 9.5, 0.1)/10**6"
    sfr_A = 1.0
    normalise = True

  [[bc03]]
    imf = 1
    metallicity = 0.004
    separation_age = 10

  [[nebular]]
    logU = -4.0, -3.5, -3.0, -2.5, -2.0, -1.5, -1.0
    zgas = 0.004
    ne = 100
    f_esc = 0.0
    f_dust = 0.0
    lines_width = 300.0
    emission = True
    line_list = 

  [[dustatt_modified_starburst]]
    E_BV_lines = "eval (np.arange(0, 1, 0.02))"
    E_BV_factor = 0.8
    uv_bump_wavelength = 217.5
    uv_bump_width = 35.0
    uv_bump_amplitude = 0.0
    powerlaw_slope = 0.0
    Ext_law_emission_lines = 1
    Rv = 3.1
    filters = galex.FUV & generic.bessell.B & generic.bessell.V

  [[dale2014]]
    fracAGN = 0.0
    alpha = 2.0

  [[restframe_parameters]]
    beta_calz94 = True
    Dn4000 = False
    IRX = False
    EW = HdeltaA/404.160/407.975/408.350/412.225/412.850/416.100 & Halpha/650.0/652.5/653.5/660.0/661.0/663.5
    luminosity_filters = galex.FUV & generic.bessell.V
    colours_filters = galex.FUV-galex.NUV & galex.NUV-sloan.sdss.r

  [[redshifting]]
    redshift = 

[analysis_params]
  variables = 
  bands = {bandinfor2}
  save_best_sed = True
  save_chi2 = none
  lim_flag = noscaling
  mock_flag = False
  redshift_decimals = 2
  blocks = 1
'''

    ini_path = os.path.join(rundir, "pcigale.ini")
    content = ini_template.format(
        datafile=os.path.basename(outfile),
        bandinfor1=bandinfor1,
        bandinfor2=bandinfor2,
    )
    with open(ini_path, "w") as fh:
        fh.write(content)

    ini_template2 = '''data_file = string()
parameters_file = string()
sed_modules = cigale_string_list()
analysis_method = string()
cores = integer(min=1)
bands = cigale_string_list()
properties = cigale_string_list()
additionalerror = float(min=0.0)
[sed_modules_params]
  [[sfhperiodic]]
    type_bursts = cigale_list(dtype=int, options=0. & 1. & 2.)
    delta_bursts = cigale_list(dtype=int, minvalue=0.)
    tau_bursts = cigale_list()
    age = cigale_list(dtype=int, minvalue=0.)
    sfr_A = cigale_list(minvalue=0.)
    normalise = boolean()
  [[bc03]]
    imf = cigale_list(dtype=int, options=0. & 1.)
    metallicity = cigale_list(options=0.0001 & 0.0004 & 0.004 & 0.008 & 0.02 & 0.05)
    separation_age = cigale_list(dtype=int, minvalue=0)
  [[nebular]]
    logU = cigale_list(options=-4.0 & -3.9 & -3.8 & -3.7 & -3.6 & -3.5 & -3.4 & -3.3 & -3.2 & -3.1 & -3.0 & -2.9 & -2.8 & -2.7 & -2.6 & -2.5 & -2.4 & -2.3 & -2.2 & -2.1 & -2.0 & -1.9 & -1.8 & -1.7 & -1.6 & -1.5 & -1.4 & -1.3 & -1.2 & -1.1 & -1.0)
    zgas = cigale_list(options=0.0001 & 0.0004 & 0.001 & 0.002 & 0.0025 & 0.003 & 0.004 & 0.005 & 0.006 & 0.007 & 0.008 & 0.009 & 0.011 & 0.012 & 0.014 & 0.016 & 0.019 & 0.020 & 0.022 & 0.025 & 0.03 & 0.033 & 0.037 & 0.041 & 0.046 & 0.051)
    ne = cigale_list(options=10 & 100 & 1000)
    f_esc = cigale_list(minvalue=0., maxvalue=1.)
    f_dust = cigale_list(minvalue=0., maxvalue=1.)
    lines_width = cigale_list(minvalue=0.)
    emission = boolean()
    line_list = string()
  [[dustatt_modified_starburst]]
    E_BV_lines = cigale_list(minvalue=0.)
    E_BV_factor = cigale_list(minvalue=0., maxvalue=1.)
    uv_bump_wavelength = cigale_list(minvalue=0.)
    uv_bump_width = cigale_list()
    uv_bump_amplitude = cigale_list(minvalue=0.)
    powerlaw_slope = cigale_list()
    Ext_law_emission_lines = cigale_list(dtype=int, options=1 & 2 & 3)
    Rv = cigale_list()
    filters = string()
  [[dale2014]]
    fracAGN = cigale_list(minvalue=0., maxvalue=1.)
    alpha = cigale_list(options=0.0625 & 0.1250 & 0.1875 & 0.2500 & 0.3125 & 0.3750 & 0.4375 & 0.5000 & 0.5625 & 0.6250 & 0.6875 & 0.7500 & 0.8125 & 0.8750 & 0.9375 & 1.0000 & 1.0625 & 1.1250 & 1.1875 & 1.2500 & 1.3125 & 1.3750 & 1.4375 & 1.5000 & 1.5625 & 1.6250 & 1.6875 & 1.7500 & 1.8125 & 1.8750 & 1.9375 & 2.0000 & 2.0625 & 2.1250 & 2.1875 & 2.2500 & 2.3125 & 2.3750 & 2.4375 & 2.5000 & 2.5625 & 2.6250 & 2.6875 & 2.7500 & 2.8125 & 2.8750 & 2.9375 & 3.0000 & 3.0625 & 3.1250 & 3.1875 & 3.2500 & 3.3125 & 3.3750 & 3.4375 & 3.5000 & 3.5625 & 3.6250 & 3.6875 & 3.7500 & 3.8125 & 3.8750 & 3.9375 & 4.0000)
  [[restframe_parameters]]
    beta_calz94 = boolean()
    Dn4000 = boolean()
    IRX = boolean()
    EW = string()
    luminosity_filters = string()
    colours_filters = string()
  [[redshifting]]
    redshift = cigale_list(minvalue=0.)
[analysis_params]
  variables = cigale_string_list()
  bands = cigale_string_list()
  save_best_sed = boolean()
  save_chi2 = option('all', 'none', 'properties', 'fluxes')
  lim_flag = option('full', 'noscaling', 'none')
  mock_flag = boolean()
  redshift_decimals = integer()
  blocks = integer(min=1)
'''
    ini_path2 = os.path.join(rundir, "pcigale.ini.spec")
    with open(ini_path2, "w") as fh:
        fh.write(ini_template2)

    # =====================================================
    # delayed folder: clear old one and remake
    # =====================================================
    if os.path.exists(rundir2):
        shutil.rmtree(rundir2)
    os.makedirs(rundir2, exist_ok=True)

    catadata.write(outfile2, format='ascii.commented_header', overwrite=True)

    ini_template = '''# File containing the input data.
data_file = {datafile}

parameters_file = 

sed_modules = sfhdelayed, bc03, nebular, dustatt_modified_starburst, dale2014, restframe_parameters, redshifting
analysis_method = pdf_analysis
cores = 8

bands = {bandinfor1}
properties = ,
additionalerror = 0.1

[sed_modules_params]

  [[sfhdelayed]]
    tau_main = "eval (10**np.arange(7, 10, 0.2)/10**6)"
    age_main = "eval (10**np.arange(6.7, 9.5, 0.1)/10**6)"
    tau_burst = 50.0
    age_burst = 2
    f_burst = 0.0
    sfr_A = 1.0
    normalise = True

  [[bc03]]
    imf = 1
    metallicity = 0.004
    separation_age = 10

  [[nebular]]
    logU = -4.0, -3.5, -3.0, -2.5, -2.0, -1.5, -1.0
    zgas = 0.004
    ne = 100
    f_esc = 0.0
    f_dust = 0.0
    lines_width = 300.0
    emission = True
    line_list = 

  [[dustatt_modified_starburst]]
    E_BV_lines = "eval (np.arange(0, 1, 0.02))"
    E_BV_factor = 0.8
    uv_bump_wavelength = 217.5
    uv_bump_width = 35.0
    uv_bump_amplitude = 0.0
    powerlaw_slope = 0.0
    Ext_law_emission_lines = 1
    Rv = 3.1
    filters = galex.FUV & generic.bessell.B & generic.bessell.V

  [[dale2014]]
    fracAGN = 0.0
    alpha = 2.0

  [[restframe_parameters]]
    beta_calz94 = True
    Dn4000 = False
    IRX = False
    EW = HdeltaA/404.160/407.975/408.350/412.225/412.850/416.100 & Halpha/650.0/652.5/653.5/660.0/661.0/663.5
    luminosity_filters = galex.FUV & generic.bessell.V
    colours_filters = galex.FUV-galex.NUV & galex.NUV-sloan.sdss.r

  [[redshifting]]
    redshift = 

[analysis_params]
  variables = 
  bands = {bandinfor2}
  save_best_sed = True
  save_chi2 = none
  lim_flag = noscaling
  mock_flag = False
  redshift_decimals = 2
  blocks = 1
'''

    ini_path = os.path.join(rundir2, "pcigale.ini")
    content = ini_template.format(
        datafile=os.path.basename(outfile2),
        bandinfor1=bandinfor1,
        bandinfor2=bandinfor2,
    )
    with open(ini_path, "w") as fh:
        fh.write(content)

    ini_template2 = '''data_file = string()
parameters_file = string()
sed_modules = cigale_string_list()
analysis_method = string()
cores = integer(min=1)
bands = cigale_string_list()
properties = cigale_string_list()
additionalerror = float(min=0.0)
[sed_modules_params]
  [[sfhdelayed]]
    tau_main = cigale_list()
    age_main = cigale_list(dtype=int, minvalue=0.)
    tau_burst = cigale_list()
    age_burst = cigale_list(dtype=int, minvalue=1.)
    f_burst = cigale_list(minvalue=0., maxvalue=0.9999)
    sfr_A = cigale_list(minvalue=0.)
    normalise = boolean()
  [[bc03]]
    imf = cigale_list(dtype=int, options=0. & 1.)
    metallicity = cigale_list(options=0.0001 & 0.0004 & 0.004 & 0.008 & 0.02 & 0.05)
    separation_age = cigale_list(dtype=int, minvalue=0)
  [[nebular]]
    logU = cigale_list(options=-4.0 & -3.9 & -3.8 & -3.7 & -3.6 & -3.5 & -3.4 & -3.3 & -3.2 & -3.1 & -3.0 & -2.9 & -2.8 & -2.7 & -2.6 & -2.5 & -2.4 & -2.3 & -2.2 & -2.1 & -2.0 & -1.9 & -1.8 & -1.7 & -1.6 & -1.5 & -1.4 & -1.3 & -1.2 & -1.1 & -1.0)
    zgas = cigale_list(options=0.0001 & 0.0004 & 0.001 & 0.002 & 0.0025 & 0.003 & 0.004 & 0.005 & 0.006 & 0.007 & 0.008 & 0.009 & 0.011 & 0.012 & 0.014 & 0.016 & 0.019 & 0.020 & 0.022 & 0.025 & 0.03 & 0.033 & 0.037 & 0.041 & 0.046 & 0.051)
    ne = cigale_list(options=10 & 100 & 1000)
    f_esc = cigale_list(minvalue=0., maxvalue=1.)
    f_dust = cigale_list(minvalue=0., maxvalue=1.)
    lines_width = cigale_list(minvalue=0.)
    emission = boolean()
    line_list = string()
  [[dustatt_modified_starburst]]
    E_BV_lines = cigale_list(minvalue=0.)
    E_BV_factor = cigale_list(minvalue=0., maxvalue=1.)
    uv_bump_wavelength = cigale_list(minvalue=0.)
    uv_bump_width = cigale_list()
    uv_bump_amplitude = cigale_list(minvalue=0.)
    powerlaw_slope = cigale_list()
    Ext_law_emission_lines = cigale_list(dtype=int, options=1 & 2 & 3)
    Rv = cigale_list()
    filters = string()
  [[dale2014]]
    fracAGN = cigale_list(minvalue=0., maxvalue=1.)
    alpha = cigale_list(options=0.0625 & 0.1250 & 0.1875 & 0.2500 & 0.3125 & 0.3750 & 0.4375 & 0.5000 & 0.5625 & 0.6250 & 0.6875 & 0.7500 & 0.8125 & 0.8750 & 0.9375 & 1.0000 & 1.0625 & 1.1250 & 1.1875 & 1.2500 & 1.3125 & 1.3750 & 1.4375 & 1.5000 & 1.5625 & 1.6250 & 1.6875 & 1.7500 & 1.8125 & 1.8750 & 1.9375 & 2.0000 & 2.0625 & 2.1250 & 2.1875 & 2.2500 & 2.3125 & 2.3750 & 2.4375 & 2.5000 & 2.5625 & 2.6250 & 2.6875 & 2.7500 & 2.8125 & 2.8750 & 2.9375 & 3.0000 & 3.0625 & 3.1250 & 3.1875 & 3.2500 & 3.3125 & 3.3750 & 3.4375 & 3.5000 & 3.5625 & 3.6250 & 3.6875 & 3.7500 & 3.8125 & 3.8750 & 3.9375 & 4.0000)
  [[restframe_parameters]]
    beta_calz94 = boolean()
    Dn4000 = boolean()
    IRX = boolean()
    EW = string()
    luminosity_filters = string()
    colours_filters = string()
  [[redshifting]]
    redshift = cigale_list(minvalue=0.)
[analysis_params]
  variables = cigale_string_list()
  bands = cigale_string_list()
  save_best_sed = boolean()
  save_chi2 = option('all', 'none', 'properties', 'fluxes')
  lim_flag = option('full', 'noscaling', 'none')
  mock_flag = boolean()
  redshift_decimals = integer()
  blocks = integer(min=1)
'''
    ini_path2 = os.path.join(rundir2, "pcigale.ini.spec")
    with open(ini_path2, "w") as fh:
        fh.write(ini_template2)

