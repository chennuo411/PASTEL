"SED output"

cigdata = Table.read(get_final_sedfitting_path(), format='ascii')

# =========================================================
# User setting
# =========================================================
sfh_mode = str(sfh_mode).strip()

if sfh_mode.upper() == "CSFH":
    run_type_list = ["CIGALE_CSFH", "BAGPIPE_CSFH"]
elif sfh_mode.lower() == "delayed":
    run_type_list = ["CIGALE_DELAYED", "BAGPIPE_DELAYED"]
else:
    raise ValueError("sfh_mode must be either 'CSFH' or 'delayed'.")

print("SED output run_type_list =", run_type_list)


# =========================================================
# Helper for BAGPIPE columns
# =========================================================
def find_bagpipe_col(colnames, exact_list=None, contains_list=None):
    if exact_list is None:
        exact_list = []
    if contains_list is None:
        contains_list = []

    for c in exact_list:
        if c in colnames:
            return c

    lowmap = {c.lower(): c for c in colnames}
    for c in exact_list:
        if c.lower() in lowmap:
            return lowmap[c.lower()]

    for key in contains_list:
        keylow = key.lower()
        for c in colnames:
            if keylow in c.lower():
                return c
    return None


# =========================================================
# Small helpers
# =========================================================
def blank_panel(ax, label):
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_frame_on(True)
    ax.text(0.5, 0.5, "no data", transform=ax.transAxes,
            ha='center', va='center', fontsize=13, color='gray')
    ax.text(0.05, 0.95, label, transform=ax.transAxes,
            va='top', ha='left', fontsize=12, color='k')


def get_obs_col(obsdata, colname):
    if colname not in obsdata.colnames:
        return None
    arr = np.array(obsdata[colname][:-1], dtype=float)
    arr[~np.isfinite(arr)] = np.nan
    return arr


def get_cutout_data(filepath):
    if not os.path.exists(filepath):
        return None
    try:
        data = fits.getdata(filepath)
        data = np.array(data, dtype=float)
        data[~np.isfinite(data)] = 0.0
        return data
    except Exception:
        return None


# =========================================================
# Loop over CIGALE/BAGPIPE outputs for selected SFH mode
# =========================================================
for run_type in run_type_list:

    # =========================================================
    # Define result location
    # =========================================================
    if run_type == "CIGALE_CSFH":
        code_type = "cigale"
        subfolder = "CSFH"
    elif run_type == "CIGALE_DELAYED":
        code_type = "cigale"
        subfolder = "delayed"
    elif run_type == "BAGPIPE_CSFH":
        code_type = "bagpipe"
        subfolder = "CSFH"
    elif run_type == "BAGPIPE_DELAYED":
        code_type = "bagpipe"
        subfolder = "delayed"
    else:
        raise ValueError(f"Unknown run_type: {run_type}")

    print("==============================================")
    print("run_type  =", run_type)
    print("code_type =", code_type)
    print("subfolder =", subfolder)
    print("==============================================")

    for i in range(len(cigdata)):
        galid = cigdata['id'][i]
        redshift = cigdata['redshift'][i]
        obj_prefix = get_object_prefix(projectname, cigdata, i)
        obj_folder = get_object_folder(projectname, cigdata, i)

        # =====================================================
        # Output filenames: define BEFORE skip check and savefig
        # =====================================================
        outfile_pdf = os.path.join(
            resultdir,
            f"{obj_prefix}_{galid}_SED_output_{run_type}.pdf"
        )
        outfile_png = os.path.join(
            resultdir,
            f"{obj_prefix}_{galid}_SED_output_{run_type}.png"
        )

        if skip_existing_sed_output and os.path.exists(outfile_pdf) and os.path.exists(outfile_png):
            print(f"[{galid}] skip existing SED output: {outfile_pdf}")
            continue

        rundir = os.path.join(cigalerundir, subfolder, obj_folder)
        obsfile = os.path.join(rundir, f"{obj_prefix}_{galid}_pastel.dat")

        if not os.path.exists(obsfile):
            print(f"[{galid}] No input catalog: {obsfile}")
            continue

        obsdata = Table.read(obsfile, format='ascii')

        if code_type == "cigale":
            fitfile = os.path.join(rundir, "out", "results.fits")
        else:
            fitfile = os.path.join(
                bagpiperundir,
                subfolder,
                "pipes",
                "cats",
                f"{subfolder}_{obj_prefix}_{galid}.fits"
            )

        if not os.path.exists(fitfile):
            print(f"[{galid}] No {run_type} result yet: {fitfile}")
            continue

        fitdata = Table.read(fitfile, format='fits')

        # pixel coordinates from input catalog
        x_pixel = np.array(obsdata['x_pixel'][:-1], dtype=int)
        y_pixel = np.array(obsdata['y_pixel'][:-1], dtype=int)

        if code_type == "cigale":
            integrate_mass = np.log10(fitdata['best.stellar.m_star'][-1])
        else:
            col_mass = find_bagpipe_col(
                fitdata.colnames,
                exact_list=["stellar_mass_50", "stellar_mass"],
                contains_list=["stellar_mass"]
            )
            if col_mass is None:
                print(f"[{galid}] No stellar-mass column in BAGPIPE output")
                continue
            integrate_mass = float(np.array(fitdata[col_mass], dtype=float)[-1])

        print(galid, redshift, integrate_mass)

        num_rows = 2
        num_cols = 4

        fig, axes = plt.subplots(
            num_rows, num_cols,
            figsize=(num_cols * 4., num_rows * 4.2),
            gridspec_kw={"wspace": 0.05, "hspace": 0.12}
        )

        # =====================================================
        # RGB image
        # order = [blue, green, red] in the config
        # =====================================================
        if ('rgbfilter' not in globals()) or (rgbfilter is None) or (len(rgbfilter) != 3):
            raise ValueError("rgbfilter must be defined in the config as a list of 3 filters, e.g. ['F115W','F150W','F277W'].")

        bad_rgb = [f for f in rgbfilter if f not in user_filternum]
        if len(bad_rgb) > 0:
            raise ValueError(f"These rgbfilter entries are not in user_filternum: {bad_rgb}")

        blue_filt  = rgbfilter[0]
        green_filt = rgbfilter[1]
        red_filt   = rgbfilter[2]

        try:
            obj_prefix = get_object_prefix(projectname, cigdata, i)
        except Exception as e:
            print(str(e))
            obj_prefix = None

        ax = axes[0, 0]
        if obj_prefix is None:
            blank_panel(ax, "RGB")
        else:
            red_path = (
                homedir + '/cutout_stamp_' + str(cutoutsize) + '/' + red_filt + '_conv/' +
                obj_prefix + '_' + red_filt + '_' + str(galid) + '.fits'
            )
            green_path = (
                homedir + '/cutout_stamp_' + str(cutoutsize) + '/' + green_filt + '_conv/' +
                obj_prefix + '_' + green_filt + '_' + str(galid) + '.fits'
            )
            blue_path = (
                homedir + '/cutout_stamp_' + str(cutoutsize) + '/' + blue_filt + '_conv/' +
                obj_prefix + '_' + blue_filt + '_' + str(galid) + '.fits'
            )

            red_data = get_cutout_data(red_path)
            green_data = get_cutout_data(green_path)
            blue_data = get_cutout_data(blue_path)

            if (red_data is None) or (green_data is None) or (blue_data is None):
                print(f"[{galid}] RGB: no data")
                blank_panel(ax, "RGB")
            else:
                if projectname[0] == "JADES":
                    rgb_image = make_lupton_rgb(red_data, green_data, blue_data, stretch=0.15, Q=3)
                elif projectname[0] == "PRIMER":
                    rgb_image = make_lupton_rgb(red_data, green_data, blue_data, stretch=1, Q=3)
                elif projectname[0] == "BEACON":
                    rgb_image = make_lupton_rgb(red_data, green_data, blue_data, stretch=0.3, Q=3)
                elif projectname[0] == "COSMOSWEB":
                    rgb_image = make_lupton_rgb(red_data, green_data, blue_data, stretch=0.3, Q=3)
                else:
                    rgb_image = make_lupton_rgb(red_data, green_data, blue_data, stretch=0.3, Q=3)

                ax.imshow(rgb_image, origin="lower")
                ax.tick_params(axis='both', which='both', bottom=False, top=False, left=False, right=False,
                               labelbottom=False, labelleft=False)
                divider = make_axes_locatable(ax)
                cax = divider.append_axes("bottom", size="5%", pad=0.1)
                cax.axis("off")
                ax.text(
                    0.05, 0.96, obj_prefix + '-' + str(cigdata['id'][i]),
                    transform=ax.transAxes, va='top', ha='left',
                    fontsize=12, color='w', fontweight='bold'
                )
                ax.text(
                    0.05, 0.89, "$z$=" + str(round(cigdata['redshift'][i], 2)),
                    transform=ax.transAxes, va='top', ha='left',
                    fontsize=11, color='w'
                )

                x0, y0 = 0.05, 0.05
                pieces = [(red_filt, "red"), (green_filt, "lime"), (blue_filt, "dodgerblue")]
                for txt, col in pieces:
                    ax.text(x0, y0, txt, transform=ax.transAxes, color=col, fontsize=15,
                            va="center", ha="left", fontweight='bold')
                    y0 += 0.08

        # =====================================================
        # F090W
        # =====================================================
        ax = axes[0, 1]
        F090wimage = get_obs_col(obsdata, 'jwst.nircam.F090W')
        #F090wimage = get_obs_col(obsdata, 'hst.acs.wfc.F814W')
        if F090wimage is None:
            print(f"[{galid}] F090W: no data")
            blank_panel(ax, "F090W [nJy]")
            #blank_panel(ax, "F814W [nJy]")
        else:
            F090wimage = F090wimage * 1000000
            sfr_uv_grid = np.full((cutoutsize, cutoutsize), np.nan)
            sfr_uv_grid[y_pixel, x_pixel] = F090wimage

            im = ax.imshow(sfr_uv_grid, origin="lower", vmin=0, cmap="inferno")
            ax.tick_params(axis='both', which='both', bottom=False, top=False, left=False, right=False,
                           labelbottom=False, labelleft=False)
            divider = make_axes_locatable(ax)
            cax = divider.append_axes("bottom", size="5%", pad=0.1)
            plt.colorbar(im, cax=cax, orientation='horizontal')
            ax.text(0.05, 0.95, "F090W [nJy]", transform=ax.transAxes, va='top', ha='left', fontsize=12, color='k')
            #ax.text(0.05, 0.95, "F814W [nJy]", transform=ax.transAxes, va='top', ha='left', fontsize=12, color='k')

        # =====================================================
        # F444W
        # =====================================================
        ax = axes[0, 2]
        F444wimage = get_obs_col(obsdata, 'jwst.nircam.F444W')
        if F444wimage is None:
            print(f"[{galid}] F444W: no data")
            blank_panel(ax, "F444W [nJy]")
        else:
            F444wimage = F444wimage * 1000000
            sfr_uv_grid = np.full((cutoutsize, cutoutsize), np.nan)
            sfr_uv_grid[y_pixel, x_pixel] = F444wimage

            im = ax.imshow(sfr_uv_grid, origin="lower", vmin=0, cmap="inferno")
            ax.tick_params(axis='both', which='both', bottom=False, top=False, left=False, right=False,
                           labelbottom=False, labelleft=False)
            divider = make_axes_locatable(ax)
            cax = divider.append_axes("bottom", size="5%", pad=0.1)
            plt.colorbar(im, cax=cax, orientation='horizontal')
            ax.text(0.05, 0.95, "F444W [nJy]", transform=ax.transAxes, va='top', ha='left', fontsize=12, color='k')

        # =====================================================
        # color of 115-277
        # =====================================================
        ax = axes[0, 3]
        F115wimage = get_obs_col(obsdata, 'jwst.nircam.F115W')
        F277wimage = get_obs_col(obsdata, 'jwst.nircam.F277W')
        if (F115wimage is None) or (F277wimage is None):
            print(f"[{galid}] F115W-F277W: no data")
            blank_panel(ax, "F115W - F277W [mag]")
        else:
            F115wimage = F115wimage * 1e6
            F277wimage = F277wimage * 1e6
            with np.errstate(divide='ignore', invalid='ignore'):
                colorimage = -2.5 * np.log10(F115wimage / F277wimage)
            colorimage[~np.isfinite(colorimage)] = np.nan

            color_grid = np.full((cutoutsize, cutoutsize), np.nan)
            color_grid[y_pixel, x_pixel] = colorimage

            im = ax.imshow(color_grid, origin="lower", vmin=-1, vmax=2, cmap="rainbow")
            ax.tick_params(axis='both', which='both', bottom=False, top=False, left=False, right=False,
                           labelbottom=False, labelleft=False)
            divider = make_axes_locatable(ax)
            cax = divider.append_axes("bottom", size="5%", pad=0.1)
            plt.colorbar(im, cax=cax, orientation='horizontal')
            ax.text(0.05, 0.95, "F115W - F277W [mag]", transform=ax.transAxes, va='top', ha='left', fontsize=12, color='k')

        # =====================================================
        # SED model maps
        # =====================================================
        if code_type == "cigale":
            stellar_mass = np.log10(np.array(fitdata['bayes.stellar.m_star'][:-1], dtype=float))
            age = np.array(fitdata['bayes.stellar.age_m_star'][:-1], dtype=float) / 1000.0
            dust = np.array(fitdata['bayes.attenuation.E_BVs'][:-1], dtype=float)
            sfr = np.array(fitdata['bayes.sfh.sfr'][:-1], dtype=float)
        else:
            col_mass = find_bagpipe_col(
                fitdata.colnames,
                exact_list=["stellar_mass_50", "stellar_mass"],
                contains_list=["stellar_mass"]
            )
            col_age = find_bagpipe_col(
                fitdata.colnames,
                exact_list=["mass_weighted_age_50", "stellar_age_50", "age_50"],
                contains_list=["mass_weighted_age", "stellar_age", "age"]
            )
            col_sfr = find_bagpipe_col(
                fitdata.colnames,
                exact_list=["sfr_50", "sfr"],
                contains_list=["sfr"]
            )
            col_av = find_bagpipe_col(
                fitdata.colnames,
                exact_list=["Av_50", "dust:Av_50", "dust_Av_50"],
                contains_list=["av"]
            )

            if col_mass is None:
                print(f"[{galid}] No mass column in BAGPIPE output")
                plt.close(fig)
                continue

            stellar_mass = np.array(fitdata[col_mass][:-1], dtype=float)
            age = np.array(fitdata[col_age][:-1], dtype=float) if col_age else np.full(len(x_pixel), np.nan)
            dust = np.array(fitdata[col_av][:-1], dtype=float) / 4.1 if col_av else np.full(len(x_pixel), np.nan)
            sfr = np.array(fitdata[col_sfr][:-1], dtype=float) if col_sfr else np.full(len(x_pixel), np.nan)

        # Stellar Mass
        ax = axes[1, 0]
        mass_grid = np.full((cutoutsize, cutoutsize), np.nan)
        mass_grid[y_pixel, x_pixel] = stellar_mass
        im = ax.imshow(mass_grid, origin="lower", vmin=np.nanmin(stellar_mass))
        ax.tick_params(axis='both', which='both', bottom=False, top=False, left=False, right=False,
                       labelbottom=False, labelleft=False)
        divider = make_axes_locatable(ax)
        cax = divider.append_axes("bottom", size="5%", pad=0.1)
        plt.colorbar(im, cax=cax, orientation='horizontal')
        ax.text(0.05, 0.95, "Stellar Mass [$\\mathrm{log}(M_*/M_\\odot)$]", transform=ax.transAxes,
                va='top', ha='left', fontsize=13, color='k')
        ax.text(0.05, 0.12, "$\\mathrm{log}(M_{*, integrate}/M_{\\odot})$=" + str("{:.2f}".format(integrate_mass)),
                transform=ax.transAxes, va='top', ha='left', fontsize=13, color='k')

        # Stellar age
        ax = axes[1, 1]
        age_grid = np.full((cutoutsize, cutoutsize), np.nan)
        age_grid[y_pixel, x_pixel] = age
        im = ax.imshow(age_grid, origin="lower", vmin=np.nanmin(age), cmap="turbo")
        ax.tick_params(axis='both', which='both', bottom=False, top=False, left=False, right=False,
                       labelbottom=False, labelleft=False)
        divider = make_axes_locatable(ax)
        cax = divider.append_axes("bottom", size="5%", pad=0.1)
        plt.colorbar(im, cax=cax, orientation='horizontal')
        ax.text(0.05, 0.95, "Stellar age [Gyr]", transform=ax.transAxes,
                va='top', ha='left', fontsize=12, color='k')

        # Dust extinction
        ax = axes[1, 2]
        dust_grid = np.full((cutoutsize, cutoutsize), np.nan)
        dust_grid[y_pixel, x_pixel] = dust
        im = ax.imshow(dust_grid, origin="lower", vmin=0, vmax=0.6, cmap="bwr")
        ax.tick_params(axis='both', which='both', bottom=False, top=False, left=False, right=False,
                       labelbottom=False, labelleft=False)
        divider = make_axes_locatable(ax)
        cax = divider.append_axes("bottom", size="5%", pad=0.1)
        plt.colorbar(im, cax=cax, orientation='horizontal')
        ax.text(0.05, 0.95, "E(B-V)", transform=ax.transAxes,
                va='top', ha='left', fontsize=12, color='k')

        # SFR
        ax = axes[1, 3]
        sfr_grid = np.full((cutoutsize, cutoutsize), np.nan)
        sfr_grid[y_pixel, x_pixel] = sfr
        vmin = np.nanpercentile(sfr, 2)
        vmax = np.nanpercentile(sfr, 98)
        im = ax.imshow(sfr_grid, origin="lower", vmin=vmin, vmax=vmax, cmap="inferno")
        ax.tick_params(axis='both', which='both', bottom=False, top=False, left=False, right=False,
                       labelbottom=False, labelleft=False)
        divider = make_axes_locatable(ax)
        cax = divider.append_axes("bottom", size="5%", pad=0.1)
        plt.colorbar(im, cax=cax, orientation='horizontal')
        ax.text(0.05, 0.95, "SFR(SED) [$M_\\odot/\\mathrm{yr}$]", transform=ax.transAxes,
                va='top', ha='left', fontsize=12, color='k')

        fig.savefig(outfile_pdf, bbox_inches='tight')
        fig.savefig(outfile_png, bbox_inches='tight')
        print(f"[{galid}] wrote SED output: {outfile_pdf}")
        print(f"[{galid}] wrote SED output: {outfile_png}")
        plt.close(fig)
