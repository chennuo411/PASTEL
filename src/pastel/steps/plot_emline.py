"plot emission line map"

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
    galid = cigdata['id'][i]
    redshift = cigdata['redshift'][i]
    obj_prefix = get_object_prefix(projectname, cigdata, i)
    obj_folder = get_object_folder(projectname, cigdata, i)

    outfile_pdf = os.path.join(
        emlineresultdir,
        f"{obj_prefix}_{galid}_emline_output_{run_type}.pdf"
    )
    outfile_png = os.path.join(
        emlineresultdir,
        f"{obj_prefix}_{galid}_emline_output_{run_type}.png"
    )
    if skip_existing_emline_plot and os.path.exists(outfile_pdf) and os.path.exists(outfile_png):
        print(f"[{galid}] skip existing emission-line map: {outfile_pdf}")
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

    emlinefile = os.path.join(
        emlineresultdir,
        f"{obj_prefix}_{galid}_{run_type.lower()}_emline.cat"
    )

    if not os.path.exists(obsfile):
        print(f"[{galid}] Missing obsdata: {obsfile}")
        continue
    if not os.path.exists(emlinefile):
        print(f"[{galid}] Missing emline output: {emlinefile}")
        continue

    obsdata = Table.read(obsfile, format='ascii')
    fitdata = Table.read(emlinefile, format='ascii')

    if 'best.stellar.m_star' in fitdata.colnames:
        integrate_mass = np.log10(fitdata['best.stellar.m_star'][-1])
    elif 'bayes.stellar.m_star' in fitdata.colnames:
        integrate_mass = np.log10(fitdata['bayes.stellar.m_star'][-1])
    else:
        integrate_mass = np.nan

    print(galid, redshift, integrate_mass)

    # pixel rows only
    x_pixel = np.array(obsdata['x_pixel'][:-1], dtype=int)
    y_pixel = np.array(obsdata['y_pixel'][:-1], dtype=int)

    num_rows = 1
    num_cols = 4

    fig, axes = plt.subplots(
        num_rows, num_cols,
        figsize=(4 * 4., 1 * 4.2),
        gridspec_kw={"wspace": 0.05, "hspace": 0.12}
    )

    # -------------------------------------------------
    # Hα flux
    # -------------------------------------------------
    ha_flux = np.array(fitdata['f_ha_obs'][:-1], dtype=float)
    ha_flux[~np.isfinite(ha_flux)] = np.nan
    ha_flux[ha_flux <= 0] = np.nan

    ha_flux_grid = np.full((cutoutsize, cutoutsize), np.nan)
    ha_flux_grid[y_pixel, x_pixel] = ha_flux

    ax = axes[0]
    ax.tick_params(
        axis='both',
        which='both',
        bottom=False,
        top=False,
        left=False,
        right=False,
        labelbottom=False,
        labelleft=False
    )
    vmin = np.nanmin(ha_flux) if np.any(np.isfinite(ha_flux)) else 0
    vmax = np.nanpercentile(ha_flux[np.isfinite(ha_flux)], 98) if np.any(np.isfinite(ha_flux)) else 1
    im = ax.imshow(ha_flux_grid, origin="lower", vmin=vmin, vmax=vmax, cmap="turbo")
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("bottom", size="5%", pad=0.1)
    plt.colorbar(im, cax=cax, orientation='horizontal')
    ax.text(
        0.05, 0.95, "H$\\alpha$ flux",
        transform=ax.transAxes,
        va='top', ha='left',
        fontsize=13, color='k'
    )

    # -------------------------------------------------
    # EW_Hα
    # -------------------------------------------------
    ha_ew = np.array(fitdata['Ha_EW'][:-1], dtype=float)
    ha_ew[~np.isfinite(ha_ew)] = np.nan
    ha_ew[ha_ew <= 0] = np.nan
    log_ha_ew = np.log10(ha_ew)

    ha_ew_grid = np.full((cutoutsize, cutoutsize), np.nan)
    ha_ew_grid[y_pixel, x_pixel] = log_ha_ew

    ax = axes[1]
    ax.tick_params(
        axis='both',
        which='both',
        bottom=False,
        top=False,
        left=False,
        right=False,
        labelbottom=False,
        labelleft=False
    )
    im = ax.imshow(ha_ew_grid, origin="lower", vmin=1, vmax=3.5, cmap="turbo")
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("bottom", size="5%", pad=0.1)
    plt.colorbar(im, cax=cax, orientation='horizontal')
    ax.text(
        0.05, 0.95, "H$\\alpha$ equivalent width",
        transform=ax.transAxes,
        va='top', ha='left',
        fontsize=12, color='k'
    )

    # -------------------------------------------------
    # [OIII] flux
    # -------------------------------------------------
    o3_flux = np.array(fitdata['f_o3_obs'][:-1], dtype=float)
    o3_flux[~np.isfinite(o3_flux)] = np.nan
    o3_flux[o3_flux <= 0] = np.nan

    o3_flux_grid = np.full((cutoutsize, cutoutsize), np.nan)
    o3_flux_grid[y_pixel, x_pixel] = o3_flux

    ax = axes[2]
    ax.tick_params(
        axis='both',
        which='both',
        bottom=False,
        top=False,
        left=False,
        right=False,
        labelbottom=False,
        labelleft=False
    )
    vmin = np.nanmin(o3_flux) if np.any(np.isfinite(o3_flux)) else 0
    vmax = np.nanpercentile(o3_flux[np.isfinite(o3_flux)], 98) if np.any(np.isfinite(o3_flux)) else 1
    im = ax.imshow(o3_flux_grid, origin="lower", vmin=vmin, vmax=vmax, cmap="rainbow")
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("bottom", size="5%", pad=0.1)
    plt.colorbar(im, cax=cax, orientation='horizontal')
    ax.text(
        0.05, 0.95, "[OIII] flux",
        transform=ax.transAxes,
        va='top', ha='left',
        fontsize=12, color='k'
    )

    # -------------------------------------------------
    # EW_[OIII]
    # -------------------------------------------------
    o3_ew = np.array(fitdata['o3_EW'][:-1], dtype=float)
    o3_ew[~np.isfinite(o3_ew)] = np.nan
    o3_ew[o3_ew <= 0] = np.nan
    log_o3_ew = np.log10(o3_ew)

    o3_ew_grid = np.full((cutoutsize, cutoutsize), np.nan)
    o3_ew_grid[y_pixel, x_pixel] = log_o3_ew

    ax = axes[3]
    ax.tick_params(
        axis='both',
        which='both',
        bottom=False,
        top=False,
        left=False,
        right=False,
        labelbottom=False,
        labelleft=False
    )
    im = ax.imshow(o3_ew_grid, origin="lower", vmin=1, vmax=3.5, cmap="rainbow")
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("bottom", size="5%", pad=0.1)
    plt.colorbar(im, cax=cax, orientation='horizontal')
    ax.text(
        0.05, 0.95, "[OIII] equivalent width",
        transform=ax.transAxes,
        va='top', ha='left',
        fontsize=12, color='k'
    )

    # -------------------------------------------------
    # Save
    # -------------------------------------------------
    outpdf = os.path.join(emlineresultdir, f"{obj_prefix}_{galid}_emline_output_{run_type}.pdf")
    outpng = os.path.join(emlineresultdir, f"{obj_prefix}_{galid}_emline_output_{run_type}.png")

    fig.savefig(outpdf, bbox_inches='tight')
    fig.savefig(outpng, bbox_inches='tight')
    plt.close(fig)

