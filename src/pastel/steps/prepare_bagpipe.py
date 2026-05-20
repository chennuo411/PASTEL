"Multipleobj SED fitting: Add all the pixel to get integrate, then put it into cigale/Bagpipe run"
"This is for BAGPIPE (currently first generate the CIGALE catalog, then create the bagpipe catalog, not independent)" 


cigdata = Table.read(get_final_sedfitting_path(), format='ascii')

# --------------------------------------------------
# IMPORTANT:
# This section assumes your CIGALE catalogs are already created.
# It will create BAGPIPE catalogs for BOTH:
#   /CSFH/
#   /delayed/
# using the new folder style:
#   xxx/cigale_run/jwst_pastel_xxx/CSFH/BEACON_1420+5253_xxx
#   xxx/bagpipe_run/jwst_pastel_xxx/CSFH/BEACON_1420+5253_xxx
# --------------------------------------------------

mode_map = {
    "CSFH": "CSFH",
    "delayed": "delayed",
}

for i in range(len(cigdata)):
    galid = cigdata['id'][i]

    obj_prefix = get_object_prefix(projectname, cigdata, i)
    obj_folder = get_object_folder(projectname, cigdata, i)

    for mode_name, folder_name in mode_map.items():

        # -------------------------
        # Input: CIGALE catalog
        # -------------------------
        rundir0 = os.path.join(cigalerundir, folder_name, obj_folder)
        input_file = os.path.join(
            rundir0,
            obj_prefix + "_" + str(galid) + "_pastel.dat"
        )

        # -------------------------
        # Output: BAGPIPE catalog
        # clear old folder first
        # -------------------------
        rundir = os.path.join(bagpiperundir, folder_name, obj_folder)
        output_file = os.path.join(
            rundir,
            obj_prefix + "_" + str(galid) + "_pastel.dat"
        )

        if skip_existing_bagpipe_prepare and os.path.exists(output_file):
            print(f"[{galid}] skip existing BAGPIPE {mode_name}: {output_file}")
            continue

        # Clear old BAGPIPE prepare folder and remake when recomputing.
        if os.path.exists(rundir):
            shutil.rmtree(rundir)
        os.makedirs(rundir, exist_ok=True)

        if not os.path.exists(input_file):
            print(f"[{galid}] Missing {mode_name} CIGALE catalog: {input_file}")
            continue

        # 1) Read and preserve the comment/header line
        with open(input_file, "r") as f:
            comment = f.readline().lstrip("# ").strip()
        colnames = comment.split()

        # 2) Read the table body
        df = pd.read_csv(
            input_file,
            sep=r"\s+",
            comment="#",
            header=None,
            names=colnames,
            engine="python"
        )

        # 3) Convert from mJy to uJy for BAGPIPE
        cols_to_convert = df.columns[4:]
        df[cols_to_convert] = df[cols_to_convert] * 1e3

        # 4) Write output
        with open(output_file, "w") as f:
            f.write("# " + " ".join(colnames) + "\n")
            df.to_csv(
                f,
                sep=" ",
                index=False,
                header=False,
                float_format="%.6e",
                na_rep='-99',
            )

        print(f"[{galid}] wrote BAGPIPE {mode_name}: {output_file}")

