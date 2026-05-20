"wrapper for running CIGALE SED fitting"

cigdata = Table.read(get_final_sedfitting_path(), format='ascii')


sfh_mode = str(sfh_mode).strip()
if sfh_mode.upper() == "CSFH":
    run_type = "CIGALE_CSFH"
elif sfh_mode.lower() == "delayed":
    run_type = "CIGALE_DELAYED"
else:
    raise ValueError("sfh_mode must be either 'CSFH' or 'delayed'.")
# options automatically controlled by sfh_mode:
# "CIGALE_CSFH"
# "CIGALE_DELAYED"

run_fit = True
run_plots = False
quiet_mode = True

# Skip CIGALE run if out/ already exists
skip_if_out_exists = skip_existing_cigale_run

# If CIGALE is in another conda environment:
use_conda_env_for_cigale = False
cigale_env_name = "cigale2025"

# cigdata, projectname, cigalerundir must already exist

# =========================================================
# Define subfolder
# =========================================================
if run_type == "CIGALE_CSFH":
    subfolder = "CSFH"
elif run_type == "CIGALE_DELAYED":
    subfolder = "delayed"
else:
    raise ValueError(f"Unknown run_type for CIGALE section: {run_type}")

print("run_type  =", run_type)
print("subfolder =", subfolder)

# =========================================================
# Loop over objects
# =========================================================
for i in range(len(cigdata)):
    galid = cigdata["id"][i]
    obj_folder = get_object_folder(projectname, cigdata, i)

    cigale_workdir = Path(cigalerundir) / subfolder / obj_folder

    if not run_fit:
        continue

    if not cigale_workdir.exists():
        print(f"[{galid}] Missing CIGALE workdir")
        continue

    out_dir = cigale_workdir / "out"
    if skip_if_out_exists and out_dir.exists():
        print(f"[{galid}] Skip CIGALE {subfolder} (CIGALE-out exists)")
        continue

    if use_conda_env_for_cigale:
        run_cmd = ["conda", "run", "-n", cigale_env_name, "pcigale", "run"]
        plot_cmd = ["conda", "run", "-n", cigale_env_name, "pcigale-plots", "sed"]
    else:
        run_cmd = ["pcigale", "run"]
        plot_cmd = ["pcigale-plots", "sed"]

    try:
        if quiet_mode:
            with open(os.devnull, "w") as fnull:
                subprocess.run(
                    run_cmd,
                    cwd=str(cigale_workdir),
                    check=True,
                    stdout=fnull,
                    stderr=fnull
                )
        else:
            subprocess.run(
                run_cmd,
                cwd=str(cigale_workdir),
                check=True
            )

        if run_plots:
            if quiet_mode:
                with open(os.devnull, "w") as fnull:
                    subprocess.run(
                        plot_cmd,
                        cwd=str(cigale_workdir),
                        check=True,
                        stdout=fnull,
                        stderr=fnull
                    )
            else:
                subprocess.run(
                    plot_cmd,
                    cwd=str(cigale_workdir),
                    check=True
                )

        print(f"[{galid}] Finished CIGALE {subfolder}")

    except subprocess.CalledProcessError as e:
        print(f"[{galid}] Run failed: {e}")

print("\n All CIGALE fitting done.")

