"wrapper for running BAGPIPE SED fitting (parallel version)"

# Warning: BAGPIPES is time-consuming.
# The worker function is kept in pastel.bagpipe_worker so multiprocessing
# can import/pickle it correctly in the installed package version.

import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor, as_completed

from pastel.bagpipe_worker import fit_one_bagpipe_worker

cigdata = Table.read(get_final_sedfitting_path(), format='ascii')

sfh_mode = str(sfh_mode).strip()
if sfh_mode.upper() == "CSFH":
    run_type = "BAGPIPE_CSFH"
elif sfh_mode.lower() == "delayed":
    run_type = "BAGPIPE_DELAYED"
else:
    raise ValueError("sfh_mode must be either 'CSFH' or 'delayed'.")
# options automatically controlled by sfh_mode:
# "BAGPIPE_CSFH"
# "BAGPIPE_DELAYED"

make_bagpipe_catalog = True
quiet_mode = True

# can be changed in pastel_config.py
n_workers = globals().get("n_workers", 4)

use_bagpipes_in_current_env = True
bagpipes_filter_root = os.path.join(pastel_code_dir, "bagpipes_filter")
bagpipes_snr_cap = 20.0

if not use_bagpipes_in_current_env:
    raise RuntimeError("BAGPIPES is not enabled in the current environment.")

# =========================================================
# Define subfolder / model type
# =========================================================
if run_type == "BAGPIPE_CSFH":
    subfolder = "CSFH"
    bag_model_type = "csfh"
elif run_type == "BAGPIPE_DELAYED":
    subfolder = "delayed"
    bag_model_type = "delayed"
else:
    raise ValueError(f"Unknown run_type for BAGPIPE section: {run_type}")

print("run_type       =", run_type)
print("subfolder      =", subfolder)
print("n_workers      =", n_workers)
print("BAGPIPE output root =", Path(bagpiperundir) / subfolder)

# =========================================================
# Build tasks
# =========================================================
results = []
tasks = []

for i in range(len(cigdata)):
    galid = int(cigdata["id"][i])
    zobj = float(cigdata["redshift"][i])
    obj_prefix = get_object_prefix(projectname, cigdata, i)
    obj_folder = obj_prefix + "_" + str(galid)

    expected_bagpipe_cat = (
        Path(bagpiperundir) /
        subfolder /
        "pipes" /
        "cats" /
        f"{subfolder}_{obj_folder}.fits"
    )

    if skip_existing_bagpipe_run and expected_bagpipe_cat.exists():
        print(f"[{galid}] skip existing BAGPIPE result: {expected_bagpipe_cat}")
        continue

    tasks.append({
        "galid": galid,
        "zobj": zobj,
        "obj_prefix": obj_prefix,
        "subfolder": subfolder,
        "cigalerundir": cigalerundir,
        "bagpiperundir": bagpiperundir,
        "bag_model_type": bag_model_type,
        "bagpipes_filter_root": bagpipes_filter_root,
        "bagpipes_snr_cap": bagpipes_snr_cap,
        "make_bagpipe_catalog": make_bagpipe_catalog,
        "quiet_mode": quiet_mode,
    })

# =========================================================
# Execute
# =========================================================
if len(tasks) == 0:
    print("No BAGPIPE objects to run.")

elif n_workers <= 1:
    print("Run BAGPIPE in serial mode.")

    for task in tasks:
        try:
            hostid = fit_one_bagpipe_worker(task)
            print(f"[{hostid}] Finished BAGPIPE {bag_model_type}")
            results.append(hostid)
        except Exception as e:
            print(f"✖ Error fitting galaxy {task['galid']}: {e}")

else:
    print(f"Run BAGPIPE in parallel mode with n_workers={n_workers}")

    # On macOS, fork is closest to the notebook behavior.
    ctx = mp.get_context("fork")

    with ProcessPoolExecutor(max_workers=n_workers, mp_context=ctx) as executor:
        futures = [executor.submit(fit_one_bagpipe_worker, task) for task in tasks]

        for fut in as_completed(futures):
            try:
                hostid = fut.result()
                print(f"[{hostid}] Finished BAGPIPE {bag_model_type}")
                results.append(hostid)
            except Exception as e:
                print(f"✖ Error fitting one galaxy: {e}")

print("All BAGPIPE done. Fitted hosts:", results)
