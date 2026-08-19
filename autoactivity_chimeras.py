"""
Batch ChimeraX analysis script -- Rx scaffold candidates only.

Compares every rxnbarc_* candidate folder against the Rx WT reference
(rxwt_nbarc_lrr_interaction), using each folder's model_0.cif file
(AF3's top-ranked model).

For each candidate, this script:
  1. Opens the model_0.cif file from inside its subfolder
  2. Aligns its CC-NB-ARC chain (chain A) to the WT reference chain A via
     matchmaker, and records the RMSD
  3. Runs "alphafold contacts" between chain A and chain B (distance 3A)
     and records the number of predicted contacts
  4. Saves the model as a .cxs session file
  5. Closes the model and moves to the next one

Results are written to a CSV file with one row per candidate.

BEFORE RUNNING:
  - Confirm CHIMERA_DIR and OUTPUT_CSV below are correct.
  - Run with TEST_MODE = True first and check the printed diagnostics
    (raw matchmaker output, pseudobond group names) before running the
    full batch -- see comments below for what to look for.
"""

from chimerax.core.commands import run
from chimerax.atomic import all_pseudobond_groups
import os
import csv

# ---- EDIT THESE IF NEEDED ----
CHIMERA_DIR = "/Users/vasilisaashurkova/Desktop/imperial_ABB/Research_Project/scripts/AlphaFold3_analysis/chimeras_alone"
WT_FOLDER_NAME = "rxwt_nbarc_lrr_interaction"
CANDIDATE_PREFIX = "rxnbarc_"   # only folders starting with this are processed
OUTPUT_CSV = os.path.join(CHIMERA_DIR, "rx_autoactivity_results.csv")
CHAIN_STRUCT = "A"   # CC + NB-ARC chain
CHAIN_LRR = "B"       # LRR chain
DISTANCE_CUTOFF = 3
TEST_MODE = False      # only processes the first candidate -- check output first
# --------------------------------


def find_model0(folder_path):
    """Find the model_0.cif file inside an AF3 output folder."""
    for fname in os.listdir(folder_path):
        if fname.endswith("_model_0.cif"):
            return os.path.join(folder_path, fname)
    return None


def find_pae0(folder_path):
    """Find the full_data_0.json (PAE data matching model_0) inside an AF3 output folder."""
    for fname in os.listdir(folder_path):
        if fname.endswith("_full_data_0.json"):
            return os.path.join(folder_path, fname)
    return None


results = []

# --- Open WT reference ---
wt_folder = os.path.join(CHIMERA_DIR, WT_FOLDER_NAME)
wt_file = find_model0(wt_folder)
if wt_file is None:
    raise FileNotFoundError(f"No *_model_0.cif found in {wt_folder}")

wt_models = run(session, f"open {wt_file}")
wt_model = wt_models[0]
wt_id = f"#{wt_model.id_string}"
print(f"WT reference opened from {wt_file} as {wt_id}")

# --- Build candidate list: only rxnbarc_* folders, excluding WT itself ---
candidate_folders = sorted(
    f for f in os.listdir(CHIMERA_DIR)
    if f.startswith(CANDIDATE_PREFIX)
    and os.path.isdir(os.path.join(CHIMERA_DIR, f))
)
print(f"Found {len(candidate_folders)} candidate folders.")

if TEST_MODE:
    candidate_folders = candidate_folders[:1]
    print("TEST_MODE is on -- only processing the first candidate:", candidate_folders)

for folder_name in candidate_folders:
    candidate_name = folder_name
    folder_path = os.path.join(CHIMERA_DIR, folder_name)
    model_path = find_model0(folder_path)

    if model_path is None:
        print(f"WARNING: no model_0.cif found in {folder_path}, skipping.")
        results.append({
            "candidate": candidate_name,
            "pruned_rmsd": None,
            "full_rmsd": None,
            "pruned_pairs": None,
            "full_pairs": None,
            "contact_count": None,
            "note": "no model_0.cif found"
        })
        continue

    print(f"\n--- Processing {candidate_name} ---")
    print(f"Model file: {model_path}")

    chimera_models = run(session, f"open {model_path}")
    chimera_model = chimera_models[0]
    cid = f"#{chimera_model.id_string}"

    # --- Load PAE data (required by "alphafold contacts") ---
    pae_path = find_pae0(folder_path)
    if pae_path is None:
        print(f"WARNING: no *_full_data_0.json found in {folder_path} -- "
              f"'alphafold contacts' will likely fail without PAE data.")
    else:
        # NOTE: syntax for this command may differ slightly by ChimeraX
        # version. If this errors, run "help alphafold pae" in the Shell
        # to check the exact expected syntax and adjust the line below.
        run(session, f"alphafold pae {cid} file {pae_path}")
        print(f"Loaded PAE data from {pae_path}")

    # --- Matchmaker alignment ---
    mm_result = run(
        session,
        f"matchmaker {cid}/{CHAIN_STRUCT} to {wt_id}/{CHAIN_STRUCT}"
    )
    print("Raw matchmaker return value:", repr(mm_result))

    pruned_rmsd = None
    full_rmsd = None
    pruned_pairs = None
    full_pairs = None
    try:
        first = mm_result[0]
        pruned_rmsd = first.get("final RMSD")
        full_rmsd = first.get("full RMSD")
        pruned_pairs = len(first.get("final match atoms"))
        full_pairs = len(first.get("full match atoms"))
    except Exception as e:
        print("Could not auto-extract RMSD/pair counts from the return value -- "
              "check the Log panel for the 'RMSD between N pruned atom pairs is X' "
              "message instead.", e)

    # --- AlphaFold contacts ---
    run(session, f"alphafold contacts {cid}/{CHAIN_STRUCT} to {cid}/{CHAIN_LRR} distance {DISTANCE_CUTOFF}")

    pbg_names = [pbg.name for pbg in all_pseudobond_groups(session)]
    print("Current pseudobond groups:", pbg_names)

    contact_count = None
    for pbg in all_pseudobond_groups(session):
        if "contact" in pbg.name.lower():
            contact_count = len(pbg.pseudobonds)
            print(f"Found contact group '{pbg.name}' with {contact_count} contacts")

    # --- Save session ---
    save_path = os.path.join(folder_path, f"{candidate_name}.cxs")
    run(session, f"save {save_path}")
    print(f"Saved session to {save_path}")

    results.append({
        "candidate": candidate_name,
        "pruned_rmsd": pruned_rmsd,
        "full_rmsd": full_rmsd,
        "pruned_pairs": pruned_pairs,
        "full_pairs": full_pairs,
        "contact_count": contact_count,
        "note": ""
    })

    run(session, f"close {cid}")

# Write results CSV
with open(OUTPUT_CSV, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=["candidate", "pruned_rmsd", "full_rmsd", "pruned_pairs", "full_pairs", "contact_count", "note"])
    writer.writeheader()
    writer.writerows(results)

print(f"\nDone. Results written to {OUTPUT_CSV}")


"""
Batch ChimeraX analysis script -- Sr35 scaffold candidates only.

Compares every rxnbarc_* candidate folder against the Rx WT reference
(sr35wt_nbarc_lrr_interaction), using each folder's model_0.cif file
(AF3's top-ranked model).

For each candidate, this script:
  1. Opens the model_0.cif file from inside its subfolder
  2. Aligns its CC-NB-ARC chain (chain A) to the WT reference chain A via
     matchmaker, and records the RMSD
  3. Runs "alphafold contacts" between chain A and chain B (distance 3A)
     and records the number of predicted contacts
  4. Saves the model as a .cxs session file
  5. Closes the model and moves to the next one

Results are written to a CSV file with one row per candidate.

BEFORE RUNNING:
  - Confirm CHIMERA_DIR and OUTPUT_CSV below are correct.
  - Run with TEST_MODE = True first and check the printed diagnostics
    (raw matchmaker output, pseudobond group names) before running the
    full batch -- see comments below for what to look for.
"""

from chimerax.core.commands import run
from chimerax.atomic import all_pseudobond_groups
import os
import csv

# ---- EDIT THESE IF NEEDED ----
CHIMERA_DIR = "/Users/vasilisaashurkova/Desktop/imperial_ABB/Research_Project/scripts/AlphaFold3_analysis/chimeras_alone"
WT_FOLDER_NAME = "sr35wt_nbarc_lrr_interaction"
CANDIDATE_PREFIX = "sr35nbarc_"   # only folders starting with this are processed
OUTPUT_CSV = os.path.join(CHIMERA_DIR, "sr35_autoactivity_results.csv")
CHAIN_STRUCT = "A"   # CC + NB-ARC chain
CHAIN_LRR = "B"       # LRR chain
DISTANCE_CUTOFF = 3
TEST_MODE = False      # only processes the first candidate -- check output first
# --------------------------------


def find_model0(folder_path):
    """Find the model_0.cif file inside an AF3 output folder."""
    for fname in os.listdir(folder_path):
        if fname.endswith("_model_0.cif"):
            return os.path.join(folder_path, fname)
    return None


def find_pae0(folder_path):
    """Find the full_data_0.json (PAE data matching model_0) inside an AF3 output folder."""
    for fname in os.listdir(folder_path):
        if fname.endswith("_full_data_0.json"):
            return os.path.join(folder_path, fname)
    return None


results = []

# --- Open WT reference ---
wt_folder = os.path.join(CHIMERA_DIR, WT_FOLDER_NAME)
wt_file = find_model0(wt_folder)
if wt_file is None:
    raise FileNotFoundError(f"No *_model_0.cif found in {wt_folder}")

wt_models = run(session, f"open {wt_file}")
wt_model = wt_models[0]
wt_id = f"#{wt_model.id_string}"
print(f"WT reference opened from {wt_file} as {wt_id}")

# --- Build candidate list: only rxnbarc_* folders, excluding WT itself ---
candidate_folders = sorted(
    f for f in os.listdir(CHIMERA_DIR)
    if f.startswith(CANDIDATE_PREFIX)
    and os.path.isdir(os.path.join(CHIMERA_DIR, f))
)
print(f"Found {len(candidate_folders)} candidate folders.")

if TEST_MODE:
    candidate_folders = candidate_folders[:1]
    print("TEST_MODE is on -- only processing the first candidate:", candidate_folders)

for folder_name in candidate_folders:
    candidate_name = folder_name
    folder_path = os.path.join(CHIMERA_DIR, folder_name)
    model_path = find_model0(folder_path)

    if model_path is None:
        print(f"WARNING: no model_0.cif found in {folder_path}, skipping.")
        results.append({
            "candidate": candidate_name,
            "pruned_rmsd": None,
            "full_rmsd": None,
            "pruned_pairs": None,
            "full_pairs": None,
            "contact_count": None,
            "note": "no model_0.cif found"
        })
        continue

    print(f"\n--- Processing {candidate_name} ---")
    print(f"Model file: {model_path}")

    chimera_models = run(session, f"open {model_path}")
    chimera_model = chimera_models[0]
    cid = f"#{chimera_model.id_string}"

    # --- Load PAE data (required by "alphafold contacts") ---
    pae_path = find_pae0(folder_path)
    if pae_path is None:
        print(f"WARNING: no *_full_data_0.json found in {folder_path} -- "
              f"'alphafold contacts' will likely fail without PAE data.")
    else:
        # NOTE: syntax for this command may differ slightly by ChimeraX
        # version. If this errors, run "help alphafold pae" in the Shell
        # to check the exact expected syntax and adjust the line below.
        run(session, f"alphafold pae {cid} file {pae_path}")
        print(f"Loaded PAE data from {pae_path}")

    # --- Matchmaker alignment ---
    mm_result = run(
        session,
        f"matchmaker {cid}/{CHAIN_STRUCT} to {wt_id}/{CHAIN_STRUCT}"
    )
    print("Raw matchmaker return value:", repr(mm_result))

    pruned_rmsd = None
    full_rmsd = None
    pruned_pairs = None
    full_pairs = None
    try:
        first = mm_result[0]
        pruned_rmsd = first.get("final RMSD")
        full_rmsd = first.get("full RMSD")
        pruned_pairs = len(first.get("final match atoms"))
        full_pairs = len(first.get("full match atoms"))
    except Exception as e:
        print("Could not auto-extract RMSD/pair counts from the return value -- "
              "check the Log panel for the 'RMSD between N pruned atom pairs is X' "
              "message instead.", e)

    # --- AlphaFold contacts ---
    run(session, f"alphafold contacts {cid}/{CHAIN_STRUCT} to {cid}/{CHAIN_LRR} distance {DISTANCE_CUTOFF}")

    pbg_names = [pbg.name for pbg in all_pseudobond_groups(session)]
    print("Current pseudobond groups:", pbg_names)

    contact_count = None
    for pbg in all_pseudobond_groups(session):
        if "contact" in pbg.name.lower():
            contact_count = len(pbg.pseudobonds)
            print(f"Found contact group '{pbg.name}' with {contact_count} contacts")

    # --- Save session ---
    save_path = os.path.join(folder_path, f"{candidate_name}.cxs")
    run(session, f"save {save_path}")
    print(f"Saved session to {save_path}")

    results.append({
        "candidate": candidate_name,
        "pruned_rmsd": pruned_rmsd,
        "full_rmsd": full_rmsd,
        "pruned_pairs": pruned_pairs,
        "full_pairs": full_pairs,
        "contact_count": contact_count,
        "note": ""
    })

    run(session, f"close {cid}")

# Write results CSV
with open(OUTPUT_CSV, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=["candidate", "pruned_rmsd", "full_rmsd", "pruned_pairs", "full_pairs", "contact_count", "note"])
    writer.writeheader()
    writer.writerows(results)

print(f"\nDone. Results written to {OUTPUT_CSV}")