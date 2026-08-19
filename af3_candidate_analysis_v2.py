"""
AF3 candidate screening pipeline
=================================
Compares AlphaFold3 predictions of synthetic vLRR-NLR candidates binding
effectors against wild-type benchmark complexes (Rx-PvxCP, Sr35-AvrSr35),
producing a standardised, ranked shortlist per backbone.

MODEL TYPES supported:
    "vLRR_only"          — vLRR domain + effector (no NLR backbone)
    "backbone_effector"  — full chimeric NLR + effector

INPUT ASSUMPTIONS (standard AF3 server output layout):
    Each prediction lives in its own folder containing:
        <job>_summary_confidences_0.json   -> iptm, ptm, ranking_score, chain_pair_iptm
        <job>_full_data_0.json             -> full PAE matrix, per-token plddt, chain ids
        <job>_model_0.cif                  -> top-ranked model structure
    If your filenames differ, edit find_prediction_files() below.

MANIFEST CSV columns:
    job_id          folder name / job identifier
    backbone        "Rx" or "Sr35" for backbone models; "vLRR_only" for isolated vLRR
    candidate_id    candidate name, or "WT" for benchmark rows
    effector        effector tested (e.g. "PvxCP", "AvrSr35", "SRE12")
    model_type      "vLRR_only" or "backbone_effector"
    chain_a         chain ID of NLR/vLRR in AF3 output (usually "A")
    chain_b         chain ID of effector in AF3 output (usually "B")
    aa_length       sequence length of vLRR/NLR chain (for length bias analysis)
    is_wt_benchmark True for the two WT positive-control rows
    is_multi_effector True if this candidate is tested against multiple effectors

USAGE:
    # Generate a manifest template first:
    python af3_candidate_analysis.py --make_template

    # Run the full pipeline:
    python af3_candidate_analysis.py --manifest manifest.csv --data_dir ./af3_outputs --out ranked_candidates.csv

    # Run with length bias analysis:
    python af3_candidate_analysis.py --manifest manifest.csv --data_dir ./af3_outputs --out ranked_candidates.csv --length_bias
"""

import argparse
import json
import os
import glob
import warnings
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

warnings.filterwarnings("ignore")


# ══════════════════════════════════════════════════════════════════════
# 1. LOCATE AF3 OUTPUT FILES
# ══════════════════════════════════════════════════════════════════════

def find_prediction_files(data_dir, job_id):
    """
    Return paths to (summary_confidences, full_data, model_cif) for a job.
    Searches inside a subfolder named job_id first, then falls back to
    data_dir itself (for flat directory layouts).
    Edit the glob patterns here if your AF3 output naming differs.
    """
    job_dir = os.path.join(data_dir, job_id)
    if not os.path.isdir(job_dir):
        job_dir = data_dir   # flat layout fallback

    def _find(*patterns):
        for pat in patterns:
            hits = glob.glob(os.path.join(job_dir, pat))
            if hits:
                return hits[0]
        return None

    summary = _find(
        f"*{job_id}*summary_confidences*0.json",
        "*summary_confidences*0.json",
    )
    full = _find(
        f"*{job_id}*full_data*0.json",
        "*full_data*0.json",
        f"*{job_id}*confidences*0.json",
        "*confidences*0.json",
    )
    model = _find(
        f"*{job_id}*model*0.cif",
        "*model*0.cif",
    )

    return summary, full, model


# ══════════════════════════════════════════════════════════════════════
# 2. CONFIDENCE METRICS FROM AF3 JSON
# ══════════════════════════════════════════════════════════════════════

def load_summary_metrics(summary_path):
    """
    Extract top-level AF3 confidence metrics from summary JSON.
    chain_pair_iptm gives interface-specific ipTM per chain pair —
    more precise than global ipTM when there are >2 chains.
    """
    with open(summary_path) as fh:
        d = json.load(fh)
    return {
        "iptm":            d.get("iptm"),
        "ptm":             d.get("ptm"),
        "ranking_score":   d.get("ranking_score"),
        "chain_pair_iptm": d.get("chain_pair_iptm"),
    }


def load_interface_confidences(full_path, chain_a, chain_b,
                                contact_pae_cutoff=12.0):
    """
    Compute interface-restricted PAE and pLDDT from the full confidences JSON.

    Restricts to residue pairs with PAE < contact_pae_cutoff to avoid
    diluting the score with irrelevant far-apart residue pairs.
    Both cross-chain PAE directions are included (AF3 PAE is asymmetric).
    """
    with open(full_path) as fh:
        d = json.load(fh)

    token_chain_ids = np.array(d["token_chain_ids"])
    pae    = np.array(d["pae"])
    plddt  = np.array(d.get("atom_plddts", d.get("token_plddts", [])))

    idx_a = np.where(token_chain_ids == chain_a)[0]
    idx_b = np.where(token_chain_ids == chain_b)[0]

    if len(idx_a) == 0 or len(idx_b) == 0:
        return {
            "interface_pae":   np.nan,
            "interface_plddt": np.nan,
            "n_low_pae_pairs": 0,
        }

    # Both cross-chain PAE directions
    cross_pae = np.concatenate([
        pae[np.ix_(idx_a, idx_b)].flatten(),
        pae[np.ix_(idx_b, idx_a)].flatten(),
    ])

    low_pae_mask   = cross_pae < contact_pae_cutoff
    interface_pae  = (cross_pae[low_pae_mask].mean()
                      if low_pae_mask.sum() > 0
                      else cross_pae.mean())

    interface_plddt = np.nan
    if len(plddt) == len(token_chain_ids):
        interface_idx   = np.concatenate([idx_a, idx_b])
        interface_plddt = float(plddt[interface_idx].mean())

    return {
        "interface_pae":   float(interface_pae),
        "interface_plddt": interface_plddt,
        "n_low_pae_pairs": int(low_pae_mask.sum()),
    }


# ══════════════════════════════════════════════════════════════════════
# 3. STRUCTURAL INTERFACE METRICS (contacts, BSA)
# ══════════════════════════════════════════════════════════════════════

def compute_structural_interface(cif_path, chain_a, chain_b,
                                  contact_cutoff=5.0):
    """
    Count interface contacts and estimate buried surface area (BSA)
    between two chains using Biopython + freesasa (optional).

    Requires: pip install biopython
    Optional: pip install freesasa  (for BSA calculation)
    """
    from Bio.PDB import MMCIFParser, NeighborSearch

    parser    = MMCIFParser(QUIET=True)
    structure = parser.get_structure("model", cif_path)
    model     = structure[0]

    if chain_a not in model or chain_b not in model:
        return {"n_contacts": np.nan, "bsa_complex_sasa": np.nan}

    atoms_a   = list(model[chain_a].get_atoms())
    atoms_b   = list(model[chain_b].get_atoms())
    ns        = NeighborSearch(atoms_a + atoms_b)

    contacts = set()
    for atom in atoms_a:
        for other in ns.search(atom.coord, contact_cutoff):
            if other.get_parent().get_parent().id == chain_b:
                contacts.add((
                    atom.get_parent().id,
                    other.get_parent().id,
                ))
    n_contacts = len(contacts)

    bsa = np.nan
    try:
        import freesasa
        result = freesasa.calc(freesasa.Structure(cif_path))
        bsa    = result.totalArea()
    except ImportError:
        pass

    return {"n_contacts": n_contacts, "bsa_complex_sasa": bsa}


# ══════════════════════════════════════════════════════════════════════
# 4. BUILD FULL METRICS TABLE
# ══════════════════════════════════════════════════════════════════════

def build_metrics_table(manifest, data_dir):
    """
    Iterate over manifest rows, locate AF3 outputs, and collect all metrics.
    Warns (but does not crash) if files are missing for a job.
    """
    rows = []
    for _, row in manifest.iterrows():
        job_id  = row["job_id"]
        chain_a = row["chain_a"]
        chain_b = row["chain_b"]

        summary_path, full_path, cif_path = find_prediction_files(
            data_dir, job_id
        )
        rec = dict(row)

        if summary_path:
            rec.update(load_summary_metrics(summary_path))
        else:
            print(f"  [WARN] No summary confidences found for {job_id}")

        if full_path:
            rec.update(load_interface_confidences(full_path, chain_a, chain_b))
        else:
            print(f"  [WARN] No full confidences found for {job_id}")

        if cif_path:
            try:
                rec.update(compute_structural_interface(
                    cif_path, chain_a, chain_b
                ))
            except Exception as e:
                print(f"  [WARN] Structural analysis failed for {job_id}: {e}")
        else:
            print(f"  [WARN] No model structure found for {job_id}")

        rows.append(rec)

    return pd.DataFrame(rows)


# ══════════════════════════════════════════════════════════════════════
# 5. NORMALISE AGAINST WT BENCHMARK AND RANK
# ══════════════════════════════════════════════════════════════════════

def normalize_and_rank(df):
    """
    For each (backbone × model_type) group independently:
      - Express each candidate's metrics relative to the WT benchmark
      - Compute an equal-weighted composite score
      - Rank within the group

    backbone_effector models are normalised against the WT for that backbone.
    vLRR_only models have no WT benchmark so are ranked on raw metrics only.

    Do NOT pool Rx and Sr35 — they are different LRR architectures.
    """
    out = []

    for (backbone, model_type), sub in df.groupby(["backbone", "model_type"]):
        sub = sub.copy()
        print(f"\n  Ranking: backbone={backbone}, model_type={model_type} "
              f"({len(sub)} rows)")

        # ── backbone_effector: normalise against WT ───────────────
        if model_type == "backbone_effector":
            wt_rows = sub[sub["is_wt_benchmark"] == True]

            if wt_rows.empty:
                print(f"  [WARN] No WT benchmark for {backbone} "
                      f"{model_type} — using raw metrics")
                _rank_raw(sub)
                out.append(sub)
                continue

            wt = wt_rows.iloc[0]
            rel_cols = []

            # ipTM: higher is better → ratio to WT
            if pd.notna(wt.get("iptm")) and wt["iptm"] > 0:
                sub["iptm_rel"] = sub["iptm"] / wt["iptm"]
                rel_cols.append("iptm_rel")

            # interface PAE: lower is better → WT / candidate
            if pd.notna(wt.get("interface_pae")) and wt["interface_pae"] > 0:
                sub["interface_pae_rel"] = (wt["interface_pae"]
                                            / sub["interface_pae"])
                rel_cols.append("interface_pae_rel")

            # contacts: higher is better → ratio to WT
            if ("n_contacts" in sub.columns
                    and sub["n_contacts"].notna().all()
                    and pd.notna(wt.get("n_contacts"))
                    and wt["n_contacts"] > 0):
                sub["n_contacts_rel"] = sub["n_contacts"] / wt["n_contacts"]
                rel_cols.append("n_contacts_rel")
            else:
                print(f"  [INFO] Contact data incomplete for {backbone} "
                      f"— composite uses ipTM + PAE only")

            if rel_cols:
                sub["composite_score"] = sub[rel_cols].mean(axis=1)
            else:
                sub["composite_score"] = np.nan

        # ── vLRR_only: no WT, rank on raw metrics ─────────────────
        else:
            _rank_raw(sub)

        # Rank within group (higher composite = better = rank 1)
        sub["rank_within_group"] = (
            sub["composite_score"]
            .rank(ascending=False, method="min")
            .astype("Int64")
        )
        out.append(sub)

    return pd.concat(out, ignore_index=True).sort_values(
        ["backbone", "model_type", "rank_within_group"]
    )


def _rank_raw(sub):
    """
    Rank vLRR_only candidates on raw metrics (no WT to normalise against).
    Composite = mean of min-max normalised ipTM, inverted PAE, contacts.
    """
    normed = []

    def _minmax(series, invert=False):
        mn, mx = series.min(), series.max()
        if mx == mn:
            return pd.Series(0.5, index=series.index)
        s = (series - mn) / (mx - mn)
        return 1 - s if invert else s

    if "iptm" in sub.columns and sub["iptm"].notna().any():
        sub["iptm_norm"] = _minmax(sub["iptm"])
        normed.append("iptm_norm")

    if "interface_pae" in sub.columns and sub["interface_pae"].notna().any():
        sub["interface_pae_norm"] = _minmax(sub["interface_pae"], invert=True)
        normed.append("interface_pae_norm")

    if ("n_contacts" in sub.columns and sub["n_contacts"].notna().any()):
        sub["n_contacts_norm"] = _minmax(sub["n_contacts"])
        normed.append("n_contacts_norm")

    sub["composite_score"] = (sub[normed].mean(axis=1)
                              if normed else np.nan)


# ══════════════════════════════════════════════════════════════════════
# 6. LENGTH BIAS ANALYSIS
# ══════════════════════════════════════════════════════════════════════

def length_bias_analysis(df, out_dir="."):
    """
    For each model_type, plot sequence length vs. binding metrics and
    compute Pearson r. Highlights multi-effector candidates.
    Prints a summary table of correlations.
    """
    print("\n" + "=" * 60)
    print("  Length bias analysis")
    print("=" * 60)

    # Exclude WT benchmarks from bias analysis
    df_cands = df[df["is_wt_benchmark"] == False].copy()

    metric_pairs = [
        ("iptm",          "ipTM",          False),
        ("interface_pae", "Interface PAE", True),   # lower is better
        ("n_contacts",    "Contact count", False),
    ]

    summary_rows = []

    for (backbone, model_type), sub in df_cands.groupby(["backbone", "model_type"]):
        if "aa_length" not in sub.columns or sub["aa_length"].isna().all():
            print(f"  [WARN] No aa_length data for {backbone} {model_type} — skipping")
            continue

        n_metrics = sum(1 for m, _, _ in metric_pairs
                        if m in sub.columns and sub[m].notna().any())
        if n_metrics == 0:
            continue

        fig, axes = plt.subplots(
            1, n_metrics,
            figsize=(6 * n_metrics, 5),
            facecolor="white"
        )
        if n_metrics == 1:
            axes = [axes]

        ax_idx = 0
        for metric, label, lower_better in metric_pairs:
            if metric not in sub.columns or sub[metric].isna().all():
                continue

            ax      = axes[ax_idx]
            lengths = sub["aa_length"].values
            scores  = sub[metric].values
            is_multi = sub.get("is_multi_effector",
                               pd.Series(False, index=sub.index)).values

            # ── Regular candidates ────────────────────────────────
            reg_mask = ~is_multi
            ax.scatter(
                lengths[reg_mask], scores[reg_mask],
                color="#1565C0", edgecolors="black",
                linewidth=0.5, s=80, alpha=0.75,
                zorder=3, label="Single-effector candidates"
            )

            # ── Multi-effector candidate ──────────────────────────
            if is_multi.any():
                ax.scatter(
                    lengths[is_multi], scores[is_multi],
                    color="#FFD600", edgecolors="black",
                    linewidth=0.8, s=130, alpha=0.95,
                    zorder=4, marker="*",
                    label="Multi-effector candidate"
                )
                # Vertical line connecting same-length points
                mx = lengths[is_multi][0]
                my = sorted(scores[is_multi])
                ax.plot([mx] * len(my), my,
                        color="#FFD600", linewidth=1.5,
                        linestyle="--", alpha=0.7, zorder=3)

            # ── Trend line ────────────────────────────────────────
            valid = ~np.isnan(lengths.astype(float)) & ~np.isnan(scores)
            if valid.sum() > 2:
                z = np.polyfit(lengths[valid], scores[valid], 1)
                p = np.poly1d(z)
                x_line = np.linspace(lengths[valid].min(),
                                     lengths[valid].max(), 100)
                r = np.corrcoef(lengths[valid], scores[valid])[0, 1]

                trend_colour = ("#C62828" if abs(r) > 0.7
                                else "#EF6C00" if abs(r) > 0.4
                                else "#2E7D32")
                ax.plot(x_line, p(x_line),
                        color=trend_colour, linewidth=1.5,
                        linestyle="--", alpha=0.8,
                        label=f"Trend (r = {r:.2f})")

                # Significance label
                if abs(r) > 0.7:
                    sig_text   = "⚠ Strong length bias"
                    sig_colour = "#C62828"
                elif abs(r) > 0.4:
                    sig_text   = "⚠ Moderate length bias"
                    sig_colour = "#EF6C00"
                else:
                    sig_text   = "✓ No significant bias"
                    sig_colour = "#2E7D32"

                ax.annotate(
                    sig_text,
                    xy=(0.5, -0.22),           # position below x-axis
                    xycoords="axes fraction",
                    ha="center", va="top",
                    fontsize=9,
                    color=sig_colour,
                    fontweight="bold",
                    annotation_clip=False      # allows drawing outside axes
                )

                # Also add r value as subtitle under the axis title
                ax.set_title(
                    f"{label}\nr = {r:.2f}",
                    fontsize=10, fontweight="bold"
                )

                summary_rows.append({
                    "model_type": model_type,
                    "metric":     metric,
                    "r":          round(r, 3),
                    "n":          int(valid.sum()),
                    "interpretation": sig_text.replace("⚠ ", "").replace("✓ ", ""),
                })

            ax.set_xlabel("Sequence length (AA)", fontsize=9)
            ax.set_ylabel(label, fontsize=9)
            ax.set_title(f"{label}", fontsize=10, fontweight="bold")
            ax.legend(fontsize=7, framealpha=0.9)
            ax.grid(True, alpha=0.3)
            ax_idx += 1

        fig.suptitle(
        f"Length bias — {backbone} {model_type}\n"
        f"★ = multi-effector candidate (same length, variable scores)",
        fontsize=11, fontweight="bold"
    )
        plt.tight_layout()
        plt.subplots_adjust(bottom=0.25)
        out_path = os.path.join(out_dir, f"length_bias_{backbone}_{model_type}.png")
        plt.savefig(out_path, dpi=300, bbox_inches="tight")
        plt.close()
        print(f"  Saved: {out_path}")

    # ── Print correlation summary table ───────────────────────────
    if summary_rows:
        summary_df = pd.DataFrame(summary_rows)
        print("\n  Correlation summary:")
        print(summary_df.to_string(index=False))
        summary_df.to_csv(
            os.path.join(out_dir, "length_bias_summary.csv"), index=False
        )


# ══════════════════════════════════════════════════════════════════════
# 7. MANIFEST TEMPLATE
# ══════════════════════════════════════════════════════════════════════

def generate_manifest_template(path="manifest_template.csv"):
    """Write a manifest CSV template with example rows for all model types."""
    template = pd.DataFrame([
        # ── WT benchmarks ─────────────────────────────────────────
        {"job_id": "rx_wt_pvxcp",      "backbone": "Rx",
         "candidate_id": "WT",         "effector": "PvxCP",
         "model_type": "backbone_effector",
         "chain_a": "A", "chain_b": "B",
         "aa_length": "",
         "is_wt_benchmark": True, "is_multi_effector": False},

        {"job_id": "sr35_wt_avrsr35",  "backbone": "Sr35",
         "candidate_id": "WT",         "effector": "AvrSr35",
         "model_type": "backbone_effector",
         "chain_a": "A", "chain_b": "B",
         "aa_length": "",
         "is_wt_benchmark": True, "is_multi_effector": False},

        # ── vLRR only examples ────────────────────────────────────
        {"job_id": "vlrr1_sre7",       "backbone": "vLRR_only",
         "candidate_id": "vLRR_1",     "effector": "SRE7",
         "model_type": "vLRR_only",
         "chain_a": "A", "chain_b": "B",
         "aa_length": 324,
         "is_wt_benchmark": False, "is_multi_effector": False},

        # ── Multi-effector candidate example ──────────────────────
        {"job_id": "vlrrx_sre7",       "backbone": "vLRR_only",
         "candidate_id": "vLRR_X",     "effector": "SRE7",
         "model_type": "vLRR_only",
         "chain_a": "A", "chain_b": "B",
         "aa_length": 255,
         "is_wt_benchmark": False, "is_multi_effector": True},

        {"job_id": "vlrrx_sre9",       "backbone": "vLRR_only",
         "candidate_id": "vLRR_X",     "effector": "SRE9",
         "model_type": "vLRR_only",
         "chain_a": "A", "chain_b": "B",
         "aa_length": 255,
         "is_wt_benchmark": False, "is_multi_effector": True},

        # ── Backbone + effector examples ──────────────────────────
        {"job_id": "rx_cfem_can_sre7", "backbone": "Rx",
         "candidate_id": "Rx-CFEM",    "effector": "SRE7",
         "model_type": "backbone_effector",
         "chain_a": "A", "chain_b": "B",
         "aa_length": "",
         "is_wt_benchmark": False, "is_multi_effector": False},

        {"job_id": "sr35_cfem_can_sre7", "backbone": "Sr35",
         "candidate_id": "Sr35-CFEM",    "effector": "SRE7",
         "model_type": "backbone_effector",
         "chain_a": "A", "chain_b": "B",
         "aa_length": "",
         "is_wt_benchmark": False, "is_multi_effector": False},
    ])
    template.to_csv(path, index=False)
    print(f"  Manifest template written to {path}")
    print("  Fill in one row per AF3 job, then re-run without --make_template")

# generation of combined candidate table to compare ranking in all backboe conditions
def generate_combined_candidate_table(ranked_df, out_path):
    """
    Pivot the ranked results into a candidate-centric table.
    
    For regular candidates: one row per candidate
    For multi-effector candidates (e.g. CFEM): one row per effector,
    so rank changes are directly comparable across the same effector.
    """
    # Exclude WT benchmarks
    df = ranked_df[ranked_df["is_wt_benchmark"] == False].copy()

    contexts = [
        ("vLRR_only", "vLRR_only",        "vLRR+effector"),
        ("Rx",        "backbone_effector", "Rx backbone"),
        ("Sr35",      "backbone_effector", "Sr35 backbone"),
    ]

    # ── Build base index from vLRR_only rows ──────────────────────
    # For multi-effector candidates, keep one row per effector
    # For regular candidates, keep one row per candidate
    base_rows = []
    vlrr_only = df[df["model_type"] == "vLRR_only"].copy()

    for _, row in vlrr_only.iterrows():
        base_rows.append({
            "Candidate":       row["candidate_id"],
            "Effector":        row["effector"],          # ← key for joining
            "vLRR length (AA)": row.get("aa_length", ""),
            "is_multi_effector": row.get("is_multi_effector", False),
        })

    base = pd.DataFrame(base_rows).drop_duplicates(
        subset=["Candidate", "Effector"]
    )

    # ── Add scores for each context ───────────────────────────────
    for backbone, model_type, label in contexts:
        subset = df[
            (df["backbone"]   == backbone) &
            (df["model_type"] == model_type)
        ][["candidate_id", "effector", "composite_score", "rank_within_group"]].copy()

        subset = subset.rename(columns={
            "candidate_id":     "Candidate",
            "effector":         "Effector",
            "composite_score":  f"{label} score",
            "rank_within_group": f"{label} rank",
        })

        # Join on BOTH candidate AND effector
        # → CFEM+SRE7 only matches with CFEM+SRE7 row
        # → CFEM+SRE9 only matches with CFEM+SRE9 row
        base = base.merge(
            subset,
            on=["Candidate", "Effector"],
            how="left"
        )

        # Round scores
        if f"{label} score" in base.columns:
            base[f"{label} score"] = base[f"{label} score"].round(3)

    # ── Add rank change columns ───────────────────────────────────
    # Only meaningful when comparing the SAME effector across contexts
    if "Rx backbone rank" in base.columns and "vLRR+effector rank" in base.columns:
        base["Rx rank change"] = (
            base["vLRR+effector rank"] - base["Rx backbone rank"]
        ).astype("Int64")

    if "Sr35 backbone rank" in base.columns and "vLRR+effector rank" in base.columns:
        base["Sr35 rank change"] = (
            base["vLRR+effector rank"] - base["Sr35 backbone rank"]
        ).astype("Int64")

    # ── Sort — multi-effector candidates grouped together ─────────
    base = base.sort_values(
        ["is_multi_effector", "Candidate", "vLRR+effector rank"],
        ascending=[True, True, True]   # regular candidates first,
    )                                  # then multi-effector grouped

    # ── Reorder columns ───────────────────────────────────────────
    col_order = ["Candidate", "Effector", "vLRR length (AA)"]
    for _, _, label in contexts:
        col_order += [f"{label} score", f"{label} rank"]
    col_order += ["Rx rank change", "Sr35 rank change"]

    # Only keep columns that exist
    col_order = [c for c in col_order if c in base.columns]

    # Drop helper column
    base = base.drop(columns=["is_multi_effector"], errors="ignore")
    base = base[col_order]

    base.to_csv(out_path, index=False)
    print(f"\n  ✅ Combined candidate table written to: {out_path}")
    print(base.to_string(index=False))

    return base

# ══════════════════════════════════════════════════════════════════════
# 8. MAIN
# ══════════════════════════════════════════════════════════════════════

def main():
    p = argparse.ArgumentParser(
        description="AF3 candidate screening pipeline"
    )
    p.add_argument("--manifest",      help="CSV manifest of AF3 jobs")
    p.add_argument("--data_dir",      help="Directory containing AF3 output folders")
    p.add_argument("--out",           default="ranked_candidates.csv",
                   help="Output CSV path (default: ranked_candidates.csv)")
    p.add_argument("--make_template", action="store_true",
                   help="Write a manifest template CSV and exit")
    p.add_argument("--length_bias",   action="store_true",
                   help="Run length bias analysis and save plots")
    args = p.parse_args()

    if args.make_template or not args.manifest:
        generate_manifest_template()
        return

    print("=" * 60)
    print("  AF3 Candidate Screening Pipeline")
    print("=" * 60)

    # ── Load manifest ─────────────────────────────────────────────
    manifest = pd.read_csv(args.manifest)
    print(f"\n  Loaded manifest: {len(manifest)} jobs")
    print(f"  Model types found: {manifest['model_type'].unique().tolist()}")

    # ── Build metrics table ───────────────────────────────────────
    print("\n  Collecting AF3 metrics...")
    df = build_metrics_table(manifest, args.data_dir)

    # ── Rank ──────────────────────────────────────────────────────
    print("\n  Normalising and ranking...")
    ranked = normalize_and_rank(df)
    ranked.to_csv(args.out, index=False)
    print(f"\n  ✅ Ranked results written to: {args.out}")

    # ── Length bias analysis ──────────────────────────────────────
    if args.length_bias:
        out_dir = os.path.dirname(args.out) or "."
        length_bias_analysis(ranked, out_dir=out_dir)

    # ── Terminal preview ──────────────────────────────────────────
    preview_cols = [
        "backbone", "model_type", "candidate_id", "effector",
        "iptm", "interface_pae", "composite_score", "rank_within_group"
    ]
    if "n_contacts" in ranked.columns:
        preview_cols.insert(6, "n_contacts")

    print("\n" + "=" * 60)
    print("  Results preview")
    print("=" * 60)
    print(ranked[preview_cols].to_string(index=False))

    # ── Generate combined candidate table ─────────────────────────
    combined_out = args.out.replace(".csv", "_combined_table.csv")
    generate_combined_candidate_table(ranked, out_path=combined_out)


if __name__ == "__main__":
    main()
    