#!/usr/bin/env python3
"""Generate validation metrics and publication-quality figures for the
PimM-like (PAS-LuxR) regulator HMM profile.
"""

from __future__ import annotations

from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parent.parent
ANALYSIS_DIR = ROOT / "Analysis"
FIG_DIR = ANALYSIS_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

LOO_CSV = ANALYSIS_DIR / "master_hmmsearch_results.csv"
MIBIG4_CSV = ANALYSIS_DIR / "mibig_4.0_hmmsearch_results.csv"
SWEEP_CSV = ANALYSIS_DIR / "antismash_threshold_sweep.csv"
MANIFEST_CSV = ROOT / "model" / "PimM_training_manifest.csv"

RECOMMENDED_CUTOFF = 165.0


def plot_mibig4_score_distribution(df4: pd.DataFrame) -> None:
    """Plot bimodal score distribution across MIBiG 4.0 by Pfam domain architecture."""
    fig, ax = plt.subplots(figsize=(10.5, 5.6), dpi=200)

    # Group into clean architectural categories
    def simplify_arch(row: pd.Series) -> str:
        arch = row["Pfam_Architecture"]
        if row["Is_Actino_PAS_LuxR_GT"]:
            if arch == "PAS+GerE":
                return "Actinobacterial PAS+GerE (n={})".format(
                    int(((df4["Is_Actino_PAS_LuxR_GT"]) & (df4["Pfam_Architecture"] == "PAS+GerE")).sum())
                )
            return "Polyene PAS-LuxR (GerE-only Pfam, n={})".format(
                int(((df4["Is_Actino_PAS_LuxR_GT"]) & (df4["Pfam_Architecture"] != "PAS+GerE")).sum())
            )
        if arch == "LAL (AAA+GerE)":
            return "LAL regulators (AAA+GerE)"
        if arch == "Two-component Response_reg+GerE":
            return "Two-component (Response_reg+GerE)"
        if arch == "GerE only":
            return "Other LuxR/GerE-only"
        return "Multi-PAS / Other"

    df4 = df4.copy()
    df4["Plot_Group"] = df4.apply(simplify_arch, axis=1)

    # Deterministic group order & colorblind-safe palette
    groups = [g for g in df4["Plot_Group"].unique()]
    palette = {}
    for g in groups:
        if "Actinobacterial PAS+GerE" in g:
            palette[g] = "#0072B2"
        elif "Polyene PAS-LuxR" in g:
            palette[g] = "#009E73"
        elif "LAL" in g:
            palette[g] = "#D55E00"
        elif "Response_reg" in g:
            palette[g] = "#CC79A7"
        elif "Other LuxR/GerE-only" in g:
            palette[g] = "#E69F00"
        else:
            palette[g] = "#7F7F7F"

    bins = np.arange(0, max(410, df4["full_seq_score"].max() + 20), 10)
    ordered_groups = sorted(
        groups,
        key=lambda x: (
            0 if "Actinobacterial" in x else 1 if "Polyene" in x else 2 if "Other LuxR" in x else 3 if "Response" in x else 4
        ),
    )

    hist_data = [df4.loc[df4["Plot_Group"] == g, "full_seq_score"].dropna().values for g in ordered_groups]
    colors = [palette[g] for g in ordered_groups]
    ax.hist(hist_data, bins=bins, stacked=True, color=colors, edgecolor="white", linewidth=0.5, label=ordered_groups)

    ax.axvline(RECOMMENDED_CUTOFF, color="#111111", linestyle="--", linewidth=1.8, label=f"Recommended cutoff ({RECOMMENDED_CUTOFF:.0f})")

    # Annotate separation zone
    pos_scores = df4.loc[df4["Is_Actino_PAS_LuxR_GT"], "full_seq_score"]
    neg_scores = df4.loc[~df4["Is_Actino_PAS_LuxR_GT"], "full_seq_score"]
    min_pos = float(pos_scores.min())
    max_neg = float(neg_scores.max())
    ax.axvspan(max_neg, min_pos, color="#009E73", alpha=0.10, zorder=0)
    ax.annotate(
        f"Clean separation gap\n({max_neg:.1f} to {min_pos:.1f} bits)",
        xy=((max_neg + min_pos) / 2, ax.get_ylim()[1] * 0.72),
        ha="center",
        fontsize=9,
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#009E73", alpha=0.9),
    )

    ax.set_xlabel("Full-sequence HMMER bitscore (hmmscan --nobias)", fontsize=11)
    ax.set_ylabel("Number of MIBiG 4.0 proteins", fontsize=11)
    ax.set_title("MIBiG 4.0 PimM_like HMM Score Distribution by Pfam Domain Architecture", fontsize=12.5, fontweight="bold")
    ax.legend(loc="upper right", fontsize=8.5, frameon=True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "mibig4_score_distribution.png", dpi=200)
    plt.close(fig)


def plot_cv_and_class_breakdown(loo_df: pd.DataFrame, manifest_df: pd.DataFrame, df4: pd.DataFrame) -> None:
    """Two-panel validation figure: LOO vs LOCO bitscores and MIBiG 4.0 NP class breakdown."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.6), dpi=200, gridspec_kw={"width_ratios": [1.25, 1.0]})

    # Panel A: LOO vs LOCO HSP bitscores
    merged = loo_df.merge(
        manifest_df[["Sequence_ID", "Regulator", "Is_Polyene"]],
        left_on="target_name",
        right_on="Sequence_ID",
        how="left",
    ).sort_values("antismash_hmmscan_hsp_score", ascending=True)

    y = np.arange(len(merged))
    colors = ["#0072B2" if p else "#D55E00" for p in merged["Is_Polyene"]]

    ax1.scatter(merged["antismash_hmmscan_hsp_score"], y, color=colors, s=60, zorder=3, label="LOO HSP bitscore")
    ax1.scatter(
        merged["loco_antismash_hsp_score"],
        y,
        facecolors="none",
        edgecolors=colors,
        linewidths=1.6,
        marker="D",
        s=55,
        zorder=3,
        label="LOCO (>=90% ID) HSP bitscore",
    )
    for idx, (_, r) in enumerate(merged.iterrows()):
        ax1.plot([r["loco_antismash_hsp_score"], r["antismash_hmmscan_hsp_score"]], [idx, idx], color="#999999", lw=1, zorder=2)

    ax1.axvline(RECOMMENDED_CUTOFF, color="#111111", linestyle="--", lw=1.6, label=f"antiSMASH cutoff ({RECOMMENDED_CUTOFF:.0f})")
    ax1.set_yticks(y)
    ax1.set_yticklabels([f"{r['Regulator']} ({'Polyene' if r['Is_Polyene'] else 'Non-polyene'})" for _, r in merged.iterrows()], fontsize=8.8)
    ax1.set_xlabel("antiSMASH hmmscan HSP bitscore (--nobias)", fontsize=10.5)
    ax1.set_title("A. Leave-One-Out & Leave-One-Cluster-Out CV", fontsize=11.5, fontweight="bold")
    ax1.legend(loc="lower right", fontsize=8, frameon=True)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B: MIBiG 4.0 hits above cutoff by Natural Product Category (unique BGCs)
    above = df4[df4["passes_antismash_cov"] & (df4["antismash_hsp_score"] >= RECOMMENDED_CUTOFF)].copy()
    bgc_cats = above.drop_duplicates(subset=["BGC_ID", "NP_Category"])
    cat_counts = bgc_cats["NP_Category"].value_counts().sort_values(ascending=True)

    bar_colors = ["#0072B2" if "Polyene macrolide" == c else "#E69F00" for c in cat_counts.index]
    bars = ax2.barh(np.arange(len(cat_counts)), cat_counts.values, color=bar_colors, edgecolor="white")
    ax2.set_yticks(np.arange(len(cat_counts)))
    ax2.set_yticklabels(cat_counts.index, fontsize=9.2)
    ax2.set_xlabel("Number of distinct MIBiG 4.0 BGCs (>= 165 bits)", fontsize=10.5)
    ax2.set_title("B. MIBiG 4.0 BGCs Above Cutoff (>=165 bits)", fontsize=10.8, fontweight="bold")
    ax2.set_xlim(0, max(cat_counts.values) + 3)
    for bar in bars:
        w = bar.get_width()
        ax2.text(w + 0.3, bar.get_y() + bar.get_height() / 2, f"{int(w)}", va="center", fontsize=9.5, fontweight="bold")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "cv_and_class_breakdown.png", dpi=200)
    plt.close(fig)


def main() -> None:
    loo_df = pd.read_csv(LOO_CSV)
    manifest_df = pd.read_csv(MANIFEST_CSV)
    df4 = pd.read_csv(MIBIG4_CSV)
    sweep_df = pd.read_csv(SWEEP_CSV)

    plot_mibig4_score_distribution(df4)
    plot_cv_and_class_breakdown(loo_df, manifest_df, df4)

    above = df4[df4["passes_antismash_cov"] & (df4["antismash_hsp_score"] >= RECOMMENDED_CUTOFF)]
    below = df4[~(df4["passes_antismash_cov"] & (df4["antismash_hsp_score"] >= RECOMMENDED_CUTOFF))]
    print("=== VALIDATION SUMMARY ===")
    print(f"LOO full-seq hmmsearch scores: min={loo_df['hmmsearch_score'].min():.1f}, max={loo_df['hmmsearch_score'].max():.1f}")
    print(f"LOO antiSMASH HSP scores: min={loo_df['antismash_hmmscan_hsp_score'].min():.1f}, max={loo_df['antismash_hmmscan_hsp_score'].max():.1f}")
    print(f"LOCO antiSMASH HSP scores: min={loo_df['loco_antismash_hsp_score'].min():.1f}, max={loo_df['loco_antismash_hsp_score'].max():.1f}")
    print(f"MIBiG 4.0 hits >= {RECOMMENDED_CUTOFF:.0f} bits (antiSMASH HSP): {len(above)} proteins across {above['BGC_ID'].nunique()} unique BGCs")
    print(f"  Polyene BGCs: {above[above['Is_Polyene']]['BGC_ID'].nunique()}, Non-polyene BGCs: {above[~above['Is_Polyene']]['BGC_ID'].nunique()}")
    print(f"Lowest GT positive in MIBiG 4.0 (antiSMASH HSP): {above['antismash_hsp_score'].min():.1f}")
    print(f"Highest non-PAS-LuxR protein in MIBiG 4.0 (raw HSP): {below['raw_best_hsp_score'].max():.1f} | (full-seq): {below['full_seq_score'].max():.1f}")
    print("\nThreshold sweep around 140-190:")
    print(sweep_df[(sweep_df["Cutoff_HSP_Bitscore"] >= 140) & (sweep_df["Cutoff_HSP_Bitscore"] <= 190)].to_string(index=False))


if __name__ == "__main__":
    main()
