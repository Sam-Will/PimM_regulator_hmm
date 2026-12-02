#!/usr/bin/env python3
"""Compile Leave-One-Out (LOO) cross-validation metrics into master_hmmsearch_results.csv,
matching Sam-Will/StrR_regulator_hmm while preventing duplicate-row bugs.
"""

from __future__ import annotations

from pathlib import Path
import pandas as pd


ANALYSIS_DIR = Path(__file__).resolve().parent
RAW_LOO_CSV = ANALYSIS_DIR / "loo_raw_metrics.csv"
LOCO_CSV = ANALYSIS_DIR / "loco_cross_validation_results.csv"
MASTER_CSV = ANALYSIS_DIR / "master_hmmsearch_results.csv"


def main() -> None:
    loo_df = pd.read_csv(RAW_LOO_CSV)
    loco_df = pd.read_csv(LOCO_CSV)[
        ["target_name", "cluster_size", "antismash_hmmscan_hsp_score", "hmmsearch_score"]
    ].rename(
        columns={
            "antismash_hmmscan_hsp_score": "loco_antismash_hsp_score",
            "hmmsearch_score": "loco_hmmsearch_score",
        }
    )

    merged = loo_df.merge(loco_df, on="target_name", how="left")
    merged = merged.sort_values("hmmsearch_score", ascending=False).reset_index(drop=True)
    merged.to_csv(MASTER_CSV, index=False)

    print(f"Wrote {len(merged)} unique LOO rows to {MASTER_CSV}")
    print(
        f"hmmsearch_score range: {merged['hmmsearch_score'].min():.1f} - {merged['hmmsearch_score'].max():.1f}"
    )
    print(
        f"antiSMASH HSP bitscore range (LOO): {merged['antismash_hmmscan_hsp_score'].min():.1f} - "
        f"{merged['antismash_hmmscan_hsp_score'].max():.1f}"
    )
    print(
        f"antiSMASH HSP bitscore range (LOCO >=90% ID): {merged['loco_antismash_hsp_score'].min():.1f} - "
        f"{merged['loco_antismash_hsp_score'].max():.1f}"
    )


if __name__ == "__main__":
    main()
