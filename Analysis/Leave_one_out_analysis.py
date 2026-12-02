#!/usr/bin/env python3
"""Leave-One-Out (LOO) and Leave-One-Cluster-Out (LOCO, >=90% ID) cross-validation
for the PimM-like (PAS-LuxR) regulator HMM model.

Mirrors the Sam-Will/StrR_regulator_hmm validation workflow while keeping
intermediate files inside temporary directories and adding antiSMASH-compatible
best-domain HSP bitscore and alignment-coverage metrics.
"""

from __future__ import annotations

import os
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, List, Tuple

import pandas as pd


ROOT = Path(__file__).resolve().parent.parent
FASTA_PATH = ROOT / "model" / "PimM_all_together.fasta"
ALIGNMENT_PATH = ROOT / "model" / "PimM_all_together_mafft.fasta"
ANALYSIS_DIR = ROOT / "Analysis"
RAW_LOO_CSV = ANALYSIS_DIR / "loo_raw_metrics.csv"
LOCO_CSV = ANALYSIS_DIR / "loco_cross_validation_results.csv"


def read_fasta(path: Path) -> List[Tuple[str, str]]:
    """Read sequences from a FASTA file preserving order."""
    records: List[Tuple[str, str]] = []
    name = None
    buf: List[str] = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(buf)))
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
    if name is not None:
        records.append((name, "".join(buf)))
    return records


def compute_clusters(records: List[Tuple[str, str]], aln_path: Path, threshold: float = 90.0) -> Dict[str, str]:
    """Group sequences at >= threshold % pairwise identity over min length."""
    aln = dict(read_fasta(aln_path))
    lengths = {name: len(seq) for name, seq in records}
    names = [name for name, _ in records]
    parent = {n: n for n in names}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: str, b: str) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for i, a in enumerate(names):
        for b in names[i + 1 :]:
            matches = sum(1 for x, y in zip(aln[a], aln[b]) if x == y and x != "-")
            pid = 100.0 * matches / min(lengths[a], lengths[b])
            if pid >= threshold:
                union(a, b)

    groups: Dict[str, List[str]] = {}
    for n in names:
        groups.setdefault(find(n), []).append(n)

    seq_to_cluster: Dict[str, str] = {}
    for idx, members in enumerate(groups.values(), start=1):
        label = members[0].split("_")[0] if len(members) == 1 else f"Clade_{members[0].split('_')[0]}_n{len(members)}"
        for m in members:
            seq_to_cluster[m] = label
    return seq_to_cluster


def eval_holdout(train_recs: List[Tuple[str, str]], test_recs: List[Tuple[str, str]]) -> List[dict]:
    """Train HMM on train_recs and evaluate test_recs with hmmsearch and antiSMASH hmmscan."""
    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        train_fa = td_path / "train.fasta"
        aln_fa = td_path / "train_mafft.fasta"
        hmm_file = td_path / "model.hmm"
        test_fa = td_path / "test.fasta"
        hs_tbl = td_path / "hmmsearch.tbl"
        scan_dom = td_path / "hmmscan.domtbl"

        with open(train_fa, "w", encoding="utf-8") as f:
            for name, seq in train_recs:
                f.write(f">{name}\n{seq}\n")
        with open(test_fa, "w", encoding="utf-8") as f:
            for name, seq in test_recs:
                f.write(f">{name}\n{seq}\n")

        with open(aln_fa, "w", encoding="utf-8") as f:
            subprocess.run(["mafft", "--quiet", "--auto", str(train_fa)], stdout=f, check=True)
        subprocess.run(["hmmbuild", "-n", "PimM_like", str(hmm_file), str(aln_fa)], stdout=subprocess.DEVNULL, check=True)
        subprocess.run(["hmmpress", "-f", str(hmm_file)], stdout=subprocess.DEVNULL, check=True)

        hmm_len = 0
        with open(hmm_file, encoding="utf-8") as f:
            for line in f:
                if line.startswith("LENG"):
                    hmm_len = int(line.split()[1])
                    break

        # StrR-style hmmsearch
        subprocess.run(
            ["hmmsearch", "--tblout", str(hs_tbl), "--noali", str(hmm_file), str(test_fa)],
            stdout=subprocess.DEVNULL,
            check=True,
        )
        # antiSMASH-style hmmscan (--nobias)
        subprocess.run(
            ["hmmscan", "--nobias", "--noali", "--domtblout", str(scan_dom), str(hmm_file), str(test_fa)],
            stdout=subprocess.DEVNULL,
            check=True,
        )

        hs_hits: Dict[str, tuple] = {}
        with open(hs_tbl, encoding="utf-8") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                p = line.split()
                hs_hits[p[0]] = (float(p[4]), float(p[5]), float(p[6]), float(p[7]), float(p[8]))

        scan_hits: Dict[str, tuple] = {}
        with open(scan_dom, encoding="utf-8") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                p = line.split()
                qname = p[3]
                full_eval, full_score, full_bias = float(p[6]), float(p[7]), float(p[8])
                dom_ievalue, dom_score, dom_bias = float(p[12]), float(p[13]), float(p[14])
                cov = (int(p[18]) - int(p[17]) + 1) / hmm_len if hmm_len else 0.0
                if qname not in scan_hits or dom_score > scan_hits[qname][4]:
                    scan_hits[qname] = (full_eval, full_score, full_bias, dom_ievalue, dom_score, dom_bias, cov)

        rows = []
        for name, seq in test_recs:
            hs = hs_hits.get(name, (None, None, None, None, None))
            sc = scan_hits.get(name, (None, None, None, None, None, None, 0.0))
            rows.append(
                {
                    "target_name": name,
                    "seq_length": len(seq),
                    "hmm_length": hmm_len,
                    "hmmsearch_evalue": hs[0],
                    "hmmsearch_score": hs[1],
                    "hmmsearch_bias": hs[2],
                    "hmmsearch_best_dom_evalue": hs[3],
                    "hmmsearch_best_dom_score": hs[4],
                    "antismash_hmmscan_full_score": sc[1],
                    "antismash_hmmscan_hsp_score": sc[4],
                    "antismash_hmmscan_hsp_evalue": sc[3],
                    "antismash_hmm_coverage": round(sc[6], 4),
                }
            )
        return rows


def main() -> None:
    records = read_fasta(FASTA_PATH)
    clusters = compute_clusters(records, ALIGNMENT_PATH, threshold=90.0)

    # 1. Leave-One-Out (LOO)
    loo_rows = []
    for i, test_rec in enumerate(records):
        train_recs = [r for j, r in enumerate(records) if j != i]
        res = eval_holdout(train_recs, [test_rec])[0]
        res["cluster_90id"] = clusters[test_rec[0]]
        loo_rows.append(res)
    loo_df = pd.DataFrame(loo_rows)
    loo_df.to_csv(RAW_LOO_CSV, index=False)

    # 2. Leave-One-Cluster-Out (LOCO)
    loco_rows = []
    unique_clusters = list(dict.fromkeys(clusters[r[0]] for r in records))
    for cl in unique_clusters:
        train_recs = [r for r in records if clusters[r[0]] != cl]
        test_recs = [r for r in records if clusters[r[0]] == cl]
        for res in eval_holdout(train_recs, test_recs):
            res["cluster_90id"] = cl
            res["cluster_size"] = len(test_recs)
            loco_rows.append(res)
    loco_df = pd.DataFrame(loco_rows)
    loco_df.to_csv(LOCO_CSV, index=False)
    print(f"Saved LOO ({len(loo_df)} rows) to {RAW_LOO_CSV}")
    print(f"Saved LOCO ({len(loco_df)} rows across {len(unique_clusters)} clusters) to {LOCO_CSV}")


if __name__ == "__main__":
    main()
