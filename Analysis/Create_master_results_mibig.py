#!/usr/bin/env python3
"""Benchmark the PimM-like (PAS-LuxR) HMM against MIBiG 3.1 and MIBiG 4.0.

Replicates the Sam-Will/StrR_regulator_hmm hmmscan workflow (--noali --nobias)
and adds antiSMASH extras.py simulation (-E 1E-16 + HSP coverage refinement),
MIBiG 4.0 compound/class metadata, and Pfam-A domain architecture annotation.
"""

from __future__ import annotations

import glob
import json
import os
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Set, Tuple

import pandas as pd


ROOT = Path(__file__).resolve().parent.parent
HMM_PATH = ROOT / "model" / "PimM_model.hmm"
DATA_DIR = ROOT / "data"
ANALYSIS_DIR = ROOT / "Analysis"

MIBIG31_FASTA = DATA_DIR / "mibig_prot_seqs_3.1.fasta"
MIBIG40_FASTA = DATA_DIR / "mibig_prot_seqs_4.0.fasta"
MIBIG40_JSON_DIR = DATA_DIR / "mibig_json_4.0" / "mibig_json_4.0"
PFAM_MIBIG4_TBL = DATA_DIR / "pfam_mibig4.tbl"
PFAM_HMM = DATA_DIR / "diagnostic_pfam.hmm"

OUT_31_CSV = ANALYSIS_DIR / "mibig_3.1_hmmsearch_results.csv"
OUT_40_CSV = ANALYSIS_DIR / "mibig_4.0_hmmsearch_results.csv"
OUT_SWEEP_CSV = ANALYSIS_DIR / "antismash_threshold_sweep.csv"

POLYENE_BGCS: Set[str] = {
    "BGC0000034",  # candicidin
    "BGC0000059",  # filipin
    "BGC0000115",  # nystatin A1
    "BGC0000116",  # nystatin-like Pseudonocardia polyene A1 (NPP A1)
    "BGC0000125",  # pimaricin (if present in 3.1/4.0)
    "BGC0001491",  # 67-121C
    "BGC0001690",  # natamycin
    "BGC0001709",  # nystatin
    "BGC0001755",  # reedsmycin
    "BGC0001773",  # selvamicin (atypical antifungal polyene)
    "BGC0002032",  # pentamycin
    "BGC0002104",  # eurocidin D/E
    "BGC0002106",  # rimocidin
    "BGC0002333",  # lucensomycin
    "BGC0002540",  # tetramycin B
    "BGC0002788",  # 14-hydroxyisochainin
}

POLYOL_MACROLIDE_BGCS: Set[str] = {
    "BGC0000002",  # aculeximycin
    "BGC0001381",  # brasilinolide A-C
    "BGC0001619",  # ibomycin
    "BGC0001856",  # caniferolide A-D
    "BGC0001877",  # cyphomycin
    "BGC0001963",  # catenulisporolide A-D
    "BGC0002349",  # epemicin A/B
    "BGC0002541",  # notonesomycin A
}

PAS_DOMAINS = {"PAS", "PAS_3", "PAS_4", "PAS_8", "PAS_9", "PAS_10", "PAS_11"}
OTHER_TF_DOMAINS = {"Response_reg", "AAA_16", "AAA", "AAA_22", "BTAD"}
KNOWN_NO_PAS_ACTINO_PAS_LUXR = {"IH19_RS0119110", "QSE03596.1", "QIZ24097.1", "QSE03595.1"}


def get_hmm_length(hmm_path: Path) -> int:
    with open(hmm_path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("LENG"):
                return int(line.split()[1])
    raise ValueError(f"Could not find LENG in {hmm_path}")


def read_fasta_lengths(fasta_path: Path) -> Dict[str, int]:
    lengths: Dict[str, int] = {}
    cur = None
    seqlen = 0
    with open(fasta_path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur is not None:
                    lengths[cur] = seqlen
                cur = line[1:].split()[0]
                seqlen = 0
            else:
                seqlen += len(line)
    if cur is not None:
        lengths[cur] = seqlen
    return lengths


def load_mibig4_metadata() -> Dict[str, dict]:
    meta: Dict[str, dict] = {}
    for jp in glob.glob(str(MIBIG40_JSON_DIR / "BGC*.json")):
        with open(jp, encoding="utf-8") as handle:
            d = json.load(handle)
        acc = os.path.basename(jp).replace(".json", "")
        cmps = [c.get("name", "") for c in d.get("compounds", [])]
        biosyn = d.get("biosynthesis", {}).get("classes", [])
        classes = [c.get("class", "") for c in biosyn]
        org = d.get("taxonomy", {}).get("name", "")
        meta[acc] = {
            "compounds": "; ".join(cmps),
            "mibig_classes": "; ".join(classes),
            "organism": org,
        }
    return meta


def classify_np_group(bgc_id: str, compounds: str, mibig_classes: str) -> Tuple[bool, str]:
    if bgc_id in POLYENE_BGCS:
        return True, "Polyene macrolide"
    if bgc_id in POLYOL_MACROLIDE_BGCS:
        return False, "Non-polyene polyol/glycosylated macrolide"
    cl_low = compounds.lower()
    if "salinomycin" in cl_low:
        return False, "Polyether ionophore"
    if "coronafacoyl" in cl_low:
        return False, "PKS-amino acid phytotoxin"
    if "NRPS" in mibig_classes:
        return False, "NRPS or NRPS-PKS hybrid"
    if "PKS" in mibig_classes:
        return False, "Other PKS"
    return False, f"Other ({mibig_classes or 'unknown'})"


def classify_pfam_arch(doms: Set[str]) -> str:
    has_pas = bool(doms & PAS_DOMAINS)
    has_gere = "GerE" in doms
    if doms & {"AAA_16", "AAA", "AAA_22"} and has_gere:
        return "LAL (AAA+GerE)"
    if "Response_reg" in doms and has_gere:
        return "Two-component Response_reg+GerE"
    if "BTAD" in doms:
        return "SARP/BTAD"
    if has_pas and has_gere:
        return "PAS+GerE"
    if has_gere:
        return "GerE only"
    if has_pas:
        return "PAS only"
    if doms:
        return "+".join(sorted(doms))
    return "No diagnostic Pfam"


def ensure_pfam_mibig4() -> Dict[str, Set[str]]:
    if not PFAM_MIBIG4_TBL.exists():
        subprocess.run(
            [
                "hmmsearch",
                "--cut_ga",
                "--cpu",
                "8",
                "--noali",
                "--tblout",
                str(PFAM_MIBIG4_TBL),
                "-o",
                "/dev/null",
                str(PFAM_HMM),
                str(MIBIG40_FASTA),
            ],
            check=True,
        )
    prot_pfams: Dict[str, Set[str]] = defaultdict(set)
    with open(PFAM_MIBIG4_TBL, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            p = line.split()
            prot_pfams[p[0]].add(p[2])
    return prot_pfams


def run_hmmscan_mibig(fasta_path: Path, hmm_len: int, evalue_opt: List[str] | None = None) -> pd.DataFrame:
    """Run hmmscan matching StrR_regulator_hmm and antiSMASH extras.py (--noali --nobias)."""
    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        tbl_out = td_path / "scan.tbl"
        dom_out = td_path / "scan.domtbl"
        cmd = [
            "hmmscan",
            "--cpu",
            "8",
            "--noali",
            "--nobias",
            "--tblout",
            str(tbl_out),
            "--domtblout",
            str(dom_out),
        ]
        if evalue_opt:
            cmd.extend(evalue_opt)
        cmd.extend([str(HMM_PATH), str(fasta_path)])
        subprocess.run(cmd, stdout=subprocess.DEVNULL, check=True)

        # Parse full-sequence hits (tblout)
        tbl_rows: Dict[str, dict] = {}
        with open(tbl_out, encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                p = line.split()
                qname = p[2]
                tbl_rows[qname] = {
                    "target_name": qname,
                    "full_seq_evalue": float(p[4]),
                    "full_seq_score": float(p[5]),
                    "full_seq_bias": float(p[6]),
                    "tbl_best_dom_evalue": float(p[7]),
                    "tbl_best_dom_score": float(p[8]),
                }

        # Parse all HSPs from domtblout to replicate antiSMASH remove_incomplete
        hsps_by_query: Dict[str, List[Tuple[float, float, float, int, int]]] = defaultdict(list)
        with open(dom_out, encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                p = line.split()
                qname = p[3]
                dom_ievalue = float(p[12])
                dom_score = float(p[13])
                alifrom, alito = int(p[17]), int(p[18])
                cov = (alito - alifrom + 1) / hmm_len if hmm_len else 0.0
                hsps_by_query[qname].append((dom_score, dom_ievalue, cov, alifrom, alito))

        rows = []
        for qname, base in tbl_rows.items():
            hsps = hsps_by_query.get(qname, [])
            if hsps:
                raw_best = max(hsps, key=lambda x: x[0])
                complete = [h for h in hsps if h[2] > 0.5]
                if not complete:
                    fb = [h for h in hsps if h[2] > (1.0 / 3.0)]
                    if fb:
                        complete = [max(fb, key=lambda x: x[2])]
                refined = max(complete, key=lambda x: x[0]) if complete else None
            else:
                raw_best = (base["tbl_best_dom_score"], base["tbl_best_dom_evalue"], 0.0, 0, 0)
                refined = None

            row = dict(base)
            row["raw_best_hsp_score"] = raw_best[0]
            row["raw_best_hsp_evalue"] = raw_best[1]
            row["raw_best_hsp_coverage"] = round(raw_best[2], 4)
            row["passes_antismash_cov"] = refined is not None
            row["antismash_hsp_score"] = refined[0] if refined is not None else float("nan")
            row["antismash_hsp_coverage"] = round(refined[2], 4) if refined is not None else 0.0
            rows.append(row)

    df = pd.DataFrame(rows).sort_values("full_seq_score", ascending=False).reset_index(drop=True)
    return df


def main() -> None:
    hmm_len = get_hmm_length(HMM_PATH)
    prot_pfams = ensure_pfam_mibig4()
    meta4 = load_mibig4_metadata()
    lengths4 = read_fasta_lengths(MIBIG40_FASTA)

    # 1. MIBiG 3.1 (comparability with StrR_regulator_hmm)
    df31 = run_hmmscan_mibig(MIBIG31_FASTA, hmm_len)
    df31["BGC_ID"] = df31["target_name"].str.split("|").str[0].str.split(".").str[0]
    df31.to_csv(OUT_31_CSV, index=False)
    print(f"Saved {len(df31)} MIBiG 3.1 hits to {OUT_31_CSV}")

    # 2. MIBiG 4.0 full scan + enrichment
    df40 = run_hmmscan_mibig(MIBIG40_FASTA, hmm_len)
    enriched_rows = []
    for _, row in df40.iterrows():
        tid = row["target_name"]
        parts = tid.split("|")
        bgc_id = parts[0].split(".")[0]
        protein_id = parts[4] if len(parts) > 4 else tid
        product_ann = parts[5] if len(parts) > 5 else ""
        seq_len = lengths4.get(tid, 0)
        doms = prot_pfams.get(tid, set())
        arch = classify_pfam_arch(doms)
        m = meta4.get(bgc_id, {})
        compounds = m.get("compounds", "")
        mibig_classes = m.get("mibig_classes", "")
        is_polyene, np_cat = classify_np_group(bgc_id, compounds, mibig_classes)

        # Ground-truth actinobacterial PAS-LuxR definition:
        # Either Pfam PAS*+GerE (<350 aa, excluding Pseudomonas PAS_3/8/9 BGC0002379 and Response_reg/AAA)
        # OR curated Pfam-PAS-negative actinobacterial polyene PAS-LuxR (RimR1, LcmRII, LcmRI, TtmRIV BGC0002540)
        is_gt_pas_luxr = (
            (
                "GerE" in doms
                and bool(doms & {"PAS", "PAS_4"})
                and seq_len < 350
                and not bool(doms & OTHER_TF_DOMAINS)
            )
            or any(k in tid for k in KNOWN_NO_PAS_ACTINO_PAS_LUXR)
        )

        rec = row.to_dict()
        rec.update(
            {
                "BGC_ID": bgc_id,
                "Protein_ID": protein_id,
                "Annotation": product_ann,
                "Seq_Length": seq_len,
                "Organism": m.get("organism", ""),
                "Compounds": compounds,
                "MIBiG_Classes": mibig_classes,
                "Is_Polyene": is_polyene,
                "NP_Category": np_cat,
                "Pfam_Domains": ";".join(sorted(doms)) if doms else "None",
                "Pfam_Architecture": arch,
                "Is_Actino_PAS_LuxR_GT": is_gt_pas_luxr,
            }
        )
        enriched_rows.append(rec)

    df40_full = pd.DataFrame(enriched_rows)
    df40_full.to_csv(OUT_40_CSV, index=False)
    print(f"Saved {len(df40_full)} MIBiG 4.0 hits to {OUT_40_CSV}")

    # 3. antiSMASH extras.py exact simulation (-E 1E-16 + coverage filter) & threshold sweep
    df_as = run_hmmscan_mibig(MIBIG40_FASTA, hmm_len, evalue_opt=["-E", "1E-16"])
    gt_map = dict(zip(df40_full["target_name"], df40_full["Is_Actino_PAS_LuxR_GT"]))
    # Ensure any protein in MIBiG 4.0 that meets GT criteria but wasn't in df40_full is counted in total GT
    all_gt_ids = {
        pid
        for pid, sl in lengths4.items()
        if (
            (
                "GerE" in prot_pfams.get(pid, set())
                and bool(prot_pfams.get(pid, set()) & {"PAS", "PAS_4"})
                and sl < 350
                and not bool(prot_pfams.get(pid, set()) & OTHER_TF_DOMAINS)
            )
            or any(k in pid for k in KNOWN_NO_PAS_ACTINO_PAS_LUXR)
        )
    }
    total_gt = len(all_gt_ids)
    df_as["Is_GT"] = df_as["target_name"].isin(all_gt_ids)

    sweep_rows = []
    for cutoff in range(110, 225, 5):
        called = df_as[df_as["passes_antismash_cov"] & (df_as["antismash_hsp_score"] >= cutoff)]
        tp = int(called["Is_GT"].sum())
        fp = int((~called["Is_GT"]).sum())
        fn = total_gt - tp
        prec = tp / (tp + fp) if (tp + fp) else 1.0
        rec = tp / total_gt if total_gt else 0.0
        f1 = 2 * prec * rec / (prec + rec) if (prec + rec) else 0.0
        sweep_rows.append(
            {
                "Cutoff_HSP_Bitscore": cutoff,
                "Total_GT": total_gt,
                "TP": tp,
                "FP": fp,
                "FN": fn,
                "Precision": round(prec, 4),
                "Recall": round(rec, 4),
                "F1": round(f1, 4),
            }
        )
    pd.DataFrame(sweep_rows).to_csv(OUT_SWEEP_CSV, index=False)
    print(f"Saved antiSMASH threshold sweep (GT={total_gt}) to {OUT_SWEEP_CSV}")


if __name__ == "__main__":
    main()
