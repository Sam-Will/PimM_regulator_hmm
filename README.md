# PimM-like (PAS–LuxR) Regulator HMM Model
**Author:** Sam Williams  
**Date:** 2026-12-02  

---

## Model Overview

This model is designed to identify **PimM-like (PAS–LuxR) pathway-specific transcriptional regulators** (~190–280 aa, combining an N-terminal PAS sensory domain and a C-terminal LuxR/GerE helix-turn-helix DNA-binding domain). Previously, antiSMASH did not annotate these genes as regulators, despite their central role in controlling the biosynthesis of a clinically important class of antifungal natural products.

### Natural Product Classes Regulated by PimM-like Regulators
Although strongly enriched in polyene macrolides, PAS–LuxR regulators also occur natively in several non-polyene pathways (and can cross-regulate non-polyene clusters such as oligomycin, avermectin, antimycin, clavulanic acid, and cephamycin C):
- **Polyene macrolides (clinical & antifungal NPs):** amphotericin B (`AmphRIV`), nystatin A1 (`NysRIV`), pimaricin/natamycin (`PimM`, `ScnRII`, `SgnM`), candicidin/FR-008 (`FscRI`), filipin (`PteF`, `FilF`), rimocidin (`RimR1`), tetramycin (`TtmRIV`), lucensomycin (`LcmRII`), aureofuscin (`AurJ3M`), reedsmycins (`RdmF`), NPP A1 (`NppRIV`/`CppRIV`)
- **Non-polyene polyol/glycosylated macrolides (MIBiG 4.0):** caniferolide, cyphomycin, brasilinolide, aculeximycin, ibomycin, epemicin, notonesomycin
- **Polyether ionophores:** salinomycin (`SalRIII`)
- **Nucleoside antifungals:** wuyiencin (`WysR`)
- **PKS–amino acid phytotoxins:** *N*-coronafacoyl-L-isoleucine (`CfaR`)

---

## Model Creation

This HMM model (`PimM_like`, HMMER3/f, length 212) was built from **15 non-redundant, experimentally characterised PAS–LuxR regulators** (**13 polyene** + **2 non-polyene**: `WysR` and `CfaR`), with exact 100% duplicates removed (`SgnM`, `SlnM`, `TetrRIV`).

- **Files Used:** [`model/PimM_all_together.fasta`](model/PimM_all_together.fasta), [`model/PimM_all_together_mafft.fasta`](model/PimM_all_together_mafft.fasta), and [`model/PimM_training_manifest.csv`](model/PimM_training_manifest.csv)
- **Model File:** [`model/PimM_model.hmm`](model/PimM_model.hmm)

```bash
mafft --auto model/PimM_all_together.fasta > model/PimM_all_together_mafft.fasta
hmmbuild -n PimM_like model/PimM_model.hmm model/PimM_all_together_mafft.fasta
hmmpress model/PimM_model.hmm
```

---

## Model Validation

Cross-validation was performed using **Leave-One-Out (LOO)** ([`Analysis/Leave_one_out_analysis.py`](Analysis/Leave_one_out_analysis.py)) and **Leave-One-Cluster-Out (LOCO, ≥90% identity)**:
- **Results Files:** [`Analysis/master_hmmsearch_results.csv`](Analysis/master_hmmsearch_results.csv) and [`Analysis/loco_cross_validation_results.csv`](Analysis/loco_cross_validation_results.csv)
- **LOO `hmmsearch` Score Range:** **141.7** (`CfaR`, *S. scabiei*) to **342.3** (`AurJ3M`, *S. aureofuscus*)
- **LOCO (≤90% ID) HSP Score Range:** **141.4** (`CfaR`) to **309.8** (`RimR1`)

---

## Application to MIBiG 4.0 Database

The model was benchmarked against MIBiG 4.0 using:

```bash
hmmscan --cpu 8 --noali --nobias --tblout mibig4.tbl --domtblout mibig4.domtbl model/PimM_model.hmm mibig_prot_seqs_4.0.fasta
```

- **Summary of Results ([`Analysis/mibig_4.0_hmmsearch_results.csv`](Analysis/mibig_4.0_hmmsearch_results.csv)):**
  - **PAS–LuxR Hits:** **27/27** actinobacterial PAS–LuxR regulators across **26 BGCs** (**14 polyene**, **12 non-polyene**) score **182.5–345.1** best-domain HSP bitscore (**182.7–345.4** full-sequence; lowest: `LcmRI` `182.5`, highest: `PteF` `SAV_409` `345.1`)
  - **Non-PAS–LuxR Ceiling:** All LAL (`AAA_16+GerE`), two-component (`Response_reg+GerE`), multi-PAS, and standalone `GerE` proteins score **≤ 133.3** HSP (**≤ 133.5** full-sequence), leaving a **49.2-bit** clean separation gap (`Precision = 1.000, Recall = 1.000, F1 = 1.000` across cutoffs **140–180** in [`Analysis/antismash_threshold_sweep.csv`](Analysis/antismash_threshold_sweep.csv))

**Suggested Cut-off based on bimodal distribution is 165**

![MIBiG 4.0 score distribution by Pfam architecture](Analysis/figures/mibig4_score_distribution.png)

---

## References
1. Antón, N. *et al.* (2007). PimM, a PAS domain positive regulator of pimaricin biosynthesis in *Streptomyces natalensis*. *Microbiology*, 153(9), 3174–3183. DOI: [10.1099/mic.0.2007/009126-0](https://doi.org/10.1099/mic.0.2007/009126-0)
2. Santos-Aberturas, J. *et al.* (2011). Functional conservation of PAS-LuxR transcriptional regulators in polyene macrolide biosynthesis. *Metabolic Engineering*, 13(6), 756–767. DOI: [10.1016/j.ymben.2011.09.011](https://doi.org/10.1016/j.ymben.2011.09.011)
3. Liu, Y. *et al.* (2014). Improvement of wuyiencin biosynthesis in *Streptomyces wuyiensis* CK-15 by identification of a key regulator, WysR. *J. Microbiol. Biotechnol.*, 24(12), 1644–1653. DOI: [10.4014/jmb.1405.05017](https://doi.org/10.4014/jmb.1405.05017)
4. Cheng, Z. *et al.* (2015). Regulation of coronafacoyl phytotoxin production by the PAS-LuxR family regulator CfaR in *Streptomyces scabies*. *PLOS ONE*, 10(3), e0122450. DOI: [10.1371/journal.pone.0122450](https://doi.org/10.1371/journal.pone.0122450)
5. Zhang, N. *et al.* (2022). Effect of PAS-LuxR family regulators on the secondary metabolism of *Streptomyces*. *Antibiotics*, 11(12), 1783. DOI: [10.3390/antibiotics11121783](https://doi.org/10.3390/antibiotics11121783)
