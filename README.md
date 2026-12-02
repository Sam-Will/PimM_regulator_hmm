# PimM-like (PAS–LuxR) Regulator HMM Model
**Author:** Sam Williams  
**Date:** 2026-12-02  

---

## Model Overview

This repository provides a validated profile Hidden Markov Model (`PimM_like`, HMMER3/f) for identifying **PimM-like (PAS–LuxR) pathway-specific transcriptional regulators** in actinomycete specialised metabolite biosynthetic gene clusters (BGCs), designed following the [`Sam-Will/StrR_regulator_hmm`](https://github.com/Sam-Will/StrR_regulator_hmm) workflow for integration into **antiSMASH** (`antismash/detection/genefunctions/tools/extras.py`).

PimM-like regulators (~190–280 aa) combine an N-terminal sensory **PAS** domain (`PF08448` / `PF00989`) with a C-terminal **LuxR-family helix-turn-helix** DNA-binding domain (`GerE`, `PF00196`) and lack an AAA+ ATPase domain (`AAA_16`, `PF13191`) or two-component receiver domain (`Response_reg`, `PF00072`). Standard Pfam scans alone miss several experimentally characterised polyene PAS–LuxR regulators (including **RimR1**, **TtmRIV**, and **LcmRII**) whose divergent PAS domains fall below Pfam's gathering thresholds (`--cut_ga`), motivating a dedicated full-length profile HMM.

---

## Literature Review: Are PimM-like Regulators Polyene-Specific?

**Short answer:** **No — while strongly enriched in polyene macrolides, PimM-like (PAS–LuxR) regulators are not strictly exclusive to polyene pathways.** Both published experimental evidence and our genome-mining audit of MIBiG 4.0 demonstrate native cluster-situated roles and regulatory cross-talk across several non-polyene natural product (NP) classes.

### 1. Canonical Polyene Macrolide Enrichment
PAS–LuxR regulators are best known as conserved pathway-specific (often downstream effector) activators of Type I PKS **polyene macrolide** BGCs, where orthologues exhibit striking functional cross-complementation across pathways via a shared 16-bp palindromic operator consensus (`CTAGNNNCTAG` / dyad-symmetry motifs) (Santos-Aberturas *et al.*, 2011; Vicente *et al.*, 2015; Zhang *et al.*, 2022):
- **Tetraenes:** Pimaricin/natamycin (**PimM**, **ScnRII**, **SgnM**, **SlnM**), aureofuscin (**AurJ3M**), nystatin A1 (**NysRIV**), NPP A1 (**NppRIV** / **CppRIV**), rimocidin (**RimR1**), tetramycin (**TtmRIV** / **TetrRIV**), and lucensomycin (**LcmRII**, alongside paralog **LcmRI**)
- **Pentaenes:** Filipin (**PteF**, **FilF**) and non-glycosylated reedsmycins (**RdmF**); plus bioinformatically linked pentamycin, eurocidin D/E, 14-hydroxyisochainin, and selvamicin
- **Heptaenes:** Amphotericin B (**AmphRIV**), candicidin/FR-008 (**FscRI**), and **67-121C** (**AceR1**)

### 2. Native Cluster-Situated PAS–LuxR Regulators in Non-Polyene BGCs
Experimentally characterised non-polyene BGCs encoding native cluster-situated PAS–LuxR regulators include:
- ***N*-Coronafacoyl-L-isoleucine (CFA-L-Ile; Type I PKS–amino acid phytotoxin):** **CfaR** (`SCAB_79591`) in *Streptomyces scabiei* 87.22 is essential for coronafacoyl phytotoxin production; deletion of either its PAS or LuxR domain abolishes CFA-L-Ile biosynthesis (Cheng *et al.*, 2015).
- **Wuyiencin (peptidyl-nucleoside / aminoglycoside-like antifungal):** **WysR** in *S. ahygroscopicus* subsp. *wuyiensis* CK-15 directly activates structural and regulatory genes (`wysE`, `wysRI`, `wysRIII`); `wysR` deletion abolishes wuyiencin and overexpression triples yield (Liu *et al.*, 2014; Wei *et al.*, 2020).
- **Salinomycin (polyether ionophore):** **SalRIII** (`ABG02265.1`) resides in the *S. albus* CCM 4719 salinomycin BGC (Knirschová *et al.*, 2007) and retains canonical PAS + GerE architecture (246.1 bits against our HMM).

In addition, our MIBiG 4.0 scan reveals **12 non-polyene BGCs** (alongside **14 polyene BGCs**) encoding high-scoring PimM-like regulators (`≥ 165` bits), led by a prominent clade of **30–36-membered non-polyene polyol/glycosylated macrolides** (aculeximycin, brasilinolide A–C, ibomycin, caniferolide A–D, cyphomycin, catenulisporolide A–D, epemicin A/B, notonesomycin A) as well as **NRPS/NRPS–PKS** macrolides/macrodiolides (nocardiopsin A–D, conglobatin).

### 3. Cross-Regulation & Heterologous Activation Outside Polyene Clusters
Because PAS–LuxR DBDs recognise a conserved operator motif, single PAS–LuxR regulators frequently act beyond their home polyene cluster:
- **PteF** (filipin cluster, *S. avermitilis*) cross-regulates oligomycin and avermectin biosynthesis as well as primary metabolism and morphology (Vicente *et al.*, 2015, 2022; Du *et al.*, 2024).
- **FscRI** (candicidin cluster) is required to co-activate the neighbouring **antimycin** BGC in *Streptomyces* (McLean *et al.*, 2016).
- Heterologous **PimM** from *S. natalensis* activates **clavulanic acid**, **cephamycin C**, and **tunicamycin** production in *S. clavuligerus* (Martínez-Burgo *et al.*, 2019).

---

## Model Creation

1. **Sequence Curation & Deduplication (`model/PimM_all_together.fasta`):**  
   We curated **15 non-redundant, experimentally characterised PAS–LuxR regulators** (**13 polyene** + **2 non-polyene**: **WysR** and **CfaR**). Exact 100% duplicates were removed (`SgnM` identical to `PimM`; `SlnM` identical to `ScnRII`; `TetrRIV` identical to `TtmRIV`), and full-length annotations were preferred (`RimR1` 253 aa over truncated 210 aa). Full provenance (accessions, MIBiG IDs, NP classes, PMIDs/DOIs) is recorded in [`model/PimM_training_manifest.csv`](model/PimM_training_manifest.csv).

2. **Training-Set Ablation (`Analysis/ablation_comparison.csv`):**  
   We compared **Set A** (13 polyene + WysR + CfaR, `n=15`), **Set B** (13 polyene + WysR, `n=14`), and **Set C** (polyene-only, `n=13`) against MIBiG 4.0 under antiSMASH `hmmscan --nobias -E 1E-16`:
   - All three sets recovered 27/27 actinobacterial PAS–LuxR regulators in MIBiG 4.0.
   - However, excluding divergent **CfaR** (31.2% aa identity to PimM) in Sets B/C collapsed CfaR's bitscore to **141.4–141.9**, leaving only a **9.4–9.9 bit** margin above the top non-PAS–LuxR `GerE`-only hit (**131.5–133.3**).
   - **Set A** raised CfaR to **250.9 bits**, widening the true-positive vs off-target separation gap across MIBiG 4.0 to **49.2 bits** (**133.3** vs **182.5**, or **67.8 bits** excluding the divergent inactive paralog LcmRI), and was selected as the final model.

3. **Alignment, Model Build & Indexing:**
   ```bash
   mafft --auto model/PimM_all_together.fasta > model/PimM_all_together_mafft.fasta
   hmmbuild -n PimM_like model/PimM_model.hmm model/PimM_all_together_mafft.fasta
   hmmpress model/PimM_model.hmm
   ```
   - **HMM Name:** `PimM_like` (`HMMER3/f`, model length = **212**, `NSEQ = 15`)
   - **Files:** [`model/PimM_model.hmm`](model/PimM_model.hmm) (+ `.h3f`, `.h3i`, `.h3m`, `.h3p` indices)

---

## Model Validation

### Leave-One-Out (LOO) & Leave-One-Cluster-Out (LOCO) Cross-Validation
Using [`Analysis/Leave_one_out_analysis.py`](Analysis/Leave_one_out_analysis.py) and [`Analysis/Create_master_results_leaveoneout.py`](Analysis/Create_master_results_leaveoneout.py):
- **LOO Results File:** [`Analysis/master_hmmsearch_results.csv`](Analysis/master_hmmsearch_results.csv) (15 unique rows)
- **LOCO Results File (≥90% pairwise ID clades held out together):** [`Analysis/loco_cross_validation_results.csv`](Analysis/loco_cross_validation_results.csv) (10 sequence clusters)
- **LOO `hmmsearch` Full-Sequence Score Range:** **141.7** (`CfaR`, *S. scabiei*) to **342.3** (`AurJ3M`, *S. aureofuscus*)
- **LOO antiSMASH `hmmscan --nobias` HSP Score Range:** **141.4** (`CfaR`) to **342.1** (`AurJ3M`); all 13 polyene regulators + WysR score **196.3–342.1** (`HMM coverage 0.854–1.042`).
- **LOCO (≤90% ID) HSP Score Range:** **141.4** (`CfaR`) to **309.8** (`RimR1`), confirming the PimM/ScnRII/AurJ3M/FilF/PteF (`301.3–306.1`) and NysRIV/WysR (`308.1–309.7`) clades retain high scores even when every ≥90%-identical relative is withheld simultaneously.

![Cross-validation and MIBiG 4.0 class breakdown](Analysis/figures/cv_and_class_breakdown.png)

---

## Application to MIBiG 3.1 and MIBiG 4.0 Databases

Using [`Analysis/Create_master_results_mibig.py`](Analysis/Create_master_results_mibig.py) (`hmmscan --noali --nobias`, matching `StrR_regulator_hmm` and antiSMASH `extras.py`):

```bash
hmmscan --cpu 8 --noali --nobias --tblout mibig4.tbl --domtblout mibig4.domtbl model/PimM_model.hmm mibig_prot_seqs_4.0.fasta
```

- **MIBiG 4.0 Summary ([`Analysis/mibig_4.0_hmmsearch_results.csv`](Analysis/mibig_4.0_hmmsearch_results.csv), 406 raw hits at default E-value):**
  - **27/27 actinobacterial PAS–LuxR regulators** across **26 unique BGCs** (**14 polyene**, **12 non-polyene**) score between **182.5** (`LcmRI`, `BGC0002333`) and **345.1** (`PteF` `SAV_409`, `BGC0000059`) in antiSMASH HSP bitscore (**182.7–345.4** full-sequence), with **0.896–1.014** HMM coverage — notably rescuing **RimR1** (`316.1`), **TtmRIV** (`312.0`), **LcmRII** (`280.8`), and **LcmRI** (`182.5`) which Pfam PAS models fail to detect.
  - **All non-PAS–LuxR proteins in MIBiG 4.0** — including `LAL` (`AAA_16+GerE`), two-component `Response_reg+GerE`, 426–431 aa multi-PAS regulators (`AQT01400.1` = 97.4, `BAJ19074.1` = 90.0), and standalone `GerE` HTH proteins — score **≤ 133.3** HSP (**≤ 133.5** full-sequence; max off-target = `ARU08090.1`, 88-aa `GerE`-only).
  - **Clean Bimodal Separation Gap:** **49.2 bits** (**133.3** to **182.5** bits; or **67.8 bits** up to **201.1** `Conglobatin` `CRI73803.1`).
  - **Threshold Sweep ([`Analysis/antismash_threshold_sweep.csv`](Analysis/antismash_threshold_sweep.csv)):** Under exact antiSMASH `extras.py` filtering (`-E 1E-16`, `remove_incomplete` coverage `> 0.5` / fallback `> 1/3`), **Precision = 1.000, Recall = 1.000, F1 = 1.000** across every cutoff from **140 to 180 bits**.

- **MIBiG 3.1 Summary ([`Analysis/mibig_3.1_hmmsearch_results.csv`](Analysis/mibig_3.1_hmmsearch_results.csv), 379 raw hits):**
  - **28 proteins** across **26 BGCs** score ≥ 165 bits (**182.5–345.5** HSP, top hit `ScnRII` `BGC0000108`), with highest below-cutoff hit at **133.3** HSP.

**Suggested bitscore cut-off based on bimodal distribution & antiSMASH HSP sweep: `165`** (with `150–165` yielding identical F1 = 1.000 on MIBiG 4.0; see caveat below).

![MIBiG 4.0 score distribution by Pfam architecture](Analysis/figures/mibig4_score_distribution.png)

---

## antiSMASH Deployment Readiness Assessment

**Verdict: Ready for deployment to antiSMASH `genefunctions/tools/extras` (with one documented sensitivity caveat for deep `CfaR`-like outliers).**

| Readiness Criterion | Status | Evidence |
| --- | --- | --- |
| **HMMER3/f format & naming** | Pass | `NAME  PimM_like`, `HMMER3/f`, `LENG 212`, pressed `.h3*` indices generated |
| **Sensitivity on MIBiG 4.0 (`extras.py` settings)** | **100% (27/27)** | Captures all 23 short Pfam `PAS/PAS_4+GerE` + 4 Pfam-PAS-negative polyene PAS–LuxRs |
| **Specificity vs LAL / Response_reg / GerE-only** | **100% (0 FP)** | Highest non-PAS–LuxR off-target = `133.3` HSP (`31.7` bits below `165`) |
| **Coverage filter compatibility (`remove_incomplete`)** | Pass | All 27 true hits cover `89.6%–101.4%` of the 212-aa model (well above `>50%`) |
| **Annotation scope accuracy** | Verified | Covers polyene macrolides (14 BGCs) *and* polyol/non-polyene PAS–LuxR pathways (12 BGCs) |

### Proposed `antismash/detection/genefunctions/tools/data/extras.json` Entry
Appending [`model/PimM_model.hmm`](model/PimM_model.hmm) to `extras.hmm` with:
```json
{
    "identifier": "PimM_like",
    "description": "PimM-like (PAS-LuxR) pathway-specific transcriptional regulator",
    "function": "regulatory",
    "cutoff": 165,
    "source": "Sam-Will/PimM_regulator_hmm"
}
```

### Caveat & Threshold Choice (`165` vs `150`)
- **`165` (recommended default for high precision):** Sits near the midpoint of the empty `133.3–182.5` bit gap, ensuring zero cross-reaction with standalone `GerE` domains, two-component response regulators, or LAL regulators.
- **Divergent `CfaR`-like edge case:** Because `CfaR` (`BGC0002808`) shares only ~31% sequence identity with polyene PimM orthologues, its full-model self-included score is `250.9`, whereas its Leave-One-Out score is `141.4`. Novel uncharacterised `CfaR`-lineage orthologues diverging further from `SCAB_79591` could score between `140–165` bits; lowering the cutoff to `150` remains completely free of false positives in MIBiG 3.1/4.0 (`F1 = 1.000`, `16.7` bits above the `133.3` off-target ceiling) if broader recall on `CfaR`-like non-polyene regulators is preferred.

---

## References
1. Antón, N., Santos-Aberturas, J., Mendes, M. V., Guerra, S. M., Martín, J. F., & Aparicio, J. F. (2007). PimM, a PAS domain positive regulator of pimaricin biosynthesis in *Streptomyces natalensis*. *Microbiology*, 153(9), 3174–3183. PMID: 17768260. DOI: [10.1099/mic.0.2007/009126-0](https://doi.org/10.1099/mic.0.2007/009126-0)
2. Santos-Aberturas, J., Payero, T. D., Vicente, C. M., Guerra, S. M., Cañibano, C., Martín, J. F., & Aparicio, J. F. (2011). Functional conservation of PAS-LuxR transcriptional regulators in polyene macrolide biosynthesis. *Metabolic Engineering*, 13(6), 756–767. PMID: 22001323. DOI: [10.1016/j.ymben.2011.09.011](https://doi.org/10.1016/j.ymben.2011.09.011)
3. Vicente, C. M., Payero, T. D., Santos-Aberturas, J., Barreales, E. G., de Pedro, A., & Aparicio, J. F. (2015). Pathway-specific regulation revisited: cross-regulation of multiple disparate gene clusters by PAS-LuxR transcriptional regulators. *Applied Microbiology and Biotechnology*, 99, 5123–5135. PMID: 25715784. DOI: [10.1007/s00253-015-6472-x](https://doi.org/10.1007/s00253-015-6472-x)
4. Cheng, Z., Bown, L., Tahlan, K., & Bignell, D. R. D. (2015). Regulation of coronafacoyl phytotoxin production by the PAS-LuxR family regulator CfaR in the common scab pathogen *Streptomyces scabies*. *PLOS ONE*, 10(3), e0122450. PMID: 25826255. DOI: [10.1371/journal.pone.0122450](https://doi.org/10.1371/journal.pone.0122450)
5. Liu, Y., Ryu, H., Ge, B., Pan, G., Sun, L., Park, K., & Zhang, K. (2014). Improvement of wuyiencin biosynthesis in *Streptomyces wuyiensis* CK-15 by identification of a key regulator, WysR. *Journal of Microbiology and Biotechnology*, 24(12), 1644–1653. PMID: 25112317. DOI: [10.4014/jmb.1405.05017](https://doi.org/10.4014/jmb.1405.05017)
6. Wei, Q., Aung, A., Liu, B., Ma, J., Shi, L., Zhang, K., & Ge, B. (2020). Overexpression of *wysR* gene enhances wuyiencin production in Δ*wysR3* mutant strain of *Streptomyces albulus* var. *wuyiensis* strain CK-15. *Journal of Applied Microbiology*, 129(3), 565–574. PMID: 32145135. DOI: [10.1111/jam.14629](https://doi.org/10.1111/jam.14629)
7. Knirschová, R., Nováková, R., Fecková, L., Timko, J., Turňa, J., Bistáková, J., & Kormanec, J. (2007). Multiple regulatory genes in the salinomycin biosynthetic gene cluster of *Streptomyces albus* CCM 4719. *Folia Microbiologica*, 52(4), 359–365. PMID: 18062184. DOI: [10.1007/BF02932090](https://doi.org/10.1007/BF02932090)
8. McLean, T. C., Hoskisson, P. A., & Seipke, R. F. (2016). Coordinate regulation of antimycin and candicidin biosynthesis. *mSphere*, 1(6), e00305-16. PMID: 27981234. DOI: [10.1128/mSphere.00305-16](https://doi.org/10.1128/mSphere.00305-16)
9. Martínez-Burgo, Y., Santos-Aberturas, J., Rodríguez-García, A., Barreales, E. G., Tauch, A., Martín, J. F., & Liras, P. (2019). Activation of secondary metabolite gene clusters in *Streptomyces clavuligerus* by the PimM regulator of *Streptomyces natalensis*. *Frontiers in Microbiology*, 10, 580. PMID: 30984130. DOI: [10.3389/fmicb.2019.00580](https://doi.org/10.3389/fmicb.2019.00580)
10. Vicente, C. M., Payero, T. D., Rodríguez-García, A., Barreales, E. G., de Pedro, A., Santos-Aberturas, J., & Aparicio, J. F. (2022). Modulation of multiple gene clusters' expression by the PAS-LuxR transcriptional regulator PteF. *Antibiotics*, 11(8), 994. PMID: 35892384. DOI: [10.3390/antibiotics11080994](https://doi.org/10.3390/antibiotics11080994)
11. Du, G., Yang, X., Wu, Z., Pan, M., Dong, Z., Zhang, Y., Xiang, W., & Li, S. (2024). Influence of cluster-situated regulator PteF in filipin biosynthetic cluster on avermectin biosynthesis in *Streptomyces avermitilis*. *Biology*, 13(5), 344. PMID: 38785828. DOI: [10.3390/biology13050344](https://doi.org/10.3390/biology13050344)
12. Zhang, N., Dong, Y., Zhou, H., & Cui, H. (2022). Effect of PAS-LuxR family regulators on the secondary metabolism of *Streptomyces*. *Antibiotics*, 11(12), 1783. PMID: 36551440. DOI: [10.3390/antibiotics11121783](https://doi.org/10.3390/antibiotics11121783)
13. Sekurova, O. N., Brautaset, T., Sletta, H., Borgos, S. E., Jakobsen, M. Ø., Ellingsen, T. E., Strøm, A. R., Valla, S., & Zotchev, S. B. (2004). In vivo analysis of the regulatory genes in the nystatin biosynthetic gene cluster of *Streptomyces noursei* ATCC 11455. *Journal of Bacteriology*, 186(5), 1345–1354. PMID: 14973026. DOI: [10.1128/JB.186.5.1345-1354.2004](https://doi.org/10.1128/JB.186.5.1345-1354.2004)
14. Du, Y. L., Chen, S. F., Cheng, L. Y., Shen, X. L., Tian, Y., & Li, Y. Q. (2009). Identification of a novel *Streptomyces chattanoogensis* L10 and enhancing its natamycin production by overexpressing positive regulator ScnRII. *Journal of Microbiology*, 47(4), 506–513. PMID: 19763427. DOI: [10.1007/s12275-009-0014-0](https://doi.org/10.1007/s12275-009-0014-0)
15. Jeon, H. G., Seo, J., Lee, M. J., Han, K., & Kim, E. S. (2011). Analysis and functional expression of NPP pathway-specific regulatory genes in *Pseudonocardia autotrophica*. *Journal of Industrial Microbiology & Biotechnology*, 38(4), 573–579. PMID: 21259092. DOI: [10.1007/s10295-011-0939-2](https://doi.org/10.1007/s10295-011-0939-2)
16. Cui, H., Ni, X., Shao, W., Su, J., Su, J., Ren, J., & Xia, H. (2015). Functional manipulations of the tetramycin positive regulatory gene *ttmRIV* to enhance the production of tetramycin A and nystatin A1 in *Streptomyces ahygroscopicus*. *Journal of Industrial Microbiology & Biotechnology*, 42(9), 1273–1282. PMID: 26198909. DOI: [10.1007/s10295-015-1660-3](https://doi.org/10.1007/s10295-015-1660-3)
17. Zhang, Y., He, H., Liu, H., Wang, H., Wang, X., & Xiang, W. (2015). Characterization of the pathway-specific regulators FscRI and FscRIV in the candicidin/FR-008 biosynthetic gene cluster of *Streptomyces* sp. FR-008. *Microbiology*, 161(3), 502–511. PMID: 25596245. DOI: [10.1099/mic.0.000033](https://doi.org/10.1099/mic.0.000033)
18. Yao, T., Liu, Z., Li, T., Zhang, H., Liu, J., Li, H., Che, Q., Zhu, T., Li, D., & Li, W. (2018). Characterization of the biosynthetic gene cluster of the polyene macrolide antibiotic reedsmycins from a marine-derived *Streptomyces* strain. *Microbial Cell Factories*, 17, 98. PMID: 29914489. DOI: [10.1186/s12934-018-0943-6](https://doi.org/10.1186/s12934-018-0943-6)
19. Yang, J., Xu, D., Yu, W., Hao, R., & Wei, J. (2020). Regulation of aureofuscin production by the PAS-LuxR family regulator AurJ3M. *Enzyme and Microbial Technology*, 137, 109532. PMID: 32423669. DOI: [10.1016/j.enzmictec.2020.109532](https://doi.org/10.1016/j.enzmictec.2020.109532)
20. Yushchuk, O., Ostash, I., Mösker, E., Vlasiuk, I., Deneka, M., Rückert, C., Kalinowski, J., Süssmuth, R. D., Fedorenko, V., & Ostash, B. (2021). Eliciting the silent lucensomycin biosynthetic pathway in *Streptomyces cyanogenus* S136 via manipulation of the global regulatory gene *adpA*. *Scientific Reports*, 11, 3507. PMID: 33568768. DOI: [10.1038/s41598-021-82934-6](https://doi.org/10.1038/s41598-021-82934-6)
21. Li, H., Hu, Y., Zhang, Y., Ma, Z., Bechthold, A., & Yu, X. (2023). Identification of RimR2 as a positive pathway-specific regulator of rimocidin biosynthesis in *Streptomyces rimosus* M527. *Microbial Cell Factories*, 22, 32. PMID: 36810073. DOI: [10.1186/s12934-023-02039-9](https://doi.org/10.1186/s12934-023-02039-9)
