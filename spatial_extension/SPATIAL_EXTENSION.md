# Spatial extension of the reproduction: what can be reconstructed from the deposit, and what it shows

*Companion to the main repository README (repository overview guide) for Park et al., Spatial transcriptomics uncovers pharmacokinetic and tumor-intrinsic determinants of resistance to trastuzumab deruxtecan in breast cancer, Cell Reports Medicine 7, 103177 (2026).*

This folder extends the main reproduction in one direction: it uses the deposited Visium HD (High Definition) spatial transcriptomics data (a method that reads gene counts in 8 µm squares across a tissue section) to determine what the public deposit allows us to say about each biopsy, and then runs the analyses the authors describe on the slides where that is possible. Everything needed to understand the results is in this document; the tables, figures, and scripts it cites are in the same folder.

## At a glance

- **The gap.** The authors' sample-information file (`clinical.csv`) was described in their repository instructions but is not in the public deposit. Without it, the 16 Visium HD slides cannot be linked automatically to patients, biopsy timing, response, or biopsy site.
- **What we rebuilt.** The paper's Table S1 gives the clinical record for all 20 biopsy specimens. For 12 of the 16 slides we can also determine which specimen is on the slide. For the 4 slides that hold two specimens each (`B13`–`B16`), the clinical facts are known but not which region of the slide belongs to which specimen; those rows are kept in the table and marked **indeterminate**.
- **Can the deposited intermediate files be trusted?** For Patient 6 (three biopsies: `B02`, `B03`, `B04`) we rebuilt all 896,249,364 paired sequencing reads from the deposited alignment files, reran 10x Genomics Space Ranger 4.1.0, and recovered the deposited count matrices almost identically (99.35%–99.40% of non-zero entries exact; fold changes between biopsies equal to 3–4 significant figures).
- **What we then did.** On that basis we started from the deposited 8 µm count matrices for the 11 single-specimen slides that pass quality control (QC; 8 patients) and ran, in the order of the authors' workflow, every analysis the deposit supports.
- **What it shows.** In Patient 6's paired breast biopsies, *ERBB2* (the gene encoding human epidermal growth factor receptor 2, HER2) and its genomic neighbour *GRB7* are much lower after treatment and *AREG* (amphiregulin) is much higher. In the other patients, *ERBB2* and *GRB7* move in the same direction, and among the two independent post-treatment patients **only Patient 8** has high *AREG* (Patient 11, slide `B08`, is 8.3 counts per million, CPM). With 3 independent pre-treatment patients against 2 post-treatment patients this cannot be tested statistically (minimum possible exact Mann–Whitney U, MWU, p-value is 0.200). The authors' own Table S3 also has 0 genes below an adjusted p-value of 0.05 in either HER2 stratum.
- **What it cannot show.** The patient counts differ from the paper's (8 vs. 13), so statistical tests are not comparable with theirs; HER2-low resistance (primary or acquired) cannot be studied on single-specimen slides; the pharmacokinetic drug-diffusion model, CellChat/COMMOT optimal-transport communication analyses, and fragment-level generalised estimating equations (GEE) were not run.

## 1. Why this extension exists

The main repository README reproduces what the public deposit supports directly: published tables, figure checks, and slide-level audits. It stopped before patient-level spatial comparisons because the sample-information file needed to assign slides to patients was missing.

On closer inspection, much of that file's content can be deduced from public files alone. Table S1 (`mmc2.xlsx`) lists, for each of the 20 specimens, the biopsy site, timing relative to treatment with trastuzumab deruxtecan (T-DXd, the antibody-drug conjugate, ADC, studied in the paper), intervening treatments, oestrogen receptor (ER), progesterone receptor (PR), and HER2 pathology tests, response group, and QC status. The Zenodo slide archives supply the slide identifier and sequencing read counts. Whenever a slide holds a single specimen, the two match with certainty.

This folder documents that reconstruction, checks whether the deposited Space Ranger count matrices match the deposited alignment files, and reports what the spatial data show across the 11 identifiable passing slides with explicit limits and controls.

## 2. What could be reconstructed

### 2.1 The specimen table

One row per specimen (20 rows). Every clinical column is populated from Table S1. The last column describes only whether a specimen can be linked to a unique region on its slide.

*Timing is months before the first T-DXd dose (Pre) or after the last T-DXd dose (Post).*

| Specimen | Slide | Site | HER2 group | Timing (months) | Treatment in between | Response group | Region of slide known? |
|---|---|---|---|---|---|---|---|
| Patient 1, biopsy 1 | B01 | Liver | Low | Pre 0.3 | none | Sensitive | **determined** |
| Patient 1, biopsy 2 | B14 | Liver | Low | Post 1.2 | none | Resistant | indeterminate |
| Patient 2 | B16 | Supraclavicular node | Low | Pre 9.0 | Gemcitabine/Cisplatin | Sensitive | indeterminate |
| Patient 3 | B14 | Liver | Low | Pre 0.2 | none | Sensitive | indeterminate |
| Patient 4 | B16 | Supraclavicular node | Positive | Pre 1.5 | none | Sensitive | indeterminate |
| Patient 5 | B10 | Breast | Positive | Pre 0.8 | none | Resistant from the start | **determined** |
| Patient 6, biopsy 1 | B02 | Breast | Positive | Pre 9.8 | Docetaxel/Trastuzumab/Pertuzumab | Sensitive | **determined** |
| Patient 6, biopsy 2 | B03 | Breast | Positive | Post 0.7 | none | Resistant | **determined** |
| Patient 6, biopsy 3 | B04 | Breast | Positive | Post 4.4 | T-DM1 | Resistant | **determined** |
| Patient 7 | B09 | Lung | Positive | Pre 24.2 | Docetaxel/Trastuzumab/Pertuzumab | Sensitive | **determined** |
| Patient 8, biopsy 1 | B05 | Mediastinal node | Positive | Pre 0.7 | none | Sensitive | determined (fails quality control; not analysed) |
| Patient 8, biopsy 2 | B06 | Brain | Positive | Post 1.0 | none | Resistant | **determined** |
| Patient 8, biopsy 3 | B07 | Brain | Positive | Post 28.5 | Eribulin/Trastuzumab, T-DM1 | Resistant | **determined** |
| Patient 9 | B12 | Axillary node | Positive | Pre 21.0 | Docetaxel/Trastuzumab/Pertuzumab | Sensitive | **determined** |
| Patient 10 | B11 | Axillary node | Positive | Pre 11.0 | Docetaxel/Trastuzumab/Pertuzumab | Sensitive | **determined** |
| Patient 11, biopsy 1 | B15 | Supraclavicular node | Positive | Pre 8.2 | Capecitabine/Lapatinib | Sensitive | indeterminate |
| Patient 11, biopsy 2 | B08 | Skin | Positive | Post 0.7 | none | Resistant | **determined** |
| Patient 12, biopsy 1 | B13 | Skin | Low | Pre 3.5 | Capecitabine | Sensitive | indeterminate (fails quality control) |
| Patient 12, biopsy 2 | B13 | Skin | Low | Post 1.1 | none | Resistant | indeterminate |
| Patient 13 | B15 | Liver | Low | Pre 0.5 | none | Resistant from the start | indeterminate |

The full machine-readable table (`tables/reconstructed_clinical_metadata.csv`) includes ER and PR immunohistochemistry (IHC) percentages, HER2 IHC and in situ hybridisation (ISH) calls, HER2 and chromosome 17 centromere (CEP17) copy numbers, best response, progression-free survival (PFS), read counts, and the authors' reported fragment counts.

### 2.2 What "indeterminate" means here

Four slides (`B13` to `B16`) each carry two specimens. Nothing in the public deposit indicates which spatial region belongs to which specimen: the 10x tissue-position files contain only the six standard grid columns, and no archive member or summary file orders the cores. For each multi-specimen slide we therefore report only properties that hold for both specimens (derived column by column in `tables/reconstructed_slide_invariants.csv`) and do not assign regions by guessing. Counting disconnected tissue pieces cannot resolve this either: our coordinate-only candidate piece count equals Table S1's reported fragment count on only 3 of the 11 analysable single-specimen slides (B08, B10, B12).

Consequence: every resistant HER2-low specimen sits on a multi-specimen slide (`B13` to `B15`). Single-specimen slides therefore cannot be used to study HER2-low resistance (primary or acquired); slide `B01` is HER2-low but pre-treatment sensitive.

### 2.3 A consistency test of the reconstruction

If each single-specimen slide is matched to the right Table S1 row, pathology scores and tumour-rich gene expression should align. Across the 11 passing slides, tumour-rich CPM correlates positively with Table S1 pathology: ER IHC percentage with *ESR1* (Spearman rho = 0.79, n = 10 slides from 8 patients, p = 0.006), PR IHC percentage with *PGR* (rho = 0.73, n = 9 slides from 8 patients, p = 0.025), HER2 IHC ordinal score with *ERBB2* (rho = 0.80, n = 10 slides from 8 patients, p = 0.006), HER2 copy number with *ERBB2* (rho = 0.70, n = 9 slides from 7 patients, p = 0.036), and HER2/CEP17 ratio with *ERBB2* (rho = 0.72, n = 9 slides from 7 patients, p = 0.030).

These Spearman p-values (0.006 to 0.036) are descriptive across slides from 7 or 8 patients (Patient 6 contributes three slides and Patient 8 contributes two), not independent-patient tests. One slide disagrees and is kept unchanged without altering Table S1: `B07` (Patient 8, brain, 28.5 months after the last dose) has Table S1 HER2 copy number 28.5 but tumour-rich *ERBB2* expression of 1,013.2 CPM (versus 4,552.2 CPM in the earlier brain biopsy `B06` of the same patient).

![Diagnostic controls and organ-matched breast-only view](figures/fig11_breast_only_and_controls.png)

## 3. Can the deposited intermediate files be trusted?

For each slide the authors deposited a Binary Alignment Map (BAM) file alongside Space Ranger count matrices. Rebuilding the count matrices from the aligned reads and checking agreement establishes whether the deposited matrices can serve as a verified starting point for the remaining slides.

We ran this check end to end on all three biopsies of Patient 6 (`B02`, `B03`, `B04`):

1. Converted each deposited BAM back to paired FASTQ read files using 10x Genomics `bamtofastq` (version 1.4.1). All 896,249,364 read pairs were recovered with zero pair mismatches and zero quality-string errors.
2. Reran Space Ranger **4.1.0** (the authors used version 3.0.1) in CytAssist-only mode (using only the instrument capture-area image `cytassist_image.tiff`), because the full-resolution microscope haematoxylin and eosin (H&E) images and manual Loupe alignment JSON files are not in the deposit. The deposited Visium Human Transcriptome Probe Set v2.0 (`probe_set.csv`) is bit-for-bit identical to the probe set bundled with Space Ranger 4.1.0.
3. Compared the 8 µm count matrices entry by entry, gene by gene, and bin by bin (`tables/ex1_triplet_verification.csv`).

| Slide | Read pairs rebuilt | Identical non-zero entries (all 37,082 genes) | Per-gene Pearson r | Valid Barcodes lift (4.1.0 vs 3.0.1) | Raw UMI total lift (4.1.0 vs 3.0.1) |
|---|---:|---:|---:|---:|---:|
| B02 | 246,713,926 | 99.37% | 0.99999994 | +0.25% | +0.27% |
| B03 | 427,338,790 | 99.40% | 0.99999996 | +0.22% | +0.23% |
| B04 | 222,196,648 | 99.35% | 0.99999995 | +0.23% | +0.25% |

Every read-quality and probe-mapping summary metric is identical (`delta = 0.0`) between Space Ranger 3.0.1 and 4.1.0. The single systematic difference—a +0.22% to +0.25% relative lift in Valid Barcodes alongside a +0.23% to +0.27% rise in total unique molecular identifiers (UMIs)—is consistent with a barcode-correction change in Space Ranger 4.1.0; the UMI lift is slightly larger than the barcode lift in every slide. Computing Patient 6's whole-slide post-versus-pre log2 fold changes strictly from our Space Ranger 4.1.0 rerun reproduces the deposited Space Ranger 3.0.1 values to 3–4 significant figures (for *ERBB2*: -2.646 and -2.566 against -2.647 and -2.566; for *AREG*: +4.121 and +4.324 against +4.122 and +4.326; full table in `tables/ex1_p6_triplet_fold_changes.csv`).

This verifies processing consistency between the deposited reads and count matrices. It does not independently validate the original sequencing or clinical pathology.

![Read-level verification of the three Patient 6 biopsies](figures/fig08_p6_triplet_spaceranger_verification.png)

## 4. Analyses on the 11 identifiable slides

The 11 single-specimen slides that pass QC cover 8 patients (`B01`–`B04` and `B06`–`B12`). Starting from the deposited 8 µm count matrices, we ran each stage of the authors' workflow that the public deposit supports, stating plainly where a substitute was required (`tables/authors_workflow_coverage.csv`, `tables/input_difference_ledger.csv`).

| Step in the authors' workflow | Status | What we did |
|---|---|---|
| Space Ranger counting | rerun for Patient 6 only | Section 3. All other slides start from the deposited 8 µm count matrices. |
| Quality filtering (8 µm bins with >=10 UMIs) | run as the authors describe | Also tested >10 UMIs and 16 µm bins as a scale check. |
| Cell-type deconvolution (TACCO against the Wu et al. breast atlas + 3×3 median smoothing) | run as the authors describe | Preserved both raw and 3×3 median-smoothed cell-type probabilities. |
| Tissue fragments and tumour/vessel segmentation | **our substitute** | The authors' fragment boundaries come from proprietary software (`curvsplit`) and manual curation and are not deposited. We propose coordinate-only **candidate pieces** using Hierarchical Density-Based Spatial Clustering of Applications with Noise (HDBSCAN) and curvature splitting. |
| *ERBB2* spatial autocorrelation (Moran's I, Geary's C) | run with our candidate pieces | 8-connected neighbours, 199 permutations, fixed seed 800, reported per candidate piece and for the largest piece. |
| Tumour-to-vessel distance | run with our candidate pieces | KD-tree distance from tumour-rich bins to vessel-edge bins strictly within each candidate piece. |
| 55 µm pseudo-Visium fragments and *ERBB2*–cathepsin co-localisation | **our substitute** | Exact 7×7 aggregation of 8 µm bins (56 µm) with co-detection, conditional probability, Jaccard, and Spearman metrics instead of STopover. |
| Pharmacokinetic (drug-diffusion) model | **not run** | Proprietary software (`pbpk_st`) is not publicly distributed. |
| Pseudobulk differential expression and PROGENy pathway activity | partly run | Ensembl-keyed raw-count tumour-rich pseudobulks and PROGENy 14-pathway multivariate linear model (MLM) across the 11 slides. The authors' 18-specimen `limma` model requires the multi-specimen slides. |
| Ligand–receptor communication (COMMOT, CellChat) | **our substitute** | Descriptive 8-neighbour effect-size scan across 16 curated pairs; effect sizes only, no p-values. |
| Generalised estimating equations (GEE) over fragments | **not run** | Authors' fragment assignments and multi-specimen keys are absent; small-N patient-level descriptive summaries are reported instead. |

Throughout this section, **tumour-rich** means 8 µm bins where raw Transfer of Annotations to Cells and their COmbinations (TACCO) assigns `Cancer_Epithelial >= 0.50`, and CPM is raw gene UMIs summed across the selected bins divided by total library UMIs in those same bins multiplied by one million.

### 4.1 Breast biopsies only (Patients 6 and 5)

Four passing slides are breast biopsies (`B02`, `B03`, `B04`, `B10`), removing host-organ variation.

**Patient 6, before and after treatment.** Between the pre-treatment breast biopsy (`B02`) and the two post-treatment breast biopsies (`B03`, `B04`), tumour-rich *ERBB2* drops from 2,298.8 to 316.5 and 301.0 CPM (7.3× and 7.6× lower), its chromosome 17q12 neighbour *GRB7* drops from 1,121.3 to 53.1 and 52.2 CPM (21.1× and 21.5× lower), and *AREG* rises from 13.3 to 305.3 and 325.5 CPM (23.0× and 24.5× higher). Independent clinical pathology in Table S1 points in the same direction: HER2 copy number 27.95 → 5.45 and 5.70, HER2/CEP17 ratio 11.18 → 0.94 and 1.50, and HER2 IHC 3+ → 1+ and 2+ with negative ISH (note that CEP17 copy number also rises from 2.5 to 5.8 and 3.8, contributing part of the ratio reduction).

Three clinical and technical caveats limit causal interpretation in this single patient: (1) pre-treatment `B02` sits on CytAssist slide `H1-MKQRQYY` (area `D1`) whereas post-treatment `B03` (area `A1`) and `B04` (area `D1`) sit on a different slide (`H1-9CFJQCF`); (2) `B04` was taken 4.4 months after the last T-DXd dose following intervening trastuzumab emtansine (T-DM1), whereas `B03` was taken 0.7 months after with no intervening therapy, yet both display the same expression shift; and (3) *ERBB2* and *GRB7* are adjacent co-amplified genes on 17q12 and represent one genomic locus rather than two independent signals.

***AREG* across tumour and non-tumour compartments.** *AREG* rises sharply in **both** compartments (`tables/control_p6_areg_baseline_and_ci.csv`): in tumour-rich bins (`>=0.50`) from 13.29 to 305.26 and 325.49 CPM (23.0× and 24.5×), in non-tumour bins (`<0.50`) from 11.21 to 128.80 and 162.27 CPM (11.5× and 14.5×), and in cancer-associated fibroblast (CAFs)-dominant bins from 5.48 to 70.04 and 82.48 CPM (12.8× and 15.1×). The resulting tumour-to-non-tumour fold-change ratio is 2.00× (`B03`) and 1.69× (`B04`). Measured against whole-slide UMI mass, tumour-rich bins hold 47.7% (`B02`), 47.4% (`B03`), and 50.9% (`B04`) of all UMIs, while the fraction of *AREG* molecules inside tumour-rich bins moves from 52.0% (273/525; 95% Clopper-Pearson interval 47.6%–56.3%) before treatment to 68.1% (9,825/14,419; 67.4%–68.9%) in `B03` and 67.5% (10,285/15,240; 66.7%–68.2%) in `B04`.

These Clopper-Pearson 95% intervals reflect counting noise within one biopsy (treating captured molecules as independent with the total-UMI fraction held fixed), not biological variation across tissue regions or between biopsies.

**Control for slide-wide shifts.** Across all 16,422 expressed genes (median non-tumour CPM >= 1) in non-tumour bins (`<0.50`), the median log2 fold change after treatment is -0.28 (`B03` vs `B02`) and -0.29 (`B04` vs `B02`), ruling out a global upward drift (`tables/control_p6_nontumour_fc_dist.csv`). *AREG* sits at the 99.98th percentile of that distribution, whereas *ERBB2* (3.4th and 7.2th percentiles) and *GRB7* (0.16th and 0.24th percentiles) sit in the extreme lower tail.

**Patient 5 (`B10`).** This single pre-treatment breast biopsy from a primary-resistant tumour shows both high *ERBB2* (5,801.4 CPM) and elevated baseline *AREG* (375.8 CPM). It is an N = 1 observation.

### 4.2 All 11 slides

![Tumour-rich ERBB2, GRB7, AREG, cathepsin L, cathepsin B and TACSTD2 in the 11 slides](figures/fig09_cohort_tumour_rich_markers.png)

| Slide | Patient, site | Group | ER % | HER2 IHC | *ERBB2* CPM | *GRB7* CPM | *AREG* CPM |
|---|---|---|---:|---|---:|---:|---:|
| B02 | P6, breast | HER2+ pre, sensitive | 90 | 3+ | 2,298.8 | 1,121.3 | 13.3 |
| B09 | P7, lung | HER2+ pre, sensitive | 1 | 3+ | 9,658.0 | 2,415.6 | 8.1 |
| B11 | P10, axillary node | HER2+ pre, sensitive | 90 | 3+ | 1,898.5 | 472.4 | 2.4 |
| B12 | P9, axillary node | HER2+ pre, sensitive | 0 | 3+ | 9,686.1 | 1,353.6 | 32.9 |
| B10 | P5, breast | HER2+ pre, resistant | 0 | 3+ | 5,801.4 | 1,358.1 | 375.8 |
| B03 | P6, breast | HER2+ post, resistant | 95 | 1+ | 316.5 | 53.1 | 305.3 |
| B04 | P6, breast | HER2+ post, resistant | 95 | 2+ | 301.0 | 52.2 | 325.5 |
| B06 | P8, brain | HER2+ post, resistant | 0 | 3+ | 4,552.2 | 921.1 | 1,740.3 |
| B07 | P8, brain | HER2+ post, resistant | n/a | n/a | 1,013.2 | 568.9 | 353.4 |
| B08 | P11, skin | HER2+ post, resistant | 0 | 1+ | 1,070.0 | 129.3 | 8.3 |
| B01 | P1, liver | HER2-low pre, sensitive | 90 | 2+ | 349.1 | 31.4 | 3.2 |

To avoid counting multi-biopsy patients twice, we also compare patient-level summaries (`tables/ex2_cohort_patient_level_comparison.csv`): 4 HER2-positive pre-treatment sensitive patients (`P6`, `P7`, `P9`, `P10`) against 3 post-treatment resistant patients (`P6` averaging `B03`/`B04`, `P8` averaging `B06`/`B07`, and `P11`), plus the strictly independent comparison of 3 patients against 2 excluding Patient 6. With these sample sizes the smallest possible two-sided exact MWU p-value is 0.057 (4 against 3) and 0.200 (independent 3 against 2), so no patient-level test can reach conventional 0.05 significance; all patient comparisons below are strictly descriptive:

- **Target markers (*ERBB2* and *GRB7*).** Patient medians are lower after treatment (independent 3 against 2: *ERBB2* 9,658.0 → 1,926.3 CPM, log2 fold change -2.33; *GRB7* 1,353.6 → 437.1 CPM, log2 fold change -1.63) — same direction in other patients, not statistically testable with n = 3 against 2. Spread within patients is wide (Patient 8 brain biopsies: `B06` = 4,552.2 CPM vs. `B07` = 1,013.2 CPM), and baseline *ERBB2* also tracks ER status (ER-positive pre-treatment `B02` and `B11` sit near 2,000 CPM; ER-negative/ER-low (`<=1%`) `B09` and `B12` near 9,700 CPM).
- ***AREG* across patients.** *AREG* is low in all four HER2-positive pre-treatment sensitive slides (2.4–32.9 CPM) and elevated in Patient 6 (`B03`, `B04`) and Patient 8 (`B06`, `B07`) after treatment, as well as pre-treatment resistant Patient 5 (`B10`), but remains low in Patient 11 (`B08`: 8.3 CPM). Thus, among the two independent post-treatment patients, **only Patient 8** shows high *AREG*.
- **Biopsy site and host-organ confounding.** Biopsy site and response are aligned in this cohort (the independent post-treatment biopsies are brain and skin; the ER-negative/ER-low (`<=1%`) pre-treatment biopsies are lung and axillary lymph node), so organ site cannot be separated from treatment response. Because deconvolution uses the Wu et al. breast single-cell atlas, selected bins on non-breast slides are best described as **bins most similar to breast epithelium under the Wu et al. breast atlas**, and they retain clear host-organ transcripts (`tables/control_11slides_host_organ_markers.csv`): liver *ALB* (593.6 CPM) and *APOC3* (203.6 CPM) on `B01`, lung *SFTPC* (88.2 CPM) and *SFTPB* (99.7 CPM) on `B09`, skin *KRT5* (437.0 CPM) and *KRT1* (243.7 CPM) on `B08`, and brain *GFAP* (14.8 and 22.8 CPM) on `B06`/`B07`, while all four breast slides stay low across every non-breast organ marker.
- **Transcriptome-wide replication check.** Taking Patient 6's 30 most concordant tumour-rich genes (28 after setting aside *AREG* and *GRB7*) and relabelling the five independent patients (`P7`, `P9`, `P10`, `P8`, `P11`) in all 10 possible 3-versus-2 ways yields 5 to 16 directional matches (`|log2(CPM + 1) difference| > 0.5`). The observed 10 of 28 non-anchor genes lies inside that reference range of 5 to 16 (`tables/control_indep_10split_relabelling.json`), providing no evidence for or against transcriptome-wide replication beyond *ERBB2*/*GRB7* and *AREG*.

<details>
<summary>Further descriptive analyses (pathway activity, spatial autocorrelation, cathepsins, scale check, edge bins, clusters, ligand–receptor scan)</summary>

- **Pathway activity (PROGENy MLM).** Across the 11 slides (gene-wise z-scored `log1p(CPM)`, n = 5,383 matched PROGENy genes; `tables/ex2_cohort_progeny_14pathways.csv`), `PI3K` (+3.27, exact patient-level MWU p = 0.400) and `EGFR` (+2.48, p = 0.400) show the largest mean increases in post-treatment resistant slides relative to pre-treatment sensitive slides. *AREG* itself carries positive weights in the `EGFR` (+3.89), `MAPK` (+4.93), and `Estrogen` (+7.88) signatures (and *IFI27* carries weight +11.20 in `JAK-STAT`), so pathway scores are not independent of the single-gene changes. On Patient 6 alone (pairwise `log2(CPM + 1)` contrast, n = 5,392 matched PROGENy genes; `tables/ex2_p6_progeny_pathway_scores.csv`), `TGFb` and `Hypoxia` rise and `JAK-STAT` falls, a pattern not consistent across the other patients.
- **Spatial autocorrelation.** *ERBB2* spatial clustering (8-connected Moran's I of the **largest piece**) is lower in slides with lower *ERBB2* expression; across the 11 slides it tracks expression level (Spearman rho = 0.93 on all largest-piece bins, 0.75 on tumour-rich bins, n = 11 slides from 8 patients). The permutation p-value (0.005 for 199 permutations) tests whether `I > 0` within a single slide, not a difference between slides.
- **Cathepsins (*CTSB* and *CTSL*).** At 56 µm (7×7 aggregation of 8 µm bins), conditional co-detection `P(CTSB+ | ERBB2+)` saturates at 88.9%–99.8% across all 11 slides because *CTSB* is broadly expressed. Tumour-rich *CTSL* rises about three-fold in Patient 6 (`B02` 39.0 → `B03` 118.0, `B04` 125.0 CPM) but does not show a consistent increase in the independent patients.
- **Spatial-scale check (8 µm vs. 16 µm).** Total tissue UMIs at 16 µm equal those at 8 µm to the exact molecule (`1.000000`) on all 8 slides with a full 100%-grid tissue selection (`B01`–`B04`, `B09`–`B12`), and lie within +0.08% to +0.24% on the 3 slides with a partial tissue mask (`B06`, `B07`, `B08`; `tables/ex2_cohort_scale_8um_vs_16um.csv`) where edge 16 µm squares include boundary 8 µm sub-bins.
- **Edge bins outside deposited images.** On `B04`, off-image bins represent 0.039% of retained UMIs; on `B10` (150 of 30,829 tumour-rich bins) and `B11` (4 of 82,458 tumour-rich bins), excluding off-image bins shifts tumour-rich *ERBB2* and *AREG* CPM by less than 0.1%.
- **Descriptive expression clusters.** Unsupervised Leiden clusters (86–199 clusters per slide at resolution 0.4, seed 800) are descriptive maps of transcriptional variation, not cell-type annotations.
- **Ligand–receptor effect-size scan.** Across 16 curated pairs (`tables/ex2_cohort_lr_descriptive_effects.csv`, effect sizes only, zero p-values), 8-neighbour *AREG*–*EGFR* Spearman correlation stays near zero (range -0.014 to 0.067) because *EGFR* is sparsely captured at 8 µm, whereas *ERBB2*–*ERBB3* (range 0.057 to 0.520) tracks high-*ERBB2* slides.

![Patient 6 sensitivity of ERBB2 and AREG to the tumour definition, scale, and candidate pieces](figures/fig05_pseudobulk_sensitivity_p6.png)

![Patient 6 AREG-positive cell composition and PROGENy pathway activity shifts](figures/fig06_areg_egfr_and_progeny_p6.png)

![Pathway activity, spatial autocorrelation, and tumour-to-vessel distance across the 11 slides](figures/fig10_cohort_progeny_and_spatial.png)

![Host-organ markers, candidate-piece spread, and 8 versus 16 micrometre scale check](figures/fig12_host_organ_and_piece_heterogeneity.png)

</details>

## 5. How this compares with the paper's own tables

- **Table S3 (`mmc4.xlsx`, pseudobulk differential expression across all 18,085 genes in each of two HER2 strata).** The authors' `limma` contrast (`9_pseudobulk_cancer_decoupler.R`) is **`Resistant − Sensitive` (Sensitive is the reference group; positive `logFC` indicates higher expression in resistant specimens)**. Across all 36,170 rows, **0 genes** pass an adjusted p-value (`adj.P.Val`) below 0.05 in the HER2-positive stratum (minimum `adj.P.Val` = 0.19) and **0 genes** pass in the HER2-low stratum (minimum = 0.30). In the HER2-positive stratum, *ERBB2* (`logFC` = -1.06, nominal p = 0.0016, `adj.P.Val` = 0.31), *GRB7* (-1.14, p = 0.0052, `adj.P.Val` = 0.40), and *AREG* (+2.70, p = 0.0021, `adj.P.Val` = 0.31) have the same sign as our comparisons (Patient 6 breast paired log2 fold changes: -2.89, -4.39, +4.47; all HER2-positive patients 4 against 3: -2.48, -3.25, +4.76; independent 3 against 2: -2.33, -1.63, +5.86; full table in `tables/control_paper_s2_s3_comparison.csv`). The contrasts are related rather than identical: Table S3 pools all specimens including the multi-specimen slides (`B13`–`B16`), whereas our analysis uses only the identifiable single-specimen subset.
- **Table S2 (`mmc3.xlsx`, multiplex immunohistochemistry, mIHC, not Visium).** The authors down-sample regions of interest (ROIs) per patient and fit GEE models clustered by patient (robust p = 0.124 across 10 patient clusters Total; p = 0.437 across 7 patient clusters HER2-positive), consistent with treating patients rather than bins as the statistical unit.

Where the paper provides no comparable number, none is invented. Numbered comparisons against the published figure panels are in [FIGURE_COMPARISONS.md](../FIGURE_COMPARISONS.md).

## 6. What this cannot tell

- **Different statistical power and design.** The paper's models include all 13 patients and the authors' manually reviewed fragment boundaries; our identifiable single-specimen subset covers 8 patients (3 against 2 independent patients for the HER2-positive post-versus-pre contrast).
- **Confounded clinical and technical factors.** Patient 6's pre- and post-treatment biopsies sit on different CytAssist slides (`H1-MKQRQYY` vs. `H1-9CFJQCF`) and `B04` followed T-DM1. Across the remaining patients, biopsy organ site, ER status, and prior therapy are aligned with treatment response and cannot be separated.
- **Reference-atlas mismatch on non-breast organs.** Because TACCO uses a breast atlas, tumour-rich bins on liver, lung, skin, and brain metastases carry measurable host-organ RNA.
- **Coordinate-only candidate pieces.** Our candidate pieces match Table S1's reported fragment counts on only 3 of 11 slides (B08, B10, B12).
- **Omitted proprietary or unavailable analyses.** The pharmacokinetic payload-diffusion model (`pbpk_st`), COMMOT/CellChat optimal-transport inference, and fragment-level GEE models were not run.
- **HER2-low resistance (primary or acquired).** All resistant HER2-low specimens reside on multi-specimen slides (`B13`–`B15`) without core labels and cannot be resolved here (Section 2.2).

## 7. Reproduce this part

Download URLs and SHA-256 checksums for the Zenodo Visium HD archives (CC0) are in [config/slides.tsv](../config/slides.tsv); URLs and checksums for the supplementary Excel workbooks (`mmc2.xlsx`–`mmc4.xlsx`) and the Wu et al. `GSE176078` single-cell archive (`GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz`) are in [config/inputs.tsv](../config/inputs.tsv) (see also [How to run the available analyses](../README.md#how-to-run-the-available-analyses)). Before running Level 2–3, export `wu_counts.h5ad` from the downloaded `GSE176078` archive (for example by calling `reference().write_h5ad("$WU_H5AD")` using `reference()` in `../scripts/pilot.py`) and generate the frozen PROGENy top-500 weight file (`progeny.csv`) with `../scripts/network.R`. Install the pinned Python 3.10.18 environment from `environment.txt` (`pip install -r environment.txt`). In our clean-directory test, Level 1 and Level 2 (slide `B01`) were executed end to end from scratch in an empty temporary directory; Level 3 was run with that freshly computed `B01` combined with pre-computed per-slide outputs for the other ten slides; for Level 4 only the matrix-comparison script (`04_verify_space_ranger_rerun.py` on slide `B02`) was run in the clean directory against earlier Space Ranger 4.1.0 outputs (the Space Ranger 4.1.0 rerun times and memory reported below come from those earlier runs); and all seven figures were regenerated from the Level 3 outputs together with the Level 4 `ex1_*` tables (full tolerances and timings in [TEST_REPORT.md](TEST_REPORT.md)).

```bash
export WORK="$HOME/spatial_extension_work"     # outputs go here
export SUPP="$WORK/supplementary_tables"       # mmc2.xlsx, mmc3.xlsx, mmc4.xlsx
export ARCHIVES="$WORK/archives"               # Zenodo Patient_*.tar.gz archives
export WU_H5AD="$WORK/reference/wu_counts.h5ad"
export PROGENY_CSV="$WORK/reference/progeny.csv"
mkdir -p "$WORK"
```

**Level 1 — rebuild specimen tables and published-table comparisons** (measured: 2.9 s, 0.29 GiB peak random-access memory (RAM), 0.03 MiB output; needs only Tables S1–S3):

```bash
SUPP_DIR="$SUPP" OUT_DIR="$WORK/level1_tables" bash run_all.sh level1
# Equivalent direct call:
python3 scripts/01_rebuild_specimen_table.py --supp-dir "$SUPP" --out-dir "$WORK/level1_tables"
```

**Level 2 — full single-slide pipeline** (smallest slide `B01`, `Patient_1_1.tar.gz`, 7.0 GiB archive; measured on `B01`: 15.1 min, 5.96 GiB peak RAM, 13.8 MiB output on 8 cores; measured range across the other 10 single-specimen slides: 14–77 min each on 8 cores, up to 3.6 h for the largest brain slide `B06`):

```bash
ARCHIVE="$ARCHIVES/Patient_1_1.tar.gz" WU_H5AD="$WU_H5AD" \
  TABLES_DIR="$WORK/level1_tables" OUT_DIR="$WORK/slides/B01" \
  bash run_all.sh level2 B01
# Equivalent direct call:
python3 scripts/02_analyse_slide.py --slide B01 \
  --archive "$ARCHIVES/Patient_1_1.tar.gz" --wu-h5ad "$WU_H5AD" \
  --tables-dir "$WORK/level1_tables" --out-dir "$WORK/slides/B01" --seed 800
```

**Level 3 — 11-slide cohort aggregation, PROGENy, controls, and figure regeneration** (after running Level 2 on `B01`–`B04` and `B06`–`B12`; measured cohort aggregation: 12.0 s, 0.16 GiB peak RAM, 1.42 MiB output; figure regeneration: 7.1 s, 0.26 GiB peak RAM, 2.69 MiB output; note that `fig08` inside `run_all.sh figures` also reads the three Level 4 `ex1_*` files, so copy `tables/ex1_*` into `$WORK/tables` unless you ran Optional Level 4 across `B02`–`B04`):

```bash
SLIDES_DIR="$WORK/slides" TABLES_DIR="$WORK/level1_tables" \
  PROGENY_CSV="$PROGENY_CSV" OUT_DIR="$WORK/tables" \
  bash run_all.sh level3
cp tables/ex1_* "$WORK/tables/"    # required for fig08 unless Level 4 was rerun on B02-B04
TABLES_DIR="$WORK/tables" FIG_DIR="$WORK/figures" bash run_all.sh figures
```

**Optional Level 4 — read-level Space Ranger verification (Section 3).** Requires 10x Genomics Space Ranger 4.1.0 (downloaded directly after accepting the 10x end-user licence agreement), `bamtofastq` v1.4.1, and `refdata-gex-GRCh38-2020-A`. Running Space Ranger 4.1.0 in CytAssist-only mode (`--create-bam=false --disable-cell-annotation`) took 1–3 h and 32–46 GiB peak RAM per slide on 16 cores (with ~12–21 GiB temporary FASTQ per slide). Comparing the resulting `outs/` against the deposited Space Ranger 3.0.1 files took 32.0 s, 4.53 GiB peak RAM, 0.36 MiB output for the slide B02 matrix comparison:

```bash
python3 scripts/04_verify_space_ranger_rerun.py \
  --slide B02 \
  --authors-raw "$WORK/authors_B02/binned_outputs/square_008um/raw_feature_bc_matrix.h5" \
  --authors-filt "$WORK/authors_B02/binned_outputs/square_008um/filtered_feature_bc_matrix.h5" \
  --authors-pos "$WORK/authors_B02/binned_outputs/square_008um/spatial/tissue_positions.parquet" \
  --authors-metrics "$WORK/authors_B02/metrics_summary.csv" \
  --ours-outs "$WORK/ours_B02/outs" \
  --out-dir "$WORK/verify_B02"
```

## 8. Files in this folder

| File or folder | Content |
|---|---|
| `SPATIAL_EXTENSION.md` | This report (generated programmatically by `scripts/05_build_spatial_extension_report.py`). |
| `TEST_REPORT.md` | Clean-scratch reproducibility test report with measured timings, peak RAM, disk sizes, and numerical tolerances. |
| `run_all.sh`, `environment.txt` | Executable workflow driver (Levels 1–3, figures, optional Level 4) and pinned Python 3.10.18 requirements. |
| `tables/reconstructed_clinical_metadata.csv` | Full 20-specimen clinical table with slide-link certainty (Section 2.1). |
| `tables/reconstructed_slide_invariants.csv` | Slide-level invariants derived programmatically column by column across all 16 slides (Section 2.2). |
| `tables/reconstructed_candidate_piece_table.csv` | Candidate-piece metrics across all 11 passing slides plus explicit rows for `B05` and `B13`–`B16`. |
| `tables/ex1_triplet_verification.csv`, `tables/ex1_p6_triplet_fold_changes.csv`, `tables/ex1_b03_b04_raw_gene_sums.csv.gz` | Read-level Space Ranger 4.1.0 versus 3.0.1 comparison on `B02`, `B03`, and `B04` (Section 3). |
| `tables/ex2_cohort_*.csv`, `tables/ex2_p6_*.csv` | 11-slide cohort summary, patient-level comparisons, PROGENy pathway scores, scale check, AREG–EGFR microenvironment, and descriptive ligand–receptor effect sizes (Section 4). |
| `tables/control_*.csv`, `tables/control_*.json` | Diagnostic controls (Table S1 consistency, non-tumour shift, AREG baseline and intervals, host-organ markers, 10-relabelling check, and Table S2/S3 comparison). |
| `tables/authors_workflow_coverage.csv`, `tables/input_difference_ledger.csv` | Stage-by-stage coverage of the authors' workflow and itemised input differences (`INP-01`–`INP-08`). |
| `figures/` | All 7 analytical PNG figures linked above (zero deposited microscopy images). |
| `scripts/` | Original Python scripts (`01`–`05` and `redraw_public_figures.py`); contains zero code from the authors' repository. |

*Data and licence.* The Visium HD archives on Zenodo are public domain (CC0); the published paper is CC BY 4.0. No authors' code (all rights reserved) is included, and no deposited microscopy image or sequencing file is copied here. All scripts in `scripts/` are original code written for this repository (see the repository root for project-wide terms; no separate `LICENSE` file is currently present in the repository root).

<details>
<summary>Glossary</summary>

- **ADC**: antibody-drug conjugate, a targeted antibody linked to a cytotoxic drug payload.
- **ALB**: albumin gene, a liver hepatocyte marker.
- **APOC3**: apolipoprotein C3 gene, a liver hepatocyte marker.
- **AREG**: amphiregulin, a ligand of the epidermal growth factor receptor.
- **BAM**: Binary Alignment Map file format for aligned sequencing reads.
- **CAFs**: cancer-associated fibroblasts.
- **CC**: Creative Commons licensing framework (CC0 public-domain dedication; CC BY 4.0 attribution licence).
- **CEP17**: chromosome 17 centromere reference probe used to calculate the HER2/CEP17 amplification ratio.
- **COMMOT**: software using optimal transport to infer spatial cell–cell communication from ligand–receptor expression.
- **CPM**: counts per million UMIs summed across the selected spatial bins.
- **CSV**: comma-separated values plain-text table format.
- **CTSB**: gene encoding cathepsin B, a lysosomal protease involved in ADC linker cleavage.
- **CTSL**: gene encoding cathepsin L, a lysosomal protease involved in ADC linker cleavage.
- **CytAssist**: 10x Genomics instrument that transfers tissue probes onto a Visium HD slide and captures a capture-area alignment image.
- **EGFR**: epidermal growth factor receptor gene and signalling pathway.
- **ER**: oestrogen receptor.
- **ERBB2**: gene encoding human epidermal growth factor receptor 2 (HER2).
- **ERBB3**: gene encoding human epidermal growth factor receptor 3 (HER3).
- **ESR1**: gene encoding oestrogen receptor alpha.
- **FASTQ**: plain-text file format storing raw sequencing reads and per-base quality scores.
- **GEE**: generalised estimating equations, a regression framework that accounts for correlated observations clustered within patients.
- **GFAP**: glial fibrillary acidic protein gene, a brain astrocyte marker.
- **GiB**: gibibyte (`1024^3` bytes), a binary unit of memory.
- **GRB7**: growth factor receptor-bound protein 7 gene, co-amplified next to *ERBB2* on chromosome 17q12.
- **HD**: High Definition (as in 10x Genomics Visium HD 2 µm / 8 µm spatial grids).
- **H&E**: haematoxylin and eosin histology stain.
- **HDBSCAN**: Hierarchical Density-Based Spatial Clustering of Applications with Noise, used here strictly on 2D bin coordinates to propose candidate tissue pieces.
- **HER2**: human epidermal growth factor receptor 2; HER2-low denotes IHC 1+ or IHC 2+ with negative ISH.
- **IFI27**: interferon alpha-inducible protein 27 gene.
- **IHC**: immunohistochemistry.
- **INP**: input-difference ledger item (`INP-01`–`INP-08` in `tables/input_difference_ledger.csv`).
- **ISH**: in situ hybridisation.
- **JAK-STAT**: Janus kinase–signal transducer and activator of transcription signalling pathway.
- **JSON**: JavaScript Object Notation structured text format.
- **KD-tree**: k-dimensional binary space-partitioning tree used for exact nearest-neighbour Euclidean distance queries.
- **KRT1**: keratin 1 gene, a skin epidermal marker.
- **KRT5**: keratin 5 gene, a basal epithelial and skin epidermal marker.
- **MAPK**: mitogen-activated protein kinase signalling pathway.
- **MiB**: mebibyte (`1024^2` bytes), a binary unit of storage.
- **mIHC**: multiplex immunohistochemistry.
- **MLM**: multivariate linear model used by PROGENy to estimate pathway activity t-statistics jointly across 14 pathways.
- **MWU**: Mann–Whitney U non-parametric rank-sum test.
- **PFS**: progression-free survival.
- **PGR**: progesterone receptor gene.
- **PI3K**: phosphoinositide 3-kinase signalling pathway.
- **PNG**: Portable Network Graphics lossless image format.
- **PR**: progesterone receptor.
- **PROGENy**: Pathway RespOnsive GENes for activity inference, a model scoring 14 signalling pathways from responsive target-gene weights.
- **QC**: quality control.
- **RAM**: random-access memory.
- **README**: top-level repository documentation file.
- **RNA**: ribonucleic acid.
- **ROI**: region of interest.
- **SFTPB**: surfactant protein B gene, a lung alveolar epithelial marker.
- **SFTPC**: surfactant protein C gene, a lung alveolar epithelial marker.
- **STAT**: signal transducer and activator of transcription (part of JAK-STAT signalling).
- **TACCO**: Transfer of Annotations to Cells and their COmbinations, used to estimate nine cell-type proportions per spatial bin from the Wu et al. breast atlas.
- **TACSTD2**: tumour-associated calcium signal transducer 2 gene (encoding TROP2).
- **T-DM1**: trastuzumab emtansine, a HER2-targeted antibody-drug conjugate.
- **T-DXd**: trastuzumab deruxtecan, a HER2-targeted antibody-drug conjugate.
- **TGFb**: transforming growth factor beta signalling pathway.
- **TSV**: tab-separated values plain-text table format.
- **UMI**: unique molecular identifier, counting individual captured RNA molecules.

</details>
