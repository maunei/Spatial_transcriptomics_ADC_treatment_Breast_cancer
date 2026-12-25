# Why do some breast tumours resist trastuzumab deruxtecan?

**An assessment of reproducibility of Park et al., *Spatial transcriptomics uncovers pharmacokinetic and tumor-intrinsic determinants of resistance to trastuzumab deruxtecan in breast cancer*, [Cell Reports Medicine 7, 103177 (2026)](https://doi.org/10.1016/j.xcrm.2026.103177).**

The analysis is performed under active human direction. Claude Science developed the initial plan. Codex led the reproduction and wrote and ran the analysis code. Agy provided independent review, and later a leading role was given to Agy. Project owner’s model labels are **Claude Sonnet 5.5 (high)** for Claude Science, **Codex GPT-6.3-Astra High** for Codex and **Antigravity/Gemini Neon (High)** for Agy.

## What the paper investigates and how it analyses the system

Park et al. (2026) ask which spatial, pharmacokinetic, and tumour-intrinsic molecular factors determine clinical sensitivity versus resistance to **trastuzumab deruxtecan (T-DXd)**—an anti-**human epidermal growth factor receptor 2 (HER2)** **antibody–drug conjugate (ADC)**—in HER2-positive and HER2-low metastatic breast cancer. Using **formalin-fixed paraffin-embedded (FFPE)** primary and metastatic biopsies paired with clinical response labels (20 specimens from 13 patients; 18 passing **quality control (QC)**, segmented into 46 tissue fragments), the authors generate **10x Genomics Visium High Definition (HD)** spatial transcriptomics maps (8-µm bins) and apply **Transfer of Annotations to Cells and their COmbinations (TACCO)** cell-type deconvolution (referenced to a breast single-cell RNA-sequencing atlas), 3×3 median filtering, and Otsu/erosion masking to delineate cancer and blood-vessel compartments.

They then dissect the multistep ADC mechanism using dedicated spatial and statistical tools:

1. **Spatial target heterogeneity and the bystander effect:** Quantified within cancer masks by ***ERBB2***-adjusted **Moran's I** and **Geary's C** (Squidpy) and compared across sensitive versus resistant fragments with **generalised estimating equations (GEE)** to account for repeated fragments, testing whether *ERBB2*-positive and *ERBB2*-negative cancer cells are evenly intermixed (favouring local payload diffusion to neighbours) rather than clustered.
2. **Pharmacokinetic delivery and payload release** (the dominant barrier reported in HER2-low resistance): Assessed with fragment-level **GEE** comparisons of **k-dimensional (KD)-tree** cancer-to-vessel distances (orthogonally checked by **cluster of differentiation 31 (CD31)**-to-**pan-cytokeratin (CK)** **multiplex immunohistochemistry (mIHC)**), **STopover** topological colocalisation of *ERBB2* with the linker-cleaving enzymes **cathepsin B (*CTSB*)** and **cathepsin L (*CTSL*)**, and a **tumour microenvironment pharmacokinetic (TME-PK)** compartment model predicting tumour-to-non-tumour payload concentration ratios.
3. **Tumour-intrinsic survival signalling and microenvironment crosstalk** (the dominant signature reported in HER2-positive resistance): Evaluated via cancer-area pseudobulk differential expression (**limma**, handling repeated fragments via `duplicateCorrelation`), **Pathway RespOnsive GENes (PROGENy)** / **decoupleR** pathway inference (highlighting **phosphoinositide 3-kinase (PI3K)** and **epidermal growth factor receptor (EGFR)** activation), and **Collective Optimal Transport (COMMOT)** ligand–receptor inference with two-stage **Robust Rank Aggregation (RRA)** in the peritumoural zone—highlighting autocrine **amphiregulin (*AREG*)–EGFR** signalling in HER2-positive tumours (further compared across fragments by **GEE** and supported by an external bulk RNA-sequencing cohort and an **SK-BR-3** cell-viability assay) and macrophage/angiogenic **platelet-derived growth factor (PDGF)** / **vascular endothelial growth factor (VEGF)** signalling in HER2-low tumours.

## What this repository sets up and runs

To evaluate Park et al. (2026) independently from the materials released with the paper, this repository implements two automated, checksum-verified workflows built on the authors' provided supplementary tables (`Tables S1–S5`), the 16 deposited Visium HD Zenodo archives (304 gigabytes (GB)), one external clinical validation cohort (`GSE163882`, 222 breast cancer patients treated with neoadjuvant chemotherapy), and two public biological reference resources used by the paper's methods (`GSE176078`, the Wu et al. 100,064-cell breast single-cell reference atlas used by **TACCO**, and the **PROGENy** gene-to-pathway weight table of 7,000 curated weights retrieved through the `decoupleR` software package):

- **Core verification workflow (`scripts/`, Steps 00–10):** Runs every clinical, tabular, external-cohort, and slide-integrity check directly supported by the deposit:
  - **Clinical and survival analyses from `Table S1` (`mmc2.xlsx`):** `Table S1` holds the recorded hospital clinical and pathology observations for all 20 specimens and 13 patients (treatment responses, progression-free survival times, discontinuation reasons, **oestrogen receptor (ER)**, **progesterone receptor (PR)**, and HER2 staining, silver in situ hybridisation copy numbers and HER2/CEP17 ratios, QC status, plus the later-added fragment counts). Starting directly from these recorded observations, we run the same statistical tests as the authors: exact Mann–Whitney U tests for HER2 amplification (**Figure 1C**), clinical tile audits (**Figure 1A**), and Kaplan–Meier survival curves (**Figure 1B**, using an explicit progression-event censoring rule because `Table S1` omits the binary event indicator column). Because `Table S1` also lacks the `Sample_ID`/`Core` and `batch` keys expected by the authors' notebooks (`1_Quality control and filtering.ipynb` and `4_Cancer_area_detection_and_Spatial_autocorrelation.ipynb`), it cannot by itself map multi-specimen slides (`B13`–`B16`) to patients.
  - **Pathway inference and differential-expression audit from `Table S3` (`mmc4.xlsx`):** `Table S3` contains the authors' already-computed differential expression table across all 18,085 genes in each HER2 group (`logFC`, `AveExpr`, `t`-statistic, `P.Value`, and `adj.P.Val`), produced by the **upstream `limma` block** (`duplicateCorrelation`) of the authors' R script `9_pseudobulk_cancer_decoupler.R` on cancer-area pseudobulks from all 46 fragments. **We could not rerun that upstream `limma` step across all 46 fragments** because `pseudobulk_cancer.csv` is not deposited, the proprietary `curvsplit` algorithm and manually reviewed 46 fragment boundaries (from the authors' notebook `2_Tissue fragment and segmentation.ipynb`) are unavailable, and the four two-specimen slides (`B13`–`B16`) lack spatial `core_name` keys—locking away **every** resistant HER2-low specimen plus two HER2-positive specimens. Starting where the authors' script transitions to pathway scoring, we run the **downstream `decoupleR`/PROGENy block** of `9_pseudobulk_cancer_decoupler.R`—combining `Table S3`'s `t`-statistics with the public **PROGENy** weight table to infer all 14 pathway activity scores per HER2 group (**Figure 5A**) and map individual EGFR driver genes (**Figures 5B and S7A**)—and separately run an arithmetic check confirming that `adj.P.Val` matches **Benjamini–Hochberg (BH)** adjustment of `P.Value`. (An analogous tumour-rich pseudobulk check on the 11 identifiable single-specimen slides is run in `spatial_extension/` below.)
  - **Peritumoural interaction rank aggregation from `Tables S4 and S5` (`mmc5.xlsx`, `mmc6.xlsx`):** `Tables S4` (HER2-positive) and `S5` (HER2-low) contain 46 ordered lists of ligand–receptor interaction names (one row per tissue fragment, sorted from most to fewest spatial connections by the authors' notebook `10_commot.ipynb`, without raw connection counts or p-values). **We could not regenerate the exact 46-fragment tables via `10_commot.ipynb`** because the reviewed `h5ad_fragment/` objects and `B13`–`B16` core keys are absent; and although open-source **COMMOT** could technically be run on the 11 single-specimen slides, we deliberately substituted a lighter descriptive 8-neighbour scan in `spatial_extension/` because that partial subset still excludes every resistant HER2-low specimen and cannot match `Tables S4–S5` one-to-one. Starting from `Tables S4–S5`, we execute the authors' own downstream R script logic (`10_commat_rra_result.R`)—two-stage **RRA** via `RobustRankAggreg`—for **Figures 5D, 6A–6C, and S7B–S7D**, adding tie-order and leave-one-patient-out checks.
  - **Multiplex immunohistochemistry arithmetic check from `Table S2` (`mmc3.xlsx`):** `Table S2` holds only the authors' already-finished summary statistics from the external **mIHC** experiment (8 rows of random **region-of-interest (ROI)** down-sampling summaries and 2 rows of fitted GEE coefficients and standard errors across 10 and 7 patient clusters). **We could not repeat the authors' mIHC analysis or Figure 4A's `p = 0.006`** because no mIHC microscopy images, pathologist ROI outlines, Akoya inForm cell centroids, per-ROI distances, or mIHC scripts were released; our workflow therefore performs an **arithmetic consistency check only**, verifying that each printed `beta/SE` pair reproduces the four reported Wald p-values (`p_robust` and `p_MD`).
  - **External clinical validation from `GSE163882`:** Downloads the raw transcripts per million (TPM) expression matrix and clinical metadata for all 222 neoadjuvant breast cancer patients and repeats the **Figure S8** two-sided Mann–Whitney U test of pretreatment *AREG* in ER-negative/PR-negative/HER2-positive tumours (18 pathological complete responses versus 8 residual-disease cases).
  - **Deposited slide audits and `B01` demonstration (16 Zenodo archives):** Checks raw count matrices and bin-filtering cutoffs (`>=10` versus `>10` unique molecular identifiers) across all 16 Visium HD slides, checks microscope-to-CytAssist image registration on the 9 shared or image-exception slides, and demonstrates **TACCO** deconvolution, 3×3 median smoothing, Otsu/erosion masking, and **KD-tree** cancer-to-vessel distance measurement on single-specimen slide `B01`.
- **Spatial extension (`spatial_extension/`):** Extends the repository into the raw Visium HD slides where specimen identity can be established without guessing (with every pipeline stage verified from an empty directory on slide `B01`, cohort aggregation combining fresh `B01` with the delivered per-slide outputs for the remaining 10 slides, `B02` matrix verification, and full figure regeneration—see [TEST_REPORT.md](spatial_extension/TEST_REPORT.md)):
  - **Clinical register rebuild and read-to-count verification:** Rebuilds the 20-specimen clinical-to-slide register from `Table S1` and the Zenodo archives (leaving multi-specimen slides `B13`–`B16` strictly unassigned), and verifies read-to-count fidelity by reconstructing all 896,249,364 paired reads (`bamtofastq`) and rerunning **Space Ranger 4.1.0** on Patient 6 (`B02`–`B04`).
  - **Spatial structure and delivery metrics across all 11 identifiable single-specimen slides (8 patients):** Runs 8-µm vs. 16-µm quality control, **TACCO** deconvolution + 3×3 median smoothing, coordinate-only **Hierarchical Density-Based Spatial Clustering of Applications with Noise (HDBSCAN)** candidate pieces (substituted because proprietary `curvsplit` and manual fragment merges are unavailable), 8-connected Moran's I and Geary's C, within-piece **KD-tree** cancer-to-vessel distances, and 56-µm *ERBB2*–cathepsin co-detection/Jaccard/Spearman (deliberately substituted for open-source **STopover** from the authors' notebook `7_stopover_pseudovisium.ipynb` because all resistant HER2-low slides sit on `B13`–`B15` and coordinate-only pieces match `Table S1` fragment counts on only 3/11 slides).
  - **Expression, pathway, crosstalk, and biological controls:** Runs Ensembl-keyed tumour-rich pseudobulk expression and per-slide **PROGENy** scoring (descriptive patient-level comparisons instead of `limma` or 46-fragment GEE because only 3 vs. 2 independent HER2-positive patients exist on single-specimen slides), descriptive 8-neighbour ligand–receptor scans across 16 pairs, and pathology, host-organ, and permutation-relabelling controls.
  - **Proprietary drug model omitted:** The **TME-PK** payload model (called in the authors' notebook `8_PBPK_55um.ipynb`) was **not run** because Portrai Inc.'s `pbpk_st` engine is proprietary and unreleased.

## How our results align with the paper

Across every step whose required inputs are publicly available, **our calculations reproduce the published numbers cleanly within stated tolerances** (exact rounding to printed p-values, `<= 1e-10` on multiple-testing adjustments, observed `<= 0.05` months on survival drops within the automated `<= 0.11`-month check, `<= 0.10` units on visual dot plots, and `>= 99%` exact non-zero matrix entries across Space Ranger versions):

- **Reproduced from raw or recorded data:** **Figure 1C** silver in situ hybridisation tests (`p = 0.775624 -> 0.776` and `0.606993 -> 0.607`), **Figure 1B** survival curves (`23.0` and `5.46 -> 5.5` months when treating recorded progressions as events and censoring ongoing treatment plus pneumonitis, with all 11 curve step times matching the published figure within `0.05` months), **Figure S8** external `GSE163882` RNA-sequencing test (`p = 0.329946 -> 0.33`), and **Patient 6's read-to-count conversion** (`99.35%`–`99.40%` identical non-zero entries across 37,082 genes; fold changes matching to 3–4 significant figures).
- **Reproduced downstream from the authors' mid-pipeline tables (and arithmetic checks):** From `Table S3`, all 36,170 BH adjustments (within `6.44e-15`), all 28 **Figure 5A** pathway dots (within `0.10` units), and 10/10 readable **Figure 5B** EGFR driver genes (within `< 0.02` units) plus **Figure S7A**. From `Tables S4–S5`, **25/25** HER2-low interaction names and **6/6** PDGF/VEGF slopes (**Figures 6A–6C**), and **6/8** HER2-positive names (**Figure 5D**; `PSAP` and `PSAP–GPR37` missed `< 0.05`, likely reflecting slide-level `sample_id` vs. patient-level grouping). From `Table S2`, all 4 Wald p-values (`0.124`, `0.268`, `0.437`, `0.625`).
- **Directional agreement and caveats from the 11-slide `spatial_extension/`:** Confirms a strong post-treatment *ERBB2*/*GRB7* decrease and *AREG* increase in Patient 6's breast biopsies and consistent directions across the remaining single-specimen HER2-positive patients, while highlighting that small independent patient numbers (`n = 3 vs. 2`, exact Mann–Whitney floor `p = 0.200`), *AREG* rises in non-tumour (`11.5x`–`14.5x`) and **cancer-associated fibroblast (CAF)**-dominant (`12.8x`–`15.1x`) bins, low *AREG* in post-treatment Patient 11 (`8.3` counts per million), and host-organ RNA from applying a breast single-cell atlas to liver, lung, skin, and brain metastases limit causal interpretation.
- **Strictly blocked without further releases from the authors:** All 46-fragment GEE comparisons and spatial, cell-type, or longitudinal panels (**Figures 2–3, 5E–5G, 6D–6E, 7, S3–S5, S10–S12**; partially scripted in the authors' notebook `11_statistical_anslysis.ipynb`), the 65-ROI **mIHC** analysis (**Figure 4**), the proprietary **TME-PK** payload-diffusion model (`pbpk_st`), the internal **ESPERO** trial validation (**Figure S6**; ongoing Phase II trial `NCT05530057` led by the senior author, individual participant data sharing: `NO`), and the **SK-BR-3** cell-viability curves (**Figure S9**; no well-level replicate readings deposited).
- **Independent audit findings:** Cross-checking the article, all 15 supplementary figures, all 6 supplementary tables, and the authors' public GitHub notebooks (commit `aa6ec5a`) surfaced **23 concrete discordances and statistical caveats**, ranging from minor printing/label swaps (such as reversed resistance colours in **Figure 1A** and reversed captions in **Figures S7C–D**) up to substantive scientific and code contradictions (such as **Figure S6B** plotting the ESPERO payload ratio in the opposite direction to **Figure 3F**, zero false-discovery-rate-significant individual genes in `Table S3`, **Figure 7** vs. `Table S1` patient-ID/HER2/organ conflicts, and Methods-vs-code mismatches in resolution, coordinate units, and clustering keys). Open the block below for the complete itemised list.

<details>
<summary><b>Full inventory of discordances, contradictions, and statistical caveats found (23 items across 4 groups)</b></summary>

**A. Printing, label, and spreadsheet formatting errors**

1. **Figure 1A resistance colours swapped vs. legend:** All 9 resistant tiles use the opposite colour to the printed key (`yellow = primary`, `brown = acquired`) and Methods (the 2 pre-treatment primary-resistant biopsies appear brown; the 7 post-progression acquired-resistant biopsies appear yellow). Separately, 3 tiles with 1%–2% ER/PR staining are drawn white/negative, consistent with an unstated 10% cutoff.
2. **Figure S7C–S7D caption reversed vs. its own plots (and our RRA rerun):** The caption describes VEGF and PDGF interactions as becoming *more prominent* in resistant HER2-positive tissue, whereas both the printed slopes and our `Table S4` rerun move downward to worse ranks (less prominent). Figure S7B's caption similarly claims reduced prominence while several highlighted lines rise.
3. **Figure 5A label typos:** Prints `VEF` (for `VEGF`) and `NKkB` (for `NFkB`).
4. **`Table S3` (`mmc4.xlsx`) Excel date corruption:** 28 rows (14 gene symbols in each HER2 group: `DEC1`, `MARCH1`–`MARCH11`, `MARC1`–`MARC2`) were silently converted into 2026 calendar dates.
5. **Figure S6 caption copy-paste error:** Claims GEE included *ERBB2* pseudobulk adjustment *"for autocorrelation metrics"*, even though Figure S6 plots vessel distance and payload ratio.

**B. Internal cohort, clinical-metadata, and patient-identity conflicts**

6. **HER2-low prior therapy lines vs. chemotherapy lines (text vs. `Table S1`):** Article text (p. 3) states *"median: 3 lines of prior treatment, range: 2–5"*, whereas `Table S1` column D—specifically labelled `Prior lines (chemotherapy)`—lists `2, 2, 2, 2, 4` (**median 2, range 2–4**) for the 5 HER2-low patients. Because 3 of those 5 patients are ER-positive, the prose may include prior non-chemotherapy (e.g., endocrine) lines omitted from `Table S1`, or the two numbers conflict.
7. **Paired patient count:** Article text (p. 3) states **4** patients had paired pre- and post-progression biopsies; `Table S1` lists **5** before QC (`Patients 1, 6, 8, 11, 12`) and **3** after QC (`Patients 1, 6, 11`).
8. **HER2-positive median progression-free survival (text vs. Figure 1B):** While **Figure 1B** prints **23.0 months**—which our Kaplan–Meier calculation reproduces directly from `Table S1`—the article text (p. 3) states **20.5 months**. Because `Table S1` omits the binary event/censoring column, we tested all `2^7 = 128` logically possible event/censoring assignments for the 8 HER2-positive patients (keeping the ongoing patient censored); `23.0` months is reproduced cleanly (and `18.32` or `20.66` months appear if the pneumonitis stop is counted as an event), whereas `20.5` months never occurs—making the prose number most likely a minor manuscript typo, a leftover value from an earlier clinical follow-up cutoff, or a transcription slip near `20.66`.
9. **Figure 7 vs. `Table S1` patient IDs, HER2 groups, and biopsy organs:** Article text (p. 10) and **Figure 7** label **Patient 1** HER2-positive, **Patient 11** HER2-low, and attribute *"isolated central nervous system (CNS) progression"* to **Patient 6**. `Table S1` instead records **Patient 1** as **HER2-low (liver)**, **Patient 11** as **HER2-positive (supraclavicular node / skin)**, **Patient 6** as **all-breast biopsies**, and **Patient 8** as the patient with **brain** post-progression biopsies. Figure 7's own plotted HER2 expression bars match `Table S1` (confirming the Patient 1/11 swap is in the text and legend); because `Table S1` records biopsy site rather than clinical site of progression, the CNS remark is a likely Patient 6/8 conflation rather than a proven impossibility.

**C. Substantive scientific contradictions and statistical caveats (plots/tables vs. text claims)**

10. **Figure S6B (ESPERO external validation) flips direction:** Article text (p. 7) states ESPERO independently reproduced the discovery cohort's tumour-to-non-tumour payload concentration ratio, yet Figure S6B (`mmc1.pdf` p. 8) plots resistant fragments **higher** (`~0.14–1.46`, with nearly all dots between `~0.28` and `1.46`) than sensitive fragments (`~0.05–0.20`, `p = 0.005`)—the opposite direction to **Figure 3F** (and in the discovery cohort's own HER2-positive group, Figure S5D was non-significant at `p = 0.614`).
11. **Figure 2B plots sensitive fragments only:** Article text (p. 5) claims even the lowest HER2-positive fragment exceeded the highest HER2-low fragment (**Figure 2B**), yet Figure 2B plots only `Sensitive` fragments—adjacent **Figure 2C** (and our `spatial_extension` on `B03`/`B04`) shows post-progression resistant HER2-positive fragments dropping to `~5.7`, below HER2-low fragments (`~6.0–6.6`).
12. **Figure S3 ER-adjusted spatial autocorrelation (statistical caveat):** After reporting significant differences in both HER2-positive and HER2-low tumours in Figures 2E–2F, the article text (p. 5) states that spatial autocorrelation associations *"remained consistent"* after ER adjustment (Figure S3). The **direction** indeed remained consistent across every panel and HER2-low stayed statistically significant, so the phrasing is defensible directionally; however, readers should note that **statistical significance was lost in HER2-positive** for both adjusted Geary's C (`p = 0.149`) and adjusted Moran's I (`p = 0.178`), as well as in Total Moran's I (`p = 0.174`).
13. **Zero false-discovery-rate-significant individual genes in `Table S3`:** Article text (p. 7) mentions *"genes exhibiting significant differential expression within the EGFR pathway"*, yet **0 of 18,085 genes** pass `adj.P.Val < 0.05` in HER2-positive (minimum `0.19`; *AREG* `0.312`, *ERBB2* `0.310`) or HER2-low (minimum `0.30`).
14. **EGFR is also significantly activated in HER2-low in Figure 5A:** Article text (p. 7) says *"pronounced activation of these two pathways [PI3K and EGFR] was not observed in HER2-low"*, yet our exact Figure 5A rerun shows **PI3K** turns negative (`-2.08`, `padj = 0.052`) while **EGFR remains strongly positive and significant in HER2-low** (`3.88`, `padj = 0.00036`, close to HER2-positive's `4.44`), and HER2-low WNT, VEGF, and Hypoxia do not pass `padj < 0.05`.
15. **Figure S13 `>=90%` bin-retention claim fails on deposited tissue bins:** Only **1 of 11** eligible single-specimen slides (`B06`) reaches 90% retention at cutoff 10 using deposited Space Ranger tissue-bin denominators (e.g., `B01` retains `18.4%` at `>10`).
16. **Figure S12 distance scale and p-value conflict with Figure 3B:** Figure S12A (`Full` Total cohort) prints `p = 0.010` with a plotted GEE coefficient above `150 µm` (`~165 µm`; `~155 µm` in S12B), whereas Figure 3B prints `p = 0.003` and almost all fragment distances lie between `15` and `100 µm`.
17. **mIHC validation (Figure 4 / `Table S2`) is non-significant after patient-level adjustment:** ROI-level Mann–Whitney gives `p = 0.006` (Total) and `0.053` (HER2+), whereas patient-clustered GEE (`p = 0.124` / `0.268` Total; `0.437` / `0.625` HER2+) and patient-level medians (`p = 0.267` / `0.857`) are all non-significant.

**D. Authors' published code (commit `aa6ec5a`) vs. STAR Methods contradictions**

18. **Count cutoff:** STAR Methods specifies `>=10` counts; authors' notebook `1_Quality control and filtering.ipynb` uses strictly `>10` (96,238 bins across 16 slides have exactly 10 counts).
19. **Bin normalisation:** STAR Methods specifies `target_sum = 1e4`; authors' notebooks 4, 5, and 7 use `1e3` (and notebook 4 assigns `adata.layers['counts'] = adata.X` without `.copy()` before in-place normalisation).
20. **STopover input resolution and denominator:** STAR Methods specifies a `55 µm` grid; authors' notebook `7_stopover_pseudovisium.ipynb` sets `h5ad_batch_55um` in cell 1 then overwrites it with 8-µm `h5ad_batch/` in cell 2 before running **STopover**, and divides overlap by total cancer bins `len(adata)` rather than *ERBB2*-positive bins `a`.
21. **COMMOT units, significance, and RRA filters:** STAR Methods describes a `10 µm` peritumoural band, `50 µm` maximum distance, *"significant bin-bin pairs"*, and `>=10%` rank change; authors' notebook `10_commot.ipynb` applies `<75` and `dis_thr=50` directly to `obsm['spatial']` without `microns_per_pixel` scaling (and no uniform unit conversion can map `75` to `10 µm` while mapping `50` to `50 µm`) and ranks by raw non-zero counts (`nnz`) with no permutation significance test, while `10_commat_rra_result.R` has no 10% filter and includes an undefined `diff != -304` plotting filter.
22. **Slide-level vs. patient-level clustering (`sample_id`):** Figure legends state GEE and RRA adjust for *"within-patient correlations"*, whereas STAR Methods refers to *"multiple tissue fragments within a slide"*, and notebook 4 sets `sample_id` from the per-slide/core filename stem (`B02`, `B03`, `B04` separately for Patient 6), which then feeds `block=metadata$sample_id` (script 9), `split(..., sample_id)` (script 10 RRA), and `groups="sample_id"` (notebook 11 GEE).
23. **Physiologically based pharmacokinetic (PBPK) scaling and cathepsin score:** Authors' notebook `8_PBPK_55um.ipynb` computes the endothelial scaling median over `dataset_list[1:]` (skipping the first slide, `B01`) and scores 4 cathepsins (`CTSB`, `CTSD`, `CTSL`, `CTSC`) rather than only the `CTSB`/`CTSL` pair highlighted in Figure 3D/S5 (STAR Methods leaves the cathepsin list unspecified for TME-PK).

</details>

**[Full workflow of the paper](AUTHORS_WORKFLOW.md)** · [Illustrated HTML edition](AUTHORS_WORKFLOW.html)

The companion guide traces the experiments, analysis methods, files and figures. It identifies the [records needed to repeat each analysis](AUTHORS_WORKFLOW.md#essential). The sections below give the detailed breakdown of the available material, individual comparisons, and how to run each check.

## Where the reproduction fits into the study

The team collected **20 specimens from 13 patients**. After quality checks, 18 specimens contributed **46 tissue fragments** to the analysis. A fragment is a piece of tissue the investigators analysed separately. A slide can carry tissue from more than one person. The experiment locates each RNA measurement on a slide, while clinical records identify the response to treatment. Comparing responses requires knowing which measurements belong to each biopsy and each reviewed tissue fragment.

![The study combines clinical records and spatial measurements. Missing tissue assignments affect the spatial comparisons. Published tables let us resume gene and interaction analyses. Separate staining, trial, cohort and cell experiments have their own inputs.](figures/study_and_reproduction.png)

**Where we could start.** The supplementary tables are labelled S1–S6. Table S1 contains recorded observations. Tables S2–S5 contain calculations the authors had already made. We could use those tables to test later steps even without the original maps. For example, Table S3 lets us calculate pathway scores, but checking the gene statistics in that table from scratch would require the authors’ tumour regions and their links to patients.

**The two missing links.** The [authors’ instructions](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/tree/aa6ec5a5a3299517f0303a2b1b691780457c41c2#data-layout) direct readers to save supplementary clinical information as `clinical.csv`. Table S1 (`mmc2.xlsx`) supplies patient and specimen information. It lacks the exact slide and core keys used by the notebooks. For example, slide B14 carries a resistant biopsy and a sensitive biopsy. The archive names both specimens, but we still need to know which locations belong to each one. [See why renaming the workbook cannot supply those links](AUTHORS_WORKFLOW.md#clinical-file).

> [!NOTE]
> **Extra effort: we rebuilt part of the missing sample information.** Table S1 and the slide archives let us reconstruct much of what the authors' `clinical.csv` should contain. With it we ran many of the authors' computational methods on the slides that can be identified. Open the block below for what we rebuilt, the analyses we ran and where to read the full report.

<details>
<summary><b>▶ Rebuilt sample information and the analyses we ran with it (click to open)</b></summary>

#### The gap

Table S1 gives patient and specimen information, but not the slide and core keys of the authors' `clinical.csv`. Without them, slides cannot be tied automatically to patients, biopsy timing or response.

#### What we could rebuild

For each of the 20 specimens, Table S1 gives the biopsy site, the timing relative to treatment, intervening therapy, hormone-receptor and HER2 tests, response group and quality-control status. Matching these rows to the slide archives is certain for the 12 slides that hold one specimen. It is not possible for the four slides that hold two (B13–B16), because nothing in the deposit says which region belongs to which specimen. We built a 20-specimen table with every fact we can establish and marked the specimen-to-slide link as determined or indeterminate. We did not assign regions by guessing.

<details>
<summary><b>▶ The 20 rebuilt specimens, one after the other</b></summary>

Timing is counted in months before the first T-DXd dose or after the last dose. Best response is the patient-level clinical imaging outcome (RECIST 1.1: PR = partial response, SD = stable disease, PD = progressive disease; a patient who initially responded and later progressed keeps that best response on both pre- and post-treatment biopsies). The same information, one row per specimen, is in [`spatial_extension/tables/reconstructed_clinical_metadata.csv`](spatial_extension/tables/reconstructed_clinical_metadata.csv).

---

#### Patient 1, biopsy 1 · slide B01

Slide-to-specimen link: ✅ determined (this slide holds one specimen)  
Zenodo archive: Patient_1_1.tar.gz  
Biopsy site: Liver  
Biopsy timing: before T-DXd, 0.3 months before the first dose  
Other treatment between this biopsy and T-DXd: none  
HER2 group (paper's grouping): Low  
HER2 immunohistochemistry: 2+  
HER2 in situ hybridisation: Negative  
HER2 gene copy number: 2.3  
Chromosome 17 centromere (CEP17) copy number: 2.1  
HER2/CEP17 ratio: 1.1  
Oestrogen receptor (% of cells): 90  
Progesterone receptor (% of cells): 20  
Response group: Sensitive  
Best response: SD (stable disease)  
Progression-free survival (months): 13.39  
T-DXd treatment: 5.4 mg/kg; 11.93 months, 18 cycles; stopped for: progressive disease  
Age; earlier lines of chemotherapy: 56; 2  
Quality control: Pass  
In the authors' analysis: yes  
Fragments reported by the authors (Table S1): 4  
Candidate pieces from our coordinate-only proposal: 5 (different number)  
Sequencing reads on the slide: 92,094,773  

---

#### Patient 1, biopsy 2 · slide B14

Slide-to-specimen link: ⚠️ indeterminate (this slide also holds Patient 3; the deposit does not say which region belongs to which)  
Zenodo archive: Patient_1_2-Patient_3.tar.gz  
Biopsy site: Liver  
Biopsy timing: after T-DXd, 1.2 months after the last dose  
Other treatment between T-DXd and this biopsy: none  
HER2 group (paper's grouping): Low  
HER2 immunohistochemistry: 1+  
HER2 in situ hybridisation: not reported  
HER2 gene copy number: not reported  
Chromosome 17 centromere (CEP17) copy number: not reported  
HER2/CEP17 ratio: not reported  
Oestrogen receptor (% of cells): 90  
Progesterone receptor (% of cells): 90  
Response group: Resistant  
Best response: SD (stable disease)  
Progression-free survival (months): 13.39  
T-DXd treatment: 5.4 mg/kg; 11.93 months, 18 cycles; stopped for: progressive disease  
Age; earlier lines of chemotherapy: 56; 2  
Quality control: Pass  
In the authors' analysis: yes  
Fragments reported by the authors (Table S1): 2  
Candidate pieces from our coordinate-only proposal: not computed for this slide  
Sequencing reads on the slide: 150,013,543 (whole shared slide)  

---

#### Patient 2 · slide B16

Slide-to-specimen link: ⚠️ indeterminate (this slide also holds Patient 4; the deposit does not say which region belongs to which)  
Zenodo archive: Patient_2-Patient_4.tar.gz  
Biopsy site: supraclavicular lymph node  
Biopsy timing: before T-DXd, 9.0 months before the first dose  
Other treatment between this biopsy and T-DXd: Gemcitabine/Cisplatin  
HER2 group (paper's grouping): Low  
HER2 immunohistochemistry: 1+  
HER2 in situ hybridisation: Negative  
HER2 gene copy number: 4.4  
Chromosome 17 centromere (CEP17) copy number: 2.65  
HER2/CEP17 ratio: 1.66  
Oestrogen receptor (% of cells): 70  
Progesterone receptor (% of cells): 0  
Response group: Sensitive  
Best response: PR (partial response)  
Progression-free survival (months): 47.21  
T-DXd treatment: 5.4 mg/kg; 43.63 months, 60 cycles; stopped for: progressive disease  
Age; earlier lines of chemotherapy: 58; 2  
Quality control: Pass  
In the authors' analysis: yes  
Fragments reported by the authors (Table S1): 3  
Candidate pieces from our coordinate-only proposal: not computed for this slide  
Sequencing reads on the slide: 91,181,895 (whole shared slide)  

---

#### Patient 3 · slide B14

Slide-to-specimen link: ⚠️ indeterminate (this slide also holds Patient 1, biopsy 2; the deposit does not say which region belongs to which)  
Zenodo archive: Patient_1_2-Patient_3.tar.gz  
Biopsy site: Liver  
Biopsy timing: before T-DXd, 0.2 months before the first dose  
Other treatment between this biopsy and T-DXd: none  
HER2 group (paper's grouping): Low  
HER2 immunohistochemistry: 1+  
HER2 in situ hybridisation: not reported  
HER2 gene copy number: not reported  
Chromosome 17 centromere (CEP17) copy number: not reported  
HER2/CEP17 ratio: not reported  
Oestrogen receptor (% of cells): 0  
Progesterone receptor (% of cells): not reported  
Response group: Sensitive  
Best response: PR (partial response)  
Progression-free survival (months): 5.46  
T-DXd treatment: 5.4 mg/kg; 4.1 months, 7 cycles; stopped for: progressive disease  
Age; earlier lines of chemotherapy: 54; 2  
Quality control: Pass  
In the authors' analysis: yes  
Fragments reported by the authors (Table S1): 4  
Candidate pieces from our coordinate-only proposal: not computed for this slide  
Sequencing reads on the slide: 150,013,543 (whole shared slide)  

---

#### Patient 4 · slide B16

Slide-to-specimen link: ⚠️ indeterminate (this slide also holds Patient 2; the deposit does not say which region belongs to which)  
Zenodo archive: Patient_2-Patient_4.tar.gz  
Biopsy site: supraclavicular lymph node  
Biopsy timing: before T-DXd, 1.53 months before the first dose  
Other treatment between this biopsy and T-DXd: none  
HER2 group (paper's grouping): Positive  
HER2 immunohistochemistry: 3+  
HER2 in situ hybridisation: Positive  
HER2 gene copy number: 11.45  
Chromosome 17 centromere (CEP17) copy number: 2.15  
HER2/CEP17 ratio: 5.33  
Oestrogen receptor (% of cells): 85  
Progesterone receptor (% of cells): 0  
Response group: Sensitive  
Best response: PR (partial response)  
Progression-free survival (months): 30.54  
T-DXd treatment: 5.4 mg/kg on Cycle 1-11 4.4 mg/kg on Cycle 12-38; 28.5 months, 38 cycles; stopped for: ongoing  
Age; earlier lines of chemotherapy: 74; 0  
Quality control: Pass  
In the authors' analysis: yes  
Fragments reported by the authors (Table S1): 2  
Candidate pieces from our coordinate-only proposal: not computed for this slide  
Sequencing reads on the slide: 91,181,895 (whole shared slide)  

---

#### Patient 5 · slide B10

Slide-to-specimen link: ✅ determined (this slide holds one specimen)  
Zenodo archive: Patient_5.tar.gz  
Biopsy site: Breast  
Biopsy timing: before T-DXd, 0.8 months before the first dose  
Other treatment between this biopsy and T-DXd: none  
HER2 group (paper's grouping): Positive  
HER2 immunohistochemistry: 3+  
HER2 in situ hybridisation: Positive  
HER2 gene copy number: 43.6  
Chromosome 17 centromere (CEP17) copy number: 2.15  
HER2/CEP17 ratio: 20.28  
Oestrogen receptor (% of cells): 0  
Progesterone receptor (% of cells): 0  
Response group: Resistant from the start  
Best response: PD (progressive disease)  
Progression-free survival (months): 2.82  
T-DXd treatment: 5.4 mg/kg; 2.13 months, 4 cycles; stopped for: progressive disease  
Age; earlier lines of chemotherapy: 61; 0  
Quality control: Pass  
In the authors' analysis: yes  
Fragments reported by the authors (Table S1): 3  
Candidate pieces from our coordinate-only proposal: 3 (same number)  
Sequencing reads on the slide: 174,052,559  

---

#### Patient 6, biopsy 1 · slide B02

Slide-to-specimen link: ✅ determined (this slide holds one specimen)  
Zenodo archive: Patient_6_1.tar.gz  
Biopsy site: Breast  
Biopsy timing: before T-DXd, 9.83 months before the first dose  
Other treatment between this biopsy and T-DXd: Docetaxel/Trastuzumab/Pertuzumab  
HER2 group (paper's grouping): Positive  
HER2 immunohistochemistry: 3+  
HER2 in situ hybridisation: Positive  
HER2 gene copy number: 27.95  
Chromosome 17 centromere (CEP17) copy number: 2.5  
HER2/CEP17 ratio: 11.18  
Oestrogen receptor (% of cells): 90  
Progesterone receptor (% of cells): 2  
Response group: Sensitive  
Best response: PR (partial response)  
Progression-free survival (months): 18.32  
T-DXd treatment: 5.4 mg/kg; 16.67 months, 25 cycles; stopped for: progressive disease  
Age; earlier lines of chemotherapy: 52; 1  
Quality control: Pass  
In the authors' analysis: yes  
Fragments reported by the authors (Table S1): 4  
Candidate pieces from our coordinate-only proposal: 2 (different number)  
Sequencing reads on the slide: 246,713,926  

---

#### Patient 6, biopsy 2 · slide B03

Slide-to-specimen link: ✅ determined (this slide holds one specimen)  
Zenodo archive: Patient_6_2.tar.gz  
Biopsy site: Breast  
Biopsy timing: after T-DXd, 0.73 months after the last dose  
Other treatment between T-DXd and this biopsy: none  
HER2 group (paper's grouping): Positive  
HER2 immunohistochemistry: 1+  
HER2 in situ hybridisation: Negative  
HER2 gene copy number: 5.45  
Chromosome 17 centromere (CEP17) copy number: 5.83  
HER2/CEP17 ratio: 0.94  
Oestrogen receptor (% of cells): 95  
Progesterone receptor (% of cells): not reported  
Response group: Resistant  
Best response: PR (partial response)  
Progression-free survival (months): 18.32  
T-DXd treatment: 5.4 mg/kg; 16.67 months, 25 cycles; stopped for: progressive disease  
Age; earlier lines of chemotherapy: 52; 1  
Quality control: Pass  
In the authors' analysis: yes  
Fragments reported by the authors (Table S1): 4  
Candidate pieces from our coordinate-only proposal: 2 (different number)  
Sequencing reads on the slide: 427,338,790  

---

#### Patient 6, biopsy 3 · slide B04

Slide-to-specimen link: ✅ determined (this slide holds one specimen)  
Zenodo archive: Patient_6_3.tar.gz  
Biopsy site: Breast  
Biopsy timing: after T-DXd, 4.37 months after the last dose  
Other treatment between T-DXd and this biopsy: T-DM1  
HER2 group (paper's grouping): Positive  
HER2 immunohistochemistry: 2+  
HER2 in situ hybridisation: Negative  
HER2 gene copy number: 5.7  
Chromosome 17 centromere (CEP17) copy number: 3.8  
HER2/CEP17 ratio: 1.5  
Oestrogen receptor (% of cells): 95  
Progesterone receptor (% of cells): 0  
Response group: Resistant  
Best response: PR (partial response)  
Progression-free survival (months): 18.32  
T-DXd treatment: 5.4 mg/kg; 16.67 months, 25 cycles; stopped for: progressive disease  
Age; earlier lines of chemotherapy: 52; 1  
Quality control: Pass  
In the authors' analysis: yes  
Fragments reported by the authors (Table S1): 4  
Candidate pieces from our coordinate-only proposal: 5 (different number)  
Sequencing reads on the slide: 222,196,648  

---

#### Patient 7 · slide B09

Slide-to-specimen link: ✅ determined (this slide holds one specimen)  
Zenodo archive: Patient_7.tar.gz  
Biopsy site: Lung  
Biopsy timing: before T-DXd, 24.17 months before the first dose  
Other treatment between this biopsy and T-DXd: Docetaxel/Trastuzumab/Pertuzumab  
HER2 group (paper's grouping): Positive  
HER2 immunohistochemistry: 3+  
HER2 in situ hybridisation: Positive  
HER2 gene copy number: 45.0  
Chromosome 17 centromere (CEP17) copy number: 2.0  
HER2/CEP17 ratio: 22.5  
Oestrogen receptor (% of cells): 1  
Progesterone receptor (% of cells): 0  
Response group: Sensitive  
Best response: SD (stable disease)  
Progression-free survival (months): 42.71  
T-DXd treatment: 5.4 mg/kg; 39.73 months, 57 cycles; stopped for: progressive disease  
Age; earlier lines of chemotherapy: 48; 1  
Quality control: Pass  
In the authors' analysis: yes  
Fragments reported by the authors (Table S1): 1  
Candidate pieces from our coordinate-only proposal: 3 (different number)  
Sequencing reads on the slide: 269,668,214  

---

#### Patient 8, biopsy 1 · slide B05

Slide-to-specimen link: ✅ determined (this slide holds one specimen)  
Zenodo archive: Patient_8_1.tar.gz  
Biopsy site: mediastinal lymph node  
Biopsy timing: before T-DXd, 0.7 months before the first dose  
Other treatment between this biopsy and T-DXd: none  
HER2 group (paper's grouping): Positive  
HER2 immunohistochemistry: 3+  
HER2 in situ hybridisation: not reported  
HER2 gene copy number: not reported  
Chromosome 17 centromere (CEP17) copy number: not reported  
HER2/CEP17 ratio: not reported  
Oestrogen receptor (% of cells): 0  
Progesterone receptor (% of cells): 0  
Response group: Sensitive  
Best response: PR (partial response)  
Progression-free survival (months): 23.0  
T-DXd treatment: 5.4 mg/kg on Cycle 1-8 4.4 mg/kg on Cycle 9-17 3.2 mg/kg on Cycle 18-28; 20.8 months, 28 cycles; stopped for: progressive disease  
Age; earlier lines of chemotherapy: 56; 1  
Quality control: Fail  
In the authors' analysis: no, insufficient spatial transcriptomic coverage (detectable transcript counts in fewer than half of tissue-area bins before qc filtering)  
Fragments reported by the authors (Table S1): 0  
Candidate pieces from our coordinate-only proposal: not computed for this slide  
Sequencing reads on the slide: 133,335,715  

---

#### Patient 8, biopsy 2 · slide B06

Slide-to-specimen link: ✅ determined (this slide holds one specimen)  
Zenodo archive: Patient_8_2.tar.gz  
Biopsy site: Brain  
Biopsy timing: after T-DXd, 1.03 months after the last dose  
Other treatment between T-DXd and this biopsy: none  
HER2 group (paper's grouping): Positive  
HER2 immunohistochemistry: 3+  
HER2 in situ hybridisation: not reported  
HER2 gene copy number: not reported  
Chromosome 17 centromere (CEP17) copy number: not reported  
HER2/CEP17 ratio: not reported  
Oestrogen receptor (% of cells): 0  
Progesterone receptor (% of cells): 0  
Response group: Resistant  
Best response: PR (partial response)  
Progression-free survival (months): 23.0  
T-DXd treatment: 5.4 mg/kg on Cycle 1-8 4.4 mg/kg on Cycle 9-17 3.2 mg/kg on Cycle 18-28; 20.8 months, 28 cycles; stopped for: progressive disease  
Age; earlier lines of chemotherapy: 56; 1  
Quality control: Pass  
In the authors' analysis: yes  
Fragments reported by the authors (Table S1): 1  
Candidate pieces from our coordinate-only proposal: 3 (different number)  
Sequencing reads on the slide: 360,937,821  

---

#### Patient 8, biopsy 3 · slide B07

Slide-to-specimen link: ✅ determined (this slide holds one specimen)  
Zenodo archive: Patient_8_3.tar.gz  
Biopsy site: Brain  
Biopsy timing: after T-DXd, 28.47 months after the last dose  
Other treatment between T-DXd and this biopsy: Eribulin/Trastuzumab, T-DM1  
HER2 group (paper's grouping): Positive  
HER2 immunohistochemistry: not reported  
HER2 in situ hybridisation: Positive  
HER2 gene copy number: 28.5  
Chromosome 17 centromere (CEP17) copy number: 2.25  
HER2/CEP17 ratio: 12.67  
Oestrogen receptor (% of cells): not reported  
Progesterone receptor (% of cells): not reported  
Response group: Resistant  
Best response: PR (partial response)  
Progression-free survival (months): 23.0  
T-DXd treatment: 5.4 mg/kg on Cycle 1-8 4.4 mg/kg on Cycle 9-17 3.2 mg/kg on Cycle 18-28; 20.8 months, 28 cycles; stopped for: progressive disease  
Age; earlier lines of chemotherapy: 56; 1  
Quality control: Pass  
In the authors' analysis: yes  
Fragments reported by the authors (Table S1): 1  
Candidate pieces from our coordinate-only proposal: 2 (different number)  
Sequencing reads on the slide: 342,266,265  

---

#### Patient 9 · slide B12

Slide-to-specimen link: ✅ determined (this slide holds one specimen)  
Zenodo archive: Patient_9.tar.gz  
Biopsy site: axillary lymph node  
Biopsy timing: before T-DXd, 20.97 months before the first dose  
Other treatment between this biopsy and T-DXd: Docetaxel/Trastuzumab/Pertuzumab  
HER2 group (paper's grouping): Positive  
HER2 immunohistochemistry: 3+  
HER2 in situ hybridisation: Positive  
HER2 gene copy number: 12.05  
Chromosome 17 centromere (CEP17) copy number: 2.05  
HER2/CEP17 ratio: 5.88  
Oestrogen receptor (% of cells): 0  
Progesterone receptor (% of cells): 0  
Response group: Sensitive  
Best response: PR (partial response)  
Progression-free survival (months): 11.57  
T-DXd treatment: 5.4 mg/kg; 10.7 months, 15 cycles; stopped for: pneumonitis  
Age; earlier lines of chemotherapy: 67; 1  
Quality control: Pass  
In the authors' analysis: yes  
Fragments reported by the authors (Table S1): 3  
Candidate pieces from our coordinate-only proposal: 3 (same number)  
Sequencing reads on the slide: 328,789,755  

---

#### Patient 10 · slide B11

Slide-to-specimen link: ✅ determined (this slide holds one specimen)  
Zenodo archive: Patient_10.tar.gz  
Biopsy site: axillary lymph node  
Biopsy timing: before T-DXd, 10.97 months before the first dose  
Other treatment between this biopsy and T-DXd: Docetaxel/Trastuzumab/Pertuzumab  
HER2 group (paper's grouping): Positive  
HER2 immunohistochemistry: 3+  
HER2 in situ hybridisation: Positive  
HER2 gene copy number: 9.4  
Chromosome 17 centromere (CEP17) copy number: 2.15  
HER2/CEP17 ratio: 4.37  
Oestrogen receptor (% of cells): 90  
Progesterone receptor (% of cells): 0  
Response group: Sensitive  
Best response: PR (partial response)  
Progression-free survival (months): 45.75  
T-DXd treatment: 5.4 mg/kg; 42.13 months, 62 cycles; stopped for: progressive disease  
Age; earlier lines of chemotherapy: 60; 1  
Quality control: Pass  
In the authors' analysis: yes  
Fragments reported by the authors (Table S1): 4  
Candidate pieces from our coordinate-only proposal: 3 (different number)  
Sequencing reads on the slide: 220,821,186  

---

#### Patient 11, biopsy 1 · slide B15

Slide-to-specimen link: ⚠️ indeterminate (this slide also holds Patient 13; the deposit does not say which region belongs to which)  
Zenodo archive: Patient_11_1-Patient_13.tar.gz  
Biopsy site: supraclavicular lymph node  
Biopsy timing: before T-DXd, 8.2 months before the first dose  
Other treatment between this biopsy and T-DXd: Capecitabine/Lapatinib  
HER2 group (paper's grouping): Positive  
HER2 immunohistochemistry: 2+  
HER2 in situ hybridisation: Negative  
HER2 gene copy number: 3.45  
Chromosome 17 centromere (CEP17) copy number: 2.0  
HER2/CEP17 ratio: 1.73  
Oestrogen receptor (% of cells): 0  
Progesterone receptor (% of cells): 0  
Response group: Sensitive  
Best response: PR (partial response)  
Progression-free survival (months): 5.68  
T-DXd treatment: 5.4 mg/kg; 4.8 months, 8 cycles; stopped for: progressive disease  
Age; earlier lines of chemotherapy: 67; 1  
Quality control: Pass  
In the authors' analysis: yes  
Fragments reported by the authors (Table S1): 1  
Candidate pieces from our coordinate-only proposal: not computed for this slide  
Sequencing reads on the slide: 51,400,261 (whole shared slide)  

---

#### Patient 11, biopsy 2 · slide B08

Slide-to-specimen link: ✅ determined (this slide holds one specimen)  
Zenodo archive: Patient_11_2.tar.gz  
Biopsy site: Skin  
Biopsy timing: after T-DXd, 0.7 months after the last dose  
Other treatment between T-DXd and this biopsy: none  
HER2 group (paper's grouping): Positive  
HER2 immunohistochemistry: 1+  
HER2 in situ hybridisation: not reported  
HER2 gene copy number: not reported  
Chromosome 17 centromere (CEP17) copy number: not reported  
HER2/CEP17 ratio: not reported  
Oestrogen receptor (% of cells): 0  
Progesterone receptor (% of cells): 0  
Response group: Resistant  
Best response: PR (partial response)  
Progression-free survival (months): 5.68  
T-DXd treatment: 5.4 mg/kg; 4.8 months, 8 cycles; stopped for: progressive disease  
Age; earlier lines of chemotherapy: 67; 1  
Quality control: Pass  
In the authors' analysis: yes  
Fragments reported by the authors (Table S1): 2  
Candidate pieces from our coordinate-only proposal: 2 (same number)  
Sequencing reads on the slide: 144,471,989  

---

#### Patient 12, biopsy 1 · slide B13

Slide-to-specimen link: ⚠️ indeterminate (this slide also holds Patient 12, biopsy 2; the deposit does not say which region belongs to which)  
Zenodo archive: Patient_12_1-Patient_12_2.tar.gz  
Biopsy site: Skin  
Biopsy timing: before T-DXd, 3.47 months before the first dose  
Other treatment between this biopsy and T-DXd: Capecitabine  
HER2 group (paper's grouping): Low  
HER2 immunohistochemistry: 2+  
HER2 in situ hybridisation: Negative  
HER2 gene copy number: 2.95  
Chromosome 17 centromere (CEP17) copy number: 2.7  
HER2/CEP17 ratio: 1.09  
Oestrogen receptor (% of cells): 0  
Progesterone receptor (% of cells): 0  
Response group: Sensitive  
Best response: PR (partial response)  
Progression-free survival (months): 5.11  
T-DXd treatment: 5.4 mg/kg; 7.5 months, 11 cycles; stopped for: progressive disease  
Age; earlier lines of chemotherapy: 53; 2  
Quality control: Fail  
In the authors' analysis: no, insufficient spatial transcriptomic coverage (detectable transcript counts in fewer than half of tissue-area bins before qc filtering)  
Fragments reported by the authors (Table S1): 0  
Candidate pieces from our coordinate-only proposal: not computed for this slide  
Sequencing reads on the slide: 142,448,926 (whole shared slide)  

---

#### Patient 12, biopsy 2 · slide B13

Slide-to-specimen link: ⚠️ indeterminate (this slide also holds Patient 12, biopsy 1; the deposit does not say which region belongs to which)  
Zenodo archive: Patient_12_1-Patient_12_2.tar.gz  
Biopsy site: Skin  
Biopsy timing: after T-DXd, 1.07 months after the last dose  
Other treatment between T-DXd and this biopsy: none  
HER2 group (paper's grouping): Low  
HER2 immunohistochemistry: 2+  
HER2 in situ hybridisation: Negative  
HER2 gene copy number: 5.03  
Chromosome 17 centromere (CEP17) copy number: 2.6  
HER2/CEP17 ratio: 1.93  
Oestrogen receptor (% of cells): 1  
Progesterone receptor (% of cells): 0  
Response group: Resistant  
Best response: PR (partial response)  
Progression-free survival (months): 5.11  
T-DXd treatment: 5.4 mg/kg; 7.5 months, 11 cycles; stopped for: progressive disease  
Age; earlier lines of chemotherapy: 53; 2  
Quality control: Pass  
In the authors' analysis: yes  
Fragments reported by the authors (Table S1): 2  
Candidate pieces from our coordinate-only proposal: not computed for this slide  
Sequencing reads on the slide: 142,448,926 (whole shared slide)  

---

#### Patient 13 · slide B15

Slide-to-specimen link: ⚠️ indeterminate (this slide also holds Patient 11, biopsy 1; the deposit does not say which region belongs to which)  
Zenodo archive: Patient_11_1-Patient_13.tar.gz  
Biopsy site: Liver  
Biopsy timing: before T-DXd, 0.47 months before the first dose  
Other treatment between this biopsy and T-DXd: none  
HER2 group (paper's grouping): Low  
HER2 immunohistochemistry: 2+  
HER2 in situ hybridisation: Negative  
HER2 gene copy number: 4.88  
Chromosome 17 centromere (CEP17) copy number: 3.1  
HER2/CEP17 ratio: 1.57  
Oestrogen receptor (% of cells): 95  
Progesterone receptor (% of cells): 0  
Response group: Resistant from the start  
Best response: PD (progressive disease)  
Progression-free survival (months): 2.07  
T-DXd treatment: 4.4 mg/kg; 11.3 months, 14 cycles; stopped for: progressive disease  
Age; earlier lines of chemotherapy: 47; 4  
Quality control: Pass  
In the authors' analysis: yes  
Fragments reported by the authors (Table S1): 1  
Candidate pieces from our coordinate-only proposal: not computed for this slide  
Sequencing reads on the slide: 51,400,261 (whole shared slide)  

---

</details>

#### Why the authors' intermediate files could be used

For one patient (Patient 6, three biopsies) we rebuilt the raw reads from the deposited alignment files and reran Space Ranger 4.1.0. The deposited count matrices came back: 99.35–99.40% of the non-zero entries across all 37,082 genes were identical (99.37–99.41% on the 18,085 filtered genes), and fold changes between biopsies agreed to 3–4 significant figures. We therefore started the other slides from the deposited matrices instead of repeating that step.

#### What we ran on the 11 identifiable slides (8 patients)

Where the authors' settings are published we used them. Where their software or files are unavailable we wrote our own substitute and say so.

- **Raw reads to counts** (Patient 6 only): `bamtofastq` and Space Ranger, compared with the deposited matrices.
- **Quality filtering** of 8 µm bins, with an 8 versus 16 µm scale check.
- **Cell-type deconvolution** with TACCO against the Wu et al. breast atlas, with 3×3 median smoothing.
- **Tissue pieces**: candidate pieces proposed from bin coordinates alone (ours, because the authors' fragment boundaries are not deposited).
- **Spatial statistics**: *ERBB2* spatial autocorrelation (Moran's I and Geary's C), tumour-to-vessel distance, and 56 µm *ERBB2*–cathepsin co-detection.
- **Pseudobulk expression and PROGENy pathway activity**, with patient-level comparisons and their exact p-value limits.
- **Descriptive clustering and a ligand–receptor scan** (effect sizes only, no p-values).
- **Controls and comparisons**: a check for slide-wide shifts, *AREG* measured against total counts, host-organ marker genes, Table S1 against expression, and the published Tables S2 and S3.

> [!IMPORTANT]
> **What this does not change.** The patient numbers are smaller than in the paper, so our statistics are not comparable with theirs. HER2-low resistance (both primary and acquired) cannot be studied on single-specimen slides. The pharmacokinetic model, CellChat/COMMOT and the fragment-level models were not run.

#### Full report

[What we rebuilt, the analyses, how they compare with the paper's tables, their limits and how to repeat them](spatial_extension/SPATIAL_EXTENSION.md)

</details>

## Our reproduction jobs

The first diagram follows the study. This one shows the jobs in this repository. Its two branches can run independently after software setup.

![Jobs 00–06 compare tables and an external expression cohort. Jobs 07–09 check deposited spatial files. Job 10 demonstrates one method on B01.](figures/fig_workflow.png)

- **00–06 · Tables and external cohort.** We recalculate clinical tests, check model arithmetic and use the published gene statistics and interaction lists to reproduce later calculations.
- **07–09 · Deposited spatial data.** We examine gene counts and spatial coordinates on all 16 slides and check image registration on nine. These checks establish what the deposited files contain.
- **10 · One-slide demonstration.** We test the cell-mapping and distance methods on slide B01. The table comparisons do not depend on it.
- **Spatial extension (separate folder, not in the diagram).** We rebuilt part of the missing sample information and ran several of the authors' methods on the 11 identifiable single-specimen slides. See the collapsible block under "The two missing links" above and the [full report](spatial_extension/SPATIAL_EXTENSION.md).

### What agreed with the paper?

| Paper result | Starting point and finding |
|---|---|
| **1C · HER2 amplification** | From S1 measurements, we obtained p = 0.775624 for the HER2 ratio and 0.606993 for copy number. Both match the printed 0.776 and 0.607 after rounding. |
| **5A · Pathway activity** | Starting with S3 gene statistics, we obtained PI3K 6.17 and EGFR 4.44 in HER2-positive tissue. All 28 scores agree with the approximate positions on the graph. Exact author scores are unavailable. |
| **5D and 6A · Communication** | Combining the ordered lists in S4 and S5 recovered 6 of 8 highlighted HER2-positive names and all 25 HER2-low names. This checks ranking after the authors’ spatial predictions. |
| **S8 · AREG in a separate cohort** | From public expression measurements, we obtained p = 0.329946, matching the printed 0.33. |
| **Raw reads to counts (Patient 6)** | Rebuilding the reads of three biopsies from the deposited alignment files and rerunning Space Ranger 4.1.0 reproduced 99.35–99.40% of the deposited matrix entries across all genes exactly (99.37–99.41% filtered), and the fold changes between biopsies to 3–4 significant figures. |
| **2–4 and 7 · Tissue comparisons** | We could not repeat the authors' patient comparisons. They need the reviewed fragment assignments, region-level staining data and drug model. On the 11 slides whose specimen can be identified we ran descriptive versions with our own candidate pieces; the [report](spatial_extension/SPATIAL_EXTENSION.md) gives the results and their limits. |

[Browse the numbered figure comparisons](FIGURE_COMPARISONS.md) for the published panels, our calculations and a verdict for each comparison.

## How to run the available analyses

**Start with the tables** if you want the numerical comparisons. The launcher installs software, retrieves and verifies inputs and writes results under `results/`. The tables route needs no slide archives.

### What did we do with the 304 GB?

The 16 compressed [Zenodo archives](config/slides.tsv) total about **304 GB**. We downloaded and verified the archives, then read selected outputs of the authors’ Space Ranger processing. In the core `scripts/` workflow we did not realign sequencing reads (see [spatial_extension/SPATIAL_EXTENSION.md](spatial_extension/SPATIAL_EXTENSION.md) for the Patient 6 read-to-count Space Ranger 4.1.0 rerun on `B02`–`B04`). Each calculation used a subset of the downloaded files.

1. **Extract the relevant data.** Step 07 reads each archive and extracts the [eight files per slide](config/members.tsv) used for the count and image checks. These include the 8 µm gene-count matrix, gene and barcode lists, positions, image scales, tissue images and summary metrics. Each barcode identifies a square, called a bin, within the slide.
2. **Check the measurements.** Step 08 checks matrix dimensions and positions, counts bins passing the two published filtering rules and calculates selected whole-slide summaries. Step 09 reads [additional registration files](config/registration.tsv) for nine slides to check where bin centres land on the images. A correct image position still cannot identify the patient who contributed that tissue.
3. **Stop before assigning a treatment response to a region.** The deposits locate bins but omit the complete specimen and fragment assignments. A whole-slide average cannot recover a separate measurement for each tumour fragment. This is why downloading all the archives did not reproduce the comparison of sensitive and resistant tissue in Figure 3B.

**Why run a pilot on one slide?** Slide B01 (`Patient_1_1.tar.gz`) contains material from one pretreatment biopsy. This lets us try the paper’s methods on real counts without guessing which patient contributed each piece. We used a reference atlas to estimate cell types at each location, identified likely vessel edges and measured distances from tumour regions. S1 reports four fragments here, but we lack their reviewed boundaries. Step 10 therefore pools the slide. This is a method demonstration, with no matched author value. Choose `tables` or `spatial` to skip it. The `all` option includes it.

For the routes that download all slides, allow at least 330 GB for data and temporary files, plus space for software and caches. The separate `pilot` route uses one 7.56 GB archive and a public reference atlas.

### Get the code and choose where to work

Use Linux x86-64 with Git, Bash, Python 3.9 or newer, curl, make and internet access. The submission commands use Slurm. A local option is below. Use the editor to fill in your cluster account and shared storage paths. The default paths are inside the clone.

~~~bash
git clone https://github.com/maunei/Spatial_transcriptomics_ADC_treatment_Breast_cancer.git
cd Spatial_transcriptomics_ADC_treatment_Breast_cancer
cp settings.local.yaml.example settings.local.yaml
nano settings.local.yaml
~~~

### Choose one run

**Tables only** · Steps 00–06 cover the clinical register, pathway scores, ranked interactions, external expression study and comparisons with the paper.

~~~bash
bash setup_and_run_all.sh submit tables
~~~

**All checks in this repository (`all`)** · Steps 00–10 include everything above, all 16 slide checks, image registration checks and the single-slide demonstration.

~~~bash
bash setup_and_run_all.sh submit all --download-slides
~~~

The launcher prints the run identifier, job numbers and monitoring commands. Slurm starts each job once its prerequisites succeed. You can close the terminal after submission. **No manual workbook preparation is required.** The 304 GB download needs the explicit flag shown above. The tables route finishes when step 06 succeeds. For `all`, check that steps 06, 08, 09 and 10 all succeeded.

<details><summary>Run on a workstation, try one result or preview the jobs</summary>

After cloning and changing directory as above, choose one command. The local commands run in the foreground. Use a workstation or compute allocation for calculations.

~~~bash
# First result from Table S1. No R or slide archives.
bash setup_and_run_all.sh local clinical

# All table comparisons and the separate expression cohort.
bash setup_and_run_all.sh local tables

# Inspect the Slurm dependency plan without submitting or downloading.
bash setup_and_run_all.sh plan all --download-slides

# Stage and check the slides without the table analyses.
bash setup_and_run_all.sh submit spatial --download-slides

# Demonstrate the distance method on B01 without comparing responses.
bash setup_and_run_all.sh submit pilot --download-slides

# Run all repository checks locally.
bash setup_and_run_all.sh local all --download-slides
~~~

If you already have the slide archives, put them in the input directory and omit `--download-slides`. The workflow still retrieves missing workbooks, weights and cohort data as needed. Use separate result directories for independent runs.

</details>

<details><summary>Map of steps, Slurm jobs, scripts, dependencies and outputs</summary>

Each numbered job uses the same [runner](scripts/step.sh) as the local commands. The [launcher](scripts/workflow.py) sets the dependencies. Step 10 can also run directly after 00 on the pilot route, where it stages B01 itself.

| Step and Slurm file | Prerequisites, calculation and output |
|---|---|
| [00 · base](jobs/00_base.sbatch)<br>(`00_base.sbatch`) | Start here · Install Python and run tests<br>[install.sh](envs/install.sh) → `.software/base/` |
| [01 · clinical](jobs/01_clinical.sbatch)<br>(`01_clinical.sbatch`) | After 00 · Clinical measurements and survival<br>[study.py](scripts/study.py) · [curves.py](scripts/curves.py) → `results/01_clinical/` |
| [02 · network](jobs/02_network.sbatch)<br>(`02_network.sbatch`) | After 00 · Install R and verify pathway weights<br>[network.R](scripts/network.R) → `input/progeny.csv` |
| [03 · pathways](jobs/03_pathways.sbatch)<br>(`03_pathways.sbatch`) | After 02 · Gene audit and pathway regression<br>[study.py](scripts/study.py) → `results/03_pathways/` |
| [04 · ranks](jobs/04_ranks.sbatch)<br>(`04_ranks.sbatch`) | After 02 · Aggregate interaction ranks<br>[study.py](scripts/study.py) · [rank.R](scripts/rank.R) → `results/04_ranks/` |
| [05 · external](jobs/05_external.sbatch)<br>(`05_external.sbatch`) | After 00 · Independent external cohort<br>[external.py](scripts/external.py) → `results/05_external/` |
| [06 · comparison](jobs/06_comparison.sbatch)<br>(`06_comparison.sbatch`) | After 01, 03, 04, 05 · Validate comparisons and draw plots<br>[compare.py](scripts/compare.py) · [plots.py](scripts/plots.py) · [figure5b.py](scripts/figure5b.py) → `results/06_comparison/` |
| [07 · archives](jobs/07_archives.sbatch)<br>(`07_archives.sbatch`) | After 00 · Verify archives and extract selected files<br>[inputs.py](scripts/inputs.py) → `input/slides/` |
| [08 · spatial](jobs/08_spatial.sbatch)<br>(`08_spatial.sbatch`) | After 07 · Count cutoffs and slide summaries<br>[spatial.py](scripts/spatial.py) → `results/08_spatial/` |
| [09 · registration](jobs/09_registration.sbatch)<br>(`09_registration.sbatch`) | After 07 · Coordinate and image checks<br>[registration.py](scripts/registration.py) → `results/09_registration/` |
| [10 · pilot](jobs/10_pilot.sbatch)<br>(`10_pilot.sbatch`) | After 07, or 00 for `pilot` · Estimate cell mixtures and distances on B01<br>[pilot.py](scripts/pilot.py) → `results/10_pilot/` |

</details>

## 1. What did we calculate, and what did the authors already calculate?

**We knew the published results when designing this reproduction.** A reader can check which numbers entered a calculation, which were used only to judge it, and which helped us choose an assumption. The workflow is a retrospective reproduction. It cannot establish what we would have chosen without seeing the paper.

| Starting point | What entered our calculations | What we compared afterwards |
|---|---|---|
| Recorded observations | Table S1 tissue measurements and clinical labels, plus the external GSE163882 expression data | Published p-values in 1C and S8. The tests use measured values. |
| Processed spatial data and independent references | Park’s Space Ranger counts, coordinates and images from Zenodo, the GSE176078 reference cells and public PROGENy weights | Count summaries and the S13 retention claim. The B01 pilot has no matched author reference map. |
| Authors’ model outputs | Coefficients and standard errors in S2, gene statistics in S3, ordered interaction lists in S4–S5 | S2 p-values, the S3 adjusted column, the 5A–B plots and highlighted interaction names. These checks start partway through the authors’ analyses. |
| Choices informed by published figures | The 1B survival curve helped select a censoring scenario. The S8 axis suggested the display transformation. In 1A we explored how a different staining cutoff would affect the colour match. | These exercises explain displays. We cannot infer the original undocumented settings uniquely. The S8 test uses the untransformed observations. |

**How the code uses expected answers.** Some scripts check known sample counts, gene counts and file fingerprints and stop on a mismatch. The comparison code also contains published values and manually read plot coordinates. These checks can reject a run. They do not replace estimates with the expected answers. Step 06 reads the step 03 and 04 outputs after calculation. The paper also tells us which genes and interactions to highlight, which is distinct from independently discovering them.

### Which supplementary results can we recover?

The publisher’s files `mmc2.xlsx` through `mmc7.xlsx` correspond in order to Tables S1–S6. The workflow retrieves S1–S5 when needed. S6 is optional.

**None of the six workbooks can be regenerated in full from earlier public measurements.** Two contain observations or laboratory details. Others already contain the results of models or spatial calculations. We distinguish recalculating a column, using a table to obtain a later result, and checking a statement against a plotted value.

| Supplement and contents | What we could check and what remains unavailable |
|---|---|
| S1 (`mmc2.xlsx`) · Clinical register<br>Treatment histories, responses, amplification and tissue counts | Response totals, paired counts and both Figure 1C tests. A censoring scenario explains Figure 1B.<br>**Limit** · Original event flags and the clinical source records. |
| S2 (`mmc3.xlsx`) · Staining sensitivity<br>Region subsampling summaries and two fitted models | **Four of four** model p-values from the supplied coefficients and standard errors, to three decimals.<br>**Limit** · Region measurements and cluster membership for refitting and resampling. |
| S3 (`mmc4.xlsx`) · Gene statistics<br>Model output for 18,085 genes in each group | **All 36,170 adjusted probabilities** from the raw p-values. We also calculated pathway scores from the t statistics.<br>**Limit** · Tumour counts per fragment, grouping keys and the original model inputs. |
| S4 (`mmc5.xlsx`) · HER2-positive interactions<br>Ranked names within each list | Second-stage comparisons with the highlighted names in Figure 5D.<br>**Limit** · Cell locations, reviewed borders and the original list grouping. |
| S5 (`mmc6.xlsx`) · HER2-low interactions<br>Ranked names within each list | Both published sets of 13 and 12 names in Figure 6A.<br>**Limit** · The same upstream information as S4. |
| S6 (`mmc7.xlsx`) · Staining protocol<br>Antibodies, dilutions and fluorescent labels | No numerical result to regenerate. This is a laboratory reference.<br>**Limit** · It contains no cell locations or measured staining outcomes. |

<details><summary>Which data underlie the boxes, dots and curves?</summary>

A boxplot summarises a set of observations. A published p-value alone cannot recover the values inside the box. The following distinctions determine whether the same distribution can be drawn.

| Display | Source of each observation | Scope of the rerun |
|---|---|---|
| 1B · Survival curves | One time per patient in S1 | Conditional reconstruction because an event and a censored observation can have the same time |
| 1C · Amplification boxes and points | S1 columns V and X, grouped by column Q | The individual measurements, group sizes, medians and test probabilities are available. Point jitter and styling can differ. |
| 2B–C, 2E–F, 3B and 3D · Expression, clustering, vessel distance and overlap | One summary per reviewed fragment | S1 provides counts of fragments. It does not contain the values plotted for each fragment. |
| 3F · Payload distribution | Predictions from the drug model | The executable and complete specification are missing. |
| 4 · Staining | Tumour and vessel measurements in individual regions | S2 summarises sensitivity tests and S6 describes reagents. Neither supplies the plotted region values. |
| 5A–B · Pathways and gene contributions | S3 gene statistics joined to pathway weights | Scores and gene coordinates can be recalculated. Exact author pathway scores are unavailable. |
| 5D and 6A · Interaction ranks | S4 and S5 ordered lists | Compare highlighted names and directions after aggregation. The line plots do not supply every underlying score. |
| 5F · Amphiregulin by fragment | Tumour expression per fragment | The single gene-level test in S3 cannot recover the two distributions. |
| S8 · External amphiregulin comparison | Pretreatment expression in GSE163882 | The observations and rank test can be reconstructed. The display transformation is inferred. |

</details>

## 2. From the clinical register to the first comparisons

- **Target distribution.** A tumour with HER2-positive cells distributed throughout might expose nearby cells to released drug. The authors call this the bystander effect. Their spatial statistics ask whether expression of ERBB2, the gene encoding HER2, clusters locally.
- **Access and release.** A vessel provides a possible route into the tissue. The paper measures distance to estimated vessel boundaries. It also asks whether ERBB2 overlaps spatially with the genes encoding cathepsins B and L, enzymes involved in linker cleavage. Expression and proximity are indirect measurements of these processes.
- **Cell signalling.** Cells might survive exposure through other signalling pathways. The authors compare gene statistics and predicted communication between nearby cells, highlighting amphiregulin (AREG) and the epidermal growth factor receptor (EGFR).

The authors called a pretreatment specimen sensitive if the patient had a complete or partial response or stable disease lasting more than six months. They classified pretreatment specimens from patients with primary refractory disease and specimens obtained after progression on treatment as resistant. These labels describe treatment history and response. They do not imply that every cell in a specimen responds the same way.

The study includes 13 patients, 20 specimens and 18 specimens after quality exclusions. The authors report 46 fragments. The HER2-positive and HER2-low groups contain eight and five patients respectively. A patient can supply both sensitive and resistant specimens. A fragment contains many square measurement units called bins. Millions of bins do not provide millions of independent patient observations.

For Figure 1C, nine sensitive and six resistant tissue measurements had amplification data. These observations include repeat specimens from the same patient. The two-sided Mann–Whitney tests compare ranks. Column X of S1 gives the ratio, column V the copy number and column Q the treatment-response group. Enumerating all 5,005 ways to allocate 15 ranks to groups of nine and six confirmed the exact probabilities returned by the statistical software.

**The medians are ours.** We calculated them from the observations in `input/mmc2.xlsx`. Figure 1C shows median lines without exact numerical labels. They are visually consistent with our values. Only the printed p-values allow a direct numerical comparison. Step 01 records our medians, group sizes and tests in `results/01_clinical/clinical.json`.

| Measurement | Our sensitive median | Our resistant median | Our p | Paper 1C p |
|---|---|---|---|---|
| HER2 to CEP17 ratio | 4.37 | 1.75 | 0.775624 | 0.776 |
| HER2 copy number | 9.4 | 5.575 | 0.606993 | 0.607 |

The first measurement uses a chromosome 17 reference probe (CEP17). The data provide little evidence for a difference in these two measures. They do not establish equivalence. Our counts match the patient response pattern in Figure 1A. Seven of eight HER2-positive patients and four of five HER2-low patients met the response definition. The resistance colours in the published key appear reversed relative to the Methods. The gallery distinguishes that issue from three staining calls that depend on an unspecified cutoff. For stable disease we used the recorded progression-free time to check the six-month criterion.

<details><summary>Why 23.0 months can appear in the figure and why 20.5 remains unexplained</summary>

Table S1 gives progression-free times and reasons for stopping treatment. The original event indicators are unavailable. As a diagnostic assumption we counted a recorded progression as an event and censored the ongoing treatment and the pneumonitis stop. The Kaplan–Meier estimate then first reaches or crosses 50% at **23.0 months** in the positive group and **5.46 months** in the low group. This agrees with the graph’s 23.0 and 5.5 months after rounding.

The positive curve has six downward steps and two visible censor marks, near 11.6 and 30.5 months. The low curve has five downward steps. All reconstructed step times are within 0.05 months of the values visually transcribed from Figure 1B. The plotting comparison uses the same graph that motivated the scenario, so this is an explanation of the figure. It cannot verify event status independently.

Counting the pneumonitis stop as an event instead gives 18.32 months at first crossing and 20.66 months using the midpoint of a plateau at exactly 50%. We enumerated all 128 positive-group event patterns with ongoing treatment censored. Neither convention yielded the **20.5 months** in the text from the supplied times. The patterns are logical possibilities with no assigned probabilities. We made no survival significance test. The table has five patients with pre- and post-treatment specimens before exclusions and three after exclusions. The paper’s text mentions four.

</details>

## 3. From Table S3 to the pathway dots

**We start with the authors’ gene statistics.** We could not reconstruct the tumour expression matrix and patient grouping needed for their gene models. Park and colleagues fitted those models with limma. Their Table S3 (`mmc4.xlsx`) gives a t statistic for each gene. A positive value means higher modelled expression in resistant fragments. We use these statistics to ask whether we can recover the pathway dots in Figure 5A.

| Question | Values taken from S3 | Calculation we performed | Comparison |
|---|---|---|---|
| Does the multiple-testing adjustment agree? | Raw gene p-values in E and group in H | Apply Benjamini–Hochberg separately in each group | Compare our result with F on the same row |
| Can we recover the pathway scores? | Gene in A, t statistic in D and group in H | Join public pathway weights and fit the 14 pathways together, as specified in the authors’ R script | Compare scores with the published dots in 5A after fitting |
| Can we locate the labelled genes? | Gene names, groups and the same t statistics | Pair each gene’s public EGFR weight with its published t statistic | Compare those coordinates with the labels in 5B. This checks the plot and the join. |

The gene adjustments in the first row do not feed the pathway fit. The pathway p-values come from a separate regression. Step 03 uses only gene identifiers, group and t statistic from S3 for that regression. The 500 targets per pathway come from the authors’ script. The plot coordinates never enter the regression.

For each of the two clinical groups, all 18,085 rows passed a sign check between the effect and t statistic. Recomputing Benjamini–Hochberg adjustments from the published probabilities gave a largest absolute difference of 6.44e-15. No individual gene met an adjusted 0.05 threshold. A pathway can still show a signal if many genes change together.

<details><summary>How many adjusted values agree with column F of S3?</summary>

We used the raw p-values in column E and compared each recalculated value with column F in the same row. Compare `mmc4.xlsx` with `results/03_pathways/gene_adjustments.csv` using `s3_row`. The file lists the two adjusted values and their absolute difference. Here are the two rows for amphiregulin (AREG), rounded to six decimals.

| S3 group | Excel row | Authors’ p (E) | Authors’ adjusted p (F) | Our adjusted p |
|---|---|---|---|---|
| Positive | 121 | 0.002069 | 0.312352 | 0.312352 |
| Low | 28147 | 0.561925 | 0.998078 | 0.998078 |

The following error summary is our comparison with column F.

| Group | Values checked | Absolute differences above 0.0000000001 | Largest difference | Gene at that row |
|---|---|---|---|---|
| Low | 18085 | 0 | 6.33e-15 | DNAJB12 |
| Positive | 18085 | 0 | 6.44e-15 | PDGFB |

These tiny differences are consistent with numerical rounding. This checks the adjustment procedure. Verifying the raw p-values would require the data used to fit the authors’ gene models.

</details>

Step 03 uses [PROGENy](https://doi.org/10.1038/s41467-017-02391-6) weights retrieved with [decoupleR](https://bioconductor.org/packages/decoupleR/). Each weight describes how a gene tends to respond to activity in a pathway. A positive score means that the observed differences align with that pathway’s expected response in resistant tissue. This is an inference from gene expression.

**Good agreement with Figure 5A.** All 28 scores reproduce the order and approximate horizontal positions of the published dots. Figure 5A gives a horizontal scale and a dot for each pathway. Table S3 supplies the gene statistics used to calculate those scores. It contains no column of final pathway scores. Below, the first number in each pair is an approximate reading of the published dot and the second is our computed value.

| Pathway | Paper positive ≈ | Our score | Paper low ≈ | Our score |
|---|---|---|---|---|
| PI3K | 6.1 | 6.167 | -2.1 | -2.084 |
| EGFR | 4.4 | 4.439 | 3.9 | 3.884 |
| MAPK | 3.4 | 3.394 | 2.4 | 2.378 |
| TGFb | -1.8 | -1.773 | 7.6 | 7.586 |
| JAK-STAT | -4.9 | -4.888 | 7.4 | 7.364 |
| WNT | 1.8 | 1.851 | 2.1 | 2.089 |

The authors highlight PI3K and EGFR in the positive group. In our calculation both scores are positive and pass the adjusted threshold there. EGFR also has a positive score in the low group. The gene encoding its ligand amphiregulin has t = 3.365 in the positive group and 0.592 in the low group. The low-group WNT, vascular endothelial growth factor and hypoxia scores are positive with adjusted probabilities above 0.05. Comparing separate group scores does not directly test a difference between groups.

<details><summary>How we read the plot and how to interpret the differences</summary>

Step 06 compares the two sets of 14 scores after estimation. We read dot centres on the upper-left 1,140 × 565 pixel crop of the 1,820 × 2,491 pixel image on PDF page 10. The crop preserves the original scale and origin. We count horizontal pixels from zero at the left edge. In the positive panel the −3 and 6 ticks fall at 163.5 and 406.5 pixels. In the low panel the −2 and 8 ticks fall at 697 and 972.5. Linear interpolation gives about 0.037 and 0.036 score units per pixel. We interpret the positive panel’s labels VEF and NKkB as VEGF and NFkB, respectively, by reference to the 14 model names.

The order agrees in both panels. Faint or overlapping dots and tick locations make a one- or two-pixel reading difference plausible. Allow roughly 0.05–0.1 score units for visual comparison. All 28 values pass the 0.1-unit check. This tolerance describes the precision of the graph. It cannot establish exact numerical equality. The [comparison script](scripts/compare.py) includes the readings. The regression uses no plot coordinates.

The adjusted probabilities below are our calculations. The paper does not provide an exact numerical benchmark for each one.

Each group is ordered from smallest to largest adjusted p-value. The approximate paper scores come from reading Figure 5A. The numerical results are available in `results/03_pathways/pathways.csv` and the visual comparisons in `results/06_comparison/figure5a.csv`.

**HER2-positive**

| Pathway | Paper 5A ≈ | Our score | Our adjusted p |
|---|---|---|---|
| PI3K | 6.1 | 6.167 | 9.98e-09 |
| JAK-STAT | -4.9 | -4.888 | 7.2e-06 |
| EGFR | 4.4 | 4.439 | 4.23e-05 |
| MAPK | 3.4 | 3.394 | 0.00242 |
| Trail | 2.0 | 2.019 | 0.122 |
| Androgen | -1.8 | -1.811 | 0.133 |
| TGFb | -1.8 | -1.773 | 0.133 |
| WNT | 1.8 | 1.851 | 0.133 |
| Hypoxia | -1.7 | -1.672 | 0.147 |
| VEGF | -1.5 | -1.468 | 0.199 |
| p53 | -1.2 | -1.158 | 0.314 |
| NFkB | -0.4 | -0.377 | 0.824 |
| TNFa | 0.3 | 0.292 | 0.829 |
| Estrogen | 0.2 | 0.215 | 0.83 |

**HER2-low**

| Pathway | Paper 5A ≈ | Our score | Our adjusted p |
|---|---|---|---|
| TGFb | 7.6 | 7.586 | 4.85e-13 |
| JAK-STAT | 7.4 | 7.364 | 1.3e-12 |
| Estrogen | 4.0 | 4.020 | 0.000273 |
| EGFR | 3.9 | 3.884 | 0.000361 |
| Trail | -3.4 | -3.388 | 0.00198 |
| TNFa | 3.2 | 3.168 | 0.00359 |
| MAPK | 2.4 | 2.378 | 0.0349 |
| PI3K | -2.1 | -2.084 | 0.0521 |
| WNT | 2.1 | 2.089 | 0.0521 |
| p53 | 2.1 | 2.100 | 0.0521 |
| VEGF | 1.9 | 1.917 | 0.0704 |
| Hypoxia | 1.3 | 1.311 | 0.222 |
| NFkB | -0.3 | -0.317 | 0.809 |
| Androgen | 0.1 | 0.087 | 0.931 |

</details>

**Figure 5B also agrees well.** Ten labelled dots can be read individually and all ten are close to the reconstructed positions. DUSP4 is close to a second dot, and the CDKN1B label obscures its expected location. The [figure guide](FIGURE_COMPARISONS.md#fig-5B) compares all 12 names. Step 03 saves `egfr_coordinates.csv`. Step 06 creates `figure5b.csv` and `figure5b.png` in the comparison folder.

<details><summary>Can we get the same scores without the authors’ gene p-values?</summary>

Yes. We ran a [restricted-input check](tests/check_s3_inputs.py) that supplies the fitting routine with gene, group and t statistic, plus the row number for traceability. It uses the same weights and fitting code. It leaves out effect sizes and all gene p-values. Only after fitting does it open the ordinary results for comparison. All 28 pathway rows and 950 EGFR gene coordinates agreed, with zero maximum absolute difference. This checks which inputs the code needs. It cannot validate the authors’ t statistics.

After step 03, with the default paths, run the check from the checkout on a compute node or workstation.

~~~bash
source envs/activate.sh base
"$PYTHON" -B tests/check_s3_inputs.py
~~~

For custom locations first export `SOFTWARE_DIR`, `INPUT_DIR` and `RESULTS_DIR` with the same values as the corresponding settings. The check writes only to a temporary directory.

</details>

<details><summary>How the date error and pathway background are handled</summary>

We read the original Excel cell types and serial values. Twenty of the 28 date cells can be mapped to DEC1 or MARCH3 through MARCH11 using the measured gene panel. March 1 could mean MARC1 or MARCH1. March 2 could mean MARC2 or MARCH2. These eight ambiguous rows retain anonymous cell keys. Neither the candidate names nor the anonymous keys have exact matches in the weight table. We preserve their observed statistics in the regression background.

For each group a joint linear regression predicts gene t statistics from the 14 pathway weight columns and an intercept. We matched 6,651 of 7,000 nonzero weights by literal symbol. Unmatched genes receive zero weights. The score is the coefficient divided by its standard error. We adjust across the 14 tests within each group. During development we verified all 28 scores to within 2 × 10⁻¹² against a separate decoupleR calculation. The distributed workflow fits the model in Python. The network we retrieved was the static PROGENy fallback supplied through OmnipathR. The workflow checks its fingerprint before inference. It uses decoupleR for network retrieval and does not repeat this independent validation. This checks the calculation on the same inputs. The original authors’ network snapshot and raw fragment-level statistics cannot be recovered from this check.

</details>

## 4. Which interaction names can be recovered?

**We start with the authors’ communication predictions.** Park and colleagues used COMMOT to infer candidate communication around tumour borders. Our `scripts/rank.R` combines their lists from `mmc5.xlsx` and `mmc6.xlsx`. The figures tell us which names to check after ranking. We compare the plotted names against `results/04_ranks/Positive_ranks.csv` and `Low_ranks.csv`. Step 06 records the overlap in `comparison.json`. Recovering a name here checks the ranking procedure. It cannot confirm the underlying spatial prediction.

Tables S4 and S5 supply 4,932 ordered entries in 46 lists. We checked list counts by patient, response and subtype against Table S1. We do not know the precise spatial identity of each row.

We first combine lists within a patient and response using [RobustRankAggreg](https://cran.r-project.org/package=RobustRankAggreg). This grouping is an assumption because the original grouping key is missing. A patient with both specimen types can contribute to both arms. We then aggregate patients in each arm. A smaller numerical rank means greater prominence. To qualify, the resistant score must be below 0.05, the sensitive score at least 0.05 and the resistant rank smaller.

- **Figure 5D.** We select 11 names for the positive group. Among the first eight, 6 match the plotted names. PSAP and PSAP–GPR37 have resistant scores of 0.199 and 0.193. Their ranks improve, but their scores miss the threshold. EGF and GAS6–MERTK appear in the rerun’s first eight.
- **Figure 6A.** Both low-group sets match the published legend, including the split into 13 and 12. The three vascular endothelial growth factor pairs and three platelet-derived growth factor pairs move up in the low group, as shown in Figures 6B–C. In the positive group all six lose prominence, as plotted in Figure S7C–D. The caption describes the opposite direction.

<details><summary>What the scores mean</summary>

Robust rank aggregation asks how surprising an item’s ordered positions across lists would be under random ordering. A singleton retains its original order in the first stage. We use the package’s tie ordering there and average tied ranks in the final comparison. An absent name receives the arm size plus one as its rank and 1.5 as a placeholder score. This placeholder is not a probability.

The original grouping key is missing, so there may be other valid ways to group lists. The comparison cannot identify the reason for the two different labels. We preserve the full union of names. We did not reproduce a plotting-only row removal based on an unexplained difference of −304. The ranking does not directly demonstrate signalling between cells.

</details>

## 5. Two other breast cancer datasets, two different jobs

**GSE163882 supplies a separate response comparison in step 05.** The [multicentre study of response to chemotherapy before surgery](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE163882) measured gene expression in pretreatment biopsies. It supplies the observations for Figure S8. These are different patients from the T-DXd study.

We matched all 222 samples by name, then selected HER2-positive samples negative for both oestrogen and progesterone receptors. Our median amphiregulin expression was 0.165 transcripts per million in 18 complete responses and 0.59 in eight specimens with residual disease. The two-sided rank test gives p = 0.329946, which rounds to the printed 0.33.

Figure S8 allows us to check the direction and the printed probability. It gives no exact median values. Our results are in `results/05_external/s8.json` and `external_plot.csv`. The direction agrees with Figure S8. The comparison provides no statistically significant evidence at the 0.05 level. It cannot establish a treatment-specific mechanism for T-DXd. The test uses raw deposited values and a tie correction. For display we use log base two of one plus the expression value, an interpretation of the displayed scale.

**GSE176078 supplies a cell atlas in step 10.** Wu and colleagues’ [single-cell and spatial atlas of human breast cancers](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078) includes single-cell profiles from 26 primary tumours. We use 100,064 annotated cells from that atlas to learn what nine cell types look like in expression data. The slide being analysed, B01, comes from **Park and colleagues’ T-DXd study**. No response labels from the atlas are assigned to the slide.

A small square on the slide may contain material from several cells. [TACCO](https://doi.org/10.1038/s41587-023-01657-3) estimates their proportions by comparing expression in the square with the reference profiles. We installed the released Python package `tacco==0.3.0` and called `tacco.tl.annotate`. The [TACCO source repository](https://github.com/simonwm/tacco) documents the implementation. The workflow uses the released package directly without cloning the source repository.

## 6. What the slide data establish

Steps 07–09 use the 16 slides deposited by Park and colleagues. The bin counts, coverage figures and expression summaries below are our calculations from those deposits. See `results/08_spatial/` and `results/09_registration/registration.csv`.

**Can we recreate Figure 1D? No.** We have experimental counts from Park’s slide B01. The external atlas provides cell profiles for the estimation method described in the paper. We cannot identify the same tissue field or recover the authors’ final cell assignments. Even a visually similar map would tell us little about the accuracy of their panel.

Step 10 uses the estimated B01 fractions only to illustrate how a tissue map leads to the distance calculation in Figure 3A. They have **no effect** on the clinical tests, pathway scores, interaction ranks or external cohort analysis. This one-slide exercise cannot test the resistance comparison in Figure 3B.

Each bin corresponds to an 8 µm square. We check the matrix against the gene list, barcode list, positions and reported summary metrics, then keep raw integer counts. The Methods retain bins with **at least ten** counts. The published plotting notebook uses **more than ten**. Across all deposited matrices, including excluded material, 4,665,743 meet the first definition and 4,569,505 meet the second. Exactly 96,238 bins account for the gap.

Only one of the eleven eligible single-tissue slides retains 90% or more of deposited tissue bins under the strict rule. The authors’ Figure S13 uses sample-specific inputs. Reproducing it requires knowing which bins belonged to each core before applying a threshold. The later position files supply the same coordinates and tissue flags, with no extra core labels.

**Image coverage.** On the four shared slides and six slides with image exceptions, counting the overlap once gives nine slides. We checked 6,320,196 grid positions. Of the retained bins, 13,609 centres fall outside at least one microscope image. All 13,609 of those centres project into the separate CytAssist instrument images with the supplied coordinate transforms. This establishes where their centres fall. It does not establish whether the bins contain tissue or whose tissue they contain.

<details><summary>Optional checks using pooled tissue, including the B01 demonstration</summary>

**Whole-slide expression.** On the eleven eligible single-tissue slides we summed counts across all cell types, divided by the total count in the same bins and multiplied by one million. We repeated this using only centres inside both microscope images. The largest absolute percentage change across the four genes on eleven slides was 0.58% for CTSL on B10. Whole-slide averages can conceal local effects. They cannot substitute for a tumour-specific comparison.

**Cell mixtures and distance.** For B01 the cell annotation method TACCO uses the expression profiles of 100,064 reference cells to estimate nine cell-type proportions in each retained bin. We applied one missing-aware three-by-three median pass. Otsu’s method separates each estimated abundance into two classes. Binary erosion identifies the edge of the high-abundance class. We converted coordinates to micrometres and measured from each tumour-class bin to the nearest endothelial edge, checking a sample by direct distance calculations.

Both rows are our estimates in `results/10_pilot/pilot.json`. There is no published benchmark for these pooled regions.

| B01 input | Bins | Estimated tumour bins | Vessel edge bins | Mean distance in µm |
|---|---|---|---|---|
| All retained | 130,966 | 52,780 | 24,516 | 10.750 |
| Inside both images | 130,948 | 52,777 | 24,509 | 10.746 |

Both calculations use one pooled slide and the same initial cell estimates. Pooling mixes normal and tumour strips when setting thresholds. A nearest edge can even lie on the other side of an empty gap. The small difference between the two means only tests the influence of image coverage here. We do not estimate a patient response effect from these numbers.

</details>

## 7. Staining and the importance of repeated measurements

The direction of measurement matters. In Figure 3 the authors start at each tumour bin and find the nearest vessel. In Figure 4A they start at a stained endothelial cell and find the nearest tumour cell. A single vessel next to a large tumour can be close to a tumour cell even if many cells deep inside that tumour are far from the vessel.

The staining analysis found greater median distances in resistant tissue. The authors report **p = 0.006** for a Mann–Whitney test across 65 regions from ten patients. The HER2-positive subset contains 57 regions from seven patients. Since regions from one patient can resemble each other, the authors also examined how the result changes when they account for repeated observations.

Table S2 gives coefficients and two estimates of uncertainty for a repeated-measures analysis using generalised estimating equations (GEE). Step 06 divides each coefficient by its standard error and evaluates a two-sided normal probability. These four checks reproduce the probability columns of the two model rows. The individual observations needed to estimate the coefficients and repeat the region subsampling are unavailable.

Compare `input/mmc3.xlsx` with `results/06_comparison/staining_wald.csv`. Only the last column is calculated here.

| Stratum | Standard error method | S2 coefficient | S2 standard error | S2 p | Our p |
|---|---|---|---|---|---|
| Total | robust | 3.754 | 2.438 | 0.124 | 0.123612 |
| Total | small sample | 3.754 | 3.387 | 0.268 | 0.267708 |
| HER2 positive | robust | 1.635 | 2.105 | 0.437 | 0.437323 |
| HER2 positive | small sample | 1.635 | 3.342 | 0.625 | 0.624680 |

None of these four probabilities falls below 0.05. Reproducing their arithmetic does not verify the original region-level test or its assumptions.

## 8. What would it take to repeat the spatial comparisons?

The [authors’ code at the inspected commit](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/tree/aa6ec5a5a3299517f0303a2b1b691780457c41c2) starts with annotated files. The deposit supplies earlier Space Ranger outputs. Notebook 2 uses pre-existing cluster labels and manually merges selected pieces. The original splitting program, curvsplit, and the reviewed assignments are unavailable. On B01 a reconstruction based on the Methods joined visibly distinct strips and divided smaller regions into many pieces. We did not accept these boundaries or adjust the method until the number matched Table S1. In the [spatial extension](spatial_extension/SPATIAL_EXTENSION.md) such proposals are kept separate: the candidate pieces are labelled as ours and used only for descriptive results.

A slide identifier and barcode locate a measurement. A core identifier links it to a specimen. A reviewed fragment identifier defines the area within which a tumour mask, vessel edge or neighbourhood is measured. These links serve different purposes. Missing any one can change the question being tested. B13–B16 have two specimens each, including every resistant HER2-low specimen. Assigning a patient from the order of names in an archive or from a similar-looking expression pattern would make the result unreliable. The extension follows this rule: B13–B16 stay marked as indeterminate.

| Paper section | Measurement or claim | Why it cannot be evaluated fully here |
|---|---|---|
| Figures 2B–C | Higher tumour ERBB2 in the positive group and lower expression in its resistant specimens | Tumour-specific pooled expression requires the reviewed fragments and cell masks |
| Figures 2E–F, S3 and S14 | More dispersed ERBB2 in sensitive tissue | Moran’s I and Geary’s C depend on which bins are neighbours inside each tumour region |
| Figures 3B and S4 | Greater distance to vessels in resistant tissue | The B01 diagnostic cannot provide the patient-level comparison |
| Figures 3D and S5 | Less overlap of ERBB2 with cathepsin genes in resistant low-group tissue | The 55 µm grid and overlap components need the original fragment area and specimen key |
| Figures 3F and S15 | Lower predicted tumour-to-neighbouring-tissue payload ratio in resistant low-group tissue | The distribution engine and its complete specification are unavailable. A replacement pharmacokinetic model would be a separate research project. |
| Figure 4 and Table S2 | Staining comparison across 65 regions from ten patients, reported p = 0.006 | Individual cell coordinates and region measurements are missing. A reported regional p-value is insufficient to repeat patient adjustment. |
| Figures 5E–G, 6D–E and S10 | Cell-specific signalling and expression | The interaction lists support a rank comparison only. Cell annotations, helper functions and original region membership are incomplete. |
| Figures 7, S11 and S12 | Vessel distances increased by 12.8%, 17.9% and 33.4% in three pairs. The authors also examined immune composition and late-specimen exclusions. | The response models need the same missing fragment-level endpoints and region definitions |
| Figures S6 and S9 | Independent trial and cell-viability experiments | The separate spatial cohort and raw cell-assay replicates are unavailable |

The missing part most likely to unlock several analyses is a de-identified table keyed by slide and barcode with pre-filter core membership, inclusion in the quality-control denominator, reviewed fragment ID and exclusion status, together with a core-to-specimen key.

## 9. What did we use from the authors’ scripts?

**How the published code informed this work.** We read the Methods alongside the [authors’ notebooks and R scripts](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/tree/aa6ec5a5a3299517f0303a2b1b691780457c41c2). They helped us identify choices that can change a result. For example, notebook 1 shows how the authors treated bins with exactly ten counts. Script 9 specifies 500 target genes per pathway, and the authors’ `10_commat_rra_result.R` script gives the score thresholds used to select interactions. Our programs implement the corresponding calculations with the inputs available here.

**What we ran separately.** We kept the original files intact and tested adapted copies of sections of `9_pseudobulk_cancer_decoupler.R` and `10_commat_rra_result.R` locally. These checks helped us verify how to use the published tables. They did not regenerate those tables from the tissue.

**What we implemented ourselves in the spatial extension.** For the 11 identifiable slides we wrote our own code for several steps the authors describe: count-matrix comparison, cell-type deconvolution, spatial autocorrelation, tumour-to-vessel distance, pseudobulk expression and pathway scoring. None of the authors' code is copied; the licence notice below applies. Where their software or files are unavailable, the [report](spatial_extension/SPATIAL_EXTENSION.md) states what we did instead.

**What runs when you clone this repository.** The launcher uses the programs listed below and their software dependencies. The [authors’ licence notice at the revision examined](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/tree/aa6ec5a5a3299517f0303a2b1b691780457c41c2#license) reserves all rights. We link to the original files. Their code and our patched copies are excluded from this repository. The commands here require no separate checkout of their code.

<details><summary>Compare each author file with our programs and see where the reproduction stops</summary>

The numbers in linked filenames belong to the authors. Our step numbers refer to the Slurm jobs above. The [full paper workflow](AUTHORS_WORKFLOW.md#scripts) also lists the inputs and outputs of each author program.

**Recalculate clinical and external comparisons**

- No complete script for 1A–C or S8
- Our steps 01, 05 · [`study.py`](scripts/study.py), [`curves.py`](scripts/curves.py), [`external.py`](scripts/external.py)
- Our code uses Table S1 and GSE163882. The survival scenario was guided by 1B.

**Filter spatial bins**

- [`1_Quality control and filtering.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/1.Quality%20control%20and%20filtering/1_Quality%20control%20and%20filtering.ipynb)
- Our steps 07–08 · [`inputs.py`](scripts/inputs.py), [`spatial.py`](scripts/spatial.py)
- We start with the deposited matrices and count both threshold rules. Testing the notebook on a substitute object could not validate the original specimen assignments.

**Split tissue and merge selected clusters**

- [`2_Tissue fragment and segmentation.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/2.Tissue%20fragment%20and%20segmentation/2_Tissue%20fragment%20and%20segmentation.ipynb)
- Our step 09 · [`registration.py`](scripts/registration.py)
- Coordinate check only. No equivalent for the original segmentation or reviewed merges.

**Smooth cell fractions on a grid**

- [`3_median_filtering.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/3.Segmentation%20of%20tumor%20cells%20and%20vessel%20area%20in%20spatial%20transcriptomic%20data/3_median_filtering.ipynb)
- Our step 10 · [`pilot.py`](scripts/pilot.py)
- We estimated new fractions for B01 and implemented the median pass.

**Supply filtering helpers**

- [`processing.py`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/3.Segmentation%20of%20tumor%20cells%20and%20vessel%20area%20in%20spatial%20transcriptomic%20data/processing.py)
- Our step 10 · [`pilot.py`](scripts/pilot.py)
- We checked filtering on a test grid and sampled positions.

**Calculate tumour expression, Moran’s I and Geary’s C**

- [`4_Cancer_area_detection_and_Spatial_autocorrelation.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/4.Spatial%20autocorrelation%20of%20HER2%20expression%20in%20cancer%20cell%20areas/4_Cancer_area_detection_and_Spatial_autocorrelation.ipynb)
- Core `scripts/` workflow: no corresponding calculation. In [`spatial_extension/`](spatial_extension/SPATIAL_EXTENSION.md), 8-connected Moran's I and Geary's C are computed on candidate pieces across the 11 identifiable single-specimen slides.
- No verified tumour neighbourhoods from the authors' reviewed fragment masks.

**Measure tumour-to-vessel distance**

- [`5_Calculate the cancer vessel diatance.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/4.Spatial%20autocorrelation%20of%20HER2%20expression%20in%20cancer%20cell%20areas/5_Calculate%20the%20cancer%20vessel%20diatance.ipynb)
- Our step 10 · [`pilot.py`](scripts/pilot.py)
- Implemented on one pooled slide. No between-patient comparison.

**Prepare tissue regions for coarser spatial analyses**

- [`6_Tissue fragment and segmentation.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/5.Detection%20of%20HER2%20and%20cathepsin%20gene%20colocalization%20areas/6_Tissue%20fragment%20and%20segmentation.ipynb)
- No corresponding calculation in this repository.
- Original assignments missing.

**Measure overlap on the coarser grid with STopover**

- [`7_stopover_pseudovisium.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/5.Detection%20of%20HER2%20and%20cathepsin%20gene%20colocalization%20areas/7_stopover_pseudovisium.ipynb)
- Core `scripts/` workflow: no corresponding calculation. In [`spatial_extension/`](spatial_extension/SPATIAL_EXTENSION.md), 56-µm *ERBB2*–cathepsin co-detection/Jaccard/Spearman metrics are computed as a descriptive substitute across the 11 identifiable single-specimen slides.
- No comparable fragment masks (and all resistant HER2-low slides sit on unassigned `B13`–`B15`).

**Construct a 55 µm grid**

- [`Generate_55um_pseudovisium.py`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/6.Mathematical%20modeling%20of%20antibody-drug%20conjugates%20payload%20distribution/Generate_55um_pseudovisium.py)
- No corresponding calculation in this repository.
- Cannot reconstruct the reviewed regions defining the grid.

**Call the drug distribution model**

- [`8_PBPK_55um.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/6.Mathematical%20modeling%20of%20antibody-drug%20conjugates%20payload%20distribution/8_PBPK_55um.ipynb)
- No corresponding calculation in this repository.
- The external model implementation is missing.

**Fit gene models and infer pathway activity**

- [`9_pseudobulk_cancer_decoupler.R`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/7.Differential%20expression%20gene%20analysis%20and%20Pathway%20activity%20inference/9_pseudobulk_cancer_decoupler.R)
- Our steps 02–03, 06 · [`network.R`](scripts/network.R), [`study.py`](scripts/study.py), [`figure5b.py`](scripts/figure5b.py)
- We adapted the downstream R section separately to check the calculation. Released code begins at S3, fits pathways in Python and compares labelled genes. The gene models remain unverified.

**Infer communication from cell locations**

- [`10_commot.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/8.Ligand-receptor%20analysis%20in%20peritumoral%20areas/10_commot.ipynb)
- Core `scripts/` workflow: no corresponding calculation (starts from the resulting lists in S4 and S5). In [`spatial_extension/`](spatial_extension/SPATIAL_EXTENSION.md), a descriptive 8-neighbour ligand–receptor effect-size scan is run across 16 curated pairs on the 11 identifiable single-specimen slides.
- No full COMMOT spatial communication rerun on the authors' 46 reviewed fragments.

**Aggregate interaction ranks**

- [`10_commat_rra_result.R`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/8.Ligand-receptor%20analysis%20in%20peritumoral%20areas/10_commat_rra_result.R)
- Our step 04 · [`study.py`](scripts/study.py), [`rank.R`](scripts/rank.R)
- We adapted the R reader and empty-list handling for a separate check. Our implementation uses explicit patient and response keys and repeats the ranking under alternative assumptions.

**Fit models for repeated measurements**

- [`11_statistical_anslysis.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/9.Statistical%20analysis/11_statistical_anslysis.ipynb)
- Our step 06 · [`compare.py`](scripts/compare.py)
- No equivalent fit without endpoint tables. Only the S2 probability calculation is checked.

</details>

## Practical reference

<details><summary>Expected files after running all repository checks</summary>

The clone contains the code, configuration, job scripts and diagrams. With the default settings the workflow adds `.software/` for installations, `input/` for source files, `logs/` for job records and `results/` for analysis outputs. Jobs 00, 02 and 07 prepare software or inputs. Each of the other eight jobs creates a result folder and a `run.json` record of the run and file fingerprints.

~~~bash
tree -L 1 -a -I .git
tree -L 2 results
~~~

Example of the second listing for `all`. The `_alphabetical.csv`, `_omissions.csv` and `_stability.csv` files record extra checks we made on the ranking procedure. The paper supplies no corresponding results. The tables route creates the first five folders.

~~~text
results/
├── 01_clinical/
│   ├── clinical.json
│   ├── curve_agreement.json
│   ├── survival_scenarios.png
│   └── run.json
├── 03_pathways/
│   ├── gene_audit.json
│   ├── gene_adjustments.csv
│   ├── egfr_coordinates.csv
│   ├── pathways.csv
│   ├── dates.csv
│   └── run.json
├── 04_ranks/
│   ├── lists.csv
│   ├── Positive_ranks.csv
│   ├── Positive_alphabetical.csv
│   ├── Positive_omissions.csv
│   ├── Positive_stability.csv
│   ├── Low_ranks.csv
│   ├── Low_alphabetical.csv
│   ├── Low_omissions.csv
│   ├── Low_stability.csv
│   └── run.json
├── 05_external/
│   ├── external_plot.csv
│   ├── s8.json
│   └── run.json
├── 06_comparison/
│   ├── comparison.json
│   ├── tie_sensitivity.json
│   ├── staining_wald.csv
│   ├── figure5a.csv
│   ├── figure5b.csv
│   ├── figure5b.png
│   ├── measurements.png
│   ├── contributions.png
│   ├── ranks.png
│   ├── pathways.png
│   └── run.json
├── 08_spatial/
│   ├── slides.csv
│   ├── retention.csv
│   ├── image_sensitivity.csv
│   ├── whole_slide.csv
│   └── run.json
├── 09_registration/
│   ├── registration.csv
│   └── run.json
└── 10_pilot/
    ├── pilot.json
    ├── pilot_smoothed.parquet
    └── run.json
~~~

In a test of the tables route, the local and Slurm runs produced 29 identical analysis files, excluding run records.

For example, each row in `figure5a.csv` records the group, pathway, position in the plot, horizontal pixel coordinate, estimated score, computed score and absolute gap. PI3K in the positive group is the first dot at pixel 410.5, roughly 6.1–6.2 on the axis, compared with 6.167 in the rerun. The same folder’s `comparison.json` summarises the ordering and tolerance check alongside the four S2 tests, the clinical and external comparisons and the interaction matches.

</details>

<details><summary>Automatic software installation, downloads and integrity checks</summary>

Step 00 installs a managed Python environment. Steps 02 and 10 add R and the spatial packages when needed. [Installation instructions in the script](envs/install.sh) include the versions and fingerprints of the uv and micromamba installers used when those programs are missing. The jobs need network access and writable shared storage.

Each calculation fetches its missing workbooks from the publisher. Tables S1–S6 correspond to `mmc2.xlsx` through `mmc7.xlsx` in order. The default analysis uses S1–S5. S6 is optional. To cache all six after step 00 with default paths, run `bash run.sh fetch-workbooks`. The [input manifest](config/inputs.tsv) gives the original URLs and SHA-256 fingerprints. If a site blocks downloads, stage unchanged originals under the listed filenames in `input_dir`. Existing workbooks with different fingerprints stop the calculation. Automatic installation uses hard links within each destination directory to avoid overwriting an existing file. On filesystems without hard links, provide uv and micromamba in `bin_dir` and stage the original workbooks in `input_dir`.

The [slide manifest](config/slides.tsv) gives the records, archive names, sizes and checksums. The workflow verifies the required members and retains the downloaded archives. The largest transfer is separate from the clinical, pathway and ranking analyses. The one-slide pilot used about 5.83 GiB peak process memory in a reference run. It requests 16 GiB.

</details>

<details><summary>Settings for a cluster or a workstation</summary>

[Public defaults](settings.yaml) apply to every key you leave out. Supply one key and one literal value per line, with comments on separate lines. Use absolute paths or paths relative to the checkout. This workflow uses a simple text settings format (YAML). The reader accepts plain strings and matching single or double quotes. It does not evaluate shell expressions, expand variables or accept parent-directory traversal.

| Setting | Meaning |
|---|---|
| `input_dir` | Original workbooks, downloads and staged members. Defaults to `input/`. |
| `results_dir` | Numbered analytical outputs. Defaults to `results/`. Use a fresh directory for each independent run. |
| `software_dir` | A writable location for `base/`, `r/` and `spatial/`. Defaults to `.software/`. |
| `logs_dir` | Scheduler output and per-job snapshots. Defaults to `logs/`. |
| `bin_dir` | Optional directory containing uv or micromamba. Missing tools are installed automatically. |
| `slurm_account`, `partition` | Site-specific Slurm options. Leave blank to use scheduler defaults. |
| `notify_email` | Blank disables mail. An address requests start, completion and failure messages. |
| `modules` | Optional space-separated environment modules. If supplied, the job purges existing modules before loading the listed ones. |

Use different locations for inputs, results, software and logs. All must be accessible to the compute nodes. Jobs need Bash and a bootstrap Python interpreter before loading any modules. Keep the checkout, settings and input files unchanged while a chain is running. Use a separate checkout and separate writable locations for simultaneous runs.

</details>

<details><summary>Repeat a step, resume after a failure or check a new checkout</summary>

Save the run identifier printed by the launcher. It is also in the job logs and result files. The Slurm route uses `afterok` dependencies and cancels jobs whose dependencies fail. Read the first failed job’s `run.log` and scheduler output. Fix the cause before submitting the affected steps again. The simplest recovery is to rerun the route. Existing staged members, downloads and installations can be reused. A completed installation has a `.complete` file. For older unmarked environments, the runner checks package versions before reuse. If an installation was interrupted, select a fresh `software_dir` and rerun the route. A standalone step 04 needs R from 02. Step 09 needs the staged slides plus either the original archives or the verified registration files.

A numeric step runs only that job. For example, if 04 failed, use the original identifier and wait for 04 and the other table jobs to finish before submitting 06. Enter the identifier at the prompt.

~~~bash
read -r -p "Original run ID " RUN_ID
bash setup_and_run_all.sh submit 04 --run-id "$RUN_ID"
# After 01, 03, 04 and 05 have finished successfully
bash setup_and_run_all.sh submit 06 --run-id "$RUN_ID"
~~~

Use the same syntax with `local` to work sequentially. A new named route generates a fresh identifier. A mixed run, incomplete result or changed file stops the comparison. Earlier files may remain in a reused directory after a failed job. Check the run identifier and completion state before interpreting any result.

For a software-only check, run the launcher tests without downloading anything, then run 00 to install the base environment and execute both test suites.

~~~bash
python3 -B tests/test_launcher.py
bash setup_and_run_all.sh local 00
~~~

The older `run.sh` interface and `jobs/run.sbatch` remain available for individual calculations. They use environment variables and a flat output directory. By default the legacy batch job writes to `results/standalone/`. Keep their outputs separate from this numbered workflow, which reads the settings file (YAML) and records run identifiers.

</details>

<details><summary>Glossary and sources</summary>

- **HER2** is human epidermal growth factor receptor 2. ERBB2 is its gene. EGFR is epidermal growth factor receptor.
- **AREG** is amphiregulin. The gene symbols for cathepsin B (CTSB) and cathepsin L (CTSL) appear in the whole-slide check.
- **PI3K** denotes phosphoinositide 3-kinase. The pathway labels include mitogen-activated protein kinase (MAPK), Janus kinase (JAK), signal transducer and activator of transcription (STAT), the Wingless-related signalling family (WNT) and vascular endothelial growth factor (VEGF). PROGENy is the pathway weight collection.
- **PSAP** denotes prosaposin. GPR37 is G protein-coupled receptor 37. Other labels include epidermal growth factor (EGF), growth arrest specific 6 (GAS6) and the Mer receptor tyrosine kinase (MERTK).
- **PDGFB** is the gene encoding the B chain of platelet-derived growth factor. **COMMOT** is the authors’ tool for inferring cell communication from spatial data.
- The annotation tool (TACCO) estimates the contributions of reference cell types to observed expression. A spatial bin can contain material from several cells.
- **CEP17** is a chromosome 17 reference probe. The HER2/CEP17 ratio compares the numbers of signals from the two probes.
- **Censoring** means that follow-up stops without an observed event. A Kaplan–Meier curve estimates the proportion still event-free over time.
- **GEE** stands for generalised estimating equations, a way to account for correlated observations. **β** is a fitted coefficient and **SE** its standard error. A Wald test compares the coefficient with zero relative to this uncertainty.
- **Adjusted p** accounts for testing many hypotheses together. We use the Benjamini–Hochberg procedure to control the false discovery rate. A **t statistic** expresses an estimate relative to its uncertainty.
- **TGFb** denotes transforming growth factor beta, **TNFa** tumour necrosis factor alpha and **NFkB** nuclear factor kappa B. TRAIL is the tumour necrosis factor-related apoptosis-inducing ligand.
- **GEO** is the Gene Expression Omnibus. A GSE identifier refers to a series of deposited samples. **TPM** means transcripts per million.
- A **core** is a tissue sample on a slide. A **fragment** is a separately analysed piece. A barcode identifies a spatial bin on a slide. **ROI** means region of interest.
- **Slurm** schedules computational jobs. A **YAML** settings file stores options such as folder locations. **CSV** and **TSV** are text tables with comma and tab separators, respectively.
- Storage is quoted in decimal gigabytes (GB) and memory in binary gibibytes (GiB). A file fingerprint uses the Secure Hash Algorithm (SHA) with 256 bits. Each local job has an identifier (ID).
- **T-DXd** is trastuzumab deruxtecan.
- Primary sources are [Park et al. and the supplement](https://doi.org/10.1016/j.xcrm.2026.103177), the [upstream code](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/tree/aa6ec5a5a3299517f0303a2b1b691780457c41c2), the [spatial archives](https://zenodo.org/communities/tdxd-visiumhd/records), [reference cells](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078) and [external expression cohort](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE163882). Cite the study and data sources when using this workflow. We link to the upstream scripts. The [figure gallery](FIGURE_COMPARISONS.md) includes credited extracts of published panels and gives their sources and permissions.

</details>
