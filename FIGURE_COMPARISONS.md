# Which results from the T-DXd study can we reproduce?

The analysis is performed under active human direction. Claude Science developed the initial plan. Codex led the reproduction and wrote and ran the analysis code. Agy provided independent review, and later a leading role was given to Agy. Project owner’s model labels are **Claude Sonnet 5.5 (high)** for Claude Science, **Codex GPT-6.3-Astra High** for Codex and **Antigravity/Gemini Neon (High)** for Agy.

Park and colleagues studied resistance to trastuzumab deruxtecan (T-DXd) in breast cancer. Among these 18 comparisons, Figure 1A shows why the distinction between data and display matters. The timing recorded in Table S1 supports the Methods, yet the printed resistance colours appear reversed. Three other tiles depend on the staining cutoff.

**[What could not be reproduced](#missing)** · [Downloadable HTML edition](FIGURE_COMPARISONS.html) · [Analysis workflow](README.md) · [Spatial extension (11 identifiable slides)](spatial_extension/SPATIAL_EXTENSION.md)

Start with the verdict above each pair. Figures 1D, 3A and S1C have no matched tissue fields. Their images are optional method illustrations. Then compare the paper on the left with the rerun on the right. We use the printed colour meanings wherever we can identify the same categories. When the specimens or labels cannot be matched, the panel explains why. HER2 means human epidermal growth factor receptor 2.

On GitHub, select an image for a larger view. For offline use, download the HTML file and open it in a browser. All images are embedded in that edition.

**Main figures**  [1A](#fig-1A) · [1B](#fig-1B) · [1C](#fig-1C) · [1D](#fig-1D) · [3A](#fig-3A) · [5A](#fig-5A) · [5B](#fig-5B) · [5D](#fig-5D) · [6A](#fig-6A) · [6B](#fig-6B) · [6C](#fig-6C)

**Supplementary figures**  [S1C](#fig-S1C) · [S7A](#fig-S7A) · [S7B](#fig-S7B) · [S7C](#fig-S7C) · [S7D](#fig-S7D) · [S8](#fig-S8) · [S13](#fig-S13)

File paths assume the default workflow directories. Run tables for steps 01–06 or all for the spatial checks as well. The published graphs are in the article and the supplement (mmc1.pdf). The spreadsheets are inputs. The results folder contains our calculations. Gallery images may add labels or show exploratory checks that the workflow does not export. We can check how their recorded values relate to a plot even when we cannot regenerate the original table. A match to a graph alone establishes only graphical agreement. The clinical tests in 1C and the independent cohort test in S8 agree numerically after rounding.

<details><summary>How to read the interaction ranks</summary>

Read ranks from the top. Smaller numbers mean greater prominence. Grey lines show the background. A name absent from one group receives a rank one beyond that group’s list. Horizontal spacing and background lines can differ. Tables S4 and S5 supply ranked lists. We assumed separate groups for each patient and response. To select an interaction, its rank must improve and its aggregation score must fall below 0.05 in resistant tissue alone.

</details>

## Main figures

<a id="fig-1A"></a>

### Figure 1A · Which clinical tiles differ?

**Mixed agreement · resistance key conflicts** · Article · PDF page 3

**Source data** · Table S1 is consistent with the Methods. Primary resistance refers to pretreatment tissue from non-responders. Acquired resistance refers to tissue taken after progression in prior responders. Columns for timing and sensitivity in S1 (L and Q) identify 2 resistant pretreatment specimens and 7 resistant post-progression specimens. The table gives percentages for oestrogen receptor (ER) and progesterone receptor (PR) staining by immunohistochemistry (IHC). Converting those percentages to positive or negative requires a cutoff.

**Where to look** · Find patient 6 at the far left and follow the PR IHC row to the first specimen. Table S1 reports 2%. The paper shows a white negative tile. Our ≥1% rule gives a purple positive tile. The two other outlined differences are in the ER IHC row. Both legends assign yellow to primary resistance and brown to acquired resistance. We added P and A to those tiles in the rerun.

**Compare files** · S1, `input/mmc2.xlsx`, columns K–L and Q–T. Our response summary is in `results/01_clinical/clinical.json`. For individual cells compare S1 with the table below. The workflow does not export tile calls.

<table><thead><tr><th>Park et al.</th><th>Our calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_1A_paper.png"><img src="figure_comparisons/Figure_1A_paper.png" alt="Figure 1A · Park et al. · Which clinical tiles differ?" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_1A_rerun.png"><img src="figure_comparisons/Figure_1A_rerun.png" alt="Figure 1A · Our calculation · Which clinical tiles differ?" width="100%"></a></td></tr></tbody></table>

| Where in Figure 1A | Table S1 | Printed key and tiles | Rerun using that key |
|---|---|---|---|
| Sensitivity · patients 5 and 13 | 2 resistant before treatment | Brown · acquired | Yellow P · primary |
| Sensitivity · post-progression specimens from patients 1, 6, 8, 11 and 12 | 7 resistant after progression | Yellow · primary | Brown A · acquired |
| Patient 6, specimen 1 · PR IHC | 2% staining | White · negative | Purple · positive |
| Patient 7 · ER IHC | 1% staining | White · negative | Pink · positive |
| Patient 12, specimen 2 · ER IHC | 1% staining | White · negative | Pink · positive |

**Why patient 11 has two colours** · Patient 11 illustrates a different situation. The red HER2 group tile and yellow HER2 IHC tiles agree with S1 on both sides. Column K gives the patient’s positive clinical group. Column T gives the individual specimens’ 2+ and 1+ staining scores. They answer different questions.

**Interpretation** · The 9 resistant tiles are the opposite colour to what the legend and Methods predict. The disagreement is in the display, with no evidence of a timing error in S1. Swapping the two legend labels would reconcile that row with S1. The three staining differences have another possible explanation. A 10% cutoff would make all three tiles white while leaving the other observed ER and PR calls unchanged. The published threshold is unclear, so the white tiles alone do not establish an error.

<details><summary>How the clinical matrix was checked</summary>

We kept the paper’s patient order and Table S1 specimen order within patients. The sensitivity row was derived from timing and response, with all resistant pretreatment specimens from non-responders and the post-progression specimens from prior responders. S1 gives sensitive or resistant, without an explicit primary or acquired subtype.

For the display we classified ER and PR immunohistochemistry (IHC) from columns R and S with a provisional 1% cutoff, treated HER2 IHC 3+ as positive and retained missing values in grey. We checked the centres of the printed tiles. The three percentages are from S1. The paper describes receptor levels at baseline. That description does not specify the plotting threshold for every specimen, including patient 12’s post-progression biopsy. This exercise checks display consistency and does not establish the original scoring protocol.

</details>

<a id="fig-1B"></a>

### Figure 1B · Time without progression

**Good curve match under an assumption** · Article · PDF page 3

**Source data** · Table S1 provides follow-up times and stopping reasons. It omits the original event flags. We treated recorded progression as an event, ongoing treatment and the pneumonitis stop as censored.

**Where to look** · Trace the red HER2-positive curve and the yellow HER2-low curve to the 50% line. Our medians are 23.0 and 5.46 months. The panel reads 23.0 and 5.5 months. All 11 drops agree within 0.05 months of the plotted times.

**Compare files** · S1, `input/mmc2.xlsx` → `results/01_clinical/curve_agreement.json` and `results/01_clinical/survival_scenarios.png`. The graph is the reference for event times.

<table><thead><tr><th>Park et al.</th><th>Our calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_1B_paper.png"><img src="figure_comparisons/Figure_1B_paper.png" alt="Figure 1B · Park et al. · Time without progression" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_1B_rerun.png"><img src="figure_comparisons/Figure_1B_rerun.png" alt="Figure 1B · Our calculation · Time without progression" width="100%"></a></td></tr></tbody></table>

**Interpretation** · The article text gives 20.5 months for the positive group. The plot helped us choose this censoring scenario, so matching the curve cannot prove which event flags the authors used or explain the text.

<a id="fig-1C"></a>

### Figure 1C · HER2 amplification by response

**Good numerical agreement** · Article · PDF page 3

**Source data** · From Table S1, columns X and V, grouped by response in Q, we recover 9 sensitive and 6 resistant observations. Exact rank tests give p = 0.775624 for the HER2 to chromosome 17 reference probe (CEP17) ratio and p = 0.606993 for copy number. Our sensitive and resistant medians are 4.37 and 1.75 for the ratio, and 9.4 and 5.575 for copy number. The box centres look consistent with these values. The paper gives no exact median labels.

**Where to look** · Compare the p-values printed above the boxes, 0.776 and 0.607. Both match after rounding. The highest sensitive observation in each plot is red (HER2-positive), with ratio 22.5 and copy number 45. Yellow marks HER2-low tissue.

**Compare files** · S1, `input/mmc2.xlsx`, Q, V and X → `results/01_clinical/clinical.json`. Compare the exact tests with the p-values printed in 1C. Our medians have only a graphical reference.

<table><thead><tr><th>Park et al.</th><th>Our calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_1C_paper.png"><img src="figure_comparisons/Figure_1C_paper.png" alt="Figure 1C · Park et al. · HER2 amplification by response" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_1C_rerun.png"><img src="figure_comparisons/Figure_1C_rerun.png" alt="Figure 1C · Our calculation · HER2 amplification by response" width="100%"></a></td></tr></tbody></table>

**Interpretation** · No numerical conflict was found in the two tests. Horizontal offsets separate overlapping points. The heights represent the measurements.

<a id="fig-1D"></a>

### Figure 1D · How cell fractions become tissue maps

**Cannot reproduce the same field** · Article · PDF page 3

**Source data** · The counts are experimental data from Park’s Visium HD slide B01. Following the paper’s approach, we used the Wu breast cancer atlas (GSE176078) as a reference for cell types. TACCO estimates the mixture of cell types at each location. We smoothed those estimates with a three-by-three median filter.

**Where to look** · The optional images illustrate the idea of a cell fraction map. Yellow means a higher estimated fraction. The fields have no verified correspondence, so comparing shapes or brightness would be misleading.

**Compare files** · Park’s `Patient_1_1.tar.gz` → `input/slides/B01/`. With `input/GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz` we obtain `results/10_pilot/pilot_smoothed.parquet`. No author file gives the matching map.

<details><summary>Optional images · Different fields, method demonstration only</summary>

<table><thead><tr><th>Park et al.</th><th>B01 demonstration</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_1D_paper.png"><img src="figure_comparisons/Figure_1D_paper.png" alt="Figure 1D · Park et al. · How cell fractions become tissue maps" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_1D_rerun.png"><img src="figure_comparisons/Figure_1D_rerun.png" alt="Figure 1D · B01 demonstration · How cell fractions become tissue maps" width="100%"></a></td></tr></tbody></table>

</details>

**Interpretation** · We cannot even approximate this particular field reliably. The authors’ fragment identities and final fractions are missing. Within the core `scripts/` workflow, our B01 estimates feed only the distance demonstration in 3A (they have no effect on the clinical, pathway, interaction or external cohort results); the separate [spatial extension](spatial_extension/SPATIAL_EXTENSION.md) runs TACCO deconvolution and 3×3 median smoothing across all 11 identifiable single-specimen slides.

<a id="fig-3A"></a>

### Figure 3A · From tumour bins to a vessel edge

**Method demonstration only** · Article · PDF page 7

**Source data** · None of the supplements gives bin-level distances. The B01 calculation used 52,780 tumour bins and 24,516 vessel-edge bins. The mean nearest-edge distance was 10.750 micrometres.

**Where to look** · In both sets of masks blue marks interiors, orange marks boundaries and green marks other bins. The distance scale runs from blue near zero to red at 200 micrometres. The paper shows two selected regions. We show the retained B01 slide without the histology background.

**Compare files** · Our `results/10_pilot/pilot_smoothed.parquet` and `results/10_pilot/pilot.json` describe the B01 exercise. There is no matching region or distance table in the supplements.

<details><summary>Optional images · Different fields, method demonstration only</summary>

<table><thead><tr><th>Park et al.</th><th>B01 demonstration</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_3A_paper.png"><img src="figure_comparisons/Figure_3A_paper.png" alt="Figure 3A · Park et al. · From tumour bins to a vessel edge" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_3A_rerun.png"><img src="figure_comparisons/Figure_3A_rerun.png" alt="Figure 3A · B01 demonstration · From tumour bins to a vessel edge" width="100%"></a></td></tr></tbody></table>

</details>

**Interpretation** · Pooled thresholds and edges across separate strips change the distances. The dark blue areas on the right cannot confirm or contradict the patient comparison in 3B.

<a id="fig-5A"></a>

### Figure 5A · Pathway activity in resistant tissue

**Good visual agreement** · Article · PDF page 10

**Source data** · We took the authors’ gene t statistics from S3, combined them with public PROGENy weights and fitted the pathway model. The gene p-values and their adjustments are separate checks. Omitting them and the effect sizes left every fitted pathway result unchanged.

**Where to look** · Compare the two upper red dots on the positive side. The graph reads approximately 6.1 for PI3K and 4.4 for EGFR. We obtain 6.17 and 4.44. On the low side PI3K turns negative (`-2.08`, `padj = 0.052`), while EGFR remains strongly positive and statistically significant (`3.88`, `padj = 0.00036`)—contrasting with the article text’s statement that pronounced PI3K and EGFR activation was not observed in HER2-low. Dot area represents adjusted significance. Blue denotes negative scores and red denotes positive scores. Colour intensity is scaled separately in each group. Compare the x coordinates across groups.

**Compare files** · S3, `input/mmc4.xlsx`, A, D and H plus `input/progeny.csv` → `results/03_pathways/pathways.csv`. Compare our scores with our readings of 5A in `results/06_comparison/figure5a.csv`. The paper gives no exact score table.

<table><thead><tr><th>Park et al.</th><th>Our calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_5A_paper.png"><img src="figure_comparisons/Figure_5A_paper.png" alt="Figure 5A · Park et al. · Pathway activity in resistant tissue" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_5A_rerun.png"><img src="figure_comparisons/Figure_5A_rerun.png" alt="Figure 5A · Our calculation · Pathway activity in resistant tissue" width="100%"></a></td></tr></tbody></table>

**Interpretation** · Good agreement given the authors’ gene statistics. All 28 horizontal positions agree within 0.1 score units of readings from the graph and both orders agree. We interpret the printed labels VEF and NKkB as VEGF and NFkB. In `Table S3` itself, **0 of 18,085 genes** pass `adj.P.Val < 0.05` in either HER2 group (minimum `0.19` in HER2-positive and `0.30` in HER2-low), even though the article text refers to *"genes exhibiting significant differential expression within the EGFR pathway"*. Graphical agreement cannot verify exact scores, dot areas or the unpublished upstream gene model.

<a id="fig-5B"></a>

### Figure 5B · Which genes contribute to the EGFR signal?

**Good visual agreement** · Article · PDF page 10

**Source data** · We matched 475 genes in the positive group of S3 to weights for the epidermal growth factor receptor (EGFR) pathway. Amphiregulin (AREG) has weight 3.89 and t statistic 3.365. The authors’ exact weight file is unavailable.

**Where to look** · All 12 printed names appear on the right. Follow GEM above AREG near the top, DUSP6 far to the right just below zero and CCND1 near the bottom. The x coordinate is a public PROGENy weight. The y coordinate is the authors’ S3 t statistic. Matching signs are red and opposite signs blue.

**Compare files** · S3, `input/mmc4.xlsx` and `input/progeny.csv` → `results/03_pathways/egfr_coordinates.csv` (Positive). See `results/06_comparison/figure5b.csv`, `figure5b.png` and `comparison.json` for the checks and labelled redraw.

<table><thead><tr><th>Park et al.</th><th>Our calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_5B_paper.png"><img src="figure_comparisons/Figure_5B_paper.png" alt="Figure 5B · Park et al. · Which genes contribute to the EGFR signal?" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_5B_rerun.png"><img src="figure_comparisons/Figure_5B_rerun.png" alt="Figure 5B · Our calculation · Which genes contribute to the EGFR signal?" width="100%"></a></td></tr></tbody></table>

We read the original pixels against the axis ticks. Our visual tolerance was 0.10 units on each axis. For the ten readable dots the largest absolute difference was under 0.02 units before rounding. Extra decimals help locate nearby points. They do not indicate the accuracy of the original graph. The ranges describe the adjacent dots and the label box. The Excel row numbers include the header.

| Gene | S3 row | Paper x ≈ | Weight x | Paper y ≈ | S3 t (y) | Verdict |
|---|---|---|---|---|---|---|
| ATP8A1 | 129 | -1.06 | -1.063 | 3.33 | 3.341 | Agrees |
| EXOC1 | 310 | -1.63 | -1.619 | 2.89 | 2.895 | Agrees |
| AREG | 121 | 3.89 | 3.888 | 3.35 | 3.365 | Agrees |
| GEM | 32 | 4.89 | 4.905 | 3.93 | 3.933 | Agrees |
| LYAR | 168 | 5.09 | 5.085 | 3.19 | 3.186 | Agrees |
| DUSP5 | 319 | 7.95 | 7.943 | 2.87 | 2.870 | Agrees |
| FOSL1 | 3808 | 7.65 | 7.648 | 1.40 | 1.404 | Agrees |
| MMP1 | 17223 | 7.65 | 7.649 | 0.06 | 0.057 | Agrees |
| DUSP6 | 13834 | 12.64 | 12.629 | -0.31 | -0.307 | Agrees |
| DUSP4 | 12318 | 6.62 to 6.98 | 6.967 | -0.43 to -0.36 | -0.428 | Pair only |
| CCND1 | 256 | 4.79 | 4.800 | -2.97 | -2.971 | Agrees |
| CDKN1B | 36 | -4.98 to -2.02 | -3.268 | -4.15 to -3.67 | -3.856 | Obscured |

**Interpretation** · Good visual agreement for all ten individually readable dots. DUSP4 is consistent with a close pair and CDKN1B falls inside the area covered by its label. Neither can be verified precisely. The code calculates positions for all 475 genes before using the published labels to select the 12 shown here. This checks the join and the display, leaving the original gene models unverified.

<a id="fig-5D"></a>

### Figure 5D · Which interactions rise in the rankings?

**Partial agreement · 6 of 8 names** · Article · PDF page 10

**Source data** · Using Table S4 and grouping by patient and response, we recover 6 of the 8 names highlighted in HER2-positive disease. PSAP and PSAP-GPR37 improve in rank but their resistant scores of 0.199 and 0.193 exceed the 0.05 cutoff.

**Where to look** · On the positive side the solid coloured lines are shared. Dashed lines show PSAP and PSAP-GPR37, which appear only in the paper’s eight. The dotted lines show EGF and GAS6-MERTK, which enter our first eight. The HER2-low half tracks the same three named examples on both sides.

**Compare files** · S4, `input/mmc5.xlsx` → `results/04_ranks/Positive_ranks.csv`. For the low group use S5, `input/mmc6.xlsx` and `results/04_ranks/Low_ranks.csv`. See `results/06_comparison/comparison.json` for the name comparison. The paper shows a graph without a final rank table.

<table><thead><tr><th>Park et al.</th><th>Our calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_5D_paper.png"><img src="figure_comparisons/Figure_5D_paper.png" alt="Figure 5D · Park et al. · Which interactions rise in the rankings?" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_5D_rerun.png"><img src="figure_comparisons/Figure_5D_rerun.png" alt="Figure 5D · Our calculation · Which interactions rise in the rankings?" width="100%"></a></td></tr></tbody></table>

**Interpretation** · The printed resistant endpoints for PSAP and PSAP-GPR37 overlap near rank 60 by eye. We get 79 and 77. The difference reaches the rank calculation and selection. The original sample grouping is unknown and tie handling can change the selection. The plot alone cannot identify the cause.

<a id="fig-6A"></a>

### Figure 6A · Two groups of HER2-low interactions

**Good agreement · all 25 names** · Article · PDF page 12

**Source data** · Aggregating the Table S5 lists recovers all 25 HER2-low names in the printed legends. Both sets match separately, including the split into 13 and 12.

**Where to look** · Compare the legend entries in each half. The rerun follows the paper’s legend order and uses the same colour families. The lines are easier to distinguish by the names and rank numbers beside them. Ranks above 275 are outside the displayed range in 6A–C.

**Compare files** · S5, `input/mmc6.xlsx` → `results/04_ranks/Low_ranks.csv`. See `results/06_comparison/comparison.json` for the name comparison. The paper shows a graph without a final rank table.

<table><thead><tr><th>Park et al.</th><th>Our calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_6A_paper.png"><img src="figure_comparisons/Figure_6A_paper.png" alt="Figure 6A · Park et al. · Two groups of HER2-low interactions" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_6A_rerun.png"><img src="figure_comparisons/Figure_6A_rerun.png" alt="Figure 6A · Our calculation · Two groups of HER2-low interactions" width="100%"></a></td></tr></tbody></table>

**Interpretation** · The names agree. Exact agreement of every line endpoint is unverified.

<a id="fig-6B"></a>

### Figure 6B · PDGF interactions in HER2-low tissue

**All three directions agree** · Article · PDF page 12

**Source data** · Table S5 contains ordered lists. Aggregating them for HER2-low disease gives smaller resistant rank numbers for all three platelet-derived growth factor pairs. The final ranks are our calculations.

**Where to look** · Follow the three coloured lines from sensitive to resistant. They slope up in both images. PDGFA-PDGFRB moves from 32.5 to 26. Smaller rank numbers appear higher on the axis.

**Compare files** · S5, `input/mmc6.xlsx` → `results/04_ranks/Low_ranks.csv`. The paper shows a graph without a final rank table.

<table><thead><tr><th>Park et al.</th><th>Our calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_6B_paper.png"><img src="figure_comparisons/Figure_6B_paper.png" alt="Figure 6B · Park et al. · PDGF interactions in HER2-low tissue" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_6B_rerun.png"><img src="figure_comparisons/Figure_6B_rerun.png" alt="Figure 6B · Our calculation · PDGF interactions in HER2-low tissue" width="100%"></a></td></tr></tbody></table>

| Interaction | Our sensitive rank | Our resistant rank | Rerun direction |
|---|---|---|---|
| PDGFA-PDGFRB | 32.5 | 26 | More prominent |
| PDGFB-PDGFRA | 99 | 25 | More prominent |
| PDGFC-PDGFRA | 147 | 45 | More prominent |

**Interpretation** · The plot and the calculated direction agree. Compare S7D, where the same three pairs move in the opposite direction. No exact author rank table was available.

<a id="fig-6C"></a>

### Figure 6C · VEGF interactions in HER2-low tissue

**All three directions agree** · Article · PDF page 12

**Source data** · Table S5 contains ordered lists. Aggregating them for HER2-low disease gives smaller resistant rank numbers for all three vascular endothelial growth factor pairs. The final ranks are our calculations.

**Where to look** · Follow the three coloured lines from sensitive to resistant. They slope up in both images. VEGFA-FLT1 moves from 40 to 33. Smaller rank numbers appear higher on the axis.

**Compare files** · S5, `input/mmc6.xlsx` → `results/04_ranks/Low_ranks.csv`. The paper shows a graph without a final rank table.

<table><thead><tr><th>Park et al.</th><th>Our calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_6C_paper.png"><img src="figure_comparisons/Figure_6C_paper.png" alt="Figure 6C · Park et al. · VEGF interactions in HER2-low tissue" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_6C_rerun.png"><img src="figure_comparisons/Figure_6C_rerun.png" alt="Figure 6C · Our calculation · VEGF interactions in HER2-low tissue" width="100%"></a></td></tr></tbody></table>

| Interaction | Our sensitive rank | Our resistant rank | Rerun direction |
|---|---|---|---|
| VEGFA-FLT1 | 40 | 33 | More prominent |
| VEGFA-KDR | 38.5 | 31 | More prominent |
| VEGFB-FLT1 | 49 | 34 | More prominent |

**Interpretation** · The plot and the calculated direction agree. Compare S7C, where the same three pairs move in the opposite direction. No exact author rank table was available.

## Supplementary figures

<a id="fig-S1C"></a>

### Figure S1C · Where does a tissue fragment end?

**Boundary reconstruction failed** · Supplement · PDF page 2

**Source data** · Table S1 lists 4 final fragments for B01. Our automated attempt generated 18 candidates before any manual review. The original splits and subsequent merges are missing.

**Where to look** · Look at the large green region spanning distinct strips on the right, and the many small pieces at the upper right. The paper shows successive stages of segmentation. Colours identify regions within each image. Matching a colour across images would imply a shared region label that we do not have.

**Compare files** · S1, `input/mmc2.xlsx` and `input/slides/B01/`. The rejected exploratory split is shown for context only. The released workflow produces no segmentation file.

<details><summary>Optional images · Rejected segmentation attempt</summary>

<table><thead><tr><th>Park et al.</th><th>Rejected attempt</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S1C_paper.png"><img src="figure_comparisons/Figure_S1C_paper.png" alt="Figure S1C · Park et al. · Where does a tissue fragment end?" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S1C_rerun.png"><img src="figure_comparisons/Figure_S1C_rerun.png" alt="Figure S1C · Rejected attempt · Where does a tissue fragment end?" width="100%"></a></td></tr></tbody></table>

</details>

**Interpretation** · We rejected these boundaries. The candidate count and the final count refer to different stages, and the specimen shown in S1C is unconfirmed. This failed reconstruction cannot establish an error in the published segmentation.

<a id="fig-S7A"></a>

### Figure S7A · The same EGFR weights in HER2-low tissue

**Good visual agreement** · Supplement · PDF page 9

**Source data** · Using the HER2-low rows of S3 with the same EGFR weights gives AREG a t statistic of 0.592, compared with 3.365 in 5B.

**Where to look** · The gold ring on the right identifies AREG near zero. The printed panel does not label it. Compare the far-right DUSP6 dot above zero (rerun t = 1.54) with its position below zero in 5B. STX19 is near the lower edge (t = -4.21).

**Compare files** · S3, `input/mmc4.xlsx` and `input/progeny.csv` → `results/03_pathways/egfr_coordinates.csv` (Low). Compare against the graph in `mmc1.pdf`. There is no original coordinate table.

<table><thead><tr><th>Park et al.</th><th>Our calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S7A_paper.png"><img src="figure_comparisons/Figure_S7A_paper.png" alt="Figure S7A · Park et al. · The same EGFR weights in HER2-low tissue" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S7A_rerun.png"><img src="figure_comparisons/Figure_S7A_rerun.png" alt="Figure S7A · Our calculation · The same EGFR weights in HER2-low tissue" width="100%"></a></td></tr></tbody></table>

**Interpretation** · The cloud and labelled examples agree visually. The AREG callout is ours. Comparing the two estimates does not test the difference between groups.

<a id="fig-S7B"></a>

### Figure S7B · The wider HER2-positive ranking

**Inconclusive selection** · Supplement · PDF page 9

**Source data** · Table S4 gives ordered inputs. Our resistant-selection rule yields 11 names. The paper shows 22 colour keys, but the labels cannot all be read reliably. We cannot establish which selection rule produced those keys.

**Where to look** · Several printed lines rise from about rank 200 to below 100. This indicates greater prominence, whereas the caption describes a reduction. The right chart colours our own selection. No one-to-one colour mapping is justified for this panel.

**Compare files** · S4, `input/mmc5.xlsx` → `results/04_ranks/Positive_ranks.csv`. The paper shows a graph without a final rank table.

<table><thead><tr><th>Park et al.</th><th>Our calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S7B_paper.png"><img src="figure_comparisons/Figure_S7B_paper.png" alt="Figure S7B · Park et al. · The wider HER2-positive ranking" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S7B_rerun.png"><img src="figure_comparisons/Figure_S7B_rerun.png" alt="Figure S7B · Our calculation · The wider HER2-positive ranking" width="100%"></a></td></tr></tbody></table>

**Interpretation** · The caption and visible lines appear inconsistent. Our rule selects improvements by construction, so the rerun cannot independently settle the disagreement. The count difference alone does not establish that names were lost.

<a id="fig-S7C"></a>

### Figure S7C · VEGF interactions in HER2-positive tissue

**Plot agrees, caption conflicts** · Supplement · PDF page 9

**Source data** · Table S4 contains ordered lists. Aggregating them for HER2-positive disease gives larger resistant rank numbers for all three vascular endothelial growth factor pairs. The final ranks are our calculations.

**Where to look** · Follow the three coloured lines from sensitive to resistant. They slope down in both images. VEGFA-FLT1 moves from 37 to 56. Smaller rank numbers appear higher on the axis.

**Compare files** · S4, `input/mmc5.xlsx` → `results/04_ranks/Positive_ranks.csv`. The paper shows a graph without a final rank table.

<table><thead><tr><th>Park et al.</th><th>Our calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S7C_paper.png"><img src="figure_comparisons/Figure_S7C_paper.png" alt="Figure S7C · Park et al. · VEGF interactions in HER2-positive tissue" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S7C_rerun.png"><img src="figure_comparisons/Figure_S7C_rerun.png" alt="Figure S7C · Our calculation · VEGF interactions in HER2-positive tissue" width="100%"></a></td></tr></tbody></table>

| Interaction | Our sensitive rank | Our resistant rank | Rerun direction |
|---|---|---|---|
| VEGFA-FLT1 | 37 | 56 | Less prominent |
| VEGFA-KDR | 39 | 47 | Less prominent |
| VEGFB-FLT1 | 35 | 54 | Less prominent |

**Interpretation** · The S7 caption describes greater prominence in resistant HER2-positive tissue. Both the printed slopes and the Table S4 rerun show less prominence. This points to a caption conflict. Compare 6C for the reverse direction in HER2-low tissue.

<a id="fig-S7D"></a>

### Figure S7D · PDGF interactions in HER2-positive tissue

**Plot agrees, caption conflicts** · Supplement · PDF page 9

**Source data** · Table S4 contains ordered lists. Aggregating them for HER2-positive disease gives larger resistant rank numbers for all three platelet-derived growth factor pairs. The final ranks are our calculations.

**Where to look** · Follow the three coloured lines from sensitive to resistant. They slope down in both images. PDGFA-PDGFRB moves from 22.5 to 25. Smaller rank numbers appear higher on the axis.

**Compare files** · S4, `input/mmc5.xlsx` → `results/04_ranks/Positive_ranks.csv`. The paper shows a graph without a final rank table.

<table><thead><tr><th>Park et al.</th><th>Our calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S7D_paper.png"><img src="figure_comparisons/Figure_S7D_paper.png" alt="Figure S7D · Park et al. · PDGF interactions in HER2-positive tissue" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S7D_rerun.png"><img src="figure_comparisons/Figure_S7D_rerun.png" alt="Figure S7D · Our calculation · PDGF interactions in HER2-positive tissue" width="100%"></a></td></tr></tbody></table>

| Interaction | Our sensitive rank | Our resistant rank | Rerun direction |
|---|---|---|---|
| PDGFA-PDGFRB | 22.5 | 25 | Less prominent |
| PDGFB-PDGFRA | 42 | 55 | Less prominent |
| PDGFC-PDGFRA | 50.5 | 69 | Less prominent |

**Interpretation** · The S7 caption describes greater prominence in resistant HER2-positive tissue. Both the printed slopes and the Table S4 rerun show less prominence. This points to a caption conflict. Compare 6B for the reverse direction in HER2-low tissue.

<a id="fig-S8"></a>

### Figure S8 · Amphiregulin and response in another cohort

**Good numerical agreement** · Supplement · PDF page 11

**Source data** · The measurements come from the separate chemotherapy cohort GSE163882. In HER2-positive tumours negative for ER and PR, the 18 pathological complete responses (pCR) and 8 residual disease cases (RD) match the caption. Our raw AREG medians are 0.165 and 0.59 transcripts per million. The rank test gives p = 0.329946.

**Where to look** · The printed p = 0.33 agrees after rounding. The red RD box has the higher median. After applying log₂(1 + expression) the highest points are 3.53 in blue and 3.99 in red, consistent with the plot.

**Compare files** · `input/GSE163882_series_matrix.txt.gz` and `input/GSE163882_all.data.tpms_222Samples.csv.gz` → `results/05_external/external_plot.csv` and `results/05_external/s8.json`. Compare our test with S8 in `mmc1.pdf`. Only the box positions allow a median check.

<table><thead><tr><th>Park et al.</th><th>Our calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S8_paper.png"><img src="figure_comparisons/Figure_S8_paper.png" alt="Figure S8 · Park et al. · Amphiregulin and response in another cohort" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S8_rerun.png"><img src="figure_comparisons/Figure_S8_rerun.png" alt="Figure S8 · Our calculation · Amphiregulin and response in another cohort" width="100%"></a></td></tr></tbody></table>

**Interpretation** · The test used raw expression. The plotted transformation is inferred and the repeated outlier symbols in the paper are not counted as additional observations. These are different patients from the main study.

<a id="fig-S13"></a>

### Figure S13 · How many bins survive quality filtering?

**Retention differs, cause unresolved** · Supplement · PDF page 17

**Source data** · Table S1 gives specimen counts but no denominator for the published curves. With all deposited tissue bins as the denominator, only B06 among 11 eligible single-tissue slides reaches 90% at a cutoff of ten. This holds for both the plotting notebook’s rule (more than ten) and the Methods rule (at least ten).

**Where to look** · Look at the left end of every curve. The caption reports at least 90% retention for every sample. The dashed line marks that level on the rerun. B01 retains 128,991 of 702,244 bins (18.4%) under the strict rule.

**Compare files** · See `config/slides.tsv` for all 16 Zenodo archives → `results/08_spatial/slides.csv` and `results/08_spatial/retention.csv`. The S13 curves in `mmc1.pdf` have no matching table of denominators.

<table><thead><tr><th>Park et al.</th><th>Our calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S13_paper.png"><img src="figure_comparisons/Figure_S13_paper.png" alt="Figure S13 · Park et al. · How many bins survive quality filtering?" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S13_rerun.png"><img src="figure_comparisons/Figure_S13_rerun.png" alt="Figure S13 · Our calculation · How many bins survive quality filtering?" width="100%"></a></td></tr></tbody></table>

**Interpretation** · Including bins with exactly ten counts cannot explain the full difference. The paper used sample-specific inputs. Until the original membership and denominator are known, a curve on one side cannot be matched by colour to a curve on the other.

<a id="missing"></a>

## What could not be reproduced

The absence of a panel here describes what we could establish with the materials available for this analysis. Some upstream checks succeeded even when the plotted observations could not be recovered.

The 1A staining thresholds are assumptions. Figures 1D and 3A illustrate the analysis on B01. Figure S1C shows why the proposed boundaries were rejected. S7B has an unresolved legend, and S13 uses a different denominator. None of these panels verifies a fragment-level response comparison.

| Panel | What it shows | What limits the comparison |
|---|---|---|
| 2A–C, 2E–F | Tumour expression and clustering | The core `scripts/` workflow checks whole-slide counts, and [spatial_extension/](spatial_extension/SPATIAL_EXTENSION.md) adds tumour-rich pseudobulks and 8-connected Moran’s I / Geary’s C on the 11 identifiable single-specimen slides (plus a Space Ranger 4.1.0 read-to-count verification on Patient 6). Representative maps, 46-fragment distributions and adjusted GEE comparisons still require the authors’ tumour masks, reviewed fragments and `B13`–`B16` core keys. Note also that Figure 2B plots sensitive fragments only, whereas adjacent Figure 2C shows resistant HER2-positive fragments dropping below HER2-low. |
| 3B | Distance to vessels by response | The single-slide method in 3A ran, and [spatial_extension/](spatial_extension/SPATIAL_EXTENSION.md) extends within-piece KD-tree distances across the 11 identifiable single-specimen slides using candidate pieces. The authors’ 46-fragment means and multi-specimen response assignments cannot be reconstructed from either run. |
| 3D | Overlap of the target and a linker-cleaving enzyme | No reliable tumour boundaries are available for the coarser grid and STopover calculation (and all resistant HER2-low slides sit on unassigned `B13`–`B15`). A descriptive 56 µm *ERBB2*–cathepsin substitute on the 11 identifiable slides is reported in [spatial_extension/](spatial_extension/SPATIAL_EXTENSION.md). |
| 3F | Predicted drug distribution | The released notebook calls a separate model (`pbpk_st`). Its implementation and full specification are unavailable. Building a replacement would test a different model. |
| 4A–C | Staining, distance boxes and example images | The 65 region measurements and cell locations are unavailable. Our four p-values in results/06_comparison/staining_wald.csv agree after rounding with Table S2 (input/mmc3.xlsx) using the supplied coefficients and standard errors (showing non-significance under patient-clustered GEE: `p = 0.124` / `0.268` Total, `0.437` / `0.625` HER2-positive). They do not recover the region-level p = 0.006 test, the boxes or the original microscopy. |
| 5E–G | Amphiregulin and receptor expression | S3 gives a single gene statistic (with 0 of 18,085 genes passing `adj.P.Val < 0.05` in either HER2 group). The bars, boxes and maps need cell-type and 46-fragment expression measurements; descriptive 11-slide *AREG*/*EGFR* summaries (including non-tumour and CAF compartments) are reported in [spatial_extension/](spatial_extension/SPATIAL_EXTENSION.md). |
| 6D–E | Vascular signalling maps and cell-type means | Interaction ranks cannot identify each cell’s expression or reconstruct the selected regions. |
| 7A–C | Changes within three patients | Recalculating the changes needs tumour measurements, spatial summaries and drug predictions for the matched fragments (two of the three paired patients have a biopsy on unassigned slides `B14`/`B15`). In addition, the text and Figure 7 legend swap the HER2 groups of Patients 1 and 11 relative to Table S1 (while Figure 7’s plotted HER2 bars match Table S1) and attribute isolated CNS progression to Patient 6 (all-breast biopsies in Table S1; Patient 8 has brain post-progression biopsies). |
| S1A, B, D | Other segmentation examples | The S1C diagnostic shows the problem. Missing original cluster assignments, split rules and manual merges preclude matching the other illustrated sections. |
| S2, S3A–B, S14 | Expression histograms and adjusted spatial statistics | The selected fragments, cancer-bin membership and neighbourhoods are missing. In published Figure S3, ER-adjusted spatial autocorrelation preserves its direction across panels and stays significant in HER2-low, but loses statistical significance in HER2-positive (`p = 0.149` Geary’s C, `p = 0.178` Moran’s I) and Total Moran’s I (`p = 0.174`). |
| S4A–B, S5A–D | Adjusted distances, enzyme overlap and drug exposure | The corresponding fragment-level endpoints from Figure 3 are unavailable. Drug exposure additionally depends on the missing model. |
| S6A–B | Independent ESPERO trial | The separate trial’s spatial observations and model inputs (`NCT05530057`, individual participant data sharing: `NO`) were unavailable. Notably, while the text states ESPERO reproduced the discovery payload ratio, Figure S6B (`mmc1.pdf` p. 8) plots resistant fragments higher (`~0.14–1.46`) than sensitive fragments (`~0.05–0.20`, `p = 0.005`)—the opposite direction to Figure 3F—and its caption contains a copy-paste reference to autocorrelation covariates. |
| S9 | Cell viability after drug treatment | The replicate dose–response measurements were unavailable. We could not refit the curves or test the difference between them. |
| S10A–D, S11 | Cell-specific expression and immune composition | The full set of cell fractions within reviewed tumour regions and their surrounding tissue is missing. The core B01 pilot cannot compare across patients, and [spatial_extension/](spatial_extension/SPATIAL_EXTENSION.md) covers only the 11 identifiable single-specimen slides without reviewed fragment boundaries. |
| S12A–B | Excluding late specimens | The original fragment endpoints and specimen links are required to repeat each exclusion and refit the models. Notably, Figure S12A (`Full` Total cohort) prints `p = 0.010` with a plotted GEE distance coefficient above `150 µm` (`~165 µm`; `~155 µm` in S12B), conflicting with Figure 3B (`p = 0.003`, where almost all fragment distances lie between `15` and `100 µm`). |

Figures 2D, 3C, 3E, 5C and S15 explain concepts or methods. They are schematics without a numerical comparison of their own. The graphical abstract also summarises claims illustrated elsewhere.

<details><summary>Glossary</summary>

- **T-DXd** · Trastuzumab deruxtecan, the antibody–drug conjugate studied here.
- **HER2 and ERBB2** · Human epidermal growth factor receptor 2 and its gene. HER2-positive and HER2-low are the clinical groups in the paper.
- **ER, PR, IHC, ISH and QC** · Oestrogen receptor, progesterone receptor, immunohistochemistry, in situ hybridisation and quality control. H&E denotes haematoxylin and eosin staining.
- **PFS and p** · Progression-free survival and a statistical test probability. A censor mark indicates that follow-up ended without an observed event.
- **PI3K, EGFR and AREG** · Phosphoinositide 3-kinase, epidermal growth factor receptor and amphiregulin. A gene t statistic measures an estimated difference relative to its standard error.
- **PROGENy** · A collection of weights representing genes that respond to different signalling pathways. The labels VEF and NKkB in 5A are interpreted as VEGF and NFkB.
- **LR, VEGF and PDGF** · Ligand–receptor, vascular endothelial growth factor and platelet-derived growth factor. The remaining labels on rank plots identify genes, signalling families or interaction names.
- **PSAP, GPR37, PTN and SDC** · Prosaposin, G protein-coupled receptor 37, pleiotrophin and syndecan. EGF is epidermal growth factor. GAS6 and MERTK refer to growth arrest specific 6 and the Mer receptor tyrosine kinase.
- **Bin, fragment and specimen** · A bin is an 8 micrometre square on a slide. A reviewed tissue piece is a fragment. A specimen can provide several fragments and a patient can provide several specimens.
- **Table S versus Figure S** · Table S1 is the clinical register. Figure S1 is a segmentation illustration. Throughout the gallery the figure numbers refer to plots and the table numbers refer to source workbooks.

</details>

## Sources and permissions

Published panels and supplement © 2026 The Authors, published by Elsevier. The paper is distributed under the Creative Commons Attribution 4.0 licence. The left images are extracts cropped to panel boundaries with whitespace adjusted around adjacent labels. Page numbers count from the first page of each PDF. The right images and interpretations are independent. No endorsement by the authors is implied.

[Park et al., Cell Reports Medicine 7, 103177 (2026)](https://doi.org/10.1016/j.xcrm.2026.103177) · [Supplementary figures](https://ars.els-cdn.com/content/image/1-s2.0-S266637912600594X-mmc1.pdf) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [Spatial data](https://zenodo.org/communities/tdxd-visiumhd/records) · [Cell reference](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078) · [External cohort](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE163882)
