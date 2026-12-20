# Which results from the T-DXd study can we reproduce?

Codex · 2026-12-20 15:40 EST · Montréal · Independent computational review

Park and colleagues studied resistance to trastuzumab deruxtecan (T-DXd) in breast cancer. These 18 comparisons range from recalculated clinical tests to unsuccessful attempts to divide tissue into fragments. The strongest numerical matches are in 1C and S8. The main unresolved problem is linking spatial measurements to reviewed fragments.

**[What could not be reproduced](#missing)** · [Downloadable HTML edition](FIGURE_COMPARISONS.html) · [Analysis workflow](README.md)

The published panel is on the left and our calculation on the right. The images use independent colours and scales. Read the axis labels before comparing heights or slopes. HER2 is human epidermal growth factor receptor 2. The numbered S figures come from the supplement.

On GitHub, select an image for a larger view. For offline use, download the HTML file and open it in a browser. All images are embedded in that edition.

**Main figures**  [1A](#fig-1A) · [1B](#fig-1B) · [1C](#fig-1C) · [1D](#fig-1D) · [3A](#fig-3A) · [5A](#fig-5A) · [5B](#fig-5B) · [5D](#fig-5D) · [6A](#fig-6A) · [6B](#fig-6B) · [6C](#fig-6C)

**Supplementary figures**  [S1C](#fig-S1C) · [S7A](#fig-S7A) · [S7B](#fig-S7B) · [S7C](#fig-S7C) · [S7D](#fig-S7D) · [S8](#fig-S8) · [S13](#fig-S13)

The right panels use the same clinical observations, gene statistics, rankings and spatial estimates as the accompanying workflow. We redrew plots to isolate individual panels. The tissue segmentation example preserves a rejected attempt. A match downstream of a supplied table checks only the calculations performed after that table was made.

<details><summary>How to read the interaction ranks</summary>

Read ranks from the top. Smaller numbers mean greater prominence. Grey lines show the background. A name absent from one group receives a rank one beyond that group’s list. Horizontal spacing and background lines can differ. Tables S4 and S5 supply ranked lists. We assumed separate groups for each patient and response. To select an interaction, its rank must improve and its aggregation score must fall below 0.05 in resistant tissue alone.

</details>

## Main figures

<a id="fig-1A"></a>

### Figure 1A · Who contributed tissue?

**Grid and legend check** · Article · PDF page 3

Table S1 gives 7 responders among 8 HER2-positive patients and 4 among 5 HER2-low patients. After exclusions there are 9 sensitive and 9 resistant specimens.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_1A_paper.png"><img src="figure_comparisons/Figure_1A_paper.png" alt="Figure 1A · Park et al. · Who contributed tissue?" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_1A_rerun.png"><img src="figure_comparisons/Figure_1A_rerun.png" alt="Figure 1A · Independent calculation · Who contributed tissue?" width="100%"></a></td></tr></tbody></table>

The Methods call resistance before treatment primary and resistance after progression acquired. In the printed key the colours appear reversed. The 7 post-progression specimens are yellow, labelled primary. The 2 resistant pretreatment specimens are brown, labelled acquired. We label the rerun by timing.

<details><summary>How staining was classified and which tiles differ</summary>

The rerun uses the paper’s column order. We treated staining of at least 1% as positive for the oestrogen and progesterone receptor rows and used 3+ for positive HER2 staining. These are display assumptions. The published grid shows white at three positions that our rule colours positive. Using 10% for the two hormone receptors would also explain the white cells. This does not identify the authors’ actual threshold.

We sampled the centres of the printed tiles to locate the differences. Patient 6, specimen 1 (PR IHC, 2%) · Patient 7 (ER IHC, 1%) · Patient 12, specimen 2 (ER IHC, 1%). The printed colours were used to align the displays, so colour agreement is not independent evidence of the clinical labels.

</details>

<a id="fig-1B"></a>

### Figure 1B · Time without progression

**Conditional match** · Article · PDF page 3

The progression-only scenario gives medians of 23.0 and 5.46 months. The published curves show 23.0 and 5.5. All 11 drops fall within 0.05 months of the times read from the plot.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_1B_paper.png"><img src="figure_comparisons/Figure_1B_paper.png" alt="Figure 1B · Park et al. · Time without progression" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_1B_rerun.png"><img src="figure_comparisons/Figure_1B_rerun.png" alt="Figure 1B · Independent calculation · Time without progression" width="100%"></a></td></tr></tbody></table>

We counted recorded progression as an event and censored ongoing treatment and the pneumonitis stop. The plus signs mark censoring. The plot informed this assumption. Event flags are missing, and the 20.5 months in the article text remain unexplained.

<a id="fig-1C"></a>

### Figure 1C · HER2 amplification by response

**Numerical match** · Article · PDF page 3

Using 9 sensitive and 6 resistant measurements from S1, we get p = 0.775624 for the HER2 to chromosome 17 reference probe (CEP17) ratio and p = 0.606993 for copy number. The published values are 0.776 and 0.607.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_1C_paper.png"><img src="figure_comparisons/Figure_1C_paper.png" alt="Figure 1C · Park et al. · HER2 amplification by response" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_1C_rerun.png"><img src="figure_comparisons/Figure_1C_rerun.png" alt="Figure 1C · Independent calculation · HER2 amplification by response" width="100%"></a></td></tr></tbody></table>

Both exact two-sided rank tests agree after rounding. Red and gold points denote HER2-positive and HER2-low tissue, respectively. The box colours in the rerun separate response groups. Horizontal jitter has no biological meaning.

<a id="fig-1D"></a>

### Figure 1D · How cell fractions become tissue maps

**Method only** · Article · PDF page 3

The right panel shows the smoothed tumour and endothelial estimates for 130,966 bins on slide B01. Endothelial cells line blood vessels. Brighter colours indicate larger estimated fractions. The endothelial scale is capped at 0.20 to make small fractions visible.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_1D_paper.png"><img src="figure_comparisons/Figure_1D_paper.png" alt="Figure 1D · Park et al. · How cell fractions become tissue maps" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_1D_rerun.png"><img src="figure_comparisons/Figure_1D_rerun.png" alt="Figure 1D · Independent calculation · How cell fractions become tissue maps" width="100%"></a></td></tr></tbody></table>

The paper illustrates filtering and classification on a selected region. We used the public cell reference and one median filter across a three-by-three grid. The original cell estimates and the correspondence to the illustrated region are unknown.

<a id="fig-3A"></a>

### Figure 3A · From tumour bins to a vessel edge

**Method only** · Article · PDF page 7

On B01 we found 52,780 tumour bins and 24,516 vessel-edge bins. The mean distance to the nearest edge was 10.750 micrometres. Yellow marks membership in each mask. The distance scale ends at 200 micrometres.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_3A_paper.png"><img src="figure_comparisons/Figure_3A_paper.png" alt="Figure 3A · Park et al. · From tumour bins to a vessel edge" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_3A_rerun.png"><img src="figure_comparisons/Figure_3A_rerun.png" alt="Figure 3A · Independent calculation · From tumour bins to a vessel edge" width="100%"></a></td></tr></tbody></table>

The left panel shows two regions. Our maps use the whole retained slide, with thresholds estimated across strips. A nearest edge can lie across a gap. This slide mean cannot be compared with the response groups in 3B.

<a id="fig-5A"></a>

### Figure 5A · Pathway activity in resistant tissue

**Graphical match** · Article · PDF page 10

All 28 dots have the same order within their panels and fall within 0.1 score units of the positions read from the paper. In HER2-positive tissue, PI3K scores 6.17 and EGFR scores 4.44.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_5A_paper.png"><img src="figure_comparisons/Figure_5A_paper.png" alt="Figure 5A · Park et al. · Pathway activity in resistant tissue" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_5A_rerun.png"><img src="figure_comparisons/Figure_5A_rerun.png" alt="Figure 5A · Independent calculation · Pathway activity in resistant tissue" width="100%"></a></td></tr></tbody></table>

We used the gene statistics in S3 and public PROGENy weights. The left and right halves of each image show HER2-positive and HER2-low tissue. Dot size reflects adjusted significance. We compared horizontal positions and order. No table of exact author pathway scores was available.

<a id="fig-5B"></a>

### Figure 5B · Which genes contribute to the EGFR signal?

**Pattern only** · Article · PDF page 10

The rerun places amphiregulin (AREG) high in the upper-right cluster, as in the paper. Among 475 matched genes its weight is 3.89 and its t statistic is 3.365.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_5B_paper.png"><img src="figure_comparisons/Figure_5B_paper.png" alt="Figure 5B · Park et al. · Which genes contribute to the EGFR signal?" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_5B_rerun.png"><img src="figure_comparisons/Figure_5B_rerun.png" alt="Figure 5B · Independent calculation · Which genes contribute to the EGFR signal?" width="100%"></a></td></tr></tbody></table>

Each point pairs a pathway weight with a gene statistic from S3. Orange indicates that their signs agree, blue that they differ. Gold marks AREG. We checked the cloud and the highlighted gene visually. We did not match every dot or annotation.

<a id="fig-5D"></a>

### Figure 5D · Which interactions rise in the rankings?

**Partial match** · Article · PDF page 10

The first 8 HER2-positive selections recover 6 printed names. PSAP and PSAP-GPR37 improve in rank but miss the selection threshold. EGF and GAS6-MERTK enter our first eight.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_5D_paper.png"><img src="figure_comparisons/Figure_5D_paper.png" alt="Figure 5D · Park et al. · Which interactions rise in the rankings?" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_5D_rerun.png"><img src="figure_comparisons/Figure_5D_rerun.png" alt="Figure 5D · Independent calculation · Which interactions rise in the rankings?" width="100%"></a></td></tr></tbody></table>

The positive panel highlights our first eight. The low panel follows the paper’s three named examples. AREG-EGFR moves from 202.5 to 48 in the positive group and from 99 to 261.5 in the low group. Reproducing a direction is different from meeting the selection rule.

<a id="fig-6A"></a>

### Figure 6A · Two groups of HER2-low interactions

**Name sets match** · Article · PDF page 12

All 25 highlighted names are recovered, including the split into 13 and 12. Only 3 still qualify in every analysis that leaves out one patient.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_6A_paper.png"><img src="figure_comparisons/Figure_6A_paper.png" alt="Figure 6A · Park et al. · Two groups of HER2-low interactions" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_6A_rerun.png"><img src="figure_comparisons/Figure_6A_rerun.png" alt="Figure 6A · Independent calculation · Two groups of HER2-low interactions" width="100%"></a></td></tr></tbody></table>

We aggregated the ordered lists in S5 by patient and response, then by response group. The name sets match within each panel. In 6A–C the display stops at rank 275 to keep the highlighted changes legible. Background ranks beyond that limit remain in the calculations. This does not establish identical rank coordinates or independently verify communication between cells.

<a id="fig-6B"></a>

### Figure 6B · PDGF interactions in HER2-low tissue

**Direction matches** · Article · PDF page 12

All three platelet-derived growth factor pairs move up in prominence in resistant tissue. For example, PDGFA-PDGFRB moves from 32.5 to 26.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_6B_paper.png"><img src="figure_comparisons/Figure_6B_paper.png" alt="Figure 6B · Park et al. · PDGF interactions in HER2-low tissue" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_6B_rerun.png"><img src="figure_comparisons/Figure_6B_rerun.png" alt="Figure 6B · Independent calculation · PDGF interactions in HER2-low tissue" width="100%"></a></td></tr></tbody></table>

The highlighted lines rise toward smaller rank numbers, consistent with the graph. Compare the opposite trend in S7D.

<a id="fig-6C"></a>

### Figure 6C · VEGF interactions in HER2-low tissue

**Direction matches** · Article · PDF page 12

All three vascular endothelial growth factor pairs move up in prominence in resistant tissue. For example, VEGFA-FLT1 moves from 40 to 33.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_6C_paper.png"><img src="figure_comparisons/Figure_6C_paper.png" alt="Figure 6C · Park et al. · VEGF interactions in HER2-low tissue" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_6C_rerun.png"><img src="figure_comparisons/Figure_6C_rerun.png" alt="Figure 6C · Independent calculation · VEGF interactions in HER2-low tissue" width="100%"></a></td></tr></tbody></table>

The highlighted lines rise toward smaller rank numbers, consistent with the graph. Compare the opposite trend in S7C.

## Supplementary figures

<a id="fig-S1C"></a>

### Figure S1C · Where does a tissue fragment end?

**Unsuccessful attempt** · Supplement · PDF page 2

Our segmentation proposed 18 pieces on B01 before review. S1 lists 4 final fragments for this specimen. Green joins several strips, while small regions at the upper right are split repeatedly.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S1C_paper.png"><img src="figure_comparisons/Figure_S1C_paper.png" alt="Figure S1C · Park et al. · Where does a tissue fragment end?" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S1C_rerun.png"><img src="figure_comparisons/Figure_S1C_rerun.png" alt="Figure S1C · Independent calculation · Where does a tissue fragment end?" width="100%"></a></td></tr></tbody></table>

The paper shows a progression from tissue to reviewed fragments. Panel C illustrates the problem. We cannot verify the exact slide correspondence. The original splitting program and reviewed merges are unavailable. We rejected these candidate boundaries.

<a id="fig-S7A"></a>

### Figure S7A · The same EGFR weights in HER2-low tissue

**Pattern only** · Supplement · PDF page 9

AREG has the same weight of 3.89 but a t statistic of 0.592, compared with 3.365 in 5B. It lies closer to zero in the low group.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S7A_paper.png"><img src="figure_comparisons/Figure_S7A_paper.png" alt="Figure S7A · Park et al. · The same EGFR weights in HER2-low tissue" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S7A_rerun.png"><img src="figure_comparisons/Figure_S7A_rerun.png" alt="Figure S7A · Independent calculation · The same EGFR weights in HER2-low tissue" width="100%"></a></td></tr></tbody></table>

The highlighted point on the right is our annotation. The paper shows a less prominent AREG contribution here. The two panels describe separate estimates and do not test a difference between groups.

<a id="fig-S7B"></a>

### Figure S7B · The wider HER2-positive ranking

**Unresolved** · Supplement · PDF page 9

The legend has 22 colour keys. Several printed lines go from about rank 200 to below 100. That means greater prominence, although the caption describes a reduction. The rerun shows our own 11 selected names.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S7B_paper.png"><img src="figure_comparisons/Figure_S7B_paper.png" alt="Figure S7B · Park et al. · The wider HER2-positive ranking" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S7B_rerun.png"><img src="figure_comparisons/Figure_S7B_rerun.png" alt="Figure S7B · Independent calculation · The wider HER2-positive ranking" width="100%"></a></td></tr></tbody></table>

The original legend is too small to read every label reliably. Our selection rule explicitly favours improvements. Our highlighted lines cannot independently resolve the disagreement or identify the complete published set.

<a id="fig-S7C"></a>

### Figure S7C · VEGF interactions in HER2-positive tissue

**Caption conflict** · Supplement · PDF page 9

All three vascular endothelial growth factor pairs move down in prominence in resistant tissue. For example, VEGFA-FLT1 moves from 37 to 56.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S7C_paper.png"><img src="figure_comparisons/Figure_S7C_paper.png" alt="Figure S7C · Park et al. · VEGF interactions in HER2-positive tissue" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S7C_rerun.png"><img src="figure_comparisons/Figure_S7C_rerun.png" alt="Figure S7C · Independent calculation · VEGF interactions in HER2-positive tissue" width="100%"></a></td></tr></tbody></table>

The published lines slope down toward larger rank numbers, as in the rerun. The caption describes greater prominence in resistant tissue. The lines and the caption therefore point in opposite directions. Compare 6C.

<a id="fig-S7D"></a>

### Figure S7D · PDGF interactions in HER2-positive tissue

**Caption conflict** · Supplement · PDF page 9

All three platelet-derived growth factor pairs move down in prominence in resistant tissue. For example, PDGFA-PDGFRB moves from 22.5 to 25.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S7D_paper.png"><img src="figure_comparisons/Figure_S7D_paper.png" alt="Figure S7D · Park et al. · PDGF interactions in HER2-positive tissue" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S7D_rerun.png"><img src="figure_comparisons/Figure_S7D_rerun.png" alt="Figure S7D · Independent calculation · PDGF interactions in HER2-positive tissue" width="100%"></a></td></tr></tbody></table>

The published lines slope down toward larger rank numbers, as in the rerun. The caption describes greater prominence in resistant tissue. The lines and the caption therefore point in opposite directions. Compare 6B.

<a id="fig-S8"></a>

### Figure S8 · Amphiregulin and response in another cohort

**Numerical match** · Supplement · PDF page 11

In the external chemotherapy cohort of HER2-positive tumours negative for oestrogen and progesterone receptors, raw median expression was 0.165 transcripts per million in 18 pathological complete responses (pCR) and 0.59 in 8 cases with residual disease (RD). The test gives p = 0.329946, matching 0.33 after rounding.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S8_paper.png"><img src="figure_comparisons/Figure_S8_paper.png" alt="Figure S8 · Park et al. · Amphiregulin and response in another cohort" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S8_rerun.png"><img src="figure_comparisons/Figure_S8_rerun.png" alt="Figure S8 · Independent calculation · Amphiregulin and response in another cohort" width="100%"></a></td></tr></tbody></table>

We tested raw measurements from GSE163882 and displayed log₂(1 + expression). The box heights are visually consistent with this transformation. The authors did not specify it. These patients received a different treatment from the main study.

<a id="fig-S13"></a>

### Figure S13 · How many bins survive quality filtering?

**Different denominators** · Supplement · PDF page 17

The caption says all samples retained at least 90% at a cutoff of 10. Using all deposited tissue bins, only 1 of 11 eligible single-tissue slides meets that mark under the strict rule. For B01 the fraction is 18.4%.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S13_paper.png"><img src="figure_comparisons/Figure_S13_paper.png" alt="Figure S13 · Park et al. · How many bins survive quality filtering?" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S13_rerun.png"><img src="figure_comparisons/Figure_S13_rerun.png" alt="Figure S13 · Independent calculation · How many bins survive quality filtering?" width="100%"></a></td></tr></tbody></table>

The right plot counts bins strictly above each cutoff, as in the plotting notebook. The Methods include bins equal to ten. The main obstacle is the original per-sample denominator. We cannot match curves by colour or infer a biological discrepancy.

<a id="missing"></a>

## What could not be reproduced

The absence of a panel here describes what we could establish with the materials available for this analysis. Some upstream checks succeeded even when the plotted observations could not be recovered.

The 1A staining thresholds are assumptions. Figures 1D and 3A illustrate the analysis on B01. Figure S1C shows why the proposed boundaries were rejected. S7B has an unresolved legend, and S13 uses a different denominator. None of these panels verifies a fragment-level response comparison.

| Panel | What it shows | What limits the comparison |
|---|---|---|
| 2A–C, 2E–F | Tumour expression and clustering | We could check whole-slide counts. Representative maps, expression distributions and spatial correlations require tumour masks and reviewed fragments. A slide average loses that information. |
| 3B | Distance to vessels by response | The single-slide method in 3A ran. The individual fragment means and their response assignments cannot be reconstructed from it. |
| 3D | Overlap of the target and a linker-cleaving enzyme | No reliable tumour boundaries are available for the coarser grid and the overlap calculation. |
| 3F | Predicted drug distribution | The released notebook calls a separate model. Its implementation and full specification are unavailable. Building a replacement would test a different model. |
| 4A–C | Staining, distance boxes and example images | The 65 region measurements and cell locations are unavailable. The four p-values in Table S2 can be recalculated from published coefficients and standard errors. They do not recover the region-level p = 0.006 test, the boxes or the original microscopy. |
| 5E–G | Amphiregulin and receptor expression | S3 gives a gene statistic. The bars, boxes and maps need cell-type and fragment expression measurements. A single statistic cannot recover those observations. |
| 6D–E | Vascular signalling maps and cell-type means | Interaction ranks cannot identify each cell’s expression or reconstruct the selected regions. |
| 7A–C | Changes within three patients | We can count paired samples. Recalculating the changes needs tumour measurements, spatial summaries and drug predictions for the matched fragments. |
| S1A, B, D | Other segmentation examples | The S1C diagnostic shows the problem. Missing original cluster assignments, split rules and manual merges preclude matching the other illustrated sections. |
| S2, S3A–B, S14 | Expression histograms and adjusted spatial statistics | The selected fragments, cancer-bin membership and neighbourhoods are missing. These are needed for the histograms, spatial correlations and patient-adjusted comparisons. |
| S4A–B, S5A–D | Adjusted distances, enzyme overlap and drug exposure | The corresponding fragment-level endpoints from Figure 3 are unavailable. Drug exposure additionally depends on the missing model. |
| S6A–B | Independent ESPERO trial | The separate trial’s spatial observations and model inputs were unavailable. We could not attempt either distribution from the study deposit. |
| S9 | Cell viability after drug treatment | The replicate dose–response measurements were unavailable. We could not refit the curves or test the difference between them. |
| S10A–D, S11 | Cell-specific expression and immune composition | The full set of cell fractions within reviewed tumour regions and their surrounding tissue is missing. The B01 pilot cannot provide either comparison across patients. |
| S12A–B | Excluding late specimens | The original fragment endpoints and specimen links are required to repeat each exclusion and refit the models. |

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
