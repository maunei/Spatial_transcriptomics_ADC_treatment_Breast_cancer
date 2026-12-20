# Which results from the T-DXd study can we reproduce?

Codex · 2026-12-20 16:13 EST · Montréal · Independent computational review

Park and colleagues studied resistance to trastuzumab deruxtecan (T-DXd) in breast cancer. Among these 18 comparisons, Figure 1A shows why the distinction between data and display matters. The timing recorded in Table S1 supports the Methods, yet the printed resistance colours appear reversed. Three other tiles depend on the staining cutoff.

**[What could not be reproduced](#missing)** · [Downloadable HTML edition](FIGURE_COMPARISONS.html) · [Analysis workflow](README.md)

Start with the source data. Then compare the paper on the left with the rerun on the right. We use the printed colour meanings wherever we can identify the same categories. When the specimens or labels cannot be matched, the panel explains why. HER2 means human epidermal growth factor receptor 2.

On GitHub, select an image for a larger view. For offline use, download the HTML file and open it in a browser. All images are embedded in that edition.

**Main figures**  [1A](#fig-1A) · [1B](#fig-1B) · [1C](#fig-1C) · [1D](#fig-1D) · [3A](#fig-3A) · [5A](#fig-5A) · [5B](#fig-5B) · [5D](#fig-5D) · [6A](#fig-6A) · [6B](#fig-6B) · [6C](#fig-6C)

**Supplementary figures**  [S1C](#fig-S1C) · [S7A](#fig-S7A) · [S7B](#fig-S7B) · [S7C](#fig-S7C) · [S7D](#fig-S7D) · [S8](#fig-S8) · [S13](#fig-S13)

Tables S1–S5 are published inputs. We can check how their recorded values relate to a plot even when we cannot regenerate the original table. A match to a graph alone establishes only graphical agreement. The clinical tests in 1C and the independent cohort test in S8 agree numerically after rounding.

<details><summary>How to read the interaction ranks</summary>

Read ranks from the top. Smaller numbers mean greater prominence. Grey lines show the background. A name absent from one group receives a rank one beyond that group’s list. Horizontal spacing and background lines can differ. Tables S4 and S5 supply ranked lists. We assumed separate groups for each patient and response. To select an interaction, its rank must improve and its aggregation score must fall below 0.05 in resistant tissue alone.

</details>

## Main figures

<a id="fig-1A"></a>

### Figure 1A · Which clinical tiles differ?

**Legend conflict and cutoff uncertainty** · Article · PDF page 3

**Source data** · Table S1 is consistent with the Methods. Primary resistance refers to pretreatment tissue from non-responders. Acquired resistance refers to tissue taken after progression in prior responders. Columns for timing and sensitivity in S1 (L and Q) identify 2 resistant pretreatment specimens and 7 resistant post-progression specimens. The table gives percentages for oestrogen receptor (ER) and progesterone receptor (PR) staining by immunohistochemistry (IHC). Converting those percentages to positive or negative requires a cutoff.

**Where to look** · Find patient 6 at the far left and follow the PR IHC row to the first specimen. Table S1 reports 2%. The paper shows a white negative tile. Our ≥1% rule gives a purple positive tile. The two other outlined differences are in the ER IHC row. Both legends assign yellow to primary resistance and brown to acquired resistance. We added P and A to those tiles in the rerun.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_1A_paper.png"><img src="figure_comparisons/Figure_1A_paper.png" alt="Figure 1A · Park et al. · Which clinical tiles differ?" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_1A_rerun.png"><img src="figure_comparisons/Figure_1A_rerun.png" alt="Figure 1A · Independent calculation · Which clinical tiles differ?" width="100%"></a></td></tr></tbody></table>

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

**Conditional match** · Article · PDF page 3

**Source data** · Table S1 provides follow-up times and stopping reasons. It omits the original event flags. We treated recorded progression as an event, ongoing treatment and the pneumonitis stop as censored.

**Where to look** · Trace the red HER2-positive curve and the yellow HER2-low curve to the 50% line. Our medians are 23.0 and 5.46 months. The panel reads 23.0 and 5.5 months. All 11 drops agree within 0.05 months of the plotted times.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_1B_paper.png"><img src="figure_comparisons/Figure_1B_paper.png" alt="Figure 1B · Park et al. · Time without progression" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_1B_rerun.png"><img src="figure_comparisons/Figure_1B_rerun.png" alt="Figure 1B · Independent calculation · Time without progression" width="100%"></a></td></tr></tbody></table>

**Interpretation** · The article text gives 20.5 months for the positive group. The plot helped us choose this censoring scenario, so matching the curve cannot prove which event flags the authors used or explain the text.

<a id="fig-1C"></a>

### Figure 1C · HER2 amplification by response

**Numerical match** · Article · PDF page 3

**Source data** · From Table S1, columns X and V, grouped by response in Q, we recover 9 sensitive and 6 resistant observations. Exact rank tests give p = 0.775624 for the HER2 to chromosome 17 reference probe (CEP17) ratio and p = 0.606993 for copy number.

**Where to look** · Compare the p-values printed above the boxes, 0.776 and 0.607. Both match after rounding. The highest sensitive observation in each plot is red (HER2-positive), with ratio 22.5 and copy number 45. Yellow marks HER2-low tissue.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_1C_paper.png"><img src="figure_comparisons/Figure_1C_paper.png" alt="Figure 1C · Park et al. · HER2 amplification by response" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_1C_rerun.png"><img src="figure_comparisons/Figure_1C_rerun.png" alt="Figure 1C · Independent calculation · HER2 amplification by response" width="100%"></a></td></tr></tbody></table>

**Interpretation** · No numerical conflict was found in the two tests. Horizontal offsets separate overlapping points. The heights represent the measurements.

<a id="fig-1D"></a>

### Figure 1D · How cell fractions become tissue maps

**Method only** · Article · PDF page 3

**Source data** · S1 reports the number of fragments. It contains no cell fractions per spatial bin. We estimated these on B01 using the GSE176078 breast cancer reference and a three-by-three median filter.

**Where to look** · The right panel corresponds to the filtered examples in the top row on the left. It covers 130,966 bins. Yellow indicates higher estimated fractions. The endothelial colour scale ends at 0.20 to show variation among small values.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_1D_paper.png"><img src="figure_comparisons/Figure_1D_paper.png" alt="Figure 1D · Park et al. · How cell fractions become tissue maps" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_1D_rerun.png"><img src="figure_comparisons/Figure_1D_rerun.png" alt="Figure 1D · Independent calculation · How cell fractions become tissue maps" width="100%"></a></td></tr></tbody></table>

**Interpretation** · The published field and B01 have no verified one-to-one mapping. Differences in strip shapes or brightness cannot establish a plotting error. The paper’s final cell assignments remain unverified.

<a id="fig-3A"></a>

### Figure 3A · From tumour bins to a vessel edge

**Method only** · Article · PDF page 7

**Source data** · None of the supplements gives bin-level distances. The B01 calculation used 52,780 tumour bins and 24,516 vessel-edge bins. The mean nearest-edge distance was 10.750 micrometres.

**Where to look** · In both sets of masks blue marks interiors, orange marks boundaries and green marks other bins. The distance scale runs from blue near zero to red at 200 micrometres. The paper shows two selected regions. We show the retained B01 slide without the histology background.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_3A_paper.png"><img src="figure_comparisons/Figure_3A_paper.png" alt="Figure 3A · Park et al. · From tumour bins to a vessel edge" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_3A_rerun.png"><img src="figure_comparisons/Figure_3A_rerun.png" alt="Figure 3A · Independent calculation · From tumour bins to a vessel edge" width="100%"></a></td></tr></tbody></table>

**Interpretation** · Pooled thresholds and edges across separate strips change the distances. The dark blue areas on the right cannot confirm or contradict the patient comparison in 3B.

<a id="fig-5A"></a>

### Figure 5A · Pathway activity in resistant tissue

**Graphical match** · Article · PDF page 10

**Source data** · Recalculating the adjusted p-values in Table S3 gives agreement within 10⁻¹⁰ for all 36,170 gene rows across both groups. The table stops at gene statistics. We calculated the pathway scores using the public PROGENy weights.

**Where to look** · Compare the two upper red dots on the positive side. PI3K scores 6.17 and EGFR scores 4.44. On the low side PI3K moves below zero, while EGFR remains positive. Dot area represents adjusted significance. Blue denotes negative scores and red denotes positive scores. Colour intensity is scaled separately in each group. Compare the x coordinates across groups.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_5A_paper.png"><img src="figure_comparisons/Figure_5A_paper.png" alt="Figure 5A · Park et al. · Pathway activity in resistant tissue" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_5A_rerun.png"><img src="figure_comparisons/Figure_5A_rerun.png" alt="Figure 5A · Independent calculation · Pathway activity in resistant tissue" width="100%"></a></td></tr></tbody></table>

**Interpretation** · All 28 horizontal positions agree within 0.1 score units of readings from the graph and both orders agree. We interpret the printed labels VEF and NKkB as VEGF and NFkB. Graphical agreement cannot verify exact scores, dot areas or the unpublished upstream gene model.

<a id="fig-5B"></a>

### Figure 5B · Which genes contribute to the EGFR signal?

**Pattern only** · Article · PDF page 10

**Source data** · We matched 475 genes in the positive group of S3 to weights for the epidermal growth factor receptor (EGFR) pathway. Amphiregulin (AREG) has weight 3.89 and t statistic 3.365. The authors’ exact weight file is unavailable.

**Where to look** · Find AREG near the top right. GEM sits higher at t = 3.93. The far-right DUSP6 point is just below zero at -0.31. The rerun marks AREG with a gold ring. Red indicates matching weight and statistic signs and blue indicates opposite signs.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_5B_paper.png"><img src="figure_comparisons/Figure_5B_paper.png" alt="Figure 5B · Park et al. · Which genes contribute to the EGFR signal?" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_5B_rerun.png"><img src="figure_comparisons/Figure_5B_rerun.png" alt="Figure 5B · Independent calculation · Which genes contribute to the EGFR signal?" width="100%"></a></td></tr></tbody></table>

**Interpretation** · The highlighted positions agree visually. The right panel labels only AREG to keep the cloud visible. We could not test every point against an author coordinate table.

<a id="fig-5D"></a>

### Figure 5D · Which interactions rise in the rankings?

**Partial match** · Article · PDF page 10

**Source data** · Using Table S4 and grouping by patient and response, we recover 6 of the 8 names highlighted in HER2-positive disease. PSAP and PSAP-GPR37 improve in rank but their resistant scores of 0.199 and 0.193 exceed the 0.05 cutoff.

**Where to look** · On the positive side the solid coloured lines are shared. Dashed lines show PSAP and PSAP-GPR37, which appear only in the paper’s eight. The dotted lines show EGF and GAS6-MERTK, which enter our first eight. The HER2-low half tracks the same three named examples on both sides.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_5D_paper.png"><img src="figure_comparisons/Figure_5D_paper.png" alt="Figure 5D · Park et al. · Which interactions rise in the rankings?" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_5D_rerun.png"><img src="figure_comparisons/Figure_5D_rerun.png" alt="Figure 5D · Independent calculation · Which interactions rise in the rankings?" width="100%"></a></td></tr></tbody></table>

**Interpretation** · The printed resistant endpoints for PSAP and PSAP-GPR37 overlap near rank 60 by eye. We get 79 and 77. The difference reaches the rank calculation and selection. The original sample grouping is unknown and tie handling can change the selection. The plot alone cannot identify the cause.

<a id="fig-6A"></a>

### Figure 6A · Two groups of HER2-low interactions

**Name sets match** · Article · PDF page 12

**Source data** · Aggregating the Table S5 lists recovers all 25 HER2-low names in the printed legends. Both sets match separately, including the split into 13 and 12.

**Where to look** · Compare the legend entries in each half. The rerun follows the paper’s legend order and uses the same colour families. The lines are easier to distinguish by the names and rank numbers beside them. Ranks above 275 are outside the displayed range in 6A–C.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_6A_paper.png"><img src="figure_comparisons/Figure_6A_paper.png" alt="Figure 6A · Park et al. · Two groups of HER2-low interactions" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_6A_rerun.png"><img src="figure_comparisons/Figure_6A_rerun.png" alt="Figure 6A · Independent calculation · Two groups of HER2-low interactions" width="100%"></a></td></tr></tbody></table>

**Interpretation** · The names agree. Exact agreement of every line endpoint is unverified. Only 3 of the 25 names qualify in every leave-one-patient-out analysis. This limits the stability of the selection.

<a id="fig-6B"></a>

### Figure 6B · PDGF interactions in HER2-low tissue

**Direction matches** · Article · PDF page 12

**Source data** · Table S5 contains ordered lists. Aggregating them for HER2-low disease gives smaller resistant rank numbers for all three platelet-derived growth factor pairs. The final ranks are our calculations.

**Where to look** · Follow the three coloured lines from sensitive to resistant. They slope up in both images. PDGFA-PDGFRB moves from 32.5 to 26. Smaller rank numbers appear higher on the axis.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_6B_paper.png"><img src="figure_comparisons/Figure_6B_paper.png" alt="Figure 6B · Park et al. · PDGF interactions in HER2-low tissue" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_6B_rerun.png"><img src="figure_comparisons/Figure_6B_rerun.png" alt="Figure 6B · Independent calculation · PDGF interactions in HER2-low tissue" width="100%"></a></td></tr></tbody></table>

| Interaction | Sensitive rank | Resistant rank | Rerun direction |
|---|---|---|---|
| PDGFA-PDGFRB | 32.5 | 26 | More prominent |
| PDGFB-PDGFRA | 99 | 25 | More prominent |
| PDGFC-PDGFRA | 147 | 45 | More prominent |

**Interpretation** · The plot and the calculated direction agree. Compare S7D, where the same three pairs move in the opposite direction. No exact author rank table was available.

<a id="fig-6C"></a>

### Figure 6C · VEGF interactions in HER2-low tissue

**Direction matches** · Article · PDF page 12

**Source data** · Table S5 contains ordered lists. Aggregating them for HER2-low disease gives smaller resistant rank numbers for all three vascular endothelial growth factor pairs. The final ranks are our calculations.

**Where to look** · Follow the three coloured lines from sensitive to resistant. They slope up in both images. VEGFA-FLT1 moves from 40 to 33. Smaller rank numbers appear higher on the axis.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_6C_paper.png"><img src="figure_comparisons/Figure_6C_paper.png" alt="Figure 6C · Park et al. · VEGF interactions in HER2-low tissue" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_6C_rerun.png"><img src="figure_comparisons/Figure_6C_rerun.png" alt="Figure 6C · Independent calculation · VEGF interactions in HER2-low tissue" width="100%"></a></td></tr></tbody></table>

| Interaction | Sensitive rank | Resistant rank | Rerun direction |
|---|---|---|---|
| VEGFA-FLT1 | 40 | 33 | More prominent |
| VEGFA-KDR | 38.5 | 31 | More prominent |
| VEGFB-FLT1 | 49 | 34 | More prominent |

**Interpretation** · The plot and the calculated direction agree. Compare S7C, where the same three pairs move in the opposite direction. No exact author rank table was available.

## Supplementary figures

<a id="fig-S1C"></a>

### Figure S1C · Where does a tissue fragment end?

**Unsuccessful attempt** · Supplement · PDF page 2

**Source data** · Table S1 lists 4 final fragments for B01. Our automated attempt generated 18 candidates before any manual review. The original splits and subsequent merges are missing.

**Where to look** · Look at the large green region spanning distinct strips on the right, and the many small pieces at the upper right. The paper shows successive stages of segmentation. Colours identify regions within each image. Matching a colour across images would imply a shared region label that we do not have.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S1C_paper.png"><img src="figure_comparisons/Figure_S1C_paper.png" alt="Figure S1C · Park et al. · Where does a tissue fragment end?" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S1C_rerun.png"><img src="figure_comparisons/Figure_S1C_rerun.png" alt="Figure S1C · Independent calculation · Where does a tissue fragment end?" width="100%"></a></td></tr></tbody></table>

**Interpretation** · We rejected these boundaries. The candidate count and the final count refer to different stages, and the specimen shown in S1C is unconfirmed. This failed reconstruction cannot establish an error in the published segmentation.

<a id="fig-S7A"></a>

### Figure S7A · The same EGFR weights in HER2-low tissue

**Pattern only** · Supplement · PDF page 9

**Source data** · Using the HER2-low rows of S3 with the same EGFR weights gives AREG a t statistic of 0.592, compared with 3.365 in 5B.

**Where to look** · The gold ring on the right identifies AREG near zero. The printed panel does not label it. Compare the far-right DUSP6 dot above zero (rerun t = 1.54) with its position below zero in 5B. STX19 is near the lower edge (t = -4.21).

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S7A_paper.png"><img src="figure_comparisons/Figure_S7A_paper.png" alt="Figure S7A · Park et al. · The same EGFR weights in HER2-low tissue" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S7A_rerun.png"><img src="figure_comparisons/Figure_S7A_rerun.png" alt="Figure S7A · Independent calculation · The same EGFR weights in HER2-low tissue" width="100%"></a></td></tr></tbody></table>

**Interpretation** · The cloud and labelled examples agree visually. The AREG callout is ours. Comparing the two estimates does not test the difference between groups.

<a id="fig-S7B"></a>

### Figure S7B · The wider HER2-positive ranking

**Unresolved** · Supplement · PDF page 9

**Source data** · Table S4 gives ordered inputs. Our resistant-selection rule yields 11 names. The paper shows 22 colour keys, but the labels cannot all be read reliably. We cannot establish which selection rule produced those keys.

**Where to look** · Several printed lines rise from about rank 200 to below 100. This indicates greater prominence, whereas the caption describes a reduction. The right chart colours our own selection. No one-to-one colour mapping is justified for this panel.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S7B_paper.png"><img src="figure_comparisons/Figure_S7B_paper.png" alt="Figure S7B · Park et al. · The wider HER2-positive ranking" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S7B_rerun.png"><img src="figure_comparisons/Figure_S7B_rerun.png" alt="Figure S7B · Independent calculation · The wider HER2-positive ranking" width="100%"></a></td></tr></tbody></table>

**Interpretation** · The caption and visible lines appear inconsistent. Our rule selects improvements by construction, so the rerun cannot independently settle the disagreement. The count difference alone does not establish that names were lost.

<a id="fig-S7C"></a>

### Figure S7C · VEGF interactions in HER2-positive tissue

**Caption conflict** · Supplement · PDF page 9

**Source data** · Table S4 contains ordered lists. Aggregating them for HER2-positive disease gives larger resistant rank numbers for all three vascular endothelial growth factor pairs. The final ranks are our calculations.

**Where to look** · Follow the three coloured lines from sensitive to resistant. They slope down in both images. VEGFA-FLT1 moves from 37 to 56. Smaller rank numbers appear higher on the axis.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S7C_paper.png"><img src="figure_comparisons/Figure_S7C_paper.png" alt="Figure S7C · Park et al. · VEGF interactions in HER2-positive tissue" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S7C_rerun.png"><img src="figure_comparisons/Figure_S7C_rerun.png" alt="Figure S7C · Independent calculation · VEGF interactions in HER2-positive tissue" width="100%"></a></td></tr></tbody></table>

| Interaction | Sensitive rank | Resistant rank | Rerun direction |
|---|---|---|---|
| VEGFA-FLT1 | 37 | 56 | Less prominent |
| VEGFA-KDR | 39 | 47 | Less prominent |
| VEGFB-FLT1 | 35 | 54 | Less prominent |

**Interpretation** · The S7 caption describes greater prominence in resistant HER2-positive tissue. Both the printed slopes and the Table S4 rerun show less prominence. This points to a caption conflict. Compare 6C for the reverse direction in HER2-low tissue.

<a id="fig-S7D"></a>

### Figure S7D · PDGF interactions in HER2-positive tissue

**Caption conflict** · Supplement · PDF page 9

**Source data** · Table S4 contains ordered lists. Aggregating them for HER2-positive disease gives larger resistant rank numbers for all three platelet-derived growth factor pairs. The final ranks are our calculations.

**Where to look** · Follow the three coloured lines from sensitive to resistant. They slope down in both images. PDGFA-PDGFRB moves from 22.5 to 25. Smaller rank numbers appear higher on the axis.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S7D_paper.png"><img src="figure_comparisons/Figure_S7D_paper.png" alt="Figure S7D · Park et al. · PDGF interactions in HER2-positive tissue" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S7D_rerun.png"><img src="figure_comparisons/Figure_S7D_rerun.png" alt="Figure S7D · Independent calculation · PDGF interactions in HER2-positive tissue" width="100%"></a></td></tr></tbody></table>

| Interaction | Sensitive rank | Resistant rank | Rerun direction |
|---|---|---|---|
| PDGFA-PDGFRB | 22.5 | 25 | Less prominent |
| PDGFB-PDGFRA | 42 | 55 | Less prominent |
| PDGFC-PDGFRA | 50.5 | 69 | Less prominent |

**Interpretation** · The S7 caption describes greater prominence in resistant HER2-positive tissue. Both the printed slopes and the Table S4 rerun show less prominence. This points to a caption conflict. Compare 6B for the reverse direction in HER2-low tissue.

<a id="fig-S8"></a>

### Figure S8 · Amphiregulin and response in another cohort

**Numerical match** · Supplement · PDF page 11

**Source data** · The measurements come from the separate chemotherapy cohort GSE163882. In HER2-positive tumours negative for ER and PR, the 18 pathological complete responses (pCR) and 8 residual disease cases (RD) match the caption. Raw AREG medians are 0.165 and 0.59 transcripts per million. The rank test gives p = 0.329946.

**Where to look** · The printed p = 0.33 agrees after rounding. The red RD box has the higher median. After applying log₂(1 + expression) the highest points are 3.53 in blue and 3.99 in red, consistent with the plot.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S8_paper.png"><img src="figure_comparisons/Figure_S8_paper.png" alt="Figure S8 · Park et al. · Amphiregulin and response in another cohort" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S8_rerun.png"><img src="figure_comparisons/Figure_S8_rerun.png" alt="Figure S8 · Independent calculation · Amphiregulin and response in another cohort" width="100%"></a></td></tr></tbody></table>

**Interpretation** · The test used raw expression. The plotted transformation is inferred and the repeated outlier symbols in the paper are not counted as additional observations. These are different patients from the main study.

<a id="fig-S13"></a>

### Figure S13 · How many bins survive quality filtering?

**Different denominators** · Supplement · PDF page 17

**Source data** · Table S1 gives specimen counts but no denominator for the published curves. With all deposited tissue bins as the denominator, only B06 among 11 eligible single-tissue slides reaches 90% at a cutoff of ten. This holds for both the plotting notebook’s rule (more than ten) and the Methods rule (at least ten).

**Where to look** · Look at the left end of every curve. The caption reports at least 90% retention for every sample. The dashed line marks that level on the rerun. B01 retains 128,991 of 702,244 bins (18.4%) under the strict rule.

<table><thead><tr><th>Park et al.</th><th>Independent calculation</th></tr></thead><tbody><tr><td width="50%"><a href="figure_comparisons/Figure_S13_paper.png"><img src="figure_comparisons/Figure_S13_paper.png" alt="Figure S13 · Park et al. · How many bins survive quality filtering?" width="100%"></a></td><td width="50%"><a href="figure_comparisons/Figure_S13_rerun.png"><img src="figure_comparisons/Figure_S13_rerun.png" alt="Figure S13 · Independent calculation · How many bins survive quality filtering?" width="100%"></a></td></tr></tbody></table>

**Interpretation** · Including bins with exactly ten counts cannot explain the full difference. The paper used sample-specific inputs. Until the original membership and denominator are known, a curve on one side cannot be matched by colour to a curve on the other.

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
