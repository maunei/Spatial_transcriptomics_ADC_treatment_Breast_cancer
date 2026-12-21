# From a breast biopsy to a published figure

Codex · 2026-12-20 20:39 EST · Montréal · Under human direction, with planning by Claude Science and independent review by agy. Project owner’s model labels are **Claude Sonnet 5.5 (high)** for Claude Science, **Codex GPT-6.3-Astra High** for Codex and **Antigravity/Gemini Neon (High)** for agy.

**How did Park and colleagues turn tissue into evidence about treatment resistance?** They combined clinical histories with measurements of where genes were expressed in each biopsy. The decisive step was linking every measured location to the right piece of tissue and every piece to the right clinical history. The public files preserve many measurements on either side of that step. They leave some of the links unspecified.

The clearest example is a slide carrying tissue from two people. One specimen was sensitive and the other resistant. We can open the slide, count RNA molecules and locate them on the image. Which counts should enter each response group? The archive names both specimens. It does not identify the owner of each location. A reliable answer requires the study team’s annotation.

This guide follows the authors’ scientific workflow as reconstructed from [the paper](https://doi.org/10.1016/j.xcrm.2026.103177), its [supplementary figures](https://ars.els-cdn.com/content/image/1-s2.0-S266637912600594X-mmc1.pdf), [deposited data](https://zenodo.org/communities/tdxd-visiumhd/records) and [published code](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/tree/aa6ec5a5a3299517f0303a2b1b691780457c41c2). We distinguish what the Methods describe, what the code actually reads and writes, and what our analysis could check. A **fundamental record** preserves something we cannot infer uniquely, such as whose tissue was mounted on a slide. A **derived file** records a calculation, such as the estimated tumour map. A derived file can be an essential input to the next script. Script numbers here belong to **Park and colleagues**. Our own job numbers appear in the [reproduction README](README.md).

[What the study team would need to supply](#essential) · [How the scripts fit together](#scripts) · [Where the supplementary tables enter](#tables) · [Figure comparisons](FIGURE_COMPARISONS.md)

<details><summary>Jump to a stage in the experiment</summary>

1. [Patients and biopsies](#step-1)
2. [Spatial counts](#step-2)
3. [Specimen links](#step-3)
4. [Cell maps](#step-4)
5. [Fragment measurements](#step-5)
6. [Genes and pathways](#step-6)
7. [Interactions](#step-7)
8. [Patient comparisons](#step-8)
9. [Other experiments](#step-9)

</details>

![The clinic supplies treatment labels and the experiment supplies spatial counts. The missing specimen and fragment assignments precede tumour maps, distance measurements, gene statistics and interaction lists.](figures/authors_workflow.png)

<a id="step-1"></a>

## 1. Start with the patient, then the specimen

Trastuzumab deruxtecan (T-DXd) combines an antibody directed against human epidermal growth factor receptor 2 (HER2) with a drug that can kill cells. Two tumours can have similar amounts of HER2 and still differ in how the drug reaches its target. How far must it travel from a blood vessel? Is the target concentrated in one patch or spread across the tumour? Are genes associated with releasing the drug expressed nearby? Could other signalling pathways help cells survive?

To ask these questions, the investigators needed two kinds of evidence for each biopsy. The treatment record tells them what happened to the patient. The tissue measurements tell them what was present in that particular specimen. A spatial map alone cannot establish response.

The study followed **13 patients** who contributed **20 specimens**. After quality exclusions, **18 specimens** contributed **46 analysed fragments**. The archive contains **16 slides** because some slides carried more than one specimen. A patient could contribute tissue at several times. Treating every fragment as a separate patient would overstate the number of independent observations.

| Unit | What it means here | Example from the study |
|---|---|---|
| Patient | A person with a treatment history | `Patient_1` contributed tissue at two times |
| Specimen | Material from a particular biopsy | `Patient_1_1` before treatment and `Patient_1_2` after progression |
| Slide | A physical support carrying sections for spatial profiling | B14 includes material from Patient 1 and Patient 3 |
| Core | A labelled tissue sample within the slide layout | The code distinguishes `C00` and `C01` on B14 |
| Fragment | A reviewed region used to calculate a tissue measurement | S1 gives four for `Patient_1_1` |
| Bin | One square of the spatial measurement grid | At the analysis resolution each side is 8 µm, or eight micrometres |

**There are two ways to organize the same material.** The clinical record follows patient → specimen. The spatial record follows slide → core → fragment → bin. The core-to-specimen key connects them. Patient 1 spans B01 and B14, while B14 contains material from two patients.

**How a response label arose.** The investigators classified pretreatment tissue as sensitive when patients had a complete or partial response or stable disease lasting more than six months. Pretreatment tissue from patients with primary refractory disease and tissue collected after progression on treatment entered the resistant group. A response label belongs to a specimen in this comparison. An individual patient can contribute to both groups.

### What the different measurements contribute

| Evidence | Observation | Use in the paper |
|---|---|---|
| Clinical follow-up | Treatment dates or intervals, response, progression and follow-up | Group assignment in Figure 1A and progression-free survival in 1B |
| Routine immunohistochemistry (IHC) | Protein staining for HER2, oestrogen and progesterone receptors | Clinical groups, specimen scores and additional adjustment |
| Silver in situ hybridization (ISH) | HER2 gene copies and the ratio to a chromosome 17 reference probe (CEP17) | Amplification measurements in Figure 1C |
| Haematoxylin and eosin (H&E) microscopy | Tissue architecture in the section used for spatial profiling | Registration and visual inspection of the inferred cell maps |
| Multiplex IHC on separate sections | Several protein markers and nuclei imaged together | A second way to measure the relationship between tumours and vessels in Figure 4 |

The clinical HER2 classification, the HER2 protein stain, the number of gene copies and the local abundance of *ERBB2* RNA answer different questions. *ERBB2* is the gene encoding HER2. Counting RNA does not recover a pathology score. In Figure 1A, for example, the clinical group and the staining score of a particular specimen can legitimately have different colours.

<details><summary>Why the same workbook supports a direct test in Figure 1C and only a scenario in Figure 1B</summary>

S1 (`mmc2.xlsx`) contains individual response labels in column Q, copy numbers in V and ratios in X. The 9 sensitive and 6 resistant observations include repeated specimens from the same patient. We can group the observations and run the two-sided Mann–Whitney tests. Our probabilities are 0.775624 for the ratio and 0.606993 for copy number. They round to the printed 0.776 and 0.607. Verification of how a pathologist obtained those measurements would require the original readings or images.

A Kaplan–Meier survival curve needs both a time and an event indicator. Two patients observed for the same time can affect the curve differently if one progresses while the other is last observed without progression. S1 omits the original event flags. Guided by 1B, we treated recorded progression as an event and treated ongoing treatment and the pneumonitis stop as censored. This gives the plotted medians of 23.0 and 5.5 months after rounding. The 20.5 months in the text remains unexplained. Only the original event records, analysis population and reporting rule could settle the discrepancy.

</details>

<a id="step-2"></a>

## 2. What the spatial experiment produced

The team selected preserved breast cancer tissue, checked RNA quality and imaged 5 µm sections stained with H&E. The Visium high-definition (HD) assay used the CytAssist instrument, a probe panel and sequencing on an Illumina NovaSeq. The section thickness of 5 µm and the width of an 8 µm square on its surface describe different dimensions.

A spatial barcode identifies a location. A unique molecular identifier (UMI) helps count captured molecules without counting multiple copies of the same tagged molecule as independent observations. Space Ranger 3.0.1 aligned reads and counted expression at spatial positions. The paper describes manual registration in Loupe, which connects grid positions to the image.

**The most useful public starting point is the count matrix with its barcode and coordinate files.** The matrix and the aligned read file are both derived from sequencing. They become starting material for later analyses. A reader starting here can study spatial expression without repeating alignment. A reader auditing the original alignment would need information from an earlier stage.

### Open a real archive

Take [`Patient_1_1.tar.gz` on Zenodo](https://doi.org/10.5281/zenodo.18603581), slide B01. In a Space Ranger output folder, look under `binned_outputs/square_008um/` for the matrix and its spatial coordinates. The [archive inventory](config/slides.tsv) maps every slide to its record and filename.

| Deposited file | What one reads from it | What it cannot establish on its own |
|---|---|---|
| `filtered_feature_bc_matrix.h5` | Counts indexed by gene and barcode | Which bins the authors ultimately included in a fragment |
| `filtered_feature_bc_matrix/matrix.mtx.gz`, `features.tsv.gz` and `barcodes.tsv.gz` in that folder | Sparse counts with separate lists naming the rows and columns, an alternative representation of the matrix | Which cell types contributed the RNA |
| `spatial/tissue_positions.parquet` | Barcode, tissue flag, grid row and column, image position | Core identity and final reviewed fragment assignment |
| `spatial/scalefactors_json.json` and the slide images `tissue_hires_image.png` and `tissue_lowres_image.png` | How to draw measurements over tissue at different image scales | Treatment history or the pathologist’s decisions |
| `metrics_summary.csv` | Run-level quality measures | Which cells or fragments later entered a statistical model |
| `possorted_genome_bam.bam` | Reads after alignment, in a binary alignment file | A complete record of the initial sequencer output and manual registration |

Our inventory of 16 archives found an aligned BAM file in each, no files named as FASTQ sequencing reads and no AnnData (`.h5ad`) objects. The paper refers to raw sequencing data. This inventory describes what we could identify in the inspected archives. An original read-level rerun would call for the original sequencing files or a verified equivalent, library and barcode metadata, reference versions and the exact registration inputs. These are unnecessary for beginning at the deposited counts.

<details><summary>Worked example · What can we measure today on B01?</summary>

For each retained barcode we can retrieve the count for *ERBB2* and add the counts across the slide. With the Methods threshold of at least ten total counts per bin, we obtained the following values. They are our calculations from the deposited data.

| Scope | Retained bins | Total counts across genes | ERBB2 counts | ERBB2 counts per million |
|---|---:|---:|---:|---:|
| B01, all retained bins | 130,966 | 13,620,760 | 3,836 | 281.629 |

Divide the ERBB2 count by the total count and multiply by a million. The result in `results/08_spatial/whole_slide.csv` includes multiple tissue fragments and cell types. To get the four tumour measurements for this specimen, we must know which bins belong to each fragment and which of those were designated tumour. Both the numerator and denominator would change. Dividing the slide result by four cannot recover those measurements.

</details>

<a id="step-3"></a>

## 3. Which piece of tissue did each count come from?

Here is the practical obstacle. These are real records from S1 matched to the deposited archive names. The last column gives the number of fragments reported by the authors.

| Specimen | Slide | Collection | HER2 | Response | Fragments |
|---|---|---|---|---|---|
| `Patient_1_1` | B01 | Pre T-DXd | Low | Sensitive | 4 |
| `Patient_1_2` | B14 | Post T-DXd | Low | Resistant | 2 |
| `Patient_3` | B14 | Pre T-DXd | Low | Sensitive | 4 |

Open `Patient_1_2-Patient_3.tar.gz`. Both specimens on B14 belong to the HER2-low group. One is resistant, the other sensitive. Notebook 2 separates `core_name` values `C00` and `C01` and uses `orig_cluster` within each. The two specimen names in the archive filename cannot tell us which barcodes constitute each core or reliably link each core to a specimen. Assigning names by their order in the archive could reverse the comparison.

This matters beyond one slide. B13–B16 each contain two specimens. Every resistant HER2-low specimen is on a shared slide. Dropping all shared slides would remove an entire arm of that comparison.

### Quality control comes before the final fragment table

The team filtered sparse bins and normalized expression with Scanpy. Figure S13 concerns the fraction of bins that survive filtering. Its denominator is the original set of bins in each tissue under consideration. Once we receive only retained bins, even a perfect final fragment label cannot tell us how many bins were discarded.

The Methods retain bins with **at least ten** total counts. Notebook 1 tests **more than ten** at that cutoff. Across the deposited matrices, including excluded material, 96,238 bins lie exactly at ten. We tested both rules. Neither recovered the reported retention pattern using all deposited tissue bins as the denominator. We need the original pre-filter core membership to compare like with like.

### A count of fragments does not locate their boundaries

The Methods describe density-based clustering of spatial positions with HDBSCAN, selection of elongated regions, tracing their boundaries and splitting at changes in curvature. Curvsplit is listed as software. Notebook 2 starts after initial labels exist and records several choices about which pieces to keep or combine.

On B01 the code keeps candidate subclusters 2, 3, 4, 5, 6, 9 and 10 where present. It combines 3 with 2 and 5 with 4. We can read these instructions, but the number 3 has meaning only if we have the same original cluster map. A fresh run may give the same physical region a different number. The list of allowed labels also cannot establish which labels actually occurred.

Our exploratory split on B01 produced 18 candidates. Some distinct strips were joined and other regions split too finely. The authors report four final fragments after review. Those are different stages. We rejected the attempted boundaries. Forcing the count to four would still leave many possible maps.

<details><summary>What a useful annotation delivery would contain</summary>

One de-identified table could hold many of the links. The same information in several linked files would work equally well. The fields below describe a proposed delivery. They do not imply that the authors used these exact column names.

| Record | Minimum information | Why it matters |
|---|---|---|
| Each location **before** the count cutoff | Slide or capture area, resolution, barcode, core, eligible for the original denominator, retained or excluded and why | A barcode can recur on another slide. Count curves require the excluded locations too. |
| Tissue ownership | Slide and core to specimen, patient, collection time and clinical group | Resolve shared slides without using expression patterns as a guess |
| Fragment history | Original cluster, subcluster, final fragment or exclusion, reviewed splits and merges | Recover final boundaries and, where needed, rerun the published merge instructions |
| Analysis identity | Final fragment to `batch`, `sample_id`, biological patient, paired specimens and interaction-list row | Identify the units entering a repeated-measures model and the two ranking stages |
| Region choices | Any manually selected fields, exclusions or masks and their coordinate system | Recreate examples and human decisions that a count matrix cannot encode |

For a new analysis the final labels may suffice. To reproduce how the original team chose those labels, the earlier labels and review history matter too. The team could also supply spatial polygons with transforms and a precise rule for assigning bins on boundaries.

</details>

<a id="step-4"></a>

## 4. From gene counts to a map of cells

The spatial experiment estimates RNA abundance in small squares. A square can sample part of a cell or material from several cells. To locate likely cancer cells and blood vessels, the team needed a way to interpret the mixture.

**Why use an outside dataset?** Wu and colleagues’ [GSE176078 breast cancer atlas](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078) supplies examples of expression in known cell types. Park’s biopsies supply the measurements being classified. The atlas has no role in deciding whether a patient responded to T-DXd.

The Methods describe TACCO, an annotation method that uses optimal transport to estimate a mixture of reference profiles at each bin. The nine groups were malignant, normal epithelial, cancer-associated fibroblast, perivascular-like, T, B, plasma, myeloid and endothelial cells. An estimated fraction is evidence about composition. Even a high endothelial fraction does not directly measure blood flow.

| Transformation | What the investigators would have after this step | Where the step appears |
|---|---|---|
| Compare spatial RNA with reference profiles using `tacco.tl.annotate` | A set of estimated cell fractions per bin | Methods. Notebook 3 expects `tacco_annotation` and per-bin values to exist already. |
| Inspect maps against H&E | A check that estimated cell types agree with visible anatomy | Methods. Specific review decisions are unavailable. |
| Apply a missing-value-aware median filter over a 3 × 3 neighbourhood | A smoother intensity map for each cell type | Notebook 3 writes `*_filtered` fields |
| Apply Otsu’s threshold separately to tumour and endothelial intensities | A yes/no map, called a mask, for each area | `processing.py`, called from notebooks 4 and 5 |
| Shrink the mask by binary erosion and retain the removed rim | Boundary bins, used as reference points for distances and surrounding regions | `processing.py` |

The distinction matters for **Figure 1D**. We can calculate a new map from experimental B01 counts and the same public atlas. We cannot identify the published field precisely or verify its final cell assignments. Our B01 map supports a demonstration of the distance calculation in 3A. It contributes no measurements to our clinical, pathway or interaction comparisons.

<details><summary>Why converting the Zenodo files to AnnData is only the first step</summary>

An AnnData file (`.h5ad`) stores a matrix together with information about the observations and genes. In this analysis each observation is a bin. `X` can hold expression, `obs` can hold labels such as `core_name` and `batch`, `obsm` can hold coordinates or a set of cell-type estimates, and `layers` can preserve counts separately from transformed expression.

It is straightforward in principle to join a deposited count matrix to its positions by barcode. That creates an object with counts and positions. A field such as `obs['subcluster']` requires additional work or the original assignments. A field such as `obsm['tacco_annotation']` requires cell-type inference. The file extension tells us nothing about which of those decisions have already been made.

</details>

<a id="step-5"></a>

## 5. What can be measured once the map exists?

Take one reviewed fragment. Keep its original counts, calibrated coordinates and tumour and vessel masks together. Each question below uses a different part of that information. Repeating the calculation for each fragment produces one row per fragment for many of the paper’s graphs.

### How much ERBB2 is expressed in the tumour? · Figures 2B–C and 5F

Select tumour bins. For each gene, sum its original counts across those bins. Divide by the total counts for all genes in those same bins, multiply by one million and take the natural logarithm of one plus that value. This creates a **pseudobulk** profile, a single expression summary for the tumour region of this fragment. It is a pool of counts from selected locations within a specimen.

Notebook 4 writes `pseudobulk_cancer.csv`. Its ERBB2 values supply the target-expression comparison. The authors report higher tumour ERBB2 expression in HER2-positive than in HER2-low tissue. Within the positive group, resistant fragments had lower expression than sensitive ones. The same operation on amphiregulin (AREG) supplies the fragment values for Figure 5F. The authors report higher tumour AREG expression in resistant HER2-positive fragments. The complete matrix later feeds differential expression. **The matrix is absent from the release.** We could calculate a new one with reliable fragment assignments and reconstructed tumour masks.

### Is expression concentrated or dispersed? · Figures 2D–F, S3 and S14

Imagine moving high ERBB2 counts from one corner of a tumour into scattered sites while keeping the total constant. The pseudobulk number stays the same. The neighbours of each high-count bin change. That is why an expression table alone cannot reproduce the spatial statistics.

Notebook 4 uses Squidpy to construct a grid neighbourhood requesting four neighbours and calculate Moran’s I and Geary’s C. Moran’s I describes how similar nearby values tend to be. Geary’s C emphasizes differences between neighbours. Park and colleagues report lower Moran’s I and higher Geary’s C in sensitive tissue, consistent with greater dispersion. They include tumour ERBB2 abundance in the statistical model because clustering can depend on overall expression.

The notebook writes `results_df_spatial.csv` with fields including `bulk_her2`, `moran_i` and `geary_c`. The original fragment rows are unavailable. Notebook 4 puts a fragment label in `sample_id` here, whereas later code needs both `batch` and a grouping identifier. The [script guide](#scripts) explains why this matters.

### How far is each tumour location from the nearest vessel? · Figures 3A–B and S4

Notebook 5 converts coordinates to micrometres and uses a spatial search structure called a k-d tree. For each tumour bin it finds the closest vessel-edge bin in the same region. Averaging these shortest distances gives `dist_cancer_area`. The notebook also calculates distances for the tumour edge and ERBB2-expressing tumour bins. It adds measurements to the spatial table and writes `results_df_spatial_vessel.csv`.

The authors report greater distances in resistant tissue. To test this, one needs the distance for each fragment and the correct grouping of fragments within patients. A single pooled average is insufficient.

| Our B01 exercise | Result |
|---|---:|
| Retained bins used together | 130,966 |
| Bins classified as tumour | 52,780 |
| Bins classified as vessel edge | 24,516 |
| Mean distance to the nearest vessel edge | 10.750 µm |

These are new calculations from `results/10_pilot/pilot.json`. Pooling the slide changes the distribution used to set thresholds and can put a nearest vessel on another tissue strip. The exercise checks the calculation. It cannot verify an author measurement for any one fragment or the resistance effect.

### Where might the linker be cleaved? · Figures 3C–D and S5

The investigators asked whether regions expressing ERBB2 overlap regions expressing the genes for cathepsin B (*CTSB*) and cathepsin L (*CTSL*). These genes are relevant to releasing the drug from its linker. The Methods describe aggregating the measurements onto a coarser 55 µm grid and using STopover to identify connected regions of expression. Notebook 7 switches its input directory before reading the data. See the [script guide](#scripts) for the unresolved grid choice.

Notebook 7 counts locations in overlapping ERBB2 and cathepsin regions. The code divides by the size of the selected analysis area, with a zero result when no ERBB2 component is present. It adds `prop_CTSB` and `prop_CTSL` to the preceding table and saves `results_df_spatial_vessel_linkerenz.csv`. The authors report reduced overlap in resistant HER2-low tissue. RNA overlap is indirect evidence about where cleavage might occur. Enzyme activity was not measured by this calculation.

### Where might the released drug accumulate? · Figures 3E–F, S5 and S15

The team used TME-PK, a pharmacokinetic model from Portrai. It represents transport from vessels, binding, uptake, release and clearance. Gene expression supplies proxies for quantities such as target and enzyme abundance. The reported tumour-to-non-tumour ratio compares predicted concentrations near the tumour boundary, using a 55 µm surrounding region. That distance and the 55 µm grid spacing above serve different purposes.

The paper reports a lower predicted ratio in resistant HER2-low tissue. **This is a simulation result.** The Visium instrument did not measure concentrations of released drug. Notebook 8 calls `pbpk_st.PBPKSimulation_ADC`. The public code lacks the complete engine. Even a perfect fragment map cannot reproduce this branch without the implementation or a complete independently usable specification.

<a id="step-6"></a>

## 6. How a derived table becomes the next analysis input

### From each fragment to each gene · Table S3

Start again at `pseudobulk_cancer.csv`. Link each fragment to its patient, response and HER2 group. Within each HER2 group, R script 9 uses **limma** to compare resistant with sensitive tissue. It estimates correlation among repeated observations using `duplicateCorrelation`, fits a linear model and applies empirical Bayes moderation to stabilize the gene-level estimates. A positive effect is higher modelled expression in resistant tissue.

The analyst running this script must know which columns belong to the same patient. Otherwise the model may treat correlated tissue fragments as independent observations. The script reads group labels from `results_df_spatial_vessel_linkerenz.csv`. The overlap and distance values themselves are unnecessary for this gene comparison. The file is also serving as a metadata table.

At this point the unit reported in the table changes. The input contained **a profile for each fragment**. S3 contains **one result per gene per HER2 group**. It includes estimated differences, t statistics, p-values and adjusted p-values for 18,085 genes per group. Many different collections of fragment measurements could yield very similar statistics. S3 cannot be inverted to recover the original specimens.

### From each gene to each pathway · Figures 5A–B and S7A

Do many genes change together in a way associated with a particular signalling pathway? The team combined the gene t statistics with public PROGENy weights using a multivariate linear model in decoupleR. The R code specifies the top 500 targets per pathway. Each pathway is evaluated alongside the others. The Benjamini–Hochberg procedure adjusts the pathway p-values across the pathways in each comparison.

The authors highlight increases in phosphoinositide 3-kinase (PI3K) and epidermal growth factor receptor (EGFR) pathway activity in resistant HER2-positive tissue. The same workbook plays three roles. Here is what we could check without access to the original tumour profiles.

| Question | Input from S3 (`mmc4.xlsx`) | What we computed or read independently | What counts as agreement |
|---|---|---|---|
| Was the gene-level adjustment applied as described? | Gene p-values in E and group in H | Recalculate adjusted values within each group | Compare with F. All 36,170 differences were below 10⁻¹⁰. |
| Do the pathway scores resemble Figure 5A? | Gene in A, t statistic in D, group in H | Join public weights and fit the pathways | All 28 positions agree within 0.1 score units of our readings of the figure. The order agrees too. |
| Can we locate the labelled genes in 5B? | The same gene names and published t statistics for the positive group | Pair each t statistic with its public epidermal growth factor receptor (EGFR) weight | All 10 individually readable points agree. DUSP4 is in a close pair. CDKN1B is obscured by its label. |

Take **AREG** as an example. S3 row 121 gives a positive-group t statistic of 3.365. The public EGFR weight is 3.888. These are the vertical and horizontal coordinates in 5B. By contrast, the boxes in 5F require each fragment’s AREG expression. We can explain the position of the labelled point in 5B while remaining unable to redraw 5F from its underlying measurements.

Our [restricted-input test](tests/check_s3_inputs.py) omitted the gene effect sizes and all gene p-values from the fitting routine. The 28 pathway rows and 950 EGFR coordinate rows across both groups were unchanged. This establishes which columns the calculation needs. It leaves the original fragment selection and the limma fit unverified. For the labelled comparison see [Figure 5B in the gallery](FIGURE_COMPARISONS.md#fig-5B).

<details><summary>Why an Excel date matters for a gene-level comparison</summary>

Some gene symbols were stored as dates in S3. The measured panel supports repairs for 20 of 28 date cells. March 1 can represent MARC1 or MARCH1, and March 2 can represent MARC2 or MARCH2. The remaining eight rows retain distinct unresolved identifiers. An unconverted export with stable gene identifiers would settle their identities. Neither candidate pair appears in the pathway network we used. The uncertainty still matters when attributing the gene statistics themselves.

</details>

<a id="step-7"></a>

## 7. From tumour boundaries to predicted communication

Consider a cell that produces a signalling molecule, the ligand, and another cell that expresses its receptor. The spatial question is whether compatible expression occurs close enough for signalling to be plausible. A ranked prediction cannot establish that the cells exchanged a signal.

**First produce a list for each fragment.** The Methods describe selecting bins within 10 µm of the tumour boundary. Notebook 10 uses COMMOT with the CellChat database of potential ligand–receptor pairs. The paper describes a maximum interaction distance of 50 µm. The code uses a cutoff of 75 in the stored coordinates for the boundary and 50 for communication. The original input object is missing, so the conversion to physical distances remains uncertain. See the [script guide](#scripts). It orders entries by the number of stored nonzero connections, including pathway summaries, and writes `commot_ranked_result.csv`.

**Then combine the lists.** Tables S4 and S5 contain 4,932 ordered entries across 46 lists. They preserve what ranked where within each list. They omit the individual spatial connections and the original `batch` keys. For example, several rows for the same patient and response can start with the same interaction. Matching a row back to its tissue using just that first name would be unreliable.

R script 10 uses Robust Rank Aggregation twice. It first combines lists grouped by `sample_id`, then compares rankings in resistant and sensitive tissue within each HER2 group. A smaller rank means greater prominence. The script selects names that improve in rank, have an aggregation score below 0.05 in resistant tissue and at least 0.05 in sensitive tissue.

| Published display | Starting point for our check | Finding |
|---|---|---|
| Figure 5D, HER2-positive | S4 (`mmc5.xlsx`) | 6 of the 8 highlighted names in our first eight. PSAP and PSAP–GPR37 improved in rank but missed the score cutoff. |
| Figure 6A, HER2-low | S5 (`mmc6.xlsx`) | Both sets of highlighted names agreed, 25 in total. Just 3 remained selected in every run omitting one patient. |
| Figures 6B–C and S7C–D | The same ordered lists | The selected vascular and platelet-derived growth factor pairs move up in the low group and down in the positive group. The latter agrees with the lines but conflicts with the supplementary caption. |

We grouped lists by patient **and response** before combining patients. This is an assumption because the original grouping key is missing and one patient can contribute both kinds of specimen. Changing the order of tied entries can change the selection. The comparisons check the later ranking procedure. They leave the original predictions and the exact tissue supporting each connection unverified.

Figures 5E and 5G, 6D–E and S10 also ask which cells might be sending or receiving signals. Figure 5F is the separate pseudobulk comparison. Those questions need the underlying expression, cellular assignments and selected regions. A list of interaction names alone loses that information. The published notebook calls `analyze_interaction` without supplying its definition.

<a id="step-8"></a>

## 8. From fragments to patient comparisons

One patient with four fragments contributes four points to some plots. Those points may resemble each other more than four observations drawn from different patients. For comparisons of fragment measurements, Park and colleagues describe **generalized estimating equations (GEE)**. Their Gaussian model with an identity link estimates a difference on the original measurement scale. An exchangeable correlation structure allows observations in the same group to be correlated.

Notebook 11 gives a concrete vessel-distance example. It compares `dist_cancer_area` by `clinical_type`, grouped by `sample_id`. Its input is the combined fragment table. The figure legends describe within-patient correlation, and the Methods also discuss fragments within slides. One cannot settle the grouping by reading the variable name. The B14 example shows why slide, patient and fragment identifiers should all be preserved separately.

Three further analyses reuse the same measurements.

- **Figure 7** follows paired specimens for patients 1, 6 and 11. To reconstruct a percentage change one needs the original choice of specimens, the fragment summaries at each time, how they were combined and which value was the denominator. The modelled payload measure also requires the simulation.
- **Figure S11** compares immune composition in tumour and surrounding regions. It needs the cell mixtures and the region definitions used to summarize them.
- **Figure S12** excludes `Patient_6_3`, `Patient_8_3` or both after long intervals and intervening treatment. The exclusions are stated. Repeating the fits requires the rows that remain after each exclusion.

<a id="step-9"></a>

## 9. Separate experiments that a spatial annotation file cannot replace

### A second measure of vessel proximity · Figure 4 and Table S2

The team used multiplex immunohistochemistry on separate 4 µm sections. A pathologist chose regions of interest. After imaging, the inForm software used nuclear staining to segment cells. The investigators used CD31 to identify endothelial cells lining vessels and cytokeratin (CK) to identify tumour cells. Each cell has an image position and a phenotype.

| Question | Spatial transcriptomics, Figure 3 | Multiplex staining, Figure 4 |
|---|---|---|
| Where does each distance start? | Each bin classified as tumour | Each CD31-positive endothelial cell |
| Where does it end? | Nearest estimated vessel edge | Nearest CK-positive tumour cell centre |
| What is plotted? | Mean across tumour bins in a fragment | Median across endothelial cells in a region |
| What identifies a cell type? | Mixture estimated from RNA | Protein markers in a stained image |

Imagine a vessel near one end of a large tumour. Endothelial cells can all be near a tumour cell, while many tumour bins are far from that vessel. Even flawless measurements need not give the same distance in the two experiments.

The paper reports a region-level Mann–Whitney p-value of 0.006 across 65 regions from ten patients. S2 (`mmc3.xlsx`) also describes subsampling and repeated-measures models. Dividing each published coefficient by the corresponding standard error and evaluating a two-sided normal probability reproduces all four reported model probabilities after rounding. The original 65 individual values are unavailable, so we cannot repeat the region test, resampling or model fits. S6 (`mmc7.xlsx`) records reagents and dilutions. It cannot supply cell locations.

### Independent evidence about resistance

| Study question | Measurement and method | Can a reader start at the observations? |
|---|---|---|
| Does the vessel and payload pattern recur in another trial? · S6 | The independent ESPERO cohort contributed 34 fragments. The supplement compares vessel distances and predicted payload ratios by response. | The main archives do not supply this cohort. We would need its spatial data and clinical key. The payload comparison also needs the model. |
| Does AREG differ by response in another breast cancer cohort? · S8 | [GSE163882](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE163882) is a public bulk expression dataset from patients receiving chemotherapy before surgery. We selected HER2-positive, oestrogen- and progesterone-receptor-negative cases and compared raw expression ranks. | Yes. We recovered 18 complete responses and 8 residual disease cases. Our p-value of 0.329946 rounds to 0.33. This cohort cannot establish a T-DXd-specific effect. |
| Does exposure to AREG change the cell-line response to T-DXd? · S9 | The authors measured plate absorbance as a cell-viability readout, fitted nonlinear dose–response curves and compared half-maximal inhibitory concentrations using an extra sum-of-squares F test. | The plot lacks the original replicate readings, treatment layout and controls. Neither patient biopsies nor S3 can recover those measurements. |

The two external public datasets have different purposes. GSE176078 supplies cell identities for the main spatial experiment. GSE163882 supplies independent observations for the separate S8 comparison. Neither supplies the ESPERO samples.

<a id="essential"></a>

## 10. What could only the study team or its collaborators supply?

**The most valuable item for the main spatial analysis is the original location-to-specimen and fragment map, including exclusions.** The information could be delivered in several linked files or a single table. “Fundamental” here means that a reader cannot uniquely recover the actual observation or decision from the public materials we inspected. Even a computationally derived boundary can contain an unrecoverable human decision.

| Priority for the question being asked | Original record or decision missing from the inspected release | What it would allow |
|---|---|---|
| 1. Main spatial study | Pre-filter bin membership, core-to-specimen key, reviewed fragment assignments, inclusion decisions and the link to clinical and analysis identifiers | Start from the deposited counts and define the correct tissue units, including the shared slides. Earlier cluster IDs and merge decisions would also allow an audit of the segmentation. |
| 2. Clinical and longitudinal comparisons | De-identified follow-up times with event or censoring flags, exact analysis population, patient grouping, specimen selection and aggregation rules | Refit survival curves and verify paired and repeated-measures analyses |
| 3. Multiplex pathology | Original multichannel images, channel and scale information, selected region boundaries, exclusions and specimen identifiers | Repeat cell segmentation, marker calls and regional distances. A cell export would let us start after segmentation. |
| 4. ESPERO validation | The independent spatial measurements with their coordinates, sample annotations and outcome groups | Repeat the independent tissue analysis in S6 |
| 5. Cell-viability experiment | Plate-level readings, blanks, controls, concentrations, treatment groups and replicate identities | Reconstruct individual responses and refit the curves in S9 |
| 6. Routine pathology audit | Original HER2, hormone-receptor and ISH images or instrument records, counted fields and reviewed scores | Verify how S1 observations were obtained. S1 already suffices to repeat the two Figure 1C tests. |

**One separate software requirement** is the TME-PK engine, version, parameterization and preprocessing choices, or a complete mathematical specification. This is needed for the modelled drug results even if every biological measurement is available. Starting from the deposited Space Ranger outputs avoids having to reprocess the sequencing reads. The clinical event flags are needed for survival analysis and do not enter the spatial maps.

### Which derived files would still be worth obtaining?

| File or information | What one could verify by starting there | What would remain unchecked |
|---|---|---|
| Annotated `.h5ad` objects with cell fractions, masks and fragment IDs | Fragment measurements from the authors’ selected tissue | How cells were classified and regions selected |
| `pseudobulk_cancer.csv` and an explicit patient and fragment key | Gene models, the statistics in S3 and the pathway analysis | Which bins were pooled and whether the masks were appropriate |
| `results_df_spatial_vessel_linkerenz.csv` and the model specifications | Many statistical comparisons of expression, spatial structure, distances and overlap | Derivation of each measurement from the underlying tissue |
| COMMOT matrices, `commot_ranked_result.csv` and the list-to-fragment key | Ordering, aggregation and attribution of predictions to tissue | Original tissue selection and the biological validity of inferred interactions |
| Cell centroids, marker calls and region membership from inForm | Recompute nearest-neighbour distances and region summaries | Cell detection and staining interpretation from the images |

A new implementation could estimate most of these derived quantities once the original units are known. The authors’ own outputs would make excellent checkpoints. Exact agreement still depends on choices such as image registration, reference versions, units, filtering order, masks and missing-value handling. Calling a file “an input” only says where a particular program starts.

<a id="scripts"></a>

## 11. Reading the authors’ repository in dependency order

The [authors’ README](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/tree/aa6ec5a5a3299517f0303a2b1b691780457c41c2) describes numbered steps. The files below link to the exact revision we inspected. An output filename is a name found in the code. Its presence in a script does not mean the authors deposited the resulting file or that the script runs unchanged. Paths are abbreviated relative to their `data/` directory.

### From slides to fragment measurements

| Authors’ file | Input it expects | Method and output |
|---|---|---|
| [`1_Quality control and filtering.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/1.Quality%20control%20and%20filtering/1_Quality%20control%20and%20filtering.ipynb) | `clinical.csv` and `h5ad/{sample}.h5ad` with `core_name` and `total_counts` | Split by core and plot count retention in `ratio_counts_by_cutoff.png`. This notebook does not create the annotated inputs for the next steps. |
| [`3_median_filtering.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/3.Segmentation%20of%20tumor%20cells%20and%20vessel%20area%20in%20spatial%20transcriptomic%20data/3_median_filtering.ipynb) | `h5ad_segmented/*_segmented.h5ad` with cell-type estimates | Smooth cell maps and write `h5ad_segmented_mf/*_mf.h5ad`. The segmentation and TACCO calls must already have happened. |
| [`2_Tissue fragment and segmentation.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/2.Tissue%20fragment%20and%20segmentation/2_Tissue%20fragment%20and%20segmentation.ipynb) | The filtered objects from 3 plus existing cluster and core labels | Review and combine labels into `batch`. Writes `h5ad_batch/` objects by slide or core. An object can contain several fragments. |
| [`processing.py`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/3.Segmentation%20of%20tumor%20cells%20and%20vessel%20area%20in%20spatial%20transcriptomic%20data/processing.py) | Per-bin intensities and grid coordinates | Defines `find_cell_areas` and `select_specific_cell`. Adds mask and edge labels or selects cells for downstream notebooks. |
| [`4_Cancer_area_detection_and_Spatial_autocorrelation.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/4.Spatial%20autocorrelation%20of%20HER2%20expression%20in%20cancer%20cell%20areas/4_Cancer_area_detection_and_Spatial_autocorrelation.ipynb) | `h5ad_batch/` and prepared `clinical.csv` | Pool tumour counts, calculate neighbourhood statistics and write `pseudobulk_cancer.csv`, `h5ad_cancer/` and `results_df_spatial.csv` |
| [`5_Calculate the cancer vessel diatance.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/4.Spatial%20autocorrelation%20of%20HER2%20expression%20in%20cancer%20cell%20areas/5_Calculate%20the%20cancer%20vessel%20diatance.ipynb) | `h5ad_batch/` plus `results_df_spatial.csv` | Measure distances and write `results_df_spatial_vessel.csv` |

### Coarse grids, overlap and drug modelling

| Authors’ file | Input it expects | Method and output |
|---|---|---|
| [`Generate_55um_pseudovisium.py`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/6.Mathematical%20modeling%20of%20antibody-drug%20conjugates%20payload%20distribution/Generate_55um_pseudovisium.py) | `h5ad_segmented_mf/`, including core and cluster labels | Aggregate spatial data onto a 55 µm grid and write `h5ad_55um_merged/sp_grid_*.h5ad` |
| [`8_PBPK_55um.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/6.Mathematical%20modeling%20of%20antibody-drug%20conjugates%20payload%20distribution/8_PBPK_55um.ipynb) | `h5ad_55um_merged/` and the separate `pbpk_st` module | Simulate drug distribution by subcluster and write `h5ad_pbpk_55um_subcluster_endo/PBPK_ADC_*.h5ad` |
| [`6_Tissue fragment and segmentation.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/5.Detection%20of%20HER2%20and%20cathepsin%20gene%20colocalization%20areas/6_Tissue%20fragment%20and%20segmentation.ipynb) | `h5ad_pbpk_55um/sp_grid_*_mf_pbpk_her2.h5ad` | Prepare labelled coarse-grid fragments in `h5ad_batch_55um/`. The expected filenames differ from those written by 8. |
| [`7_stopover_pseudovisium.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/5.Detection%20of%20HER2%20and%20cathepsin%20gene%20colocalization%20areas/7_stopover_pseudovisium.ipynb) | Tissue objects and `results_df_spatial_vessel.csv` | Compute STopover overlap and write `results_df_spatial_vessel_linkerenz.csv`. Verify the active directory before interpreting the resolution. |

### Gene models, interactions and statistics

| Authors’ file | Input it expects | Method and output |
|---|---|---|
| [`9_pseudobulk_cancer_decoupler.R`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/7.Differential%20expression%20gene%20analysis%20and%20Pathway%20activity%20inference/9_pseudobulk_cancer_decoupler.R) | Gene-by-fragment expression and group labels from `results_df_spatial_vessel_linkerenz.csv` | limma writes `DEG_results_HER2_positive.csv` and `DEG_results_HER2_low.csv`. The combined gene export is `Supplementary_table2.csv`. The gene results correspond to published **S3**. |
| [`10_commot.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/8.Ligand-receptor%20analysis%20in%20peritumoral%20areas/10_commot.ipynb) | `h5ad_fragment/` with tumour-edge labels, then the combined fragment table | Infer communication, save `commot_result_sub/` objects and write `commot_ranked_result.csv` |
| [`10_commat_rra_result.R`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/8.Ligand-receptor%20analysis%20in%20peritumoral%20areas/10_commat_rra_result.R) | `commot_ranked_result.csv` with row identifiers and the combined fragment table | Combine ranks within `sample_id` and then across groups. Draw interaction plots. |
| [`11_statistical_anslysis.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/9.Statistical%20analysis/11_statistical_anslysis.ipynb) | `results_df_spatial_vessel_linkerenz.csv` with distance, response, time, HER2 and grouping fields | Fit repeated-measures models and plot vessel-distance comparisons. This file does not implement every model in the article. |

**The shortest way to trace a figure backwards.** For Figure 3B start at notebook 11 and find the distance column. Notebook 5 calculated it from the fragment masks and coordinates. Notebook 2 defined the fragment labels using maps smoothed in 3. That file already needed estimated cell fractions and cluster assignments. The first unsupported step is well before the final statistical test. Notebook 11 happens to read the table written by 7, but the vessel distance itself does not depend on cathepsin overlap.

<details><summary>Seven places where the public scripts need extra information or adaptation</summary>

These observations come from reading the released files at the linked revision. The researchers may have used preparation steps or notebook state that are absent from this version. A discrepancy in the release alone does not establish a mistake in the published analysis.

1. **The clinical join.** Notebook 1 uses `Sample_ID` and `Core` to build a key. Notebook 4 expects `batch`, `time_point` and `HER2_type` alongside response. Exporting S1 as `clinical.csv` does not create the physical ownership map or every required field.
2. **Filtering and ordering.** Notebook 2 reads the output of 3. Notebook 3 already needs the segmentation and cell fractions. The Methods describe normalization to 10,000 counts per bin, while notebooks 4, 5 and 7 call `normalize_total` with 1,000 at their processing stage. Establish the input layer and the stage of normalization before comparing values. Retain an independent raw-count layer for pseudobulk.
3. **The fragment identifier.** Notebook 4 populates `flt_adata_list` but later iterates over `adata_list_fin` without a visible assignment connecting them. It builds a result field called `sample_id` from fragment labels. Notebook 5 merges on `batch`. Later scripts require both a fragment key and a grouping key. Renaming a column cannot recover a missing patient relationship.
4. **Matrix orientation.** Notebook 4 constructs one row per fragment, gene columns and a `batch` column. R script 9 aligns metadata to expression **columns**. Set aside the fragment IDs, orient the numeric matrix with genes in rows, then verify one-to-one matches to fragment metadata before fitting. The script also writes `pathway_activity_decoupler.csv` from an expression-level calculation. Its later analysis of gene t statistics produces the group contrasts for 5A. These have different inputs.
5. **Coarse-grid continuity.** Notebook 8 writes different filenames and a different directory from those read by 6. Notebook 7 initially names `h5ad_batch_55um`, then sets the directory to `h5ad_batch/` before reading. The Methods specify 55 µm. The inspected code cannot by itself establish which grid produced the plotted overlap. An independent overlap implementation could construct a documented grid from the original counts without simulating drug release.
6. **Distance units.** Notebook 5 explicitly applies `microns_per_pixel`. Notebook 10 reads `obsm['spatial']` from an unavailable object and tests a distance below 75 for the tumour neighbourhood, with `dis_thr=50` for communication. The Methods describe 10 µm and 50 µm respectively. Without the stored coordinate units and preprocessing, the equivalence of those cutoffs is unresolved. The notebook counts nonzero connections. A separate significance rule for every bin pair is not evident in that count.
7. **Handing lists to R.** Notebook 10 reads `h5ad_fragment/`, whose creation is not shown. The tumour-only objects from 4 would leave out surrounding tissue. The notebook saves the ranked list in `../data/` while its R counterpart reads the bare filename. The path is easy to fix. Recovering original list keys, grouping, skipped fragments, tie handling and undocumented plotting choices is harder.

</details>

<a id="tables"></a>

## 12. Where do the six supplementary tables enter?

The publisher numbers the supplementary figure PDF as `mmc1.pdf`. The spreadsheet numbers therefore run one ahead of the table numbers. These links go to the publisher. The right column names files generated by **our** [workflow](README.md) under `results/`.

| File | Where it sits in the authors’ workflow | What a reader can compare after running our workflow |
|---|---|---|
| S1 · [`mmc2.xlsx`](https://ars.els-cdn.com/content/image/1-s2.0-S266637912600594X-mmc2.xlsx) | A mixture of clinical observations, classifications, quality decisions and counts of final fragments | `01_clinical/clinical.json` and `01_clinical/curve_agreement.json` |
| S2 · [`mmc3.xlsx`](https://ars.els-cdn.com/content/image/1-s2.0-S266637912600594X-mmc3.xlsx) | Outputs from staining sensitivity analyses and fitted models | `06_comparison/staining_wald.csv` gives supplied coefficients and uncertainties alongside calculated probabilities |
| S3 · [`mmc4.xlsx`](https://ars.els-cdn.com/content/image/1-s2.0-S266637912600594X-mmc4.xlsx) | Gene models already fitted. Input to pathway inference. | `03_pathways/gene_adjustments.csv` and `03_pathways/egfr_coordinates.csv` preserve spreadsheet row numbers. See `03_pathways/pathways.csv` and `06_comparison/figure5a.csv` and `figure5b.csv` for the plots. |
| S4 · [`mmc5.xlsx`](https://ars.els-cdn.com/content/image/1-s2.0-S266637912600594X-mmc5.xlsx) | Ordered interaction lists from HER2-positive tissue | `04_ranks/lists.csv` and `04_ranks/Positive_ranks.csv` |
| S5 · [`mmc6.xlsx`](https://ars.els-cdn.com/content/image/1-s2.0-S266637912600594X-mmc6.xlsx) | Ordered interaction lists from HER2-low tissue | `04_ranks/lists.csv` and `04_ranks/Low_ranks.csv` |
| S6 · [`mmc7.xlsx`](https://ars.els-cdn.com/content/image/1-s2.0-S266637912600594X-mmc7.xlsx) | Laboratory reference for the multiplex staining protocol | No numerical test. **Table S6** is the protocol. **Figure S6** concerns ESPERO. |

<details><summary>Short glossary and source notes</summary>

- **AnnData, H5AD** · Annotated matrix and its on-disk file format. **HDF5** is the underlying container format.
- **BAM, FASTQ** · Binary Alignment/Map files contain aligned sequencing records here. FASTQ stores reads with quality scores.
- **CSV, TSV** · Text tables separated by commas or tabs. **PDF** means Portable Document Format.
- **RNA, UMI, CPM** · Ribonucleic acid, unique molecular identifier and counts per million. A barcode locates the bin within a slide. A UMI helps distinguish captured molecules.
- **HER2, ERBB2, EGFR, AREG** · Human epidermal growth factor receptor 2, its gene, epidermal growth factor receptor and amphiregulin. Other short labels on gene and interaction plots are gene symbols or names carried by the source tables.
- **H&E, IHC, ISH** · Haematoxylin and eosin, immunohistochemistry and in situ hybridization.
- **HDBSCAN** · Hierarchical density-based spatial clustering of applications with noise. **TACCO** transfers cell-type annotations and estimates mixtures. **COMMOT** infers communication with collective optimal transport. **PROGENy** supplies weighted gene responses for pathway inference.
- **GEE** · Generalized estimating equations, used here for comparisons with correlated observations. **DEG** in filenames refers to differential gene expression results.
- **Source trail** · Park and colleagues, [Cell Reports Medicine 7, 103177 (2026)](https://doi.org/10.1016/j.xcrm.2026.103177). The main experimental and statistical methods are on PDF pages 20–24. Code links point to the inspected [revision `aa6ec5a`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/tree/aa6ec5a5a3299517f0303a2b1b691780457c41c2). Use the [input inventory](config/inputs.tsv) for public file locations and fingerprints.

</details>

**What does a match tell us?** To test whether a published transformation works, start at its nearest available input. To test whether the biological conclusion follows from the biopsies, work back to the original tissue identities and observations. The same S3 spreadsheet is a successful starting point for the first question and a result still to be explained for the second.
