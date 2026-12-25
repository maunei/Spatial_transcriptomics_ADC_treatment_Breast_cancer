# From a breast biopsy to a published figure

**Why follow one patient?** We use Patient 1’s two biopsies to show how the same person can contribute both sensitive and resistant tissue. The specimen names and slide assignments come from the study. We switch to four invented locations to illustrate calculations where the real assignments are missing. The published comparisons draw on the wider cohort.

[Return to the reproduction README](README.md) · [Why Table S1 alone cannot supply `clinical.csv`](#clinical-file) · [Spatial extension (11 identifiable slides)](spatial_extension/SPATIAL_EXTENSION.md)

Patient 1 contributed two biopsies. One was collected before treatment and the other after the cancer progressed. The team measured gene expression in both. To compare them, the investigators had to find the pieces of tissue belonging to each biopsy, locate the tumour within each piece and decide which measurements to combine. The second biopsy shared a slide with tissue from **a different patient**.

That detail explains much of what we could reproduce. We can open that slide and locate the genes. We cannot reliably assign the measurements to the two patients from the archive name alone. Further along in the analysis, the authors published tables that let us pick up the calculation again. This guide follows the measurements through those steps, including what information is lost each time a result is summarized.

[Clinical records](#clinic) · [Spatial experiment](#slides) · [Tissue identities](#identity) · [Cell maps](#maps) · [Expression and distances](#measure) · [Gene statistics](#genes) · [Communication](#signals) · [Staining](#staining) · [Missing records](#essential) · [Files and scripts](#scripts)

**How to read the filenames.** Linked author programs are the actual files in the [published code revision](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/tree/aa6ec5a5a3299517f0303a2b1b691780457c41c2). A filename that the code writes tells us what the next step expects. We say explicitly when the file itself was unavailable. Names marked **proposed** are ours, to describe information missing from the release. **Our check** identifies the starting point, result and limit of our reproduction. Our own output paths begin with `results/`.

![The study starts with tissue and clinical records. Original tissue assignments connect these observations to cell maps. The analysis branches into distances, gene expression and predicted interactions. Tables S3 to S5 let readers resume two branches downstream.](figures/authors_workflow.png)

<a id="clinic"></a>

## 1. A patient can contribute to both sides of the comparison

Trastuzumab deruxtecan (T-DXd) carries a drug on an antibody directed against human epidermal growth factor receptor 2 (HER2). [Park and colleagues](https://doi.org/10.1016/j.xcrm.2026.103177) asked why some breast tumours resist treatment. The amount of HER2 is one possibility. The distance the drug travels from a vessel, the distribution of its target and the signals that help cells survive offer other explanations.

At the clinic, the investigators recorded what happened during treatment. The team knew when each biopsy was taken, how the patient responded and when the disease progressed. They classified pretreatment tissue as sensitive after a complete or partial response or stable disease lasting more than six months. Pretreatment tissue from a patient with primary refractory disease and tissue obtained after progression on treatment entered the resistant group. This explains how two specimens from one person can carry different response labels.

The published record is [`mmc2.xlsx`](https://ars.els-cdn.com/content/image/1-s2.0-S266637912600594X-mmc2.xlsx) · Table S1. Characteristics of patients and samples included for spatial transcriptomics analysis. Open `mmc2.xlsx` at row 3. Patient 1’s best response is recorded as SD (stable disease), and the progression-free interval is 13.39 months. That explains why the pretreatment specimen met the study’s sensitivity rule. The first two columns distinguish `Tissue_id` from `Patient_id`. The clinical and pathology observations came first. Other columns, including the number of fragments that survived review, could only be filled in later. **The first supplementary table already mixes original observations with results of the spatial analysis.**

Here are three real specimens. We joined S1 to the deposited [archive names in `slides.tsv`](config/slides.tsv) to show the slide alongside the clinical record.

| Specimen | Slide | Collection | HER2 | Response | Fragments |
|---|---|---|---|---|---|
| `Patient_1_1` | B01 | Pre T-DXd | Low | Sensitive | 4 |
| `Patient_1_2` | B14 | Post T-DXd | Low | Resistant | 2 |
| `Patient_3` | B14 | Pre T-DXd | Low | Sensitive | 4 |

Read down the first two rows to follow one patient over time. Read the last two to see why grouping by slide would combine a resistant and a sensitive biopsy. Overall, 13 patients contributed 20 specimens. After quality exclusions, 18 specimens contributed 46 analysed fragments. A single biopsy can contribute several fragments and thousands of measurement locations. The number of independent patients stays the same.

**A caution about patient numbers.** This example follows Table S1. It lists Patient 1 as HER2-low (liver) and Patients 6 (breast) and 11 (supraclavicular node / skin) as HER2-positive. The article text and Figure 7 legend instead label Patient 1 as HER2-positive and Patient 11 as HER2-low, and attribute isolated central nervous system (CNS) progression to Patient 6 (whereas Table S1 records brain post-progression biopsies for Patient 8 and all-breast biopsies for Patient 6). Figure 7’s own plotted HER2 expression bars match Table S1, indicating that the Patient 1/11 swap sits in the text and legend; because Table S1 records biopsy site rather than clinical progression site, the CNS remark is a likely Patient 6/8 conflation rather than a proven impossibility. We therefore follow Table S1 to illustrate specimen handling and avoid assigning the panels in Figure 7 directly.

### What could already be plotted before analysing the RNA?

Routine immunohistochemistry (IHC) showed staining for HER2 and the oestrogen and progesterone receptors. In situ hybridization (ISH) supplied HER2 gene copy numbers and a ratio to a chromosome 17 reference probe (CEP17). These are different measurements from the abundance of RNA from *ERBB2*, the gene encoding HER2. A gene copy number cannot tell us the location of that RNA within a biopsy.

**Our check · [Figure 1A](FIGURE_COMPARISONS.md#fig-1A) and [Figure 1C](FIGURE_COMPARISONS.md#fig-1C).** We followed the specimen timing and response in `mmc2.xlsx`. They support the Methods, although the primary and acquired resistance colours in the published key appear reversed. Separately, three staining scores of 1% or 2% appear as white tiles. A 10% cutoff would explain those tiles, but we lack the original plotting rule.

For 1C, [our `study.py`](scripts/study.py) groups columns V and X by response in Q. The 9 sensitive and 6 resistant observations include repeat specimens from some patients. Our two-sided Mann–Whitney tests give p = 0.606993 for copy number and 0.775624 for the ratio, matching the printed 0.607 and 0.776 after rounding. The medians and tests are in `results/01_clinical/clinical.json`. We checked the comparison from the recorded scores. Independently scoring the tissue would require the pathology images and original counting records.

**Why [Figure 1B](FIGURE_COMPARISONS.md#fig-1B) is different.** A Kaplan–Meier curve needs the follow-up time and whether progression or another qualifying event occurred. Someone last seen without an event contributes observation time but causes no downward step. S1 lacks the exact event indicators. A **proposed, unavailable** `survival_events.csv` would contain patient ID, analysis time, event flag and inclusion decision. With [`curves.py`](scripts/curves.py) we tested a graph-guided scenario that counts recorded progression as an event and censors ongoing treatment and the pneumonitis stop. It yields 23.0 and 5.5 months after rounding, as plotted. The 20.5 months in the text remains unexplained. See `results/01_clinical/curve_agreement.json`.

<a id="slides"></a>

## 2. What the instrument adds to the biopsy record

The clinic could say how the patient did. To ask *where* the target was expressed, the team cut sections from preserved tumour blocks. For the spatial assay they acquired a haematoxylin and eosin (H&E) image of a 5 µm thick section. This shows the tissue architecture. The Visium high-definition (HD) assay, with CytAssist and sequencing on an Illumina NovaSeq, gave molecular measurements linked to locations on that section.

A spatial barcode identifies a location within a capture area. A unique molecular identifier (UMI) helps count a captured RNA molecule once even when many copies of it were sequenced. Space Ranger 3.0.1 processed the reads and quantified expression at spatial positions. Manual registration in Loupe related those positions to the image.

The team could now choose a grid resolution for analysis. They used **8 × 8 µm squares called bins**. The 8 µm measures a side on the surface. The earlier 5 µm was the thickness of the section.

### Open Patient 1’s pretreatment slide

The [`Patient_1_1.tar.gz` archive](https://doi.org/10.5281/zenodo.18603581) contains slide B01. In its Space Ranger directory, start at `binned_outputs/square_008um/`. The following files are **present**.

| File | What it contributes to the same measurement |
|---|---|
| `filtered_feature_bc_matrix.h5` | Select a gene and a barcode to obtain its RNA count for that bin. |
| `filtered_feature_bc_matrix/matrix.mtx.gz`, `features.tsv.gz` and `barcodes.tsv.gz` | An alternative representation of those counts. The two lists identify the genes and locations indexed in the sparse matrix. |
| `spatial/tissue_positions.parquet` | Match the barcode to its grid row and column, tissue flag and position on the image. |
| `spatial/scalefactors_json.json`, plus the slide’s `tissue_hires_image.png` and `tissue_lowres_image.png` | Place the point over the tissue at the appropriate image scale. |
| `metrics_summary.csv` at the slide level | Compare run-level quality measurements with the count data. |

The result of joining the first and third files can be read as a table with one row per bin. The files store it more efficiently. The **small invented example** below follows the same four locations through the next few sections. The example uses letters for barcodes and shows only two genes. None of its values describe a patient.

| Bin | Grid row | Grid column | ERBB2 counts | AREG counts | Total counts across all genes |
|---|---:|---:|---:|---:|---:|
| A | 0 | 0 | 6 | 0 | 80 |
| B | 0 | 1 | 4 | 1 | 120 |
| C | 0 | 2 | 1 | 1 | 95 |
| D | 1 | 0 | 0 | 0 | 6 |

At this point we can colour the squares by gene count. We cannot yet tell whether an ERBB2 count came from a tumour region or whether two neighbouring bins should enter the same patient comparison.

**Our check.** We inspected all 16 [Zenodo archives](https://zenodo.org/communities/tdxd-visiumhd/records) and used [`spatial.py`](scripts/spatial.py) to check the deposited matrices. Each archive included aligned reads in `possorted_genome_bam.bam`. We found no FASTQ files or annotated `.h5ad` objects in the archive listings. Both the alignment and count matrix are already **derived** files, so the core `scripts/` workflow begins at counts. Separately, in [spatial_extension/SPATIAL_EXTENSION.md](spatial_extension/SPATIAL_EXTENSION.md) we reconstructed all 896,249,364 paired reads from the deposited BAMs (`bamtofastq` v1.4.1) and reran Space Ranger 4.1.0 on Patient 6 (`B02`–`B04`), recovering 99.35%–99.40% exact non-zero matrix entries and biopsy fold changes to 3–4 significant figures. Independently auditing the original sequencing before BAM creation would still require the raw FASTQ files, library and reference configuration, and registration inputs.

<a id="identity"></a>

## 3. Give each location a specimen and a fragment

**Finding a point on an image and assigning it to a patient are separate operations.** On 9 slides we checked the deposited coordinate transforms using [`registration.py`](scripts/registration.py). The centres of 13,609 retained bins fell outside at least one microscope image. All of those centres mapped inside the corresponding instrument images (`spatial/cytassist_image.tiff`). We recorded that in `results/09_registration/registration.csv`. This tells us where to look. It still cannot identify the biopsy at that position.

The next step joins two records that use different identifiers. The clinical record follows **patient → specimen**. The spatial record follows **slide → core → fragment → bin**. A core here is tissue tracked separately on the same slide. The core-to-specimen key connects the two records.

Patient 1’s second biopsy illustrates the problem. [`Patient_1_2-Patient_3.tar.gz`](https://doi.org/10.5281/zenodo.18603581) contains B14. The published code uses `C00` and `C01` on this slide. Which barcodes belong to each core, and which core came from which biopsy? The two names in the archive cannot answer both questions. The distinction is consequential. All resistant HER2-low specimens were on shared slides. Dropping those slides would remove one side of the comparison.

<a id="clinical-file"></a>

### Was `clinical.csv` supplied?

**We found Table S1, but no ready-to-run `clinical.csv` in the published materials we examined.** The [authors’ data instructions](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/tree/aa6ec5a5a3299517f0303a2b1b691780457c41c2#data-layout) refer to “Supplementary Data 1” and ask readers to save the clinical metadata as `data/clinical.csv`. The publisher supplies clinical information in `mmc2.xlsx` (Table S1). Exporting it to CSV preserves its columns. The problem appears when the notebooks try to match those columns to the slides.

[`1_Quality control and filtering.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/1.Quality%20control%20and%20filtering/1_Quality%20control%20and%20filtering.ipynb) reads `clinical.csv` and `h5ad/{sample}.h5ad`. AnnData (`.h5ad`) is a container in which the expression matrix can travel together with its coordinates and annotations. The notebook expects columns including `Sample_ID` and `Core` in the clinical file, and `core_name` and `total_counts` for the bins.

1. **Which specimen belongs to which core?** S1 identifies the tissue and patient (columns A and B), HER2 group (K), timing (L), response (Q) and number of analysed fragments (AA). It has no `Sample_ID` or `Core` columns. Notebook 1 joins the two values with an underscore to create `batch`, a core identifier at this stage. Even with the B14 archive name, we cannot tell from S1 which of `C00` and `C01` belongs to `Patient_1_2`.
2. **Which locations belong to each core?** Suppose the investigators supplied that key tomorrow. We would still need the `core_name` for each original barcode before filtering. Counts and image coordinates locate a square on the slide. They do not record the investigators’ assignment of that square. Saving the matrix in AnnData format cannot add this information.
3. **Which reviewed fragment enters the comparison?** Notebook 4 also uses the name `batch`, this time to match a fragment to its `HER2_type`, `time_point` and `Response to T-Dxd`. The key constructed in notebook 1 identifies a core, which can contain multiple fragments. We could recode “Pre T-DXd” as `pre` and “Positive” as `Pos`. We cannot infer the fragment key `batch` or the reviewed boundaries from a count of fragments. Knowing that Patient 1 contributed two fragments after progression still leaves us unable to select either one.

**What would close the gap?** The two essential links are a key from slide and core to specimen, and a record assigning locations to cores and reviewed fragments, including exclusions. The authors could supply them in several formats. A prepared clinical file could provide the first link. The second requires the spatial annotations.

A **proposed, unavailable** `bin_annotations.tsv` could preserve the assignments and decisions as one table. It would need a row for each original location, keyed by slide, resolution and barcode. Here is what it would add to our invented example. The fragment column would be filled in after review.

| Bin | Core | Specimen | Eligible for quality check? | Retained? | Reviewed fragment |
|---|---|---|---|---|---|
| A | North | Example only | Yes | Yes | Blue |
| B | North | Example only | Yes | Yes | Blue |
| C | North | Example only | Yes | Yes | Blue |
| D | North | Example only | Yes | No | Excluded |

The three retained bins in this example belong to one fragment, called Blue. Bin D still belongs in the starting count even though it was later removed. Without a record of such bins, the fraction that passed quality control cannot be recovered from the final labels. This is the issue in [Figure S13](FIGURE_COMPARISONS.md#fig-S13).

**Our check.** The Methods retain bins with at least ten counts. Notebook 1 plots the fraction strictly above each cutoff. Across the deposited matrices, including excluded material, 96,238 bins have exactly ten. We tried both rules in `results/08_spatial/retention.csv`. Using all deposited tissue bins as the denominator, only one of eleven eligible single-tissue slides reached 90% under either rule. We cannot assume these denominators equal the authors’ pre-filter core populations.

> [!NOTE]
> **Spatial extension built from the single-specimen slides.** Although `clinical.csv` is absent and the four two-specimen slides (`B13`–`B16`) remain indeterminate, the 12 slides holding a single specimen match Table S1 uniquely. In a separate [spatial extension](spatial_extension/SPATIAL_EXTENSION.md), we rebuilt the [20-specimen clinical table](spatial_extension/tables/reconstructed_clinical_metadata.csv) (marking `B13`–`B16` as indeterminate), verified the deposited Space Ranger count matrices against raw reads on Patient 6, and ran descriptive versions of the authors’ downstream spatial analyses on the 11 passing single-specimen slides (8 patients), using explicitly labelled coordinate-only candidate pieces in place of the missing reviewed fragment boundaries.

### Why four reported fragments are insufficient to draw four boundaries

The team next had to decide which locations form a continuous piece of tissue. The Methods describe density-based spatial clustering with HDBSCAN, followed by tracing elongated pieces and finding changes in the curvature of their outlines. The authors name Curvsplit for the original splitting step. Their repository does not supply that implementation or the original cluster map.

[`2_Tissue fragment and segmentation.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/2.Tissue%20fragment%20and%20segmentation/2_Tissue%20fragment%20and%20segmentation.ipynb) shows the subsequent review. On B01 it selects certain existing `subcluster` labels, merging 3 into 2 and 5 into 4. On B14 it separates the cores and uses `orig_cluster`. A new clustering run can assign the number 3 to an entirely different piece. The visible instructions cannot determine which bins originally bore that number.

**Our check · [Figure S1C](FIGURE_COMPARISONS.md#fig-S1C).** Our B01 attempt produced 18 candidate pieces before review. Some distinct strips were joined and other areas split too finely. S1 gives four final fragments. We rejected these candidate boundaries. Even a split with exactly four pieces could put the boundaries in the wrong places.

Notebook 2 also reveals a second dependency. It opens `h5ad_segmented_mf/`, where the letters `mf` refer to median filtering. That folder is written by **notebook 3**. Before returning to the fragment files we need to understand what the team filtered.

<a id="maps"></a>

## 4. From counts to a tumour outline

A location can contain part of a cell or material from several cells. To estimate where the tumour and vessels were, the team needed examples of the gene patterns characteristic of different cell types. Those examples came from a second experiment, Wu and colleagues’ [breast cancer single-cell atlas GSE176078](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078). The public reference file is `GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz`. Park’s own biopsies supply every location being classified.

### Estimate a mixture at each retained location

The Methods describe `tacco.tl.annotate`. TACCO uses optimal transport to match a location’s expression pattern to a mixture of reference profiles. The nine categories were malignant, normal epithelial, cancer-associated fibroblast, perivascular-like, T, B, plasma, myeloid and endothelial cells. The team also inspected the resulting cell maps over the H&E images. An endothelial signal helps locate a possible vessel. It cannot tell how much blood flowed through it.

No complete script creating these estimates from the Zenodo counts accompanies the release. We know what the next notebook expects because [`3_median_filtering.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/3.Segmentation%20of%20tumor%20cells%20and%20vessel%20area%20in%20spatial%20transcriptomic%20data/3_median_filtering.ipynb) opens `h5ad_segmented/*_segmented.h5ad` and reads `obsm['tacco_annotation']` and named cell fractions. Those input objects were unavailable.

### Turn the mixture into areas and edges

The notebook treats each cell-type map as an image. It replaces a bin’s value with the median of available values in a 3 × 3 neighbourhood. An isolated high value can disappear, while a broad patch of high values tends to persist. The new fields have names such as `Cancer_Epithelial_filtered` and `Endothelial_filtered`. The file written is `h5ad_segmented_mf/*_mf.h5ad`.

We can now return to notebook 2. It reads these smoothed maps with the original cluster labels and writes `h5ad_batch/`, including `B01.h5ad` and the separate `B14_C00.h5ad` and `B14_C01.h5ad`. An object may hold several pieces, distinguished by the field `batch`. These files are named in the code and absent from the deposit.

When the downstream notebooks select one fragment at a time, they call [`processing.py`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/3.Segmentation%20of%20tumor%20cells%20and%20vessel%20area%20in%20spatial%20transcriptomic%20data/processing.py). Its `find_cell_areas` function uses Otsu’s method to divide intensities into two groups. The bins above the threshold form a **mask**, a yes/no map. Shrinking the mask by binary erosion and keeping the removed rim identifies its edge. The code does this separately for tumour and endothelial areas.

**Continuing the invented example.** These are illustrative fractions before smoothing and illustrative classifications after processing a larger field. The other seven types are combined for readability. The surrounding bins needed to determine the thresholds and edges are omitted.

| Bin | Malignant fraction | Endothelial fraction | Other types | Final classification in this example |
|---|---:|---:|---:|---|
| A | 0.85 | 0.01 | 0.14 | Tumour |
| B | 0.72 | 0.04 | 0.24 | Tumour |
| C | 0.02 | 0.88 | 0.10 | Vessel edge |

The original counts still travel with these labels. Bins A and B will contribute to tumour expression. Bin C gives us a vessel edge to measure from. D was removed before the maps were made. We now have a choice between summing the counts and keeping their locations. The authors needed both.

**Our check · [Figure 1D](FIGURE_COMPARISONS.md#fig-1D).** [Our `pilot.py`](scripts/pilot.py) used the actual B01 matrix and the public reference to estimate cell mixtures and smooth the maps. Our `results/10_pilot/pilot_smoothed.parquet` contains the cancer and endothelial estimates. B01 is experimental tissue from Park’s study. We cannot identify the specific field in 1D or recover the authors’ final assignments. Within the core `scripts/` workflow, this map feeds only the B01 distance demonstration below (none of the clinical, gene-statistic or interaction-list checks uses it); the separate [spatial extension](spatial_extension/SPATIAL_EXTENSION.md) runs TACCO deconvolution and 3×3 median smoothing across all 11 identifiable single-specimen slides.

<a id="measure"></a>

## 5. One tumour map gives two different kinds of measurement

### Pool the counts to find how much of a gene the tumour expresses

[`4_Cancer_area_detection_and_Spatial_autocorrelation.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/4.Spatial%20autocorrelation%20of%20HER2%20expression%20in%20cancer%20cell%20areas/4_Cancer_area_detection_and_Spatial_autocorrelation.ipynb) reads the `h5ad_batch/` objects, selects each `batch` and uses `select_specific_cell` to extract tumour bins. It pools the original counts of each gene across those bins. The result is called **tumour pseudobulk** because a set of individual spatial measurements becomes one expression profile per fragment.

Return to A and B. Their ERBB2 counts are 6 and 4, and their total counts across genes are 80 and 120. The denominator must come from the same two bins as the numerator. Counting C would add RNA from the estimated vessel area. Including D would undo the quality filter.

| Step in the invented fragment | ERBB2 | AREG |
|---|---:|---:|
| Pooled count | 10 | 1 |
| Divide by all 200 counts and multiply by one million | 50,000 | 5,000 |
| Log-transformed expression | 10.820 | 8.517 |

For each gene the code divides the pooled count by the total across genes and multiplies by one million to obtain counts per million (CPM). It then applies the natural logarithm of one plus CPM. Repeating this for every gene fills one fragment row. Repeating it for all fragments creates **`pseudobulk_cancer.csv`**. Notebook 4 also writes tumour-only objects in `h5ad_cancer/`. Neither output was supplied.

The *ERBB2* column gives the observations for Figures 2B–C. Park and colleagues report higher tumour ERBB2 in HER2-positive than HER2-low specimens (note that Figure 2B plots sensitive fragments only, whereas adjacent Figure 2C shows post-progression resistant HER2-positive fragments dropping below HER2-low), and lower expression in resistant than sensitive fragments within the positive group. The *AREG* column gives the amphiregulin observations for Figure 5F. All gene columns together will later be used to make Table S3.

**Our check with actual counts.** For B01 we can carry out the arithmetic across the entire retained slide. In `results/08_spatial/whole_slide.csv` we found 3,836 ERBB2 counts among 13,620,760 counts across all genes in 130,966 bins. That is **281.629 CPM** before taking logarithms. This includes many cell types across four reported fragments. Dividing by four cannot recover four tumour measurements. Each needs its own selected bins and its own denominator.

### Keep the coordinates to find whether expression is concentrated

Two pieces of tissue can have identical totals and very different patterns. The drawing below keeps the number of high and low bins fixed. Only their positions change.

![Illustration with six high ERBB2 bins in each field. On the left they touch in one patch. On the right they are separated. Pooling erases this difference.](figures/erbb2_neighbours.png)

A molecule released near a target-bearing cell may affect neighbouring cells. This proposed bystander effect gives the spatial arrangement biological relevance. The paper asks whether target expression is more dispersed in sensitive tissue.

Notebook 4 returns to the tumour bins with coordinates intact. It uses Squidpy to construct a grid neighbourhood requesting four neighbours. **Moran’s I** measures the tendency of nearby values to vary together. **Geary’s C** emphasizes differences between neighbours. The authors report lower Moran’s I and higher Geary’s C in sensitive tissue, consistent with more dispersed expression. They adjust for the fragment’s overall ERBB2 expression because abundance itself can affect clustering.

This is where two outputs first meet. A second file, **`results_df_spatial.csv`**, combines the pooled ERBB2 value (`bulk_her2`), spatial measurements (`moran_i`, `geary_c`) and metadata from `clinical.csv`. This original table is missing. A complete pseudobulk matrix alone would still lack the neighbours needed for Figures 2E–F, S3 and S14.

<details><summary>Two preparation steps to check before running notebook 4</summary>

The Methods describe Scanpy normalization to 10,000 counts per bin. Notebooks 4, 5 and 7 call `normalize_total` with a target of 1,000 at their processing stage. These values concern scaling individual bins. The pseudobulk calculation separately calls for untouched counts, summed first and then normalized across a fragment. Notebook 4 assigns `adata.X` to `adata.layers['counts']` without making an explicit copy. If normalization changes the shared object in place, that layer could change too. We would preserve a separate copy and check it directly against the input matrix.

The released notebook appends selected tumour objects to `flt_adata_list` and later iterates over `adata_list_fin` without a visible assignment connecting the two. It also builds `sample_id` from fragment labels, while the next notebook merges on `batch`. A reader can repair a variable reference after verifying the intended content. Recovering which fragments came from the same patient requires the original key.

</details>

## 6. How far would the drug have to travel, and where might it be released?

### Measure a distance before comparing patients

[`5_Calculate the cancer vessel diatance.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/4.Spatial%20autocorrelation%20of%20HER2%20expression%20in%20cancer%20cell%20areas/5_Calculate%20the%20cancer%20vessel%20diatance.ipynb) starts with the same fragment objects, including the tissue around the tumour. A tumour-only object could have discarded the vessel we need. The notebook identifies vessel edges, converts image coordinates to micrometres with `microns_per_pixel` and builds a spatial index called a k-d tree. For each tumour bin the tree finds the closest vessel-edge bin.

In the **invented example**, A, B and C lie on the same row, 8 µm between adjacent centres. If C is the nearest vessel edge for both tumour bins, A is 16 µm away and B is 8 µm away. Their mean is **12 µm**. The fragment now has a single number that could be plotted as a dot in Figure 3B.

For the first time we can put the results of both calculations side by side. This row combines values that the authors’ workflow stores in different files. It is still the invented fragment.

| Fragment | Tumour bins | ERBB2, log of 1 + CPM | AREG, log of 1 + CPM | Mean distance |
|---|---|---:|---:|---:|
| Blue | A and B | 10.820 | 8.517 | 12 µm |

Repeat this for the other fragments and attach their response labels. Reading down an expression column gives the observations for a gene comparison. Reading down the last column gives the observations for the vessel comparison.

Notebook 5 calls this number `dist_cancer_area`. It also measures distances for tumour-edge bins and tumour bins expressing ERBB2. It joins them to `results_df_spatial.csv` by `batch` and writes **`results_df_spatial_vessel.csv`**. The output is missing. The paper reports greater distances in resistant tissue.

**Our check · [Figure 3A](FIGURE_COMPARISONS.md#fig-3A).** Our core B01 calculation classified 52,780 tumour bins and 24,516 vessel-edge bins. The mean distance was **10.750 µm** in `results/10_pilot/pilot.json`. We checked a sample of nearest distances by calculating them directly. Pooling the slide changes the threshold and can let a vessel on another strip become the nearest edge. Separately, the [spatial extension](spatial_extension/SPATIAL_EXTENSION.md) computes within-piece KD-tree cancer-to-vessel distances across all 11 identifiable single-specimen slides using coordinate-only candidate pieces; neither check recovers the authors’ 46-fragment comparison in Figure 3B.

### Locate genes associated with releasing the drug

Reaching the tumour is one step. The linker that holds the drug to its antibody must also be cleaved. The authors asked how often ERBB2-rich regions coincide with regions expressing genes for cathepsin B (*CTSB*) or cathepsin L (*CTSL*). Overlap of RNA expression provides indirect evidence about where cleavage might occur.

The Methods describe a coarser 55 µm grid. [`Generate_55um_pseudovisium.py`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/6.Mathematical%20modeling%20of%20antibody-drug%20conjugates%20payload%20distribution/Generate_55um_pseudovisium.py) groups measurements from `h5ad_segmented_mf/` and writes `h5ad_55um_merged/sp_grid_*.h5ad`. [`6_Tissue fragment and segmentation.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/5.Detection%20of%20HER2%20and%20cathepsin%20gene%20colocalization%20areas/6_Tissue%20fragment%20and%20segmentation.ipynb) labels coarse fragments in `h5ad_batch_55um/`. Its input directory, `h5ad_pbpk_55um/`, and expected filename pattern differ from the grid writer’s output. The intervening files are missing.

[`7_stopover_pseudovisium.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/5.Detection%20of%20HER2%20and%20cathepsin%20gene%20colocalization%20areas/7_stopover_pseudovisium.ipynb) uses STopover to find connected areas of expression within tumour tissue. It counts positions in both an ERBB2 component and a cathepsin component, and divides by the total cancer bin count (`len(adata)`) rather than *ERBB2*-positive bins (`a`). It then adds `prop_CTSB` and `prop_CTSL` to the vessel table, producing **`results_df_spatial_vessel_linkerenz.csv`**. This third table is absent too. The paper reports reduced overlap in resistant HER2-low tissue in Figure 3D.

**What we could establish.** The code first points to `h5ad_batch_55um` and then overwrites it with 8 µm `h5ad_batch/` before reading files, so we cannot tell from those lines which grid produced the graph. In the separate [spatial extension](spatial_extension/SPATIAL_EXTENSION.md), we computed 56 µm *ERBB2*–cathepsin co-detection, Jaccard, and Spearman summaries as a descriptive substitute across the 11 identifiable single-specimen slides; testing Figure 3D as published would still require the authors’ reviewed fragment masks and the unassigned HER2-low resistant slides (`B13`–`B15`). The overlap calculation itself does not require simulating drug release.

### Predict local drug concentration

The separate modelling branch uses blood vessel locations, target expression and enzyme-related signals to estimate transport, binding, uptake, release and clearance. [`8_PBPK_55um.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/6.Mathematical%20modeling%20of%20antibody-drug%20conjugates%20payload%20distribution/8_PBPK_55um.ipynb) reads `h5ad_55um_merged/`, calls `pbpk_st.PBPKSimulation_ADC` and names outputs under `h5ad_pbpk_55um_subcluster_endo/`. These filenames also differ from those notebook 6 expects. In the inspected notebook, the endothelial scaling median is computed over `dataset_list[1:]` (skipping the first slide, `B01`), and cathepsin expression is scored across four genes (`CTSB`, `CTSD`, `CTSL`, `CTSC`) rather than only the `CTSB`/`CTSL` pair highlighted in Figure 3D and Figure S5 (STAR Methods leaves the TME-PK cathepsin list unspecified).

The authors call the system **TME-PK**. Its results are predicted concentrations. Visium measured RNA. For Figure 3F the authors compare predicted concentrations in tumour and neighbouring non-tumour bins within a 55 µm region around the boundary. That distance defines a region and serves a different purpose from the grid spacing. They report a lower tumour-to-non-tumour ratio in resistant HER2-low tissue.

**Where our analysis stops.** The calling notebook is public. The full simulation engine and its implementation details are unavailable. Even with correct fragment labels, a reader would need the engine or a complete specification to reproduce this branch, including the related results in Figures S5, S6, S15 and 7.

<a id="genes"></a>

## 7. How one row per fragment becomes one row per gene

The spatial measurements answered questions about the shape of a tumour and its distance from vessels. To look for genes associated with resistance, the authors returned to **`pseudobulk_cancer.csv`**, the table created when they pooled tumour bins. One fragment’s AREG expression is a single observation. It takes many fragments with response labels to ask whether AREG expression tends to be higher in resistant tissue.

[`9_pseudobulk_cancer_decoupler.R`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/7.Differential%20expression%20gene%20analysis%20and%20Pathway%20activity%20inference/9_pseudobulk_cancer_decoupler.R) opens that expression matrix and `results_df_spatial_vessel_linkerenz.csv`. Why read an overlap table when studying gene expression? The script selects four columns from it, `batch`, `clinical_type`, `HER2_type` and `sample_id`. These identify fragments, responses, HER2 groups and the groups of repeated observations. The distance and overlap measurements are unnecessary for this particular calculation. A smaller table with the correct identifiers could do the same job.

<details><summary>What would a reader have to fix to run the two scripts together?</summary>

Notebook 4 writes one fragment per row, genes in columns and a `batch` column. The R script expects genes in rows and fragment identifiers on its columns. To adapt the files, preserve the fragment IDs, transpose the numeric measurements and check that each resulting column matches exactly one metadata row. Confirm that repeated biopsies carry the correct blocking factor. Transposing a matrix is straightforward. The matrix cannot reveal which fragments came from the same person.

</details>

### Compare resistant and sensitive tissue to produce Table S3

The investigators separated the HER2-positive and HER2-low specimens. Within each group they fitted a model for each gene using **limma**. The model compares resistant with sensitive fragments. The `duplicateCorrelation` step estimates the correlation among repeated observations, and empirical Bayes moderation uses information across genes to stabilize uncertainty estimates. A positive effect indicates higher modelled expression in resistant fragments.

The R script writes `DEG_results_HER2_positive.csv` and `DEG_results_HER2_low.csv`, labels the groups and combines the results in `Supplementary_table2.csv`. These three working files were unavailable. The published gene results are in **[`mmc4.xlsx`](https://ars.els-cdn.com/content/image/1-s2.0-S266637912600594X-mmc4.xlsx) · Table S3. Differential gene expression analysis comparing T-Dxd sensitive and resistant groups using pseudobulk data derived from cancer areas**. Despite the number in the scripted export, the publisher’s Table S2 deals with staining. The two formats can be related by their contents. We cannot establish that the authors converted one file directly into the other without further editing.

Open `mmc4.xlsx` at **row 121**. This is one real gene result in the HER2-positive group.

| Gene (A) | Group (H) | t statistic (D) | Gene p (E) | Authors’ adjusted p (F) | Our adjusted p |
|---|---|---:|---:|---:|---:|
| AREG | Positive | 3.365 | 0.002069 | 0.312352 | 0.312352 |

**Our check.** We had the p-values in E, so we could repeat the Benjamini–Hochberg multiple-testing adjustment independently within each group of 18,085 genes. [Our `study.py`](scripts/study.py) records every comparison in `results/03_pathways/gene_adjustments.csv`. All 36,170 differences were below 10⁻¹⁰. Across all 18,085 genes in each group, **0 genes** pass `adj.P.Val < 0.05` (minimum `0.19` in HER2-positive and `0.30` in HER2-low), even though the article text refers to *"genes exhibiting significant differential expression within the EGFR pathway"*. The AREG example also shows why a small unadjusted p-value need not meet a 0.05 threshold after testing thousands of genes. Recomputing the original t statistic would require the missing fragment profiles and metadata.

<details><summary>Why the original gene identifiers matter even in a published workbook</summary>

Excel stored 28 gene names as dates. The measured gene panel supports restoring 20 entries as DEC1 or MARCH3 through MARCH11. March 1 could be MARC1 or MARCH1, and March 2 could be MARC2 or MARCH2. The remaining eight rows retain separate unresolved identifiers in our analysis. See `results/03_pathways/dates.csv`. The candidate pairs are absent from the network we used below. A pre-conversion export with stable gene IDs would settle their individual identities.

</details>

### The same result is now the input for Figure 5A

Many genes can show a weak but coordinated change even when no individual gene passes the adjusted threshold. The authors asked whether these changes resemble the response to a known signalling pathway. In the later part of script 9, the input is the column of gene **t statistics**. Each statistic carries a direction and expresses the estimated difference relative to its uncertainty.

The script requests the top 500 human gene targets per pathway from PROGENy using decoupleR. Each reference weight describes how a gene tends to respond when that pathway is active. The `run_mlm` function fits the genes’ t statistics against the pathway weights together. The authors thereby obtain a pathway score and a new probability for each pathway, with another multiple-testing adjustment across pathways. The gene p-values in columns E and F never need to enter this fit.

**Our check · [Figure 5A](FIGURE_COMPARISONS.md#fig-5A).** [`network.R`](scripts/network.R) obtains weights for `input/progeny.csv`. Our Python regression takes gene, group and t statistic from S3. For the positive group we obtained 6.167 for PI3K and 4.439 for the epidermal growth factor receptor (EGFR) pathway. All 28 scores reproduce the order and positions of the printed dots within 0.1 score units. The agreement is good given the authors’ gene statistics. The paper supplies no exact score table for these contrasts.

The [restricted-input test](tests/check_s3_inputs.py) left out effect sizes and all gene p-values. All 28 fitted pathway records and 950 EGFR coordinate records were unchanged. The [plot comparison in `compare.py`](scripts/compare.py) uses the figure only after fitting. Compare `results/03_pathways/pathways.csv` with `results/06_comparison/figure5a.csv`. Script 9 also writes `pathway_activity_decoupler.csv` from an earlier expression-level calculation. That filename alone does not identify the group contrasts plotted in 5A.

### Why we can locate AREG in Figure 5B and still cannot redraw Figure 5F

The authors highlight amphiregulin, a signalling molecule that can bind EGFR. Follow the same gene through the three displays.

| Published question | What has to be read | How far we got |
|---|---|---|
| **5B** · Where does AREG sit among the EGFR genes? | AREG’s public pathway weight gives x = 3.888. Row 121 of S3 gives y = 3.365. | [`figure5b.py`](scripts/figure5b.py) locates the point. All 10 individually readable labelled points agree visually. DUSP4 is in a close pair and CDKN1B is covered by its label. |
| **5F** · How much AREG was expressed in each fragment? | Individual AREG values in `pseudobulk_cancer.csv` with response and patient IDs. The paper uses generalized estimating equations to account for repeated observations. | The authors report higher values in resistant HER2-positive fragments. The single limma t statistic in S3 cannot recover the original distribution or repeat that model. |
| **5G** · Where was AREG expressed relative to EGFR? | Individual bins, their expression and the selected tissue fields | Even a complete pseudobulk table has already discarded the locations. |

The [5B comparison](FIGURE_COMPARISONS.md#fig-5B) gives the individual gene rows. Our coordinates are in `results/03_pathways/egfr_coordinates.csv` and the comparison is in `results/06_comparison/figure5b.csv`. The low-group rows also let us examine [Figure S7A](FIGURE_COMPARISONS.md#fig-S7A). The low-group plotting example in script 9 selects JAK-STAT. To follow the published panel we used EGFR, as labelled in S7A.

<a id="signals"></a>

## 8. From neighbours at the tumour edge to Tables S4 and S5

The team could now ask whether AREG-producing cells and cells expressing its receptor were close enough for signalling to be plausible. This branch goes back to **the bins around the tumour boundary**. The averaged expression values in S3 would no longer tell us which cells were neighbours.

[`10_commot.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/8.Ligand-receptor%20analysis%20in%20peritumoral%20areas/10_commot.ipynb) starts with `h5ad_fragment/`. The folder is missing, and the released code does not show how it was created. The objects must preserve tumour edges **and** surrounding tissue. Substituting the tumour-only files from notebook 4 could remove one side of the interaction.

The Methods describe a 10 µm band around the tumour and a maximum interaction distance of 50 µm. The notebook finds bins close to an edge, then uses COMMOT and the CellChat reference of compatible ligand and receptor genes to infer possible connections. A connection is a prediction from expression and proximity. It cannot establish that two cells actually exchanged a signal.

<details><summary>Why the distance units and selection of connections remain open questions</summary>

Notebook 5 explicitly converts coordinates with `microns_per_pixel`. Notebook 10 tests a distance below 75 in `obsm['spatial']` for the boundary band, then passes `dis_thr=50` for communication. One common conversion factor cannot turn both 75 into 10 µm and 50 into 50 µm. The original coordinate units and any additional transformations must be established before treating the code and Methods as equivalent. The code can also skip files after errors. The final set of fragments used would need to be checked against the original run.

</details>

### First make one ranked list per piece of tissue

The notebook writes individual communication objects under `commot_result_sub/`. For each interaction or pathway it counts nonzero connections in the stored matrix, then orders names from most to fewest connections. The Methods describe significant pairs. The count alone does not document a separate significance test for each connection.

The working output is `commot_ranked_result.csv`. We do not have that file with its original fragment keys. We do have the published lists split by HER2 group.

- **[`mmc5.xlsx`](https://ars.els-cdn.com/content/image/1-s2.0-S266637912600594X-mmc5.xlsx) · Table S4. Ranked list of significant ligand-receptor interactions in peritumoral areas of HER2-positive samples**
- **[`mmc6.xlsx`](https://ars.els-cdn.com/content/image/1-s2.0-S266637912600594X-mmc6.xlsx) · Table S5. Ranked list of significant ligand-receptor interactions in peritumoral areas of HER2-low samples**

These two workbooks contain 4,932 ordered entries in 46 lists. In `mmc5.xlsx`, follow AREG–EGFR across two actual rows. We count the first interaction as position 1. The spreadsheet labels that first list column 0.

| S4 Excel row | Patient | Tissue | Position of AREG–EGFR within this list |
|---|---|---|---:|
| 3 | `Patient_6` | Sensitive | 101 |
| 7 | `Patient_6` | Resistant | 35 |

This shows what survives in the supplement. We can look up a name in a list. We cannot recover which bins produced the links, how many connections each name had or which exact tissue outline corresponds to that row. Two lists cannot answer the group question by themselves.

### Then combine the lists across patients

[`10_commat_rra_result.R`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/8.Ligand-receptor%20analysis%20in%20peritumoral%20areas/10_commat_rra_result.R) expects `commot_ranked_result.csv` and the same `results_df_spatial_vessel_linkerenz.csv` used by the gene model. It groups the fragment lists by `sample_id`, combines their orderings with Robust Rank Aggregation and then combines across samples within the response groups. A name that repeatedly appears near the top can earn a strong score. A smaller numerical rank means greater prominence.

The authors’ Python notebook writes `commot_ranked_result.csv` under `../data/`, and their R script executes `setwd("../data/")` on line 104 before reading `"commot_ranked_result.csv"` on line 107; line 117 then reads `"../data/results_df_spatial_vessel_linkerenz.csv"`, which prepends `../data/` a second time after `setwd()`. That directory path is easy to reconcile, whereas the missing fragment keys require additional information.

Our [`rank.R`](scripts/rank.R) uses the published lists after [`study.py`](scripts/study.py) reads them and checks the number of lists against the S1 fragment counts for each patient, response and group. We grouped by patient and response because a patient can contribute to both arms and the original `batch`-to-`sample_id` mapping is unavailable. `results/04_ranks/lists.csv` preserves the spreadsheet row and original position. `Positive_ranks.csv` and `Low_ranks.csv` in the same folder contain our combined ranks. These are different quantities from the individual positions above.

| Our HER2-positive aggregation | Sensitive rank | Resistant rank | Resistant score | Passes our selection? |
|---|---:|---:|---:|---|
| AREG-EGFR | 202.5 | 48 | 0.0202 | Yes |
| PSAP-GPR37 | 326 | 77 | 0.1928 | No |

In our implementation of the scripted selection, a name must improve in rank, have a resistant score below 0.05 and have a sensitive score at least 0.05. PSAP–GPR37 illustrates why improving in rank alone is insufficient. An interaction missing from an arm receives a rank one beyond its list. Tied scores can produce a fractional rank such as 202.5.

<details><summary>What the Methods and the R selection rule say about rank changes</summary>

The Methods describe a sensitive score above 0.05 and emphasize changes of at least 10% of the list length. The R selection accepts a sensitive score equal to 0.05 and requires any positive rank improvement. There is no 10% test in that selection block. A later HER2-low plotting line uses `diff != -304` without explaining the exclusion. We checked the specified selection separately from the plotted names. The public files do not uniquely identify all the display choices.

</details>

**Our check.** For [Figure 5D](FIGURE_COMPARISONS.md#fig-5D) we recovered 6 of 8 highlighted names among our first eight. For [Figure 6A](FIGURE_COMPARISONS.md#fig-6A) both HER2-low sets agreed, 25 names in total. The growth factor pairs agree with the directions in 6B–C and S7C–D, though the S7 caption describes the opposite direction. The wider S7B selection remains uncertain.

Figures 5E, 6D–E and S10 ask which cell types might produce a ligand or carry a receptor. They need the cell profiles and the selected tissue regions again. The notebook calls `analyze_interaction` without providing its definition. These panels therefore cannot be reconstructed just from the two ranked workbooks.

## 9. Turn a set of tissue fragments into a comparison of patients

Return to the distance to the nearest vessel. For Patient 1’s first biopsy, the authors have four fragments. All four share a treatment history. There is more information about variation within this biopsy than there would be from one fragment, but there are still only two biopsies from this patient.

[`11_statistical_anslysis.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/9.Statistical%20analysis/11_statistical_anslysis.ipynb) opens `results_df_spatial_vessel_linkerenz.csv` and reads `dist_cancer_area`, the distance produced by notebook 5. It compares the distance by `clinical_type`, grouping observations using `sample_id`. Generalized estimating equations (GEE) allow measurements in the same group to be correlated. The Gaussian model uses an identity link, so a group difference is expressed on the original distance scale. The exchangeable working correlation treats each pair of observations in a group as similarly correlated.

The figure legends describe accounting for patients. The Methods also discuss fragments within slides. A slide, a specimen and a patient can represent different groups, as B14 demonstrates. A **proposed, unavailable** `fragment_key.csv` linking each `batch` and interaction-list row to a specimen, biological patient and actual model group would settle that ambiguity. The clinical table alone does not supply these joins. We therefore could not refit the original vessel comparison. The same limitation applies to models adjusting for ERBB2 abundance or oestrogen receptor status (note that in published Figure S3, ER-adjusted spatial autocorrelation preserves its direction across panels and stays significant in HER2-low, but loses statistical significance in HER2-positive for both Geary’s C, `p = 0.149`, and Moran’s I, `p = 0.178`, as well as in Total Moran’s I, `p = 0.174`).

The authors reused the observations in three other ways.

- **Figure 7** follows three patients over time. As noted in Section 1, the text and Figure 7 legend swap the HER2 groups of Patients 1 and 11 relative to [Table S1](#clinic) (while the plotted HER2 bars match Table S1) and attribute isolated CNS progression to Patient 6 (all-breast biopsies in Table S1; Patient 8 has brain post-progression biopsies). To calculate a percentage change, one needs the selected pre- and post-treatment specimens, the way fragments were combined at each time and the denominator used. The payload comparison also needs the simulator.
- **Figure S11** compares immune composition. This returns to the estimated cell fractions and requires the original definitions of the tumour and surrounding regions.
- **Figure S12** removes `Patient_6_3`, `Patient_8_3` or both after long intervals and intervening therapy. We know which specimens the authors excluded. Repeating the fits requires the fragment measurements for all the other specimens. Notably, Figure S12A (`Full` Total cohort) prints `p = 0.010` with a plotted GEE distance coefficient above `150 µm` (`~165 µm`; `~155 µm` in S12B), conflicting with Figure 3B (`p = 0.003`, where almost all fragment distances lie between `15` and `100 µm`).

<a id="staining"></a>

## 10. Check the vessel finding with a separate staining experiment

The RNA analysis located a vessel indirectly by estimating the abundance of endothelial cells. The investigators also examined separate 4 µm sections by multiplex immunohistochemistry (mIHC). Several protein stains can be read together in the same field of view.

The laboratory recipe is **[`mmc7.xlsx`](https://ars.els-cdn.com/content/image/1-s2.0-S266637912600594X-mmc7.xlsx) · Table S6. Summary of antibody clones, vendors, dilutions, and fluorophore assignments for mIHC**. It tells us which reagents were used. The next records would be images and outlines of regions of interest (ROIs) chosen by a pathologist. **Proposed, unavailable** `multiplex_images/` and `roi_selection.tsv` would preserve the calibrated image channels, selected regions, exclusions and specimen identifiers.

The team used inForm software to segment cells using nuclear staining. CD31 identified endothelial cells and cytokeratin (CK) identified tumour cells. The software exported cell identities and centre coordinates. A **proposed, unavailable derived file** `cell_centroids.csv` with a region ID, cell ID, x, y and marker calls would allow the reader to start after segmentation.

Now consider a vessel running along just one end of a large tumour. Each endothelial cell could have a tumour cell nearby while most tumour cells are far from the vessel. This explains how the two experiments can tell a consistent story and still give different distance values.

| Measurement | RNA maps · Figure 3 | Multiplex images · Figure 4 |
|---|---|---|
| Start at | Each tumour bin | Each CD31-positive cell |
| Find the nearest | Vessel-edge bin | CK-positive tumour cell centre |
| Summarize by | Mean across the fragment | Median across the region |

The staining experiment produced a median for each of 65 regions from ten patients. Those medians and their patient links would let us redraw the distributions, repeat the region-level Mann–Whitney comparison reported as p = 0.006 and investigate how repeated observations affect the result.

The team also subsampled regions and fitted models accounting for repeated measurements. The published output is **[`mmc3.xlsx`](https://ars.els-cdn.com/content/image/1-s2.0-S266637912600594X-mmc3.xlsx) · Table S2. Sensitivity analyses to account for the non-independence of ROIs within the same sample in mIHC analyses**. This is where we can resume the analysis. The workbook supplies coefficients and standard errors from the models. It omits the individual region values. We found no complete author script for going from these images to Table S2.

**Our check.** For one model, the published coefficient is 3.754 and its robust standard error is 2.438. Dividing the first by the second and evaluating the two-sided normal probability gives 0.123612, which rounds to the reported 0.124. [Our `compare.py`](scripts/compare.py) reproduced all four model probabilities after rounding. See `results/06_comparison/staining_wald.csv`. The earlier p = 0.006 belongs to a different test and cannot be recovered from those coefficients.

## 11. Three more experiments ask different questions

**Does the spatial finding recur in another trial?** Figure S6 reports vessel distances and predicted payload ratios for 34 fragments from the independent ESPERO trial (ongoing Phase II study `NCT05530057`, individual participant data sharing: `NO`). We would need its spatial counts, coordinates, tissue assignments and treatment labels. A **proposed, unavailable** `espero_samples.tsv` would connect those separate slides to their outcomes. The primary study archives cannot supply the second cohort. Even with those data the payload prediction still requires TME-PK. Notably, while the article text states ESPERO reproduced the discovery cohort’s payload ratio, Figure S6B (`mmc1.pdf` p. 8) plots resistant fragments **higher** (`~0.14–1.46`, nearly all `~0.28–1.46`) than sensitive fragments (`~0.05–0.20`, `p = 0.005`)—the opposite direction to Figure 3F—and its caption contains a copy-paste reference to *"ERBB2 pseudobulk as a covariate for autocorrelation metrics"*. **Figure S6** concerns this trial. **Table S6** describes the staining reagents.

**Does AREG differ by response in an independent expression dataset?** Figure S8 uses [GSE163882](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE163882), a public study of chemotherapy before surgery. Here we could start at the individual observations. [Our `external.py`](scripts/external.py) matches the sample names in `GSE163882_series_matrix.txt.gz` to the expression columns in `GSE163882_all.data.tpms_222Samples.csv.gz`. We retained HER2-positive tumours negative for oestrogen and progesterone receptors. Among 18 complete responses and 8 cases with residual disease, the raw AREG medians were 0.165 and 0.59 transcripts per million, respectively. The rank test gives p = 0.329946, matching 0.33 in [Figure S8](FIGURE_COMPARISONS.md#fig-S8). See `results/05_external/s8.json` and `external_plot.csv` in that folder. The result offers no statistically significant evidence of a difference at 0.05. These patients received a different treatment. This study and the Wu cell atlas serve entirely separate purposes.

**Could AREG itself affect drug response?** Figure S9 moves to a cell-line experiment. The authors measured plate absorbance as a readout of viability, fitted nonlinear dose–response curves in GraphPad Prism and used an extra sum-of-squares F test to compare half-maximal inhibitory concentrations. A **proposed, unavailable** `viability_readings.csv` would record the individual wells, treatments, concentrations, blanks, controls and replicate IDs. The summary curves cannot recover those measurements. We did not refit them.

<a id="essential"></a>

## 12. Where would a new analysis need the study team’s help?

The most valuable missing information is the **link between locations, reviewed fragments and clinical identities**. The authors may have kept it in several files. A single de-identified table could also carry most of it. A **fundamental record** preserves an observation or choice we cannot uniquely infer. A **derived file** preserves a calculation we could in principle repeat. An annotated object can contain both.

| Question | Fundamental observations or decisions still needed | Example of a derived result we could then calculate |
|---|---|---|
| Which tissue was analysed? | Pre-filter core membership, exclusions, original and reviewed fragment labels, core-to-specimen and fragment-to-patient keys | New tumour and vessel masks, distances, tumour expression and spatial interactions |
| Which patients contributed to each comparison? | Event flags, exact follow-up and inclusion rules, blocking and paired-specimen choices | Survival curves and properly grouped models given the endpoint measurements |
| Which cells were stained? | Multiplex images, channel metadata, reviewed region outlines and specimen links | Cell coordinates, distance distributions and Table S2 sensitivity analyses |
| What happened in ESPERO? | The second cohort’s spatial observations and annotations | Its independent spatial measurements |
| What happened in the cell assay? | Per-well readings, treatments, controls and replicate identities | Dose–response fits |
| How were the routine pathology scores assigned? | Original IHC and ISH images or instrument readings, reviewed fields and scoring decisions | An independent audit of S1. Its recorded observations already suffice for Figure 1C. |

The simulation engine is a **separate software requirement**. Correct tissue assignments would allow a much fuller independent spatial analysis. They would neither supply the missing simulation nor fix every undocumented preprocessing choice.

<details><summary>What would an annotation delivery have to preserve?</summary>

The following are proposed records, with illustrative filenames. The same fields in well-documented AnnData objects, related tables or registered polygons would also work.

| Proposed file | One row describes | Fields that must be connected |
|---|---|---|
| `bin_annotations.tsv` | One location before the count cutoff | Slide, resolution, barcode, core, quality denominator, inclusion, exclusion reason, original cluster, subcluster and reviewed fragment |
| `fragment_key.csv` | One reviewed tissue fragment | Slide, core, fragment ID, `batch`, specimen, patient, collection time, response, HER2 group, model grouping key and corresponding list row |
| `reviewed_regions.tsv` | One manually selected field or boundary | Image identity, coordinate scale, polygon or mask reference, specimen and region purpose |

The final assignments would allow new calculations over the correct units. Earlier labels and decisions are needed to audit how those assignments were made. Further details such as the original cell reference preparation, coordinate units and tie rules matter for exact agreement.

</details>

<a id="scripts"></a>

### Which file would let a reader start where?

The file descriptions follow the authors’ dependencies. All linked programs also appear where they enter the narrative. Files named as outputs are identified from the released code. We did not find these working files in the deposited archives. The exact sequence used for the paper remains uncertain.

<details><summary>Open the reference for all 14 author files, their inputs and their outputs</summary>

### From slides to fragment measurements

**[`1_Quality control and filtering.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/1.Quality%20control%20and%20filtering/1_Quality%20control%20and%20filtering.ipynb)**

- **Input** · `clinical.csv` and `h5ad/{sample}.h5ad` with `core_name` and `total_counts`
- **Method and output** · Split by core and plot count retention in `ratio_counts_by_cutoff.png`. This notebook does not create the annotated inputs for the next steps.

**[`3_median_filtering.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/3.Segmentation%20of%20tumor%20cells%20and%20vessel%20area%20in%20spatial%20transcriptomic%20data/3_median_filtering.ipynb)**

- **Input** · `h5ad_segmented/*_segmented.h5ad` with cell-type estimates
- **Method and output** · Smooth cell maps and write `h5ad_segmented_mf/*_mf.h5ad`. Segmentation and cell-type estimation must already have happened.

**[`2_Tissue fragment and segmentation.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/2.Tissue%20fragment%20and%20segmentation/2_Tissue%20fragment%20and%20segmentation.ipynb)**

- **Input** · The filtered objects from 3 plus existing cluster and core labels
- **Method and output** · Review and combine labels into `batch`. Writes `h5ad_batch/` objects by slide or core. An object can contain several fragments.

**[`processing.py`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/3.Segmentation%20of%20tumor%20cells%20and%20vessel%20area%20in%20spatial%20transcriptomic%20data/processing.py)**

- **Input** · Per-bin intensities and grid coordinates
- **Method and output** · Defines `find_cell_areas` and `select_specific_cell`. Adds mask and edge labels or selects cells for downstream notebooks.

**[`4_Cancer_area_detection_and_Spatial_autocorrelation.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/4.Spatial%20autocorrelation%20of%20HER2%20expression%20in%20cancer%20cell%20areas/4_Cancer_area_detection_and_Spatial_autocorrelation.ipynb)**

- **Input** · `h5ad_batch/` and prepared `clinical.csv`
- **Method and output** · Pool tumour counts, calculate neighbourhood statistics and write `pseudobulk_cancer.csv`, `h5ad_cancer/` and `results_df_spatial.csv`

**[`5_Calculate the cancer vessel diatance.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/4.Spatial%20autocorrelation%20of%20HER2%20expression%20in%20cancer%20cell%20areas/5_Calculate%20the%20cancer%20vessel%20diatance.ipynb)**

- **Input** · `h5ad_batch/` plus `results_df_spatial.csv`
- **Method and output** · Measure distances and write `results_df_spatial_vessel.csv`

### Coarse grids, overlap and drug modelling

**[`Generate_55um_pseudovisium.py`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/6.Mathematical%20modeling%20of%20antibody-drug%20conjugates%20payload%20distribution/Generate_55um_pseudovisium.py)**

- **Input** · `h5ad_segmented_mf/`, including core and cluster labels
- **Method and output** · Aggregate spatial data onto a 55 µm grid and write `h5ad_55um_merged/sp_grid_*.h5ad`

**[`8_PBPK_55um.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/6.Mathematical%20modeling%20of%20antibody-drug%20conjugates%20payload%20distribution/8_PBPK_55um.ipynb)**

- **Input** · `h5ad_55um_merged/` and the separate `pbpk_st` module
- **Method and output** · Simulate drug distribution by subcluster and write `h5ad_pbpk_55um_subcluster_endo/PBPK_ADC_*.h5ad`

**[`6_Tissue fragment and segmentation.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/5.Detection%20of%20HER2%20and%20cathepsin%20gene%20colocalization%20areas/6_Tissue%20fragment%20and%20segmentation.ipynb)**

- **Input** · `h5ad_pbpk_55um/sp_grid_*_mf_pbpk_her2.h5ad`
- **Method and output** · Prepare labelled coarse-grid fragments in `h5ad_batch_55um/`. The expected filenames differ from those written by 8.

**[`7_stopover_pseudovisium.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/5.Detection%20of%20HER2%20and%20cathepsin%20gene%20colocalization%20areas/7_stopover_pseudovisium.ipynb)**

- **Input** · Tissue objects and `results_df_spatial_vessel.csv`
- **Method and output** · Compute STopover overlap and write `results_df_spatial_vessel_linkerenz.csv`. Verify the active directory before interpreting the resolution.

### Gene models, interactions and statistics

**[`9_pseudobulk_cancer_decoupler.R`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/7.Differential%20expression%20gene%20analysis%20and%20Pathway%20activity%20inference/9_pseudobulk_cancer_decoupler.R)**

- **Input** · Gene-by-fragment expression and group labels from `results_df_spatial_vessel_linkerenz.csv`
- **Method and output** · limma writes `DEG_results_HER2_positive.csv` and `DEG_results_HER2_low.csv`. The combined gene export is `Supplementary_table2.csv`. The gene results correspond to published **S3**.

**[`10_commot.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/8.Ligand-receptor%20analysis%20in%20peritumoral%20areas/10_commot.ipynb)**

- **Input** · `h5ad_fragment/` with tumour-edge labels, then the combined fragment table
- **Method and output** · Infer communication, save `commot_result_sub/` objects and write `commot_ranked_result.csv`

**[`10_commat_rra_result.R`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/8.Ligand-receptor%20analysis%20in%20peritumoral%20areas/10_commat_rra_result.R)**

- **Input** · `commot_ranked_result.csv` with row identifiers and the combined fragment table
- **Method and output** · Combine ranks within `sample_id` and then across groups. Draw interaction plots.

**[`11_statistical_anslysis.ipynb`](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/blob/aa6ec5a5a3299517f0303a2b1b691780457c41c2/9.Statistical%20analysis/11_statistical_anslysis.ipynb)**

- **Input** · `results_df_spatial_vessel_linkerenz.csv` with distance, response, time, HER2 and grouping fields
- **Method and output** · Fit repeated-measures models and plot vessel-distance comparisons. This file does not implement every model in the article.

</details>

<a id="tables"></a>

### Which of these results reached a public spreadsheet?

The publisher starts the supplement with [`mmc1.pdf`](https://ars.els-cdn.com/content/image/1-s2.0-S266637912600594X-mmc1.pdf), the supplementary figures. The six workbooks follow. Their full titles above come from the first row of each workbook. The publication step may have included manual editing.

| Workbook | What the authors had already done | Where a reader can resume |
|---|---|---|
| `mmc2.xlsx` · S1 | Collected patient and pathology records, classified specimens and recorded the final fragment counts | Clinical comparisons, with an assumption for the survival curve |
| `mmc3.xlsx` · S2 | Calculated staining distances, subsampled regions and fitted models | Check probabilities from coefficients and standard errors |
| `mmc4.xlsx` · S3 | Selected tumour bins, pooled counts and fitted gene models | Repeat gene p-value adjustment and estimate pathway activity |
| `mmc5.xlsx` · S4 | Predicted and ranked interactions in HER2-positive tissue | Combine the ordered lists and compare selected names |
| `mmc6.xlsx` · S5 | Predicted and ranked interactions in HER2-low tissue | Repeat the same ranking comparison for the low group |
| `mmc7.xlsx` · S6 | Documented the multiplex staining protocol | Review reagents and marker definitions |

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

**What a successful reproduction means depends on the starting file.** In 1C we reached the printed p-values from individual pathology measurements. In 5A we reached the pathway dots from the authors’ gene statistics. In 3B we could measure a distance on their experimental tissue, but we could not recover the fragment-by-fragment patient comparison. That is why the same study can yield a numerical match, a good graphical match and an unresolved biological question.

[Run our analysis](README.md) · [Spatial extension (11 identifiable slides)](spatial_extension/SPATIAL_EXTENSION.md) · [Compare the figures side by side](FIGURE_COMPARISONS.md) · [See what remains unavailable](FIGURE_COMPARISONS.md#missing)
