# Can the spatial analysis of resistance to trastuzumab deruxtecan be reproduced?

**An independent computational workflow for Park et al., [Cell Reports Medicine 7, 103177 (2026)](https://doi.org/10.1016/j.xcrm.2026.103177).**

**Codex · 2026-12-20 09:10 EST Montréal time.** Developed with human direction, Claude Science project planning and independent review by agy. Computing used resources of the Digital Research Alliance of Canada.

Why might two breast tumours with similar amounts of a drug target respond differently? Park and colleagues asked whether the **locations** of target-expressing cells, blood vessels and enzymes that release the drug help explain resistance. This repository follows the evidence from patient measurements to the spatial count grids, then checks the published pathway scores and interaction rankings where the necessary inputs exist.

**What worked.** Both clinical p-values in Figure 1C and the external comparison in Figure S8 agree at the precision printed in the paper. Starting from the authors’ interaction lists recovered 25 of 25 highlighted interactions for the low group and 6 of 8 for the positive group. Only 3 of those 25 low-group names still qualified in every analysis omitting one patient. All 16 slide matrices passed count checks.

**Where the evidence ends.** The archives identify the tissues on a slide. Four slides contain two specimens each, and we found no verified map of which bins belong to which specimen. The original reviewed fragment boundaries are also missing. This prevents a direct test of the main spatial resistance claims. A working downstream calculation from published intermediate tables cannot validate the missing upstream analysis.

## Quick start

The first result needs one workbook. The full table analysis needs four workbooks, two public expression files and pathway weights. The spatial analysis is optional and substantially larger.

Run commands from the repository root in Bash on Linux x86-64. Install [uv](https://docs.astral.sh/uv/) for Python, and [micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html) for the R steps. The download commands use curl. R installation also requires a working build toolchain and make. The example uses a new local software directory and keeps data and results outside version control.

```bash
bash envs/install.sh base
source envs/activate.sh base
bash run.sh test
mkdir -p input
```

Download the original **Table S1** workbook from the [article’s supplemental information](https://doi.org/10.1016/j.xcrm.2026.103177) into `input/mmc2.xlsx`. Use the downloaded bytes directly. Opening and saving in a spreadsheet can change identifiers and checksums.

```bash
bash run.sh clinical
cat results/clinical.json
```

Open `results/survival_scenarios.png` to see how a change to one censoring assumption affects the survival curve. The scenario is reconstructed from the clinical table. The file `curve_agreement.json` compares the resulting steps to readings from Figure 1B.

<details><summary>Run all four workbooks, pathway scores, interaction rankings and the external comparison</summary>

| Published input | Local file | Role |
|---|---|---|
| Table S1 | `mmc2.xlsx` | Clinical measurements and specimen register |
| Table S3 | `mmc4.xlsx` | Gene-level statistics from the authors’ model |
| Table S4 | `mmc5.xlsx` | Ordered interactions for the positive group |
| Table S5 | `mmc6.xlsx` | Ordered interactions for the low group |

Place all four in the input directory. The R installation uses a pinned Linux environment and two checksummed Bioconductor source packages. Run the network command once in an empty input location for that file. It refuses to overwrite an existing network. The external download is independent of the spatial study.

```bash
bash envs/install.sh r
source envs/activate.sh base
bash run.sh fetch-external
bash run.sh network
bash run.sh tables
bash run.sh check
cat results/comparison.json
```

The comparison command checks for the **observed partial match** in Figure 5D. A passing check means the workflow regenerated the comparison, including the two missing names. To run individual steps use `clinical`, `genes`, `ranks`, `external` or `pathways` in place of `tables`. The last command needs the saved network. The external step needs the public data. The rankings require R and Tables S1, S4 and S5.

The input manifest in `config/inputs.tsv` records SHA-256 checksums. A provider can update a file. A fingerprint failure stops the affected calculation. Preserve the old and new versions separately, check the source, and describe any recalculation as a new version. The pathway calculation is specific to the retrieved human PROGENy network of 500 targets per pathway. Its historical equivalence to the authors’ network is unknown.

</details>

## 1. Understanding the paper

Trastuzumab deruxtecan (T-DXd) is an antibody–drug conjugate. The antibody recognises human epidermal growth factor receptor 2 (HER2). A linker connects it to a toxic payload. The paper examines several points where delivery or action might differ between specimens.

- **Target distribution.** A tumour with positive cells distributed throughout might expose nearby cells to released drug. The authors call this the bystander effect. Their spatial statistics ask whether expression of ERBB2, the gene encoding HER2, clusters locally.
- **Access and release.** A vessel provides a possible route into the tissue. The paper measures distance to estimated vessel boundaries. It also asks whether ERBB2 overlaps spatially with the genes encoding cathepsins B and L, enzymes involved in linker cleavage. Expression and proximity are indirect measurements of these processes.
- **Cell signalling.** Cells might survive exposure through other signalling pathways. The authors compare gene statistics and predicted communication between nearby cells, highlighting amphiregulin (AREG) and the epidermal growth factor receptor (EGFR).

The authors called a pretreatment specimen sensitive if the patient had a complete or partial response or stable disease lasting more than six months. They classified specimens taken after progression as resistant. These labels describe treatment history and response. They do not imply that every cell in a specimen responds the same way.

The study includes 13 patients, 20 specimens and 18 specimens after quality exclusions. The authors report 46 fragments. The HER2-positive and HER2-low groups contain eight and five patients respectively. A patient can supply both sensitive and resistant specimens. A fragment contains many square measurement units called bins. Millions of bins do not provide millions of independent patient observations.

## 2. Following the evidence

| Step | Input and method | What can be concluded |
|---|---|---|
| 1. Clinical | Table S1, independent exact tests and survival scenarios | Direct numerical comparison for amplification and a conditional explanation of Figure 1B |
| 2. Count grids | Space Ranger outputs, ordered barcodes, gene identifiers and coordinates | Count integrity and slide-level coverage |
| 3. Registration | Alternative position lists, binary masks and two image coordinate systems | Placement and image coverage only |
| 4. Cell mixtures | Public reference, cell annotation and spatial filtering | One whole-slide diagnostic on B01 |
| 5. Spatial endpoints | Original fragment selection, masks and patient attribution required | The main spatial effects remain unresolved |
| 6. Gene statistics | Table S3, multiple-testing audit and joint pathway regression | Downstream statistics conditional on supplied gene values |
| 7. Interaction lists | Tables S4 and S5, two stages of rank aggregation | Agreement of selected names conditional on grouping |
| 8. External expression | Separate public cohort and independent response comparison | A numerical check in a different treatment setting |

Steps 1, 2, 3, 4 and 8 use public measurements or reference data directly. Steps 6 and 7 deliberately start from published derived tables. The code for those steps never passes their values to the spatial reconstruction.

<details><summary>Which upstream scripts exist, and what does this repository implement?</summary>

The numbering below follows the authors’ source files. The workflow in this repository uses independently written code and leaves the upstream repository unchanged.

| Upstream material | Available starting point | What runs here |
|---|---|---|
| Clinical and external comparisons | Table S1 and public expression measurements. No complete figure-generation workflow. | Independent rank tests, graphical survival scenarios and external sample selection |
| Notebooks 1–2 | Quality filtering and label merges. The original annotated objects and splitting program are missing. | Matrix validation, counts under both threshold rules and a registration audit |
| Notebook 3 and its helper | Filtering code. The original cell estimates and full annotation workflow are missing. | A new B01 cell mixture calculation and median filter using the public reference |
| Notebooks 4–5 | Spatial statistics and vessel calculations. Reviewed regions are missing. | A pooled B01 distance diagnostic only |
| Notebooks 6–8 | Grid conversion, overlap code and a call to a separate drug model | No fragment-level overlap result or simulation. The drug model itself is missing. |
| Script 9 | Gene model and pathway inference. Table S3 contains the gene statistics. | Independent gene checks and pathway regression using those statistics |
| Notebook and script 10 | Spatial communication and aggregation code. Tables S4–S5 contain ordered lists. | New aggregation from those lists and sensitivity to ties and patient inclusion |
| Notebook 11 | Statistical analysis code that expects precomputed endpoints | No patient model without a verified table of fragment endpoints |

A calculation can run correctly on a slide even when the patient comparison remains impossible. For example, a known coordinate pair lets us check a distance in micrometres. A comparison by response also needs to establish which tumour and vessel regions came from the same specimen.

</details>

## 3. Clinical results and the survival discrepancy

For Figure 1C, nine sensitive and six resistant tissue measurements had amplification data. These observations include repeat specimens from the same patient. The two-sided Mann–Whitney tests compare ranks. Enumerating all 5,005 ways to allocate 15 ranks to groups of nine and six confirmed the exact probabilities returned by the statistical software.

| Measurement | Sensitive median | Resistant median | Recomputed p | Printed p |
|---|---|---|---|---|
| HER2 to CEP17 ratio | 4.37 | 1.75 | 0.775624 | 0.776 |
| HER2 copy number | 9.4 | 5.575 | 0.606993 | 0.607 |

The first measurement uses a chromosome 17 reference probe (CEP17). The data provide little evidence for a difference in these two measures. They do not establish equivalence. Seven of eight HER2-positive patients and four of five HER2-low patients met the response definition. For stable disease we used the recorded progression-free time to check the six-month criterion.

<details><summary>Why 23.0 months can appear in the figure and why 20.5 remains unexplained</summary>

Table S1 gives progression-free times and reasons for stopping treatment. The original event indicators are unavailable. As a diagnostic assumption we counted a recorded progression as an event and censored the ongoing treatment and the pneumonitis stop. The Kaplan–Meier estimate then first reaches or crosses 50% at **23.0 months** in the positive group and **5.46 months** in the low group. This agrees with the graph’s 23.0 and 5.5 months after rounding.

The positive curve has six downward steps and two visible censor marks, near 11.6 and 30.5 months. The low curve has five downward steps. All reconstructed step times are within 0.05 months of the values visually transcribed from Figure 1B. The plotting comparison uses the same graph that motivated the scenario, so this is an explanation of the figure. It cannot verify event status independently.

Counting the pneumonitis stop as an event instead gives 18.32 months at first crossing and 20.66 months using the midpoint of a plateau at exactly 50%. We enumerated all 128 positive-group event patterns with ongoing treatment censored. Neither convention yielded the **20.5 months** in the text from the supplied times. The patterns are logical possibilities with no assigned probabilities. We made no survival significance test. The table has five patients with pre- and post-treatment specimens before exclusions and three after exclusions. The paper’s text mentions four.

</details>

## 4. Spatial workflow

<details><summary>Storage, downloads and commands for the optional large steps</summary>

The 16 original archives total about 304.2 GB compressed. Allow at least 330 GB of free space for the archives, selected inputs and temporary work, plus software and caches. Use a persistent filesystem with room for interrupted downloads. The command below downloads the large archives only when explicitly invoked. The exact record, filename, byte count and source MD5 checksum for each archive appear in `config/slides.tsv`. Alternatively obtain the archives from the [Zenodo community](https://zenodo.org/communities/tdxd-visiumhd/records) and put them directly under `input/` with their original names.

```bash
source envs/activate.sh base
bash run.sh fetch-slides
bash run.sh spatial
bash run.sh registration
```

With local archives, replace `fetch-slides` with `stage`. Staging reads the archives serially and verifies the selected members against `config/members.tsv`. Only regular files on the list are extracted. Repeating the command rechecks existing staged members. The registration step needs the archives again to read additional files listed in `config/registration.tsv`. For the smaller B01 demonstration alone, use these commands.

```bash
bash envs/install.sh spatial
source envs/activate.sh spatial
bash run.sh fetch-slides B01
bash run.sh fetch-reference
bash run.sh pilot
```

For locally supplied B01 replace `fetch-slides B01` with `stage B01`. The pilot uses the [GSE176078 breast cancer reference](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078). One reference calculation used about 5.83 GiB of peak process memory. A 16 GiB allocation gives headroom for this pilot. Large archives are read sequentially, so download and storage throughput affect the runtime considerably.

</details>

Each bin corresponds to an 8 µm square. We check the matrix against the gene list, barcode list, positions and reported summary metrics, then keep raw integer counts. The Methods retain bins with **at least ten** counts. The published plotting notebook uses **more than ten**. Across all deposited matrices, including excluded material, 4,665,743 meet the first definition and 4,569,505 meet the second. Exactly 96,238 bins account for the gap.

Only one of the eleven eligible single-tissue slides retains 90% or more of deposited tissue bins under the strict rule. The authors’ Figure S13 uses sample-specific inputs. Reproducing it requires knowing which bins belonged to each core before applying a threshold. The later position files supply the same coordinates and tissue flags, with no extra core labels.

**Image coverage.** On the four shared slides and six slides with image exceptions, counting the overlap once gives nine slides. We checked 6,320,196 grid positions. Of the retained bins, 13,609 centres fall outside at least one microscope image. All 13,609 of those centres project into the separate CytAssist instrument images with the supplied coordinate transforms. This establishes where their centres fall. It does not establish whether the bins contain tissue or whose tissue they contain.

<details><summary>Two exploratory checks that do not require the reviewed fragment labels</summary>

**Whole-slide expression.** On the eleven eligible single-tissue slides we summed counts across all cell types, divided by the total count in the same bins and multiplied by one million. We repeated this using only centres inside both microscope images. The largest absolute percentage change across the four genes on eleven slides was 0.58% for CTSL on B10. Whole-slide averages can conceal local effects. They cannot substitute for a tumour-specific comparison.

**Cell mixtures and distance.** For B01 the cell annotation method TACCO uses the expression profiles of 100,064 reference cells to estimate nine cell-type proportions in each retained bin. We applied one missing-aware three-by-three median pass. Otsu’s method separates each estimated abundance into two classes. Binary erosion identifies the edge of the high-abundance class. We converted coordinates to micrometres and measured from each tumour-class bin to the nearest endothelial edge, checking a sample by direct distance calculations.

| B01 input | Bins | Estimated tumour bins | Vessel edge bins | Mean distance in µm |
|---|---|---|---|---|
| All retained | 130,966 | 52,780 | 24,516 | 10.750 |
| Inside both images | 130,948 | 52,777 | 24,509 | 10.746 |

Both calculations use one pooled slide and the same initial cell estimates. Pooling mixes normal and tumour strips when setting thresholds. A nearest edge can even lie on the other side of an empty gap. The small difference between the two means only tests the influence of image coverage here. We do not estimate a patient response effect from these numbers.

</details>

## 5. What the spatial files cannot tell us

The [authors’ code at the inspected commit](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/tree/aa6ec5a5a3299517f0303a2b1b691780457c41c2) starts with annotated files. The deposit supplies earlier Space Ranger outputs. Notebook 2 uses pre-existing cluster labels and manually merges selected pieces. The original splitting program, curvsplit, and the reviewed assignments are unavailable. On B01 a reconstruction based on the Methods joined visibly distinct strips and divided smaller regions into many pieces. We did not accept these boundaries or adjust the method until the number matched Table S1.

A slide identifier and barcode locate a measurement. A core identifier links it to a specimen. A reviewed fragment identifier defines the area within which a tumour mask, vessel edge or neighbourhood is measured. These links serve different purposes. Missing any one can change the question being tested. B13–B16 have two specimens each, including every resistant HER2-low specimen. Assigning a patient from the order of names in an archive or from a similar-looking expression pattern would make the result unreliable.

| Paper section | Measurement or claim | Why it cannot be evaluated fully here |
|---|---|---|
| Figures 2B–C | Higher tumour ERBB2 in the positive group and lower expression in its resistant specimens | Tumour-specific pooled expression requires the reviewed fragments and cell masks |
| Figures 2E–F, S3 and S14 | More dispersed ERBB2 in sensitive tissue | Moran’s I and Geary’s C depend on which bins are neighbours inside each tumour region |
| Figures 3B and S4 | Greater distance to vessels in resistant tissue | The B01 diagnostic cannot provide the patient-level comparison |
| Figures 3D and S5 | Less overlap of ERBB2 with cathepsin genes in resistant low-group tissue | The 55 µm grid and overlap components need the original fragment area and specimen key |
| Figures 3F and S15 | Lower predicted tumour-to-neighbouring-tissue payload ratio in resistant low-group tissue | The distribution engine and its complete specification are unavailable. A replacement pharmacokinetic model would be a separate research project. |
| Figure 4 and Table S2 | Staining comparison across 65 regions from ten patients, reported p = 0.006 | Individual cell coordinates and region measurements are missing. A reported regional p-value is insufficient to repeat patient adjustment. |
| Figures 5E–G, 6 and S10 | Cell-specific signalling and expression | The interaction lists support a rank comparison only. Cell annotations, helper functions and original region membership are incomplete. |
| Figures 7, S11 and S12 | Vessel distances increased by 12.8%, 17.9% and 33.4% in three pairs. The authors also examined immune composition and late-specimen exclusions. | The response models need the same missing fragment-level endpoints and region definitions |
| Figures S6 and S9 | Independent trial and cell-viability experiments | The separate spatial cohort and raw cell-assay replicates are unavailable |

The missing part most likely to unlock several analyses is a de-identified table keyed by slide and barcode with pre-filter core membership, inclusion in the quality-control denominator, reviewed fragment ID and exclusion status, together with a core-to-specimen key.

## 6. From gene statistics to pathways

The authors modelled expression in tumour regions, accounting for repeated fragments from a patient. We start downstream, with the gene statistics in Table S3. Positive t statistics indicate higher modelled expression in resistant fragments. They are not new effect estimates from the whole-slide counts.

For each of the two clinical groups, all 18,085 rows passed a sign check between the effect and t statistic. Recomputing Benjamini–Hochberg adjustments from the published probabilities gave a largest absolute difference of 6.44e-15. No individual gene met an adjusted 0.05 threshold. A pathway can still show a signal if many genes change together.

| Pathway | Positive group score | Adjusted p | Low group score | Adjusted p |
|---|---|---|---|---|
| Androgen | -1.811 | 0.133 | 0.087 | 0.931 |
| EGFR | 4.439 | 4.23e-05 | 3.884 | 0.000361 |
| Estrogen | 0.215 | 0.83 | 4.020 | 0.000273 |
| Hypoxia | -1.672 | 0.147 | 1.311 | 0.222 |
| JAK-STAT | -4.888 | 7.2e-06 | 7.364 | 1.3e-12 |
| MAPK | 3.394 | 0.00242 | 2.378 | 0.0349 |
| NFkB | -0.377 | 0.824 | -0.317 | 0.809 |
| PI3K | 6.167 | 9.98e-09 | -2.084 | 0.0521 |
| TGFb | -1.773 | 0.133 | 7.586 | 4.85e-13 |
| TNFa | 0.292 | 0.829 | 3.168 | 0.00359 |
| Trail | 2.019 | 0.122 | -3.388 | 0.00198 |
| VEGF | -1.468 | 0.199 | 1.917 | 0.0704 |
| WNT | 1.851 | 0.133 | 2.089 | 0.0521 |
| p53 | -1.158 | 0.314 | 2.100 | 0.0521 |

The authors highlight PI3K and EGFR in the positive group. Both scores are positive and pass the adjusted threshold there. EGFR also has a positive score in the low group. The gene encoding its ligand amphiregulin has t = 3.365 in the positive group and 0.592 in the low group. The low-group WNT, vascular endothelial growth factor and hypoxia scores are positive with adjusted probabilities above 0.05. Comparing separate group scores does not directly test a difference between groups.

<details><summary>How the date error and pathway background are handled</summary>

We read the original Excel cell types and serial values. Twenty of the 28 date cells can be mapped to DEC1 or MARCH3 through MARCH11 using the measured gene panel. March 1 could mean MARC1 or MARCH1. March 2 could mean MARC2 or MARCH2. These eight ambiguous rows retain anonymous cell keys. Neither the candidate names nor the anonymous keys have exact matches in the weight table. We preserve their observed statistics in the regression background.

For each group a joint linear regression predicts gene t statistics from the 14 pathway weight columns and an intercept. We matched 6,651 of 7,000 nonzero weights by literal symbol. Unmatched genes receive zero weights. The score is the coefficient divided by its standard error. We adjust across the 14 tests within each group. During development we verified all 28 scores to within 2 × 10⁻¹² against a separate decoupleR calculation. The distributed workflow fits the model in Python. It uses decoupleR for network retrieval and does not repeat this independent validation. This checks the calculation on the same inputs. The original authors’ network snapshot and raw fragment-level statistics cannot be recovered from this check.

</details>

## 7. Which interactions move up the ranking?

The paper infers candidate communication around tumour borders. Tables S4 and S5 supply 4,932 ordered entries in 46 lists. We checked list counts by patient, response and subtype against Table S1. We do not know the precise spatial identity of each row.

We first combine lists within a patient and response using robust rank aggregation. A patient with both specimen types can contribute to both arms. We then aggregate patients in each arm. A smaller numerical rank means greater prominence. To qualify, the resistant score must be below 0.05, the sensitive score at least 0.05 and the resistant rank smaller.

- **Figure 5D.** We select 11 names for the positive group. Among the first eight, 6 match the plotted names. PSAP and PSAP–GPR37 have resistant scores of 0.199 and 0.193. Their ranks improve, but their scores miss the threshold. EGF and GAS6–MERTK appear in the rerun’s first eight.
- **Figure 6A.** Both low-group sets match the published legend, including the split into 13 and 12. The three vascular endothelial growth factor pairs and three platelet-derived growth factor pairs improve in the low group. In the positive group all six lose prominence, as plotted in Figure S7C–D. The caption describes the opposite direction.
- **Sensitivity to ties.** Alphabetically ordering exact ties after combining multiple lists within patients changed the final selection. The positive group went from 11 to 13 selected names, with 9 in common. The low group went from 25 to 31 selected names, with 25 in common. The ordering of tied names can therefore affect which signals pass the threshold.

### How much does one patient matter?

We removed each patient in turn, including all their sensitive and resistant lists together. We then recomputed both ranking stages and counted which names still met the original rules. An interaction absent from both remaining arms cannot qualify.

| Group | Patients omitted one at a time | Selected with all patients | Original names retained per run | Original names retained in every run | Runs selecting AREG–EGFR |
|---|---|---|---|---|---|
| Positive | 8 | 11 | 6–11 | 5 | 5 of 8 |
| Low | 5 | 25 | 8–25 | 3 | 0 of 5 |

An independent Python calculation starting from the same within-patient orders confirmed the selection frequencies for all 844 group-by-name combinations. A close match to a printed list can coexist with substantial dependence on which patients contributed. Each omission can change the number of lists, the names available for ranking and the scores. These counts describe sensitivity to patient inclusion. They are neither confidence levels nor independent tests of a drug mechanism.

<details><summary>What the scores mean</summary>

Robust rank aggregation asks how surprising an item’s ordered positions across lists would be under random ordering. A singleton retains its original order in the first stage. We use the package’s tie ordering there and average tied ranks in the final comparison. An absent name receives the arm size plus one as its rank and 1.5 as a placeholder score. This placeholder is not a probability.

The original grouping key is missing, so there may be other valid ways to group lists. The comparison cannot identify the reason for the two different labels. We preserve the full union of names. We did not reproduce a plotting-only row removal based on an unexplained difference of −304. The ranking does not directly demonstrate signalling between cells.

</details>

## 8. External comparison

[Series GSE163882](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE163882) contains pretreatment expression measurements from a separate neoadjuvant treatment setting. We matched all 222 samples by name, then selected HER2-positive samples negative for both oestrogen and progesterone receptors. Median amphiregulin expression was 0.165 transcripts per million in 18 complete responses and 0.59 in eight specimens with residual disease. The two-sided rank test gives p = 0.329946, which rounds to the printed 0.33.

The direction agrees with Figure S8. The comparison provides no statistically significant evidence at the 0.05 level. It cannot establish a treatment-specific mechanism for T-DXd. The test uses raw deposited values and a tie correction. For display we use log base two of one plus the expression value, an interpretation of the displayed scale.

## 9. Running and checking the workflow

<details><summary>Directory layout, alternate paths and Slurm</summary>

| Location | Contents |
|---|---|
| `README.html` | Standalone reading copy of this guide with sections expanded |
| `config/` | Input names, source records and file fingerprints |
| `envs/` | Python package lists, explicit R environment and source checksums |
| `scripts/` | Original analysis, acquisition, comparison and plotting code |
| `tests/` | Small examples, including invalid data that must be rejected |
| `jobs/` | A generic Slurm batch template. Supply your own account or partition at submission. |
| `input/` and `results/` | Created locally. The repository contains neither the downloaded data nor run outputs. |

Set `INPUT_DIR`, `OUTPUT_DIR` and `SOFTWARE_DIR` to absolute paths before running if the defaults are unsuitable. Use a fresh output directory for each analysis version. All table commands and their final comparison must point to the same output directory. The environment scripts use Python 3.10.18 and R 4.4.3. The larger Python environment includes the base packages. Keep the numerical library path set by the activation script when using the cell annotation package.

For example, after installing the environments and providing the inputs, submit from the repository root. Wait for successful completion before running a dependent step. The large download may require multiple jobs. Pass one or more slide codes to limit a download, for example `bash run.sh fetch-slides B01 B02`.

```bash
sbatch jobs/run.sbatch clinical
sbatch jobs/run.sbatch tables
```

Run the examples separately or use different output directories. The batch script records the job ID, node, script snapshot and output log locally. It checks both the exit code and the completion message. Local use does not require Slurm.

</details>

<details><summary>Outputs and validation</summary>

| Output | What to inspect |
|---|---|
| `clinical.json`, `curve_agreement.json` | Patient and tissue counts, exact tests, survival scenarios and visual comparison errors |
| `gene_audit.json`, `dates.csv`, `pathways.csv` | Probability checks, ambiguous identifiers, scores and adjustments |
| `Positive_ranks.csv`, `Low_ranks.csv`, `tie_sensitivity.json` | Complete ranks, selection and the effect of tie ordering |
| `*_omissions.csv`, `*_stability.csv` | Counts per omission and per interaction. Omission numbers follow first appearance of each patient within the subtype. |
| `s8.json`, `comparison.json` | External test and checks against published figures |
| `slides.csv`, `retention.csv`, `registration.csv` | Coverage, both threshold conventions and position checks |
| `whole_slide.csv`, `image_sensitivity.csv`, `pilot.json` | Exploratory analyses, separate from the study’s fragment-level results |

The external step writes `external_plot.csv` with the response and expression values needed to draw the plot. Keep all locally generated files outside version control. The table workflow generates five charts locally. Open `measurements.png` for Figures 1C and S8, `survival_scenarios.png` for Figure 1B, `pathways.png` and `contributions.png` for Figures 5A–B, and `ranks.png` for selected interactions in Figures 5, 6 and S7. The test command checks checksum rejection, ambiguous gene dates, known survival curves, the count boundary, duplicated coordinates, empty vessel sets and a known distance. Successful tests establish software behaviour on those inputs. They cannot establish that an unobserved fragment label is correct.

</details>

<details><summary>Glossary and sources</summary>

- **HER2** is human epidermal growth factor receptor 2. ERBB2 is its gene. EGFR is epidermal growth factor receptor.
- **AREG** is amphiregulin. The gene symbols for cathepsin B (CTSB) and cathepsin L (CTSL) appear in the whole-slide check.
- **PI3K** denotes phosphoinositide 3-kinase. The pathway labels include mitogen-activated protein kinase (MAPK), Janus kinase (JAK), signal transducer and activator of transcription (STAT), the Wingless-related signalling family (WNT) and vascular endothelial growth factor (VEGF). PROGENy is the pathway weight collection.
- **PSAP** denotes prosaposin. GPR37 is G protein-coupled receptor 37. Other labels include epidermal growth factor (EGF), growth arrest specific 6 (GAS6) and the Mer receptor tyrosine kinase (MERTK).
- The annotation tool (TACCO) estimates the contributions of reference cell types to observed expression. A spatial bin can contain material from several cells.
- Storage is quoted in decimal gigabytes (GB) and memory in binary gibibytes (GiB). A file fingerprint uses the Secure Hash Algorithm (SHA) with 256 bits. Each local job has an identifier (ID).
- **T-DXd** is trastuzumab deruxtecan. The time stamp uses Eastern Standard Time (EST).
- Primary sources are [Park et al. and the supplement](https://doi.org/10.1016/j.xcrm.2026.103177), the [upstream code](https://github.com/minkichoi1103/T-DXd-Visium-HD-spatial-transcriptomics-analysis/tree/aa6ec5a5a3299517f0303a2b1b691780457c41c2), the [spatial archives](https://zenodo.org/communities/tdxd-visiumhd/records), [reference cells](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078) and [external expression cohort](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE163882). Cite the study and data sources when using this workflow. The upstream scripts and paper figures are not redistributed here.

</details>
