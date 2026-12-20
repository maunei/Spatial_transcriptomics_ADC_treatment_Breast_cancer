# Can the spatial analysis of resistance to trastuzumab deruxtecan be reproduced?

**An independent reproduction of Park et al., *Spatial transcriptomics uncovers pharmacokinetic and tumor-intrinsic determinants of resistance to trastuzumab deruxtecan in breast cancer*, [Cell Reports Medicine 7, 103177 (2026)](https://doi.org/10.1016/j.xcrm.2026.103177).**

**Codex · 2026-12-20 13:43 EST Montréal time.** Developed with human direction, Claude Science project planning and independent review by agy. Computing used resources of the Digital Research Alliance of Canada.

Why might two breast tumours with similar amounts of a drug target respond differently? Park and colleagues asked whether the **locations** of target-expressing cells, blood vessels and enzymes that release the drug help explain resistance. This repository follows the evidence from patient measurements to the spatial count grids, then checks the published pathway scores and interaction rankings where the necessary inputs exist.

**What worked.** Both clinical p-values in Figure 1C and the external comparison in Figure S8 agree at the precision printed in the paper. Using the authors’ interaction lists, we recovered 25 of 25 highlighted interactions for the low group and 6 of 8 for the positive group. Only 3 of those 25 low-group names still qualified in every analysis omitting one patient. All 16 slide matrices passed count checks.

**Where the evidence ends.** The archives identify the tissues on a slide. Four slides contain two specimens each, and we found no verified map of which bins belong to which specimen. The original reviewed fragment boundaries are also missing. This prevents a direct test of the main spatial resistance claims. A working downstream calculation from published intermediate tables cannot validate the missing upstream analysis.

## Run the workflow

**Start with the clinical route if you have one workbook.** The table route adds the gene, interaction and external comparisons. The two spatial routes can run independently of the workbooks. The complete route includes every runnable analysis.

![Workflow from software setup through the two branches. Table S1, the derived tables and the external cohort lead to separate comparisons. Slide archives lead to count checks, registration and a B01 demonstration.](figures/fig_workflow.png)

[Open the scalable diagram](figures/fig_workflow.svg) · [Numbered jobs](jobs/) · [Settings template](settings.local.yaml.example) · [Input fingerprints](config/inputs.tsv)

| Route | Job numbers | What to supply | Where to look first |
|---|---|---|---|
| `clinical` | 00, 01 | Table S1 | `results/01_clinical/survival_scenarios.png` |
| `tables` | 00–06 | Tables S1, S3, S4 and S5 | `results/06_comparison/comparison.json` |
| `spatial` | 00, 07–09 | 16 slide archives | `results/08_spatial/slides.csv` and `results/09_registration/registration.csv` |
| `pilot` | 00, 10 | B01 only, plus a public reference | `results/10_pilot/pilot.json` |
| `all` | 00–10 | Four workbooks and all slides | The eight numbered results folders below |

### 1. Get the code and set the locations

Use Bash on Linux x86-64 with Python 3.9 or later, curl and [uv](https://docs.astral.sh/uv/). For `tables` and `all` also install [micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html) and make. Step 00 creates the analysis environment with Python 3.10.18. Step 02 sets up R 4.4.3. Only step 10 installs the larger spatial Python environment.

Clone the repository using its **Code** menu. From the root of the clone, copy the template once if you want to change the defaults or use Slurm. Edit only `settings.local.yaml`. Git ignores this file.

~~~bash
cp -n settings.local.yaml.example settings.local.yaml
bash setup_and_run_all.sh plan tables
~~~

The plan prints the submission commands without creating directories, requesting resources or downloading anything. `JOB_00` and similar labels stand for future job numbers. The plan may include your local account and paths. Keep it private.

<details><summary>Settings for a cluster or a workstation</summary>

[Public defaults](settings.yaml) apply to every key you leave out. Supply one key and one literal value per line, with comments on separate lines. Use absolute paths or paths relative to the checkout. This workflow uses a simple text settings format (YAML). The reader accepts plain strings and matching single or double quotes. It does not evaluate shell expressions, expand variables or accept parent-directory traversal.

| Setting | Meaning |
|---|---|
| `input_dir` | Original workbooks, downloads and staged members. Defaults to `input/`. |
| `results_dir` | Numbered analytical outputs. Defaults to `results/`. Use a fresh directory for each independent run. |
| `software_dir` | A writable location for `base/`, `r/` and `spatial/`. Defaults to `.software/`. |
| `logs_dir` | Scheduler output and per-job snapshots. Defaults to `logs/`. |
| `bin_dir` | Optional directory containing uv or micromamba. Otherwise the programs must be on your command search path. |
| `slurm_account`, `partition` | Site-specific Slurm options. Leave blank to use scheduler defaults. |
| `notify_email` | Blank disables mail. An address requests start, completion and failure messages. |
| `modules` | Optional space-separated environment modules. If supplied, the job purges existing modules before loading the listed ones. |

Use different locations for inputs, results, software and logs. All must be accessible to the compute nodes. Jobs need Bash and a bootstrap Python interpreter before loading any modules. Keep the checkout, settings and input files unchanged while a chain is running. Use a separate checkout and separate writable locations for simultaneous runs.

</details>

### 2. Place the original files

Download the required workbooks from the [paper’s supplemental information](https://doi.org/10.1016/j.xcrm.2026.103177). Put them directly in `input_dir` with the following names. Preserve the original bytes. Opening and resaving a workbook can alter gene identifiers and will change its fingerprint.

| Published input | Local file | Role |
|---|---|---|
| Table S1 | `mmc2.xlsx` | Clinical measurements and specimen register |
| Table S3 | `mmc4.xlsx` | Gene-level statistics from the authors’ model |
| Table S4 | `mmc5.xlsx` | Ordered interactions for the positive group |
| Table S5 | `mmc6.xlsx` | Ordered interactions for the low group |

The external comparison retrieves GSE163882 from the Gene Expression Omnibus. Step 02 obtains the human PROGENy pathway weights through decoupleR. Step 10 retrieves the GSE176078 reference. Each step reuses existing files after verification. On clusters with restricted outbound access, prepare the software and downloads on an internet-connected Linux host sharing those locations. The [input manifest](config/inputs.tsv) identifies the expected files and hashes. A changed fingerprint stops the affected calculation. Do not bypass it to force a comparison.

### 3. Choose one command

For a **local run**, these are alternatives. Use `local` on a workstation or inside an adequate allocation. Avoid heavy work on a shared login node.

~~~bash
bash setup_and_run_all.sh local clinical
bash setup_and_run_all.sh local tables
~~~

For **Slurm**, submit once from the repository root. The launcher prints a run identifier, job numbers and ready-to-copy monitoring commands. Submission returns before execution finishes. Each dependent job waits for its prerequisites to exit successfully.

~~~bash
bash setup_and_run_all.sh submit tables
~~~

<details><summary>Run the spatial data, one slide or everything</summary>

The 16 original archives total about 304.2 GB compressed. Allow at least 330 GB of free space for the archives, selected inputs and temporary work, plus software and caches. Use a persistent filesystem with room for interrupted downloads. The exact record, filename, byte count and source MD5 checksum for each archive appear in `config/slides.tsv`. Alternatively obtain the archives from the [Zenodo community](https://zenodo.org/communities/tdxd-visiumhd/records) and put them directly under your input directory with their original names.

With the original archives in `input_dir`, choose one command below. The complete route also needs the four workbooks.

~~~bash
bash setup_and_run_all.sh submit pilot
bash setup_and_run_all.sh submit spatial
bash setup_and_run_all.sh submit all
~~~

To have the workflow download the required Zenodo archives, **add the explicit download flag**. The first example retrieves only the B01 archive, about 7.56 GB, if missing. The second can retrieve all 16. The B01 reference is a separate download. Substitute `local` for `submit` to run sequentially.

~~~bash
bash setup_and_run_all.sh submit pilot --download-slides
bash setup_and_run_all.sh submit all --download-slides
~~~

The spatial branch can also be prepared in smaller batches after step 00. The lower-level commands below use the default paths. For custom locations export `INPUT_DIR` and `SOFTWARE_DIR` as absolute paths first.

~~~bash
source envs/activate.sh base
bash run.sh fetch-slides B01 B02
~~~

Retain the archives through step 09. Staging verifies the selected members again when it finds them locally. Registration reads three additional files per audited slide unless those files are already staged and verified.

</details>

### 4. Read the comparison

For `tables` and `all`, inspect `results/06_comparison/comparison.json` after step 06 succeeds. A pass means the calculation recovered the documented agreement **and the documented discrepancies**. In particular, the positive-group comparison should list PSAP and PSAP–GPR37 as paper-only names. A perfect match would require investigation.

| Analysis | Comparison with the paper | What it tests |
|---|---|---|
| Figure 1C | Both clinical probabilities round to the printed values | Exact tests on the supplied tissue measurements |
| Figure 1B | Progression-only events explain the plotted median, while 20.5 months in the text remains unresolved | Sensitivity to a missing event indicator |
| Figure 5D | 6 of 8 highlighted names match | Aggregation of published positive-group lists |
| Figure 6A | 25 of 25 match, with 3 retained in every patient omission | Agreement with a legend and dependence on the cohort |
| Figure S8 | The external comparison rounds to 0.33 | A separate treatment setting |
| Spatial counts | 16 slide matrices checked, 9 slides audited for registration | Input integrity and coordinate coverage |

The next section gives every step and file. The scientific discussion follows the workflow, including the analyses for which key materials are unavailable.

## The jobs, step by step

Each row links to a Slurm job. The same analysis runs through `local` without a scheduler. The **needs** column lists upstream jobs in the complete run. The separate `pilot` route stages B01 itself and needs only 00. Each job calls the [launcher](scripts/workflow.py) and [shared runner](scripts/step.sh). Resource requests are starting values and include time for installation or file access.

| Step and job | Needs | Task | Hours and minutes / memory | Main destination |
|---|---|---|---|---|
| [00 · base](jobs/00_base.sbatch) | — | Install base Python and test | 01:00 / 4 GiB | `.software/base/` |
| [01 · clinical](jobs/01_clinical.sbatch) | 00 | Clinical measurements and survival | 00:15 / 4 GiB | `results/01_clinical/` |
| [02 · network](jobs/02_network.sbatch) | 00 | Install R and verify pathway weights | 02:00 / 8 GiB | `input/progeny.csv` |
| [03 · pathways](jobs/03_pathways.sbatch) | 02 | Gene audit and pathway regression | 00:30 / 6 GiB | `results/03_pathways/` |
| [04 · ranks](jobs/04_ranks.sbatch) | 02 | Rank aggregation and sensitivity | 00:20 / 4 GiB | `results/04_ranks/` |
| [05 · external](jobs/05_external.sbatch) | 00 | Independent external cohort | 00:30 / 4 GiB | `results/05_external/` |
| [06 · comparison](jobs/06_comparison.sbatch) | 01, 03, 04, 05 | Validate comparisons and draw plots | 00:20 / 6 GiB | `results/06_comparison/` |
| [07 · archives](jobs/07_archives.sbatch) | 00 | Verify and stage slide members | 12:00 / 4 GiB | `input/slides/` |
| [08 · spatial](jobs/08_spatial.sbatch) | 07 | Count cutoffs and slide summaries | 02:00 / 16 GiB | `results/08_spatial/` |
| [09 · registration](jobs/09_registration.sbatch) | 07 | Coordinate and image checks | 03:00 / 16 GiB | `results/09_registration/` |
| [10 · pilot](jobs/10_pilot.sbatch) | 07 or 00 | One-slide cell mixture diagnostic | 04:00 / 16 GiB | `results/10_pilot/` |

<details><summary>00–02 · Set up the software, test the clinical data and obtain pathway weights</summary>

- **00** creates the base environment from `envs/base.txt` or reuses the one under `software_dir`. The tests exercise the scheduler plan, settings, file integrity, Kaplan–Meier examples, date repairs, mask boundaries and known distances. A failure stops dependent jobs.
- **01** reads `mmc2.xlsx` using [study.py](scripts/study.py). It compares the exact rank tests to full enumeration. [curves.py](scripts/curves.py) reconstructs two event scenarios. In `01_clinical/`, open `clinical.json`, `curve_agreement.json` and `survival_scenarios.png`. The graph explains how one change to censoring affects the median.
- **02** uses the explicit R environment and two checksum-verified Bioconductor sources. [network.R](scripts/network.R) retrieves weights if `progeny.csv` is absent. The resulting file in `input_dir` must match the recorded fingerprint. The package may use its static fallback. The original authors’ historical network is unknown.

</details>

<details><summary>03–06 · Recalculate and compare the published tables</summary>

- **03** reads Table S3, checks all gene statistics and fits a joint regression using the verified pathway weights. Inspect `03_pathways/dates.csv` for the worksheet cells, `gene_audit.json` for probability and sign checks, and `pathways.csv` for both sets of 14 pathway scores.
- **04** uses Table S1 to check the list counts in Tables S4 and S5. [rank.R](scripts/rank.R) first combines lists within patient and response, then ranks patients’ contributions together. Inspect `04_ranks/lists.csv`, the full `*_ranks.csv` files, the alternate `*_alphabetical.csv` rankings, and the `*_stability.csv` and `*_omissions.csv` sensitivity summaries. Omission numbers follow order of first appearance within each subtype.
- **05** fetches the external series matrix and expression table. [external.py](scripts/external.py) joins by sample name and tests the selected groups. The local `05_external/` directory contains `s8.json` and the two columns needed for plotting.
- **06** checks the run identifier and hashes from 01, 03, 04 and 05 before copying the inputs to a fresh workspace. [compare.py](scripts/compare.py) checks the rerun against transcribed targets. [plots.py](scripts/plots.py) generates the clinical and external comparison, pathway, gene contribution and rank figures. Look in `06_comparison/` for `comparison.json`, `tie_sensitivity.json` and the four figures.

</details>

<details><summary>07–10 · Check the spatial measurements and run the one-slide demonstration</summary>

- **07** uses [inputs.py](scripts/inputs.py) and [slides.tsv](config/slides.tsv). The first staging pass checks each archive’s byte count and published MD5 checksum and extracts eight selected members per slide into `input/slides/`. It checks each member’s SHA-256 fingerprint against [members.tsv](config/members.tsv). No clinical workbook is needed.
- **08** uses [spatial.py](scripts/spatial.py) to compare counts, gene and barcode order, positions and reported metrics. `08_spatial/` contains `slides.csv`, `retention.csv` and the exploratory `whole_slide.csv` and `image_sensitivity.csv` tables.
- **09** uses [registration.py](scripts/registration.py) to read the three extra files per slide listed in [registration.tsv](config/registration.tsv). It compares position formats, tissue masks and image coordinate systems. Inspect `09_registration/registration.csv`. A coordinate inside an instrument image cannot identify a specimen.
- **10** uses [pilot.py](scripts/pilot.py) with B01 and a breast cancer reference. It estimates cell mixtures and compares two rules for image coverage. See `10_pilot/pilot.json` for the diagnostic and `pilot_smoothed.parquet` for local smoothed proportions. It cannot replace the missing fragment-level calculations.

</details>

<details><summary>Expected folders in a clone and files after a complete run</summary>

Git tracks the source, configuration, diagram and empty directory markers. Each `.gitkeep` represents a place to write files. The analytical outputs in this example appear only after execution. The diagram has its own [regeneration script](scripts/make_workflow_figure.py) using Python and the `rsvg-convert` program. You do not need that program to run the analysis.

~~~text
.
├── README.md, README.html
├── setup_and_run_all.sh, run.sh
├── settings.yaml, settings.local.yaml.example
├── config/                 file manifests and checksums
├── envs/                   installation scripts and package versions
├── scripts/                analysis and workflow code
├── tests/                  launcher and scientific tests
├── jobs/                   00_base.sbatch through 10_pilot.sbatch
├── figures/                fig_workflow.png and fig_workflow.svg
├── .software/              base/, r/, spatial/
├── input/                  workbooks, public downloads, slides/, registration/
├── logs/                   job logs and snapshots
└── results/
    ├── 01_clinical/         clinical.json
    ├── 03_pathways/         gene_audit.json
    ├── 04_ranks/            Positive_ranks.csv
    ├── 05_external/         external_plot.csv
    ├── 06_comparison/       comparison.json
    ├── 08_spatial/          slides.csv
    ├── 09_registration/     registration.csv
    └── 10_pilot/            pilot.json
~~~

The two full Slurm rehearsals used local copies of verified archives, staged members, pathway weights and public expression files. All 30 analytical files in the eight results folders matched the earlier calculations byte for byte. These checks cover the scientific outputs and reuse of existing data. Download time and network access depend on your site.

Each numbered results directory also contains `run.json` after a successful job. Files under the software, input, log and results directories stay local. A job writes its script snapshot, start and finish markers, node, run identifier and output to its own timestamped log directory. The `success` file appears only on completion.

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

## Scientific interpretation

The following sections explain what each analysis contributes to the study. Two-digit step numbers refer to the jobs above. Read the sections in any order.

### The study and its treatment groups

Trastuzumab deruxtecan (T-DXd) is an antibody–drug conjugate. The antibody recognises human epidermal growth factor receptor 2 (HER2). A linker connects it to a toxic payload. The paper examines several points where delivery or action might differ between specimens.

- **Target distribution.** A tumour with positive cells distributed throughout might expose nearby cells to released drug. The authors call this the bystander effect. Their spatial statistics ask whether expression of ERBB2, the gene encoding HER2, clusters locally.
- **Access and release.** A vessel provides a possible route into the tissue. The paper measures distance to estimated vessel boundaries. It also asks whether ERBB2 overlaps spatially with the genes encoding cathepsins B and L, enzymes involved in linker cleavage. Expression and proximity are indirect measurements of these processes.
- **Cell signalling.** Cells might survive exposure through other signalling pathways. The authors compare gene statistics and predicted communication between nearby cells, highlighting amphiregulin (AREG) and the epidermal growth factor receptor (EGFR).

The authors called a pretreatment specimen sensitive if the patient had a complete or partial response or stable disease lasting more than six months. They classified pretreatment specimens from patients with primary refractory disease and specimens obtained after progression on treatment as resistant. These labels describe treatment history and response. They do not imply that every cell in a specimen responds the same way.

The study includes 13 patients, 20 specimens and 18 specimens after quality exclusions. The authors report 46 fragments. The HER2-positive and HER2-low groups contain eight and five patients respectively. A patient can supply both sensitive and resistant specimens. A fragment contains many square measurement units called bins. Millions of bins do not provide millions of independent patient observations.

### What the authors supplied

Steps 01, 05 and 07–10 start from public measurements or reference data. Steps 03 and 04 use published intermediate tables. They check the calculations after those tables were made. Neither table enters the spatial reconstruction.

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

### 01 · Clinical results and the survival discrepancy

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

### 07–10 · Spatial measurements

The pilot uses the [GSE176078 breast cancer reference](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078). One reference calculation used about 5.83 GiB of peak process memory. A 16 GiB allocation gives headroom for this pilot. Large archives are read sequentially, so download and storage throughput affect the runtime considerably.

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

### What the spatial files cannot tell us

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

### 03 · From gene statistics to pathways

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

### 04 · Which interactions move up the ranking?

The paper infers candidate communication around tumour borders. Tables S4 and S5 supply 4,932 ordered entries in 46 lists. We checked list counts by patient, response and subtype against Table S1. We do not know the precise spatial identity of each row.

We first combine lists within a patient and response using robust rank aggregation. A patient with both specimen types can contribute to both arms. We then aggregate patients in each arm. A smaller numerical rank means greater prominence. To qualify, the resistant score must be below 0.05, the sensitive score at least 0.05 and the resistant rank smaller.

- **Figure 5D.** We select 11 names for the positive group. Among the first eight, 6 match the plotted names. PSAP and PSAP–GPR37 have resistant scores of 0.199 and 0.193. Their ranks improve, but their scores miss the threshold. EGF and GAS6–MERTK appear in the rerun’s first eight.
- **Figure 6A.** Both low-group sets match the published legend, including the split into 13 and 12. The three vascular endothelial growth factor pairs and three platelet-derived growth factor pairs improve in the low group. In the positive group all six lose prominence, as plotted in Figure S7C–D. The caption describes the opposite direction.
- **Sensitivity to ties.** Alphabetically ordering exact ties after combining multiple lists within patients changed the final selection. The positive group went from 11 to 13 selected names, with 9 in common. The low group went from 25 to 31 selected names, with 25 in common. The ordering of tied names can therefore affect which signals pass the threshold.

#### How much does one patient matter?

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

### 05 · External comparison

[Series GSE163882](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE163882) contains pretreatment expression measurements from a separate neoadjuvant treatment setting. We matched all 222 samples by name, then selected HER2-positive samples negative for both oestrogen and progesterone receptors. Median amphiregulin expression was 0.165 transcripts per million in 18 complete responses and 0.59 in eight specimens with residual disease. The two-sided rank test gives p = 0.329946, which rounds to the printed 0.33.

The direction agrees with Figure S8. The comparison provides no statistically significant evidence at the 0.05 level. It cannot establish a treatment-specific mechanism for T-DXd. The test uses raw deposited values and a tie correction. For display we use log base two of one plus the expression value, an interpretation of the displayed scale.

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
