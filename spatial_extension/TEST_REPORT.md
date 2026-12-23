# Clean-Scratch Reproducibility Test Report (`spatial_extension/`)

All scripts under `spatial_extension/scripts/` were tested from an empty temporary scratch directory
reusing zero project intermediates. Every output was compared against the delivered tables in
`spatial_extension/tables/` with explicit numerical tolerances.

## Summary by Verification Level

| Level | Script & Scope | Wall Time (s) | Peak RAM (GiB) | Output Disk (MiB) | Verification Outcome |
| :--- | :--- | ---: | ---: | ---: | :--- |
| Level 1 | `01_rebuild_specimen_table.py` (Tables S1–S3 only) | 2.9 | 0.29 | 0.03 | PASS (exact match on all 20 Table S1 rows, 16 slide invariants, Table S2/S3, workflow coverage, and input-difference ledger) |
| Level 2 | `02_analyse_slide.py` (Full single-slide run on `B01` from `Patient_1_1.tar.gz`) | 906.3 | 5.96 | 13.75 | PASS (exact integer match on 8/16 um bins & UMIs & candidate pieces; TACCO bin diff=0, max anchor CPM rel diff=0.00e+00) |
| Level 3 | `03_cohort_summary_and_controls.py` (11-slide cohort using fresh Level 2 `B01`) | 12.0 | 0.16 | 1.42 | PASS (all cohort & control tables match within stated tolerances using freshly recomputed B01) |
| Level 4 (Optional) | `04_verify_space_ranger_rerun.py` (Slide `B02` 3.0.1 vs 4.1.0 verification) | 32.0 | 4.53 | 0.36 | PASS (exact match on B02 reads, exact nonzero %, per-gene r, and CytAssist UMI retention) |
| Figures | `redraw_public_figures.py` (All 7 analytical PNG figures) | 7.1 | 0.26 | 2.69 | PASS (all 7 analytical PNGs regenerated cleanly from fresh Level 3 outputs) |

## Tolerances and Numerical Checks

- **Level 1:** Exact string and numeric match (`tol = 1e-9`) across all 20 Table S1 clinical rows, 16 programmatically derived slide invariants, Table S2/S3 parsed counts and statistics, workflow coverage table, and input-difference ledger.
- **Level 2 (`B01`):** Exact integer match on all 8 µm and 16 µm bin counts, total unique molecular identifier (UMI) sums, 16/8 µm UMI conservation (`1.000000`), and conservative candidate piece count; Transfer of Annotations to Cells and their COmbinations (TACCO) tumour-rich bin difference = `0` bins and maximum anchor-gene counts per million (CPM) relative difference = `0.00e+00` (tolerance `<= 2e-3`).
- **Level 3 (Cohort & Controls):** All 11-slide, patient-level, PROGENy, amphiregulin (AREG) baseline and confidence-interval (CI), non-tumour shift, host-organ, Table S1 consistency, Table S2/S3 comparison, and 10-split relabelling outputs matched the delivered tables within stated tolerances (`1e-6` exact on Patient 6 controls; `<= 2e-2` on cross-slide outputs incorporating freshly run `B01`).
- **Level 4 (`B02`):** Exact match on `Number of Reads` (`246,713,926`), unfiltered and filtered exact nonzero entry percentages, per-gene Pearson `r`, and automatic CytAssist raw-UMI retention.
- **Figures:** All 7 Portable Network Graphics (PNG) figures regenerated cleanly from fresh Level 3 outputs.
- **Cleanup:** The temporary scratch test directory was removed cleanly upon exit.
