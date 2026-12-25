# Clean-Directory Reproducibility Test Report (`spatial_extension/`)

Five analysis and plotting scripts under `spatial_extension/scripts/` (`01`–`04` and `redraw_public_figures.py`; excluding the report builder `05_build_spatial_extension_report.py`) were verified in an empty temporary output directory. Levels 1 and 2 (`B01`) ran end to end from raw inputs with zero reused intermediates; Level 3 combined that freshly computed `B01` with pre-computed per-slide Level 2 outputs for the remaining 10 slides (`B02`–`B04`, `B06`–`B12`); Level 4 ran the `B02` matrix-comparison script against earlier Space Ranger 4.1.0 outputs; and figure regeneration ran from the fresh Level 3 tables together with the Level 4 `ex1_*` files. Every output was compared against the delivered tables in `spatial_extension/tables/` with explicit numerical tolerances.

## Summary by Verification Level

| Level | Script & Scope | Wall Time (s) | Peak RAM (GiB) | Output Disk (MiB) | Verification Outcome |
| :--- | :--- | ---: | ---: | ---: | :--- |
| Level 1 | `01_rebuild_specimen_table.py` (Tables S1–S3 only, from scratch) | 2.9 | 0.29 | 0.03 | PASS (exact match on all 20 Table S1 rows, 16 slide invariants, Table S2/S3, workflow coverage, and input-difference ledger) |
| Level 2 | `02_analyse_slide.py` (Full single-slide run on `B01` from `Patient_1_1.tar.gz`, from scratch) | 906.3 | 5.96 | 13.75 | PASS (exact integer match on 8/16 µm bins & UMIs & candidate pieces; TACCO bin diff=0, max anchor CPM rel diff=0.00e+00) |
| Level 3 | `03_cohort_summary_and_controls.py` (11-slide cohort: fresh Level 2 `B01` + pre-computed Level 2 outputs for the other 10 slides) | 12.0 | 0.16 | 1.42 | PASS (all cohort & control tables match within stated tolerances using freshly recomputed `B01`) |
| Level 4 (Optional) | `04_verify_space_ranger_rerun.py` (Slide `B02` 3.0.1 vs earlier 4.1.0 `outs/` verification) | 32.0 | 4.53 | 0.36 | PASS (exact match on `B02` reads, exact nonzero %, per-gene `r`, and CytAssist UMI retention) |
| Figures | `redraw_public_figures.py` (All 7 analytical PNG figures from fresh Level 3 outputs + Level 4 `ex1_*` tables) | 7.1 | 0.26 | 2.69 | PASS (all 7 analytical PNGs regenerated cleanly) |

## Tolerances and Numerical Checks

- **Level 1:** Exact string and numeric match (`tol = 1e-9`) across all 20 Table S1 clinical rows, 16 programmatically derived slide invariants, Table S2/S3 parsed counts and statistics, workflow coverage table, and input-difference ledger.
- **Level 2 (`B01`):** Exact integer match on all 8 µm and 16 µm bin counts, total unique molecular identifier (UMI) sums, 16/8 µm UMI conservation (`1.000000`), and conservative candidate piece count; Transfer of Annotations to Cells and their COmbinations (TACCO) tumour-rich bin difference = `0` bins and maximum anchor-gene counts per million (CPM) relative difference = `0.00e+00` (tolerance `<= 2e-3`).
- **Level 3 (Cohort & Controls):** All 11-slide, patient-level, PROGENy, amphiregulin (AREG) baseline and confidence-interval (CI), non-tumour shift, host-organ, Table S1 consistency, Table S2/S3 comparison, and 10-split relabelling outputs matched the delivered tables within stated tolerances (`1e-6` exact on Patient 6 controls; `<= 2e-2` on cross-slide outputs incorporating freshly run `B01`).
- **Level 4 (`B02`):** Exact match on `Number of Reads` (`246,713,926`), unfiltered and filtered exact nonzero entry percentages, per-gene Pearson `r`, and automatic CytAssist raw-UMI retention (comparing against the earlier Space Ranger 4.1.0 `outs/`).
- **Figures:** All 7 Portable Network Graphics (PNG) figures regenerated cleanly from fresh Level 3 outputs together with the three Level 4 `ex1_*` tables required by `fig08`.
- **Cleanup:** The temporary scratch test directory was removed cleanly upon exit.
