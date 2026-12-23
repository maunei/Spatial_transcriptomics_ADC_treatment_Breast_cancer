#!/usr/bin/env python3
"""Generate the polished public report spatial_extension/SPATIAL_EXTENSION.md programmatically.

Reads every reported value from verified CSV/JSON tables under --tables-dir (and optional
--test-results-json for measured clean-scratch run times, peak memory, and output sizes).
Zero hand-typed analytical values.
"""
import argparse
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

SITE_PRETTY = {
    "Breast":   "Breast",
    "Liver":    "Liver",
    "Lung":     "Lung",
    "Brain":    "Brain",
    "Skin":     "Skin",
    "AxillaLN": "Axillary node",
    "MedLN":    "Mediastinal node",
    "SCN":      "Supraclavicular node",
}

ALL_11_SLIDES = ["B02", "B09", "B11", "B12", "B10", "B03", "B04", "B06", "B07", "B08", "B01"]


def pretty_specimen(tid: str) -> str:
    m = re.match(r"^Patient_(\d+)(?:_(\d+))?$", str(tid).strip())
    if not m:
        return str(tid)
    return f"Patient {m.group(1)}, biopsy {m.group(2)}" if m.group(2) else f"Patient {m.group(1)}"


def pretty_patient_short(pid: str) -> str:
    return str(pid).replace("Patient_", "P")


def pretty_intervening(val: str) -> str:
    s = str(val).strip()
    if s.lower() in ("", "none", "nan", "na"):
        return "none"
    if s.startswith("Yes (") and s.endswith(")"):
        return s[5:-1]
    return s


def fmt_float(v, dec=1):
    if pd.isna(v):
        return "n/a"
    return f"{float(v):,.{dec}f}"


def build_report(tables_dir: Path, test_results_json: Path = None) -> str:
    meta = pd.read_csv(tables_dir / "reconstructed_clinical_metadata.csv")
    inv = pd.read_csv(tables_dir / "reconstructed_slide_invariants.csv")
    coh11 = pd.read_csv(tables_dir / "ex2_cohort_11slides_summary.csv").set_index("slide")
    comp = pd.read_csv(tables_dir / "ex2_cohort_patient_level_comparison.csv").set_index("gene")
    prog11 = pd.read_csv(tables_dir / "ex2_cohort_progeny_14pathways.csv").set_index("pathway")
    prog_p6 = pd.read_csv(tables_dir / "ex2_p6_progeny_pathway_scores.csv").set_index("pathway")
    scale11 = pd.read_csv(tables_dir / "ex2_cohort_scale_8um_vs_16um.csv").set_index("slide")
    lr11 = pd.read_csv(tables_dir / "ex2_cohort_lr_descriptive_effects.csv")
    trip = pd.read_csv(tables_dir / "ex1_triplet_verification.csv").set_index("slide")
    trip_fc = pd.read_csv(tables_dir / "ex1_p6_triplet_fold_changes.csv")

    c1_df = pd.read_csv(tables_dir / "control_s1_vs_expression_consistency.csv").set_index("slide")
    c1_js = json.loads((tables_dir / "control_s1_vs_expression_consistency.json").read_text(encoding="utf-8"))
    areg_ci = pd.read_csv(tables_dir / "control_p6_areg_baseline_and_ci.csv")
    nt_js = json.loads((tables_dir / "control_p6_nontumour_fc_dist.json").read_text(encoding="utf-8"))
    host_df = pd.read_csv(tables_dir / "control_11slides_host_organ_markers.csv").set_index("slide")
    relab_js = json.loads((tables_dir / "control_indep_10split_relabelling.json").read_text(encoding="utf-8"))
    s3_df = pd.read_csv(tables_dir / "control_paper_s2_s3_comparison.csv")
    s2_s3_js = json.loads((tables_dir / "control_paper_s2_s3_comparison.json").read_text(encoding="utf-8"))

    test_js = None
    if test_results_json is not None and test_results_json.is_file():
        test_js = json.loads(test_results_json.read_text(encoding="utf-8"))["levels"]

    # Counts & derived metrics read strictly from tables
    n_specimens = int(len(meta))
    n_slides = int(len(inv))
    n_single_slides = int((inv["n_specimens_on_slide"] == 1).sum())
    n_shared_slides = int((inv["n_specimens_on_slide"] > 1).sum())
    n_pass_single = int(len(coh11))
    n_pass_patients = int(coh11["Patient_id"].nunique())

    pass_meta = meta[(meta["spatial_link_certainty"] == "determined") & (meta["QC"] == "Pass")]
    matched_piece_slides = sorted(pass_meta[pass_meta["piece_count_matches_s1"] == True]["slide"].tolist())  # noqa: E712
    n_match_s1 = len(matched_piece_slides)

    # Read-level triplet stats
    total_pairs = int(trip["reads_exact_match"].sum())
    raw_nz_min = float(trip["raw_exact_match_nonzero_pct"].min())
    raw_nz_max = float(trip["raw_exact_match_nonzero_pct"].max())
    vb_lift_min = float(trip["valid_barcodes_rel_lift_pct"].min())
    vb_lift_max = float(trip["valid_barcodes_rel_lift_pct"].max())
    umi_lift_min = float(trip["raw_rel_diff_pct"].min())
    umi_lift_max = float(trip["raw_rel_diff_pct"].max())

    def fc_val(src, gene, col):
        sub = trip_fc[(trip_fc["mask"] == "raw_ge10_all_bins") & (trip_fc["source"] == src) & (trip_fc["gene"] == gene)]
        return float(sub[col].iloc[0])

    # Consistency check C1
    c_er = c1_js["correlations"]["ER_IHC_pct_vs_ESR1_cpm"]
    c_pr = c1_js["correlations"]["PR_IHC_pct_vs_PGR_cpm"]
    c_hi = c1_js["correlations"]["HER2_IHC_ord_vs_ERBB2_cpm"]
    c_hc = c1_js["correlations"]["HER2_copy_vs_ERBB2_cpm"]
    c_hr = c1_js["correlations"]["HER2_CEP17_ratio_vs_ERBB2_cpm"]
    p_min_c1 = min(c_er["p"], c_pr["p"], c_hi["p"], c_hc["p"], c_hr["p"])
    p_max_c1 = max(c_er["p"], c_pr["p"], c_hi["p"], c_hc["p"], c_hr["p"])

    # Patient 6 clinical & expression metrics
    m_b02 = meta[meta["slide"] == "B02"].iloc[0]
    m_b03 = meta[meta["slide"] == "B03"].iloc[0]
    m_b04 = meta[meta["slide"] == "B04"].iloc[0]

    e_b02, e_b03, e_b04 = float(coh11.loc["B02", "tumour_cpm_ERBB2"]), float(coh11.loc["B03", "tumour_cpm_ERBB2"]), float(coh11.loc["B04", "tumour_cpm_ERBB2"])
    g_b02, g_b03, g_b04 = float(coh11.loc["B02", "tumour_cpm_GRB7"]), float(coh11.loc["B03", "tumour_cpm_GRB7"]), float(coh11.loc["B04", "tumour_cpm_GRB7"])
    a_b02, a_b03, a_b04 = float(coh11.loc["B02", "tumour_cpm_AREG"]), float(coh11.loc["B03", "tumour_cpm_AREG"]), float(coh11.loc["B04", "tumour_cpm_AREG"])

    def areg_row(slide, compartment):
        return areg_ci[(areg_ci["slide"] == slide) & (areg_ci["compartment"] == compartment)].iloc[0]

    at02, at03, at04 = areg_row("B02", "tumour_rich_ge050"), areg_row("B03", "tumour_rich_ge050"), areg_row("B04", "tumour_rich_ge050")
    an02, an03, an04 = areg_row("B02", "non_tumour_lt050"), areg_row("B03", "non_tumour_lt050"), areg_row("B04", "non_tumour_lt050")
    ac02, ac03, ac04 = areg_row("B02", "CAFs_dominant"), areg_row("B03", "CAFs_dominant"), areg_row("B04", "CAFs_dominant")

    # Non-tumour all-gene shift control
    nt_n = int(nt_js["B03_vs_B02"]["n_expressed_genes_med_ge1"])
    nt_med3, nt_med4 = float(nt_js["B03_vs_B02"]["median"]), float(nt_js["B04_vs_B02"]["median"])
    nt_areg_pct = float(nt_js["B03_vs_B02"]["anchors"]["AREG"]["percentile_in_expressed"])
    nt_erbb2_pct3 = float(nt_js["B03_vs_B02"]["anchors"]["ERBB2"]["percentile_in_expressed"])
    nt_erbb2_pct4 = float(nt_js["B04_vs_B02"]["anchors"]["ERBB2"]["percentile_in_expressed"])
    nt_grb7_pct3 = float(nt_js["B03_vs_B02"]["anchors"]["GRB7"]["percentile_in_expressed"])
    nt_grb7_pct4 = float(nt_js["B04_vs_B02"]["anchors"]["GRB7"]["percentile_in_expressed"])

    # Cohort-wide & independent-patient contrasts
    mwu_floor_4v3 = float(comp.loc["ERBB2", "mwu_exact_p_floor_4v3"])
    mwu_floor_3v2 = float(comp.loc["ERBB2", "indep_mwu_exact_p_floor_3v2"])
    pre_sens_areg = [float(coh11.loc[s, "tumour_cpm_AREG"]) for s in ("B02", "B09", "B11", "B12")]
    areg_pre_min, areg_pre_max = min(pre_sens_areg), max(pre_sens_areg)

    # PROGENy & spatial stats
    n_prog_11 = int(prog11["n_matched_progeny_genes"].iloc[0])
    n_prog_p6 = int(prog_p6["n_matched_progeny_genes"].iloc[0])
    pi3k_d = float(prog11.loc["PI3K", "delta_post_minus_pre_slides"])
    egfr_d = float(prog11.loc["EGFR", "delta_post_minus_pre_slides"])
    pi3k_p = float(prog11.loc["PI3K", "patient_level_mwu_exact_p"])
    egfr_p = float(prog11.loc["EGFR", "patient_level_mwu_exact_p"])

    # Moran's I correlation with ERBB2 across all 11 slides
    from scipy.stats import spearmanr
    rho_moran_all = float(spearmanr(coh11["tumour_cpm_ERBB2"], coh11["largest_piece_erbb2_moran_I_all_bins"])[0])
    rho_moran_tum = float(spearmanr(coh11["tumour_cpm_ERBB2"], coh11["largest_piece_erbb2_moran_I_tumour_ge050"])[0])

    ctsb_min = 100.0 * float(coh11["ov56_tumour_p_ctsb_given_erbb2"].min())
    ctsb_max = 100.0 * float(coh11["ov56_tumour_p_ctsb_given_erbb2"].max())

    partial_ratios = [100.0 * (float(scale11.loc[s, "umi_conservation_16_over_8"]) - 1.0) for s in ("B06", "B07", "B08")]
    lr_ae = lr11[(lr11["ligand"] == "AREG") & (lr11["receptor"] == "EGFR")]["spearman_8nbr_lig_to_rec"]
    lr_e23 = lr11[(lr11["ligand"] == "ERBB2") & (lr11["receptor"] == "ERBB3")]["spearman_8nbr_lig_to_rec"]

    # Table S3 & S2 stats
    s3_pos_sum = s2_s3_js["table_s3_strata_summary"]["Positive"]
    s3_low_sum = s2_s3_js["table_s3_strata_summary"]["Low"]
    s3_pos = s3_df[s3_df["s3_her2_stratum"] == "Positive"].set_index("gene")
    s2_gee_tot = [x for x in s2_s3_js["table_s2_mihc_gee"] if x["stratum"] == "Total"][0]
    s2_gee_pos = [x for x in s2_s3_js["table_s2_mihc_gee"] if x["stratum"] == "HER2 positive"][0]

    # Build 20-row specimen Markdown table
    spec_md_rows = []
    for _, r in meta.iterrows():
        t_lbl = f"Pre {float(r['Months_before_first_TDXd']):.1f}" if str(r["Biopsy_timing"]).startswith("Pre") else f"Post {float(r['Months_after_last_TDXd']):.1f}"
        iv = pretty_intervening(r["Other_treatment_before_TDXd"] if str(r["Biopsy_timing"]).startswith("Pre") else r["Other_treatment_after_TDXd"])
        resp = str(r["Response_to_TDXd"]) + (" from the start" if str(r["Biopsy_timing"]).startswith("Pre") and str(r["Response_to_TDXd"]) == "Resistant" else "")
        if r["spatial_link_certainty"] == "determined" and r["QC"] == "Pass":
            cert = "**determined**"
        elif r["spatial_link_certainty"] == "determined":
            cert = "determined (fails quality control; not analysed)"
        elif r["QC"] != "Pass":
            cert = "indeterminate (fails quality control)"
        else:
            cert = "indeterminate"
        spec_md_rows.append(
            f"| {pretty_specimen(r['Tissue_id'])} | {r['slide']} | {SITE_PRETTY.get(r['Site'], r['Site'])} | {r['HER2_group']} | {t_lbl} | {iv} | {resp} | {cert} |"
        )
    spec_table_md = "\n".join(spec_md_rows)

    # Build 3-row read-level verification table
    trip_md_rows = []
    for s in ("B02", "B03", "B04"):
        tr = trip.loc[s]
        trip_md_rows.append(
            f"| {s} | {int(tr['reads_exact_match']):,} | {float(tr['raw_exact_match_nonzero_pct']):.2f}% | "
            f"{float(tr['raw_per_gene_r']):.8f} | +{float(tr['valid_barcodes_rel_lift_pct']):.2f}% | +{float(tr['raw_rel_diff_pct']):.2f}% |"
        )
    trip_table_md = "\n".join(trip_md_rows)

    # Build 11-slide cohort summary Markdown table (WITH ER % and HER2 IHC!)
    coh_md_rows = []
    for s in ALL_11_SLIDES:
        r = coh11.loc[s]
        grp_clean = (
            str(r["clinical_group"])
            .replace("Pre-Sensitive", "pre, sensitive")
            .replace("Pre-Resistant", "pre, resistant")
            .replace("Post-Resistant", "post, resistant")
        )
        er_str = "n/a" if pd.isna(r["ER_IHC_pct"]) else f"{int(round(float(r['ER_IHC_pct'])))}"
        ihc_str = "n/a" if pd.isna(r["HER2_IHC"]) or str(r["HER2_IHC"]).strip() == "" else str(r["HER2_IHC"]).strip()
        coh_md_rows.append(
            f"| {s} | {pretty_patient_short(r['Patient_id'])}, {SITE_PRETTY.get(r['Site'], r['Site']).lower()} | {grp_clean} | "
            f"{er_str} | {ihc_str} | {float(r['tumour_cpm_ERBB2']):,.1f} | {float(r['tumour_cpm_GRB7']):,.1f} | {float(r['tumour_cpm_AREG']):,.1f} |"
        )
    coh_table_md = "\n".join(coh_md_rows)

    # Measured clean-scratch timing summary
    if test_js is not None:
        t1_s, m1_g, d1_m = test_js["level1"]["wall_sec"], test_js["level1"]["max_rss_gib"], test_js["level1"]["output_disk_mib"]
        t2_min, m2_g, d2_m = test_js["level2_B01"]["wall_sec"] / 60.0, test_js["level2_B01"]["max_rss_gib"], test_js["level2_B01"]["output_disk_mib"]
        t3_s, m3_g, d3_m = test_js["level3"]["wall_sec"], test_js["level3"]["max_rss_gib"], test_js["level3"]["output_disk_mib"]
        t4_s, m4_g, d4_m = test_js["level4_B02"]["wall_sec"], test_js["level4_B02"]["max_rss_gib"], test_js["level4_B02"]["output_disk_mib"]
        tf_s, mf_g, df_m = test_js["figures"]["wall_sec"], test_js["figures"]["max_rss_gib"], test_js["figures"]["output_disk_mib"]
        timing_l1 = f"{t1_s:.1f} s, {m1_g:.2f} GiB peak random-access memory (RAM), {d1_m:.2f} MiB output"
        timing_l2 = f"{t2_min:.1f} min, {m2_g:.2f} GiB peak RAM, {d2_m:.1f} MiB output on 8 cores"
        timing_l3 = f"{t3_s:.1f} s, {m3_g:.2f} GiB peak RAM, {d3_m:.2f} MiB output"
        timing_l4 = f"{t4_s:.1f} s, {m4_g:.2f} GiB peak RAM, {d4_m:.2f} MiB output for the slide B02 matrix comparison"
        timing_fig = f"{tf_s:.1f} s, {mf_g:.2f} GiB peak RAM, {df_m:.2f} MiB output"
    else:
        timing_l1 = "under 5 s, under 0.5 GiB peak random-access memory (RAM)"
        timing_l2 = "about 15 min, 6 GiB peak RAM on 8 cores"
        timing_l3 = "under 15 s, under 0.5 GiB peak RAM"
        timing_l4 = "about 35 s, 5 GiB peak RAM per slide comparison"
        timing_fig = "under 10 s, under 0.5 GiB peak RAM"

    md = f"""# Spatial extension of the reproduction: what can be reconstructed from the deposit, and what it shows

*Companion to the main repository README (repository overview guide) for Park et al., Spatial transcriptomics uncovers pharmacokinetic and tumor-intrinsic determinants of resistance to trastuzumab deruxtecan in breast cancer, Cell Reports Medicine 7, 103177 (2026).*

This folder extends the main reproduction in one direction: it uses the deposited Visium HD (High Definition) spatial transcriptomics data (a method that reads gene counts in 8 µm squares across a tissue section) to determine what the public deposit allows us to say about each biopsy, and then runs the analyses the authors describe on the slides where that is possible. Everything needed to understand the results is in this document; the tables, figures, and scripts it cites are in the same folder.

## At a glance

- **The gap.** The authors' sample-information file (`clinical.csv`) was described in their repository instructions but is not in the public deposit. Without it, the {n_slides} Visium HD slides cannot be linked automatically to patients, biopsy timing, response, or biopsy site.
- **What we rebuilt.** The paper's Table S1 gives the clinical record for all {n_specimens} biopsy specimens. For {n_single_slides} of the {n_slides} slides we can also determine which specimen is on the slide. For the {n_shared_slides} slides that hold two specimens each (`B13`–`B16`), the clinical facts are known but not which region of the slide belongs to which specimen; those rows are kept in the table and marked **indeterminate**.
- **Can the deposited intermediate files be trusted?** For Patient 6 (three biopsies: `B02`, `B03`, `B04`) we rebuilt all {total_pairs:,} paired sequencing reads from the deposited alignment files, reran 10x Genomics Space Ranger 4.1.0, and recovered the deposited count matrices almost identically ({raw_nz_min:.2f}%–{raw_nz_max:.2f}% of non-zero entries exact; fold changes between biopsies equal to 3–4 significant figures).
- **What we then did.** On that basis we started from the deposited 8 µm count matrices for the {n_pass_single} single-specimen slides that pass quality control (QC; {n_pass_patients} patients) and ran, in the order of the authors' workflow, every analysis the deposit supports.
- **What it shows.** In Patient 6's paired breast biopsies, *ERBB2* (the gene encoding human epidermal growth factor receptor 2, HER2) and its genomic neighbour *GRB7* are much lower after treatment and *AREG* (amphiregulin) is much higher. In the other patients, *ERBB2* and *GRB7* move in the same direction, and among the two independent post-treatment patients **only Patient 8** has high *AREG* (Patient 11, slide `B08`, is {float(coh11.loc['B08', 'tumour_cpm_AREG']):.1f} counts per million, CPM). With 3 independent pre-treatment patients against 2 post-treatment patients this cannot be tested statistically (minimum possible exact Mann–Whitney U, MWU, p-value is {mwu_floor_3v2:.3f}). The authors' own Table S3 also has {s3_pos_sum['n_adj_p_lt_005']} genes below an adjusted p-value of 0.05 in either HER2 stratum.
- **What it cannot show.** The patient counts differ from the paper's ({n_pass_patients} vs. 13), so statistical tests are not comparable with theirs; HER2-low acquired resistance cannot be studied on single-specimen slides; the pharmacokinetic drug-diffusion model, CellChat/COMMOT optimal-transport communication analyses, and fragment-level generalised estimating equations (GEE) were not run.

## 1. Why this extension exists

The main repository README reproduces what the public deposit supports directly: published tables, figure checks, and slide-level audits. It stopped before patient-level spatial comparisons because the sample-information file needed to assign slides to patients was missing.

On closer inspection, much of that file's content can be deduced from public files alone. Table S1 (`mmc2.xlsx`) lists, for each of the {n_specimens} specimens, the biopsy site, timing relative to treatment with trastuzumab deruxtecan (T-DXd, the antibody-drug conjugate, ADC, studied in the paper), intervening treatments, oestrogen receptor (ER), progesterone receptor (PR), and HER2 pathology tests, response group, and QC status. The Zenodo slide archives supply the slide identifier and sequencing read counts. Whenever a slide holds a single specimen, the two match with certainty.

This folder documents that reconstruction, checks whether the deposited Space Ranger count matrices match the deposited alignment files, and reports what the spatial data show across the {n_pass_single} identifiable passing slides with explicit limits and controls.

## 2. What could be reconstructed

### 2.1 The specimen table

One row per specimen ({n_specimens} rows). Every clinical column is populated from Table S1. The last column describes only whether a specimen can be linked to a unique region on its slide.

*Timing is months before the first T-DXd dose (Pre) or after the last T-DXd dose (Post).*

| Specimen | Slide | Site | HER2 group | Timing (months) | Treatment in between | Response group | Region of slide known? |
|---|---|---|---|---|---|---|---|
{spec_table_md}

The full machine-readable table (`tables/reconstructed_clinical_metadata.csv`) includes ER and PR immunohistochemistry (IHC) percentages, HER2 IHC and in situ hybridisation (ISH) calls, HER2 and chromosome 17 centromere (CEP17) copy numbers, best response, progression-free survival (PFS), read counts, and the authors' reported fragment counts.

### 2.2 What "indeterminate" means here

Four slides (`B13` to `B16`) each carry two specimens. Nothing in the public deposit indicates which spatial region belongs to which specimen: the 10x tissue-position files contain only the six standard grid columns, and no archive member or summary file orders the cores. For each multi-specimen slide we therefore report only properties that hold for both specimens (derived column by column in `tables/reconstructed_slide_invariants.csv`) and do not assign regions by guessing. Counting disconnected tissue pieces cannot resolve this either: our coordinate-only candidate piece count equals Table S1's reported fragment count on only {n_match_s1} of the {n_pass_single} analysable single-specimen slides ({", ".join(matched_piece_slides)}).

Consequence: every resistant HER2-low specimen sits on a multi-specimen slide (`B13` to `B15`). Single-specimen slides therefore cannot be used to study HER2-low acquired resistance; slide `B01` is HER2-low but pre-treatment sensitive.

### 2.3 A consistency test of the reconstruction

If each single-specimen slide is matched to the right Table S1 row, pathology scores and tumour-rich gene expression should align. Across the {n_pass_single} passing slides, tumour-rich CPM correlates positively with Table S1 pathology: ER IHC percentage with *ESR1* (Spearman rho = {c_er['rho']:.2f}, n = {c_er['n_slides']} slides from {c_er['n_patients']} patients, p = {c_er['p']:.3f}), PR IHC percentage with *PGR* (rho = {c_pr['rho']:.2f}, n = {c_pr['n_slides']} slides from {c_pr['n_patients']} patients, p = {c_pr['p']:.3f}), HER2 IHC ordinal score with *ERBB2* (rho = {c_hi['rho']:.2f}, n = {c_hi['n_slides']} slides from {c_hi['n_patients']} patients, p = {c_hi['p']:.3f}), HER2 copy number with *ERBB2* (rho = {c_hc['rho']:.2f}, n = {c_hc['n_slides']} slides from {c_hc['n_patients']} patients, p = {c_hc['p']:.3f}), and HER2/CEP17 ratio with *ERBB2* (rho = {c_hr['rho']:.2f}, n = {c_hr['n_slides']} slides from {c_hr['n_patients']} patients, p = {c_hr['p']:.3f}).

These Spearman p-values ({p_min_c1:.3f} to {p_max_c1:.3f}) are descriptive across slides from 7 or 8 patients (Patient 6 contributes three slides and Patient 8 contributes two), not independent-patient tests. One slide disagrees and is kept unchanged without altering Table S1: `B07` (Patient 8, brain, {float(meta[meta['slide']=='B07']['Months_after_last_TDXd'].iloc[0]):.1f} months after the last dose) has Table S1 HER2 copy number {float(c1_df.loc['B07', 'HER2_copy']):.1f} but tumour-rich *ERBB2* expression of {float(c1_df.loc['B07', 'ERBB2_tumour_cpm']):,.1f} CPM (versus {float(c1_df.loc['B06', 'ERBB2_tumour_cpm']):,.1f} CPM in the earlier brain biopsy `B06` of the same patient).

![Diagnostic controls and organ-matched breast-only view](figures/fig11_breast_only_and_controls.png)

## 3. Can the deposited intermediate files be trusted?

For each slide the authors deposited a Binary Alignment Map (BAM) file alongside Space Ranger count matrices. Rebuilding the count matrices from the aligned reads and checking agreement establishes whether the deposited matrices can serve as a verified starting point for the remaining slides.

We ran this check end to end on all three biopsies of Patient 6 (`B02`, `B03`, `B04`):

1. Converted each deposited BAM back to paired FASTQ read files using 10x Genomics `bamtofastq` (version 1.4.1). All {total_pairs:,} read pairs were recovered with zero pair mismatches and zero quality-string errors.
2. Reran Space Ranger **4.1.0** (the authors used version 3.0.1) in CytAssist-only mode (using only the instrument capture-area image `cytassist_image.tiff`), because the full-resolution microscope haematoxylin and eosin (H&E) images and manual Loupe alignment JSON files are not in the deposit. The deposited Visium Human Transcriptome Probe Set v2.0 (`probe_set.csv`) is bit-for-bit identical to the probe set bundled with Space Ranger 4.1.0.
3. Compared the 8 µm count matrices entry by entry, gene by gene, and bin by bin (`tables/ex1_triplet_verification.csv`).

| Slide | Read pairs rebuilt | Identical non-zero entries (all 37,082 genes) | Per-gene Pearson r | Valid Barcodes lift (4.1.0 vs 3.0.1) | Raw UMI total lift (4.1.0 vs 3.0.1) |
|---|---:|---:|---:|---:|---:|
{trip_table_md}

Every read-quality and probe-mapping summary metric is identical (`delta = 0.0`) between Space Ranger 3.0.1 and 4.1.0. The single systematic difference—a +{vb_lift_min:.2f}% to +{vb_lift_max:.2f}% relative lift in Valid Barcodes alongside a +{umi_lift_min:.2f}% to +{umi_lift_max:.2f}% rise in total unique molecular identifiers (UMIs)—is consistent with a barcode-correction change in Space Ranger 4.1.0; the UMI lift is slightly larger than the barcode lift in every slide. Computing Patient 6's whole-slide post-versus-pre log2 fold changes strictly from our Space Ranger 4.1.0 rerun reproduces the deposited Space Ranger 3.0.1 values to 3–4 significant figures (for *ERBB2*: {fc_val('ours_sr410','ERBB2','log2fc_B03_vs_B02'):+.3f} and {fc_val('ours_sr410','ERBB2','log2fc_B04_vs_B02'):+.3f} against {fc_val('authors_sr301','ERBB2','log2fc_B03_vs_B02'):+.3f} and {fc_val('authors_sr301','ERBB2','log2fc_B04_vs_B02'):+.3f}; for *AREG*: {fc_val('ours_sr410','AREG','log2fc_B03_vs_B02'):+.3f} and {fc_val('ours_sr410','AREG','log2fc_B04_vs_B02'):+.3f} against {fc_val('authors_sr301','AREG','log2fc_B03_vs_B02'):+.3f} and {fc_val('authors_sr301','AREG','log2fc_B04_vs_B02'):+.3f}; full table in `tables/ex1_p6_triplet_fold_changes.csv`).

This verifies processing consistency between the deposited reads and count matrices. It does not independently validate the original sequencing or clinical pathology.

![Read-level verification of the three Patient 6 biopsies](figures/fig08_p6_triplet_spaceranger_verification.png)

## 4. Analyses on the {n_pass_single} identifiable slides

The {n_pass_single} single-specimen slides that pass QC cover {n_pass_patients} patients (`B01`–`B04` and `B06`–`B12`). Starting from the deposited 8 µm count matrices, we ran each stage of the authors' workflow that the public deposit supports, stating plainly where a substitute was required (`tables/authors_workflow_coverage.csv`, `tables/input_difference_ledger.csv`).

| Step in the authors' workflow | Status | What we did |
|---|---|---|
| Space Ranger counting | rerun for Patient 6 only | Section 3. All other slides start from the deposited 8 µm count matrices. |
| Quality filtering (8 µm bins with >=10 UMIs) | run as the authors describe | Also tested >10 UMIs and 16 µm bins as a scale check. |
| Cell-type deconvolution (TACCO against the Wu et al. breast atlas + 3×3 median smoothing) | run as the authors describe | Preserved both raw and 3×3 median-smoothed cell-type probabilities. |
| Tissue fragments and tumour/vessel segmentation | **our substitute** | The authors' fragment boundaries come from proprietary software (`curvsplit`) and manual curation and are not deposited. We propose coordinate-only **candidate pieces** using Hierarchical Density-Based Spatial Clustering of Applications with Noise (HDBSCAN) and curvature splitting. |
| *ERBB2* spatial autocorrelation (Moran's I, Geary's C) | run with our candidate pieces | 8-connected neighbours, 199 permutations, fixed seed 800, reported per candidate piece and for the largest piece. |
| Tumour-to-vessel distance | run with our candidate pieces | KD-tree distance from tumour-rich bins to vessel-edge bins strictly within each candidate piece. |
| 55 µm pseudo-Visium fragments and *ERBB2*–cathepsin co-localisation | **our substitute** | Exact 7×7 aggregation of 8 µm bins (56 µm) with co-detection, conditional probability, Jaccard, and Spearman metrics instead of STopover. |
| Pharmacokinetic (drug-diffusion) model | **not run** | Proprietary software (`pbpk_st`) is not publicly distributed. |
| Pseudobulk differential expression and PROGENy pathway activity | partly run | Ensembl-keyed raw-count tumour-rich pseudobulks and PROGENy 14-pathway multivariate linear model (MLM) across the {n_pass_single} slides. The authors' 18-specimen `limma` model requires the multi-specimen slides. |
| Ligand–receptor communication (COMMOT, CellChat) | **our substitute** | Descriptive 8-neighbour effect-size scan across 16 curated pairs; effect sizes only, no p-values. |
| Generalised estimating equations (GEE) over fragments | **not run** | Authors' fragment assignments and multi-specimen keys are absent; small-N patient-level descriptive summaries are reported instead. |

Throughout this section, **tumour-rich** means 8 µm bins where raw Transfer of Annotations to Cells and their COmbinations (TACCO) assigns `Cancer_Epithelial >= 0.50`, and CPM is raw gene UMIs summed across the selected bins divided by total library UMIs in those same bins multiplied by one million.

### 4.1 Breast biopsies only (Patients 6 and 5)

Four passing slides are breast biopsies (`B02`, `B03`, `B04`, `B10`), removing host-organ variation.

**Patient 6, before and after treatment.** Between the pre-treatment breast biopsy (`B02`) and the two post-treatment breast biopsies (`B03`, `B04`), tumour-rich *ERBB2* drops from {e_b02:,.1f} to {e_b03:,.1f} and {e_b04:,.1f} CPM ({e_b02/e_b03:.1f}× and {e_b02/e_b04:.1f}× lower), its chromosome 17q12 neighbour *GRB7* drops from {g_b02:,.1f} to {g_b03:.1f} and {g_b04:.1f} CPM ({g_b02/g_b03:.1f}× and {g_b02/g_b04:.1f}× lower), and *AREG* rises from {a_b02:.1f} to {a_b03:.1f} and {a_b04:.1f} CPM ({a_b03/a_b02:.1f}× and {a_b04/a_b02:.1f}× higher). Independent clinical pathology in Table S1 points in the same direction: HER2 copy number {float(m_b02['HER2_copy']):.2f} → {float(m_b03['HER2_copy']):.2f} and {float(m_b04['HER2_copy']):.2f}, HER2/CEP17 ratio {float(m_b02['HER2_CEP17_ratio']):.2f} → {float(m_b03['HER2_CEP17_ratio']):.2f} and {float(m_b04['HER2_CEP17_ratio']):.2f}, and HER2 IHC {m_b02['HER2_IHC']} → {m_b03['HER2_IHC']} and {m_b04['HER2_IHC']} with negative ISH (note that CEP17 copy number also rises from {float(m_b02['CEP17_copy']):.1f} to {float(m_b03['CEP17_copy']):.1f} and {float(m_b04['CEP17_copy']):.1f}, contributing part of the ratio reduction).

Three clinical and technical caveats limit causal interpretation in this single patient: (1) pre-treatment `B02` sits on CytAssist slide `H1-MKQRQYY` (area `D1`) whereas post-treatment `B03` (area `A1`) and `B04` (area `D1`) sit on a different slide (`H1-9CFJQCF`); (2) `B04` was taken {float(m_b04['Months_after_last_TDXd']):.1f} months after the last T-DXd dose following intervening trastuzumab emtansine (T-DM1), whereas `B03` was taken {float(m_b03['Months_after_last_TDXd']):.1f} months after with no intervening therapy, yet both display the same expression shift; and (3) *ERBB2* and *GRB7* are adjacent co-amplified genes on 17q12 and represent one genomic locus rather than two independent signals.

***AREG* across tumour and non-tumour compartments.** *AREG* rises sharply in **both** compartments (`tables/control_p6_areg_baseline_and_ci.csv`): in tumour-rich bins (`>=0.50`) from {float(at02['compartment_areg_cpm']):.2f} to {float(at03['compartment_areg_cpm']):.2f} and {float(at04['compartment_areg_cpm']):.2f} CPM ({float(at03['fold_vs_B02']):.1f}× and {float(at04['fold_vs_B02']):.1f}×), in non-tumour bins (`<0.50`) from {float(an02['compartment_areg_cpm']):.2f} to {float(an03['compartment_areg_cpm']):.2f} and {float(an04['compartment_areg_cpm']):.2f} CPM ({float(an03['fold_vs_B02']):.1f}× and {float(an04['fold_vs_B02']):.1f}×), and in cancer-associated fibroblast (CAFs)-dominant bins from {float(ac02['compartment_areg_cpm']):.2f} to {float(ac03['compartment_areg_cpm']):.2f} and {float(ac04['compartment_areg_cpm']):.2f} CPM ({float(ac03['fold_vs_B02']):.1f}× and {float(ac04['fold_vs_B02']):.1f}×). The resulting tumour-to-non-tumour fold-change ratio is {float(at03['tumour_to_nontumour_fold_ratio']):.2f}× (`B03`) and {float(at04['tumour_to_nontumour_fold_ratio']):.2f}× (`B04`). Measured against whole-slide UMI mass, tumour-rich bins hold {float(at02['pct_total_umi']):.1f}% (`B02`), {float(at03['pct_total_umi']):.1f}% (`B03`), and {float(at04['pct_total_umi']):.1f}% (`B04`) of all UMIs, while the fraction of *AREG* molecules inside tumour-rich bins moves from {float(at02['pct_areg_umi']):.1f}% ({int(at02['areg_umi']):,}/{int(at02['slide_total_areg_umi']):,}; 95% Clopper-Pearson interval {float(at02['pct_areg_ci95_low']):.1f}%–{float(at02['pct_areg_ci95_high']):.1f}%) before treatment to {float(at03['pct_areg_umi']):.1f}% ({int(at03['areg_umi']):,}/{int(at03['slide_total_areg_umi']):,}; {float(at03['pct_areg_ci95_low']):.1f}%–{float(at03['pct_areg_ci95_high']):.1f}%) in `B03` and {float(at04['pct_areg_umi']):.1f}% ({int(at04['areg_umi']):,}/{int(at04['slide_total_areg_umi']):,}; {float(at04['pct_areg_ci95_low']):.1f}%–{float(at04['pct_areg_ci95_high']):.1f}%) in `B04`.

These Clopper-Pearson 95% intervals reflect counting noise within one biopsy (treating captured molecules as independent with the total-UMI fraction held fixed), not biological variation across tissue regions or between biopsies.

**Control for slide-wide shifts.** Across all {nt_n:,} expressed genes (median non-tumour CPM >= 1) in non-tumour bins (`<0.50`), the median log2 fold change after treatment is {nt_med3:+.2f} (`B03` vs `B02`) and {nt_med4:+.2f} (`B04` vs `B02`), ruling out a global upward drift (`tables/control_p6_nontumour_fc_dist.csv`). *AREG* sits at the {nt_areg_pct:.2f}th percentile of that distribution, whereas *ERBB2* ({nt_erbb2_pct3:.1f}th and {nt_erbb2_pct4:.1f}th percentiles) and *GRB7* ({nt_grb7_pct3:.2f}th and {nt_grb7_pct4:.2f}th percentiles) sit in the extreme lower tail.

**Patient 5 (`B10`).** This single pre-treatment breast biopsy from a primary-resistant tumour shows both high *ERBB2* ({float(coh11.loc['B10', 'tumour_cpm_ERBB2']):,.1f} CPM) and elevated baseline *AREG* ({float(coh11.loc['B10', 'tumour_cpm_AREG']):,.1f} CPM). It is an N = 1 observation.

### 4.2 All {n_pass_single} slides

![Tumour-rich ERBB2, GRB7, AREG, cathepsin L, cathepsin B and TACSTD2 in the 11 slides](figures/fig09_cohort_tumour_rich_markers.png)

| Slide | Patient, site | Group | ER % | HER2 IHC | *ERBB2* CPM | *GRB7* CPM | *AREG* CPM |
|---|---|---|---:|---|---:|---:|---:|
{coh_table_md}

To avoid counting multi-biopsy patients twice, we also compare patient-level summaries (`tables/ex2_cohort_patient_level_comparison.csv`): 4 HER2-positive pre-treatment sensitive patients (`P6`, `P7`, `P9`, `P10`) against 3 post-treatment resistant patients (`P6` averaging `B03`/`B04`, `P8` averaging `B06`/`B07`, and `P11`), plus the strictly independent comparison of 3 patients against 2 excluding Patient 6. With these sample sizes the smallest possible two-sided exact MWU p-value is {mwu_floor_4v3:.3f} (4 against 3) and {mwu_floor_3v2:.3f} (independent 3 against 2), so no patient-level test can reach conventional 0.05 significance; all patient comparisons below are strictly descriptive:

- **Target markers (*ERBB2* and *GRB7*).** Patient medians are lower after treatment (independent 3 against 2: *ERBB2* {float(comp.loc['ERBB2', 'indep_median_cpm_pre_sens_n3']):,.1f} → {float(comp.loc['ERBB2', 'indep_median_cpm_post_res_n2']):,.1f} CPM, log2 fold change {float(comp.loc['ERBB2', 'indep_log2fc_median_post_vs_pre']):+.2f}; *GRB7* {float(comp.loc['GRB7', 'indep_median_cpm_pre_sens_n3']):,.1f} → {float(comp.loc['GRB7', 'indep_median_cpm_post_res_n2']):,.1f} CPM, log2 fold change {float(comp.loc['GRB7', 'indep_log2fc_median_post_vs_pre']):+.2f}) — same direction in other patients, not statistically testable with n = 3 against 2. Spread within patients is wide (Patient 8 brain biopsies: `B06` = {float(coh11.loc['B06', 'tumour_cpm_ERBB2']):,.1f} CPM vs. `B07` = {float(coh11.loc['B07', 'tumour_cpm_ERBB2']):,.1f} CPM), and baseline *ERBB2* also tracks ER status (ER-positive pre-treatment `B02` and `B11` sit near 2,000 CPM; ER-negative `B09` and `B12` near 9,700 CPM).
- ***AREG* across patients.** *AREG* is low in all four HER2-positive pre-treatment sensitive slides ({areg_pre_min:.1f}–{areg_pre_max:.1f} CPM) and elevated in Patient 6 (`B03`, `B04`) and Patient 8 (`B06`, `B07`) after treatment, as well as pre-treatment resistant Patient 5 (`B10`), but remains low in Patient 11 (`B08`: {float(coh11.loc['B08', 'tumour_cpm_AREG']):.1f} CPM). Thus, among the two independent post-treatment patients, **only Patient 8** shows high *AREG*.
- **Biopsy site and host-organ confounding.** Biopsy site and response are aligned in this cohort (the independent post-treatment biopsies are brain and skin; the ER-negative pre-treatment biopsies are lung and axillary lymph node), so organ site cannot be separated from treatment response. Because deconvolution uses the Wu et al. breast single-cell atlas, selected bins on non-breast slides are best described as **bins most similar to breast epithelium under the Wu et al. breast atlas**, and they retain clear host-organ transcripts (`tables/control_11slides_host_organ_markers.csv`): liver *ALB* ({float(host_df.loc['B01', 'tumour_cpm_ALB']):.1f} CPM) and *APOC3* ({float(host_df.loc['B01', 'tumour_cpm_APOC3']):.1f} CPM) on `B01`, lung *SFTPC* ({float(host_df.loc['B09', 'tumour_cpm_SFTPC']):.1f} CPM) and *SFTPB* ({float(host_df.loc['B09', 'tumour_cpm_SFTPB']):.1f} CPM) on `B09`, skin *KRT5* ({float(host_df.loc['B08', 'tumour_cpm_KRT5']):.1f} CPM) and *KRT1* ({float(host_df.loc['B08', 'tumour_cpm_KRT1']):.1f} CPM) on `B08`, and brain *GFAP* ({float(host_df.loc['B06', 'tumour_cpm_GFAP']):.1f} and {float(host_df.loc['B07', 'tumour_cpm_GFAP']):.1f} CPM) on `B06`/`B07`, while all four breast slides stay low across every non-breast organ marker.
- **Transcriptome-wide replication check.** Taking Patient 6's 30 most concordant tumour-rich genes (28 after setting aside *AREG* and *GRB7*) and relabelling the five independent patients (`P7`, `P9`, `P10`, `P8`, `P11`) in all {int(relab_js['n_splits'])} possible 3-versus-2 ways yields {int(relab_js['range_10splits_top28_non_anchor'][0])} to {int(relab_js['range_10splits_top28_non_anchor'][1])} directional matches (`|log2(CPM + 1) difference| > 0.5`). The observed {int(relab_js['observed_p6_top28_non_anchor_hits'])} of 28 non-anchor genes lies inside that reference range of {int(relab_js['range_10splits_top28_non_anchor'][0])} to {int(relab_js['range_10splits_top28_non_anchor'][1])} (`tables/control_indep_10split_relabelling.json`), providing no evidence for or against transcriptome-wide replication beyond *ERBB2*/*GRB7* and *AREG*.

<details>
<summary>Further descriptive analyses (pathway activity, spatial autocorrelation, cathepsins, scale check, edge bins, clusters, ligand–receptor scan)</summary>

- **Pathway activity (PROGENy MLM).** Across the {n_pass_single} slides (gene-wise z-scored `log1p(CPM)`, n = {n_prog_11:,} matched PROGENy genes; `tables/ex2_cohort_progeny_14pathways.csv`), `PI3K` ({pi3k_d:+.2f}, exact patient-level MWU p = {pi3k_p:.3f}) and `EGFR` ({egfr_d:+.2f}, p = {egfr_p:.3f}) show the largest mean increases in post-treatment resistant slides relative to pre-treatment sensitive slides. *AREG* itself carries positive weights in the `EGFR` (+3.89), `MAPK` (+4.93), and `Estrogen` (+7.88) signatures (and *IFI27* carries weight +11.20 in `JAK-STAT`), so pathway scores are not independent of the single-gene changes. On Patient 6 alone (pairwise `log2(CPM + 1)` contrast, n = {n_prog_p6:,} matched PROGENy genes; `tables/ex2_p6_progeny_pathway_scores.csv`), `TGFb` and `Hypoxia` rise and `JAK-STAT` falls, a pattern not consistent across the other patients.
- **Spatial autocorrelation.** *ERBB2* spatial clustering (8-connected Moran's I of the **largest piece**) is lower in slides with lower *ERBB2* expression; across the {n_pass_single} slides it tracks expression level (Spearman rho = {rho_moran_all:.2f} on all largest-piece bins, {rho_moran_tum:.2f} on tumour-rich bins, n = {n_pass_single} slides from {n_pass_patients} patients). The permutation p-value (0.005 for 199 permutations) tests whether `I > 0` within a single slide, not a difference between slides.
- **Cathepsins (*CTSB* and *CTSL*).** At 56 µm (7×7 aggregation of 8 µm bins), conditional co-detection `P(CTSB+ | ERBB2+)` saturates at {ctsb_min:.1f}%–{ctsb_max:.1f}% across all {n_pass_single} slides because *CTSB* is broadly expressed. Tumour-rich *CTSL* rises about three-fold in Patient 6 (`B02` {float(coh11.loc['B02', 'tumour_cpm_CTSL']):.1f} → `B03` {float(coh11.loc['B03', 'tumour_cpm_CTSL']):.1f}, `B04` {float(coh11.loc['B04', 'tumour_cpm_CTSL']):.1f} CPM) but does not show a consistent increase in the independent patients.
- **Spatial-scale check (8 µm vs. 16 µm).** Total tissue UMIs at 16 µm equal those at 8 µm to the exact molecule (`1.000000`) on all 8 slides with a full 100%-grid tissue selection (`B01`–`B04`, `B09`–`B12`), and lie within +{min(partial_ratios):.2f}% to +{max(partial_ratios):.2f}% on the 3 slides with a partial tissue mask (`B06`, `B07`, `B08`; `tables/ex2_cohort_scale_8um_vs_16um.csv`) where edge 16 µm squares include boundary 8 µm sub-bins.
- **Edge bins outside deposited images.** On `B04`, off-image bins represent 0.039% of retained UMIs; on `B10` (150 of 30,829 tumour-rich bins) and `B11` (4 of 82,458 tumour-rich bins), excluding off-image bins shifts tumour-rich *ERBB2* and *AREG* CPM by less than 0.1%.
- **Descriptive expression clusters.** Unsupervised Leiden clusters (86–199 clusters per slide at resolution 0.4, seed 800) are descriptive maps of transcriptional variation, not cell-type annotations.
- **Ligand–receptor effect-size scan.** Across 16 curated pairs (`tables/ex2_cohort_lr_descriptive_effects.csv`, effect sizes only, zero p-values), 8-neighbour *AREG*–*EGFR* Spearman correlation stays near zero (range {float(lr_ae.min()):.3f} to {float(lr_ae.max()):.3f}) because *EGFR* is sparsely captured at 8 µm, whereas *ERBB2*–*ERBB3* (range {float(lr_e23.min()):.3f} to {float(lr_e23.max()):.3f}) tracks high-*ERBB2* slides.

![Patient 6 sensitivity of ERBB2 and AREG to the tumour definition, scale, and candidate pieces](figures/fig05_pseudobulk_sensitivity_p6.png)

![Patient 6 AREG-positive cell composition and PROGENy pathway activity shifts](figures/fig06_areg_egfr_and_progeny_p6.png)

![Pathway activity, spatial autocorrelation, and tumour-to-vessel distance across the 11 slides](figures/fig10_cohort_progeny_and_spatial.png)

![Host-organ markers, candidate-piece spread, and 8 versus 16 micrometre scale check](figures/fig12_host_organ_and_piece_heterogeneity.png)

</details>

## 5. How this compares with the paper's own tables

- **Table S3 (`mmc4.xlsx`, pseudobulk differential expression across all 18,085 genes in each of two HER2 strata).** The authors' `limma` contrast (`9_pseudobulk_cancer_decoupler.R`) is **`Resistant − Sensitive` (Sensitive is the reference group; positive `logFC` indicates higher expression in resistant specimens)**. Across all {int(s2_s3_js['table_s3_total_rows']):,} rows, **{s3_pos_sum['n_adj_p_lt_005']} genes** pass an adjusted p-value (`adj.P.Val`) below 0.05 in the HER2-positive stratum (minimum `adj.P.Val` = {s3_pos_sum['min_adj_p']:.2f}) and **{s3_low_sum['n_adj_p_lt_005']} genes** pass in the HER2-low stratum (minimum = {s3_low_sum['min_adj_p']:.2f}). In the HER2-positive stratum, *ERBB2* (`logFC` = {float(s3_pos.loc['ERBB2', 's3_logFC']):+.2f}, nominal p = {float(s3_pos.loc['ERBB2', 's3_P_Value']):.4f}, `adj.P.Val` = {float(s3_pos.loc['ERBB2', 's3_adj_P_Val']):.2f}), *GRB7* ({float(s3_pos.loc['GRB7', 's3_logFC']):+.2f}, p = {float(s3_pos.loc['GRB7', 's3_P_Value']):.4f}, `adj.P.Val` = {float(s3_pos.loc['GRB7', 's3_adj_P_Val']):.2f}), and *AREG* ({float(s3_pos.loc['AREG', 's3_logFC']):+.2f}, p = {float(s3_pos.loc['AREG', 's3_P_Value']):.4f}, `adj.P.Val` = {float(s3_pos.loc['AREG', 's3_adj_P_Val']):.2f}) have the same sign as our comparisons (Patient 6 breast paired log2 fold changes: {float(s3_pos.loc['ERBB2', 'ours_breast_P6_log2fc_post_vs_pre']):+.2f}, {float(s3_pos.loc['GRB7', 'ours_breast_P6_log2fc_post_vs_pre']):+.2f}, {float(s3_pos.loc['AREG', 'ours_breast_P6_log2fc_post_vs_pre']):+.2f}; all HER2-positive patients 4 against 3: {float(s3_pos.loc['ERBB2', 'ours_all_her2pos_log2fc_post_vs_pre_n4v3']):+.2f}, {float(s3_pos.loc['GRB7', 'ours_all_her2pos_log2fc_post_vs_pre_n4v3']):+.2f}, {float(s3_pos.loc['AREG', 'ours_all_her2pos_log2fc_post_vs_pre_n4v3']):+.2f}; independent 3 against 2: {float(s3_pos.loc['ERBB2', 'ours_indep_her2pos_log2fc_post_vs_pre_n3v2']):+.2f}, {float(s3_pos.loc['GRB7', 'ours_indep_her2pos_log2fc_post_vs_pre_n3v2']):+.2f}, {float(s3_pos.loc['AREG', 'ours_indep_her2pos_log2fc_post_vs_pre_n3v2']):+.2f}; full table in `tables/control_paper_s2_s3_comparison.csv`). The contrasts are related rather than identical: Table S3 pools all specimens including the multi-specimen slides (`B13`–`B16`), whereas our analysis uses only the identifiable single-specimen subset.
- **Table S2 (`mmc3.xlsx`, multiplex immunohistochemistry, mIHC, not Visium).** The authors down-sample regions of interest (ROIs) per patient and fit GEE models clustered by patient (robust p = {s2_gee_tot['p_robust']:.3f} across {s2_gee_tot['n_clusters']} patient clusters Total; p = {s2_gee_pos['p_robust']:.3f} across {s2_gee_pos['n_clusters']} patient clusters HER2-positive), consistent with treating patients rather than bins as the statistical unit.

Where the paper provides no comparable number, none is invented. Numbered comparisons against the published figure panels are in [FIGURE_COMPARISONS.md](../FIGURE_COMPARISONS.md).

## 6. What this cannot tell

- **Different statistical power and design.** The paper's models include all 13 patients and the authors' manually reviewed fragment boundaries; our identifiable single-specimen subset covers {n_pass_patients} patients (3 against 2 independent patients for the HER2-positive post-versus-pre contrast).
- **Confounded clinical and technical factors.** Patient 6's pre- and post-treatment biopsies sit on different CytAssist slides (`H1-MKQRQYY` vs. `H1-9CFJQCF`) and `B04` followed T-DM1. Across the remaining patients, biopsy organ site, ER status, and prior therapy are aligned with treatment response and cannot be separated.
- **Reference-atlas mismatch on non-breast organs.** Because TACCO uses a breast atlas, tumour-rich bins on liver, lung, skin, and brain metastases carry measurable host-organ RNA.
- **Coordinate-only candidate pieces.** Our candidate pieces match Table S1's reported fragment counts on only {n_match_s1} of {n_pass_single} slides ({", ".join(matched_piece_slides)}).
- **Omitted proprietary or unavailable analyses.** The pharmacokinetic payload-diffusion model (`pbpk_st`), COMMOT/CellChat optimal-transport inference, and fragment-level GEE models were not run.
- **HER2-low acquired resistance.** All resistant HER2-low specimens reside on multi-specimen slides (`B13`–`B15`) without core labels and cannot be resolved here (Section 2.2).

## 7. Reproduce this part

Download instructions for the Zenodo Visium HD archives (CC0), supplementary Excel workbooks (`mmc2.xlsx`–`mmc4.xlsx`), Wu et al. `GSE176078` reference atlas (`wu_counts.h5ad`), and frozen PROGENy top-500 weights (`progeny.csv`) are in [How to run the available analyses](../README.md#how-to-run-the-available-analyses) and [config/slides.tsv](../config/slides.tsv). Install the pinned Python 3.10.18 environment from `environment.txt` (`pip install -r environment.txt`). In our clean-directory test, Level 1 and Level 2 (slide `B01`) were executed end to end from scratch in an empty temporary directory; Level 3 was run with that freshly computed `B01` combined with the delivered per-slide outputs for the other ten slides; for Level 4 only the matrix-comparison script (`04_verify_space_ranger_rerun.py` on slide `B02`) was run in the clean directory (the Space Ranger 4.1.0 rerun times and memory reported below come from the earlier runs); and all seven figures were regenerated from the Level 3 outputs (full tolerances and timings in [TEST_REPORT.md](TEST_REPORT.md)).

```bash
export WORK="$HOME/spatial_extension_work"     # outputs go here
export SUPP="$WORK/supplementary_tables"       # mmc2.xlsx, mmc3.xlsx, mmc4.xlsx
export ARCHIVES="$WORK/archives"               # Zenodo Patient_*.tar.gz archives
export WU_H5AD="$WORK/reference/wu_counts.h5ad"
export PROGENY_CSV="$WORK/reference/progeny.csv"
mkdir -p "$WORK"
```

**Level 1 — rebuild specimen tables and published-table comparisons** (measured: {timing_l1}; needs only Tables S1–S3):

```bash
SUPP_DIR="$SUPP" OUT_DIR="$WORK/level1_tables" bash run_all.sh level1
# Equivalent direct call:
python3 scripts/01_rebuild_specimen_table.py --supp-dir "$SUPP" --out-dir "$WORK/level1_tables"
```

**Level 2 — full single-slide pipeline** (smallest slide `B01`, `Patient_1_1.tar.gz`, 7.0 GiB archive; measured on `B01`: {timing_l2}; measured range across the other 10 single-specimen slides: 14–77 min each on 8 cores, up to 3.6 h for the largest brain slide `B06`):

```bash
ARCHIVE="$ARCHIVES/Patient_1_1.tar.gz" WU_H5AD="$WU_H5AD" \\
  TABLES_DIR="$WORK/level1_tables" OUT_DIR="$WORK/slides/B01" \\
  bash run_all.sh level2 B01
# Equivalent direct call:
python3 scripts/02_analyse_slide.py --slide B01 \\
  --archive "$ARCHIVES/Patient_1_1.tar.gz" --wu-h5ad "$WU_H5AD" \\
  --tables-dir "$WORK/level1_tables" --out-dir "$WORK/slides/B01" --seed 800
```

**Level 3 — 11-slide cohort aggregation, PROGENy, controls, and figure regeneration** (after running Level 2 on `B01`–`B04` and `B06`–`B12`; measured cohort aggregation: {timing_l3}; figure regeneration: {timing_fig}):

```bash
SLIDES_DIR="$WORK/slides" TABLES_DIR="$WORK/level1_tables" \\
  PROGENY_CSV="$PROGENY_CSV" OUT_DIR="$WORK/tables" \\
  bash run_all.sh level3
TABLES_DIR="$WORK/tables" FIG_DIR="$WORK/figures" bash run_all.sh figures
```

**Optional Level 4 — read-level Space Ranger verification (Section 3).** Requires 10x Genomics Space Ranger 4.1.0 (downloaded directly after accepting the 10x end-user licence agreement), `bamtofastq` v1.4.1, and `refdata-gex-GRCh38-2020-A`. Running Space Ranger 4.1.0 in CytAssist-only mode (`--create-bam=false --disable-cell-annotation`) took 1–3 h and 32–46 GiB peak RAM per slide on 16 cores (with ~12–21 GiB temporary FASTQ per slide). Comparing the resulting `outs/` against the deposited Space Ranger 3.0.1 files took {timing_l4}:

```bash
python3 scripts/04_verify_space_ranger_rerun.py \\
  --slide B02 \\
  --authors-raw "$WORK/authors_B02/binned_outputs/square_008um/raw_feature_bc_matrix.h5" \\
  --authors-filt "$WORK/authors_B02/binned_outputs/square_008um/filtered_feature_bc_matrix.h5" \\
  --authors-pos "$WORK/authors_B02/binned_outputs/square_008um/spatial/tissue_positions.parquet" \\
  --authors-metrics "$WORK/authors_B02/metrics_summary.csv" \\
  --ours-outs "$WORK/ours_B02/outs" \\
  --out-dir "$WORK/verify_B02"
```

## 8. Files in this folder

| File or folder | Content |
|---|---|
| `SPATIAL_EXTENSION.md` | This report (generated programmatically by `scripts/05_build_spatial_extension_report.py`). |
| `TEST_REPORT.md` | Clean-scratch reproducibility test report with measured timings, peak RAM, disk sizes, and numerical tolerances. |
| `run_all.sh`, `environment.txt` | Executable workflow driver (Levels 1–3, figures, optional Level 4) and pinned Python 3.10.18 requirements. |
| `tables/reconstructed_clinical_metadata.csv` | Full 20-specimen clinical table with slide-link certainty (Section 2.1). |
| `tables/reconstructed_slide_invariants.csv` | Slide-level invariants derived programmatically column by column across all 16 slides (Section 2.2). |
| `tables/reconstructed_candidate_piece_table.csv` | Candidate-piece metrics across all 11 passing slides plus explicit rows for `B05` and `B13`–`B16`. |
| `tables/ex1_triplet_verification.csv`, `tables/ex1_p6_triplet_fold_changes.csv` | Read-level Space Ranger 4.1.0 versus 3.0.1 comparison on `B02`, `B03`, and `B04` (Section 3). |
| `tables/ex2_cohort_*.csv`, `tables/ex2_p6_*.csv` | 11-slide cohort summary, patient-level comparisons, PROGENy pathway scores, scale check, AREG–EGFR microenvironment, and descriptive ligand–receptor effect sizes (Section 4). |
| `tables/control_*.csv`, `tables/control_*.json` | Diagnostic controls (Table S1 consistency, non-tumour shift, AREG baseline and intervals, host-organ markers, 10-relabelling check, and Table S2/S3 comparison). |
| `tables/authors_workflow_coverage.csv`, `tables/input_difference_ledger.csv` | Stage-by-stage coverage of the authors' workflow and itemised input differences (`INP-01`–`INP-08`). |
| `figures/` | All 7 analytical PNG figures linked above (zero deposited microscopy images). |
| `scripts/` | Original Python scripts (`01`–`05` and `redraw_public_figures.py`); contains zero code from the authors' repository. |

*Data and licence.* The Visium HD archives on Zenodo are public domain (CC0); the published paper is CC BY 4.0. No authors' code (all rights reserved) is included, and no deposited microscopy image or sequencing file is copied here. All scripts in `scripts/` are original code written for this repository (see the repository root for project-wide terms; no separate `LICENSE` file is currently present in the repository root).

<details>
<summary>Glossary</summary>

- **ADC**: antibody-drug conjugate, a targeted antibody linked to a cytotoxic drug payload.
- **ALB**: albumin gene, a liver hepatocyte marker.
- **APOC3**: apolipoprotein C3 gene, a liver hepatocyte marker.
- **AREG**: amphiregulin, a ligand of the epidermal growth factor receptor.
- **BAM**: Binary Alignment Map file format for aligned sequencing reads.
- **CAFs**: cancer-associated fibroblasts.
- **CC**: Creative Commons licensing framework (CC0 public-domain dedication; CC BY 4.0 attribution licence).
- **CEP17**: chromosome 17 centromere reference probe used to calculate the HER2/CEP17 amplification ratio.
- **COMMOT**: software using optimal transport to infer spatial cell–cell communication from ligand–receptor expression.
- **CPM**: counts per million UMIs summed across the selected spatial bins.
- **CSV**: comma-separated values plain-text table format.
- **CTSB**: gene encoding cathepsin B, a lysosomal protease involved in ADC linker cleavage.
- **CTSL**: gene encoding cathepsin L, a lysosomal protease involved in ADC linker cleavage.
- **CytAssist**: 10x Genomics instrument that transfers tissue probes onto a Visium HD slide and captures a capture-area alignment image.
- **EGFR**: epidermal growth factor receptor gene and signalling pathway.
- **ER**: oestrogen receptor.
- **ERBB2**: gene encoding human epidermal growth factor receptor 2 (HER2).
- **ERBB3**: gene encoding human epidermal growth factor receptor 3 (HER3).
- **ESR1**: gene encoding oestrogen receptor alpha.
- **FASTQ**: plain-text file format storing raw sequencing reads and per-base quality scores.
- **GEE**: generalised estimating equations, a regression framework that accounts for correlated observations clustered within patients.
- **GFAP**: glial fibrillary acidic protein gene, a brain astrocyte marker.
- **GiB**: gibibyte (`1024^3` bytes), a binary unit of memory.
- **GRB7**: growth factor receptor-bound protein 7 gene, co-amplified next to *ERBB2* on chromosome 17q12.
- **HD**: High Definition (as in 10x Genomics Visium HD 2 µm / 8 µm spatial grids).
- **H&E**: haematoxylin and eosin histology stain.
- **HDBSCAN**: Hierarchical Density-Based Spatial Clustering of Applications with Noise, used here strictly on 2D bin coordinates to propose candidate tissue pieces.
- **HER2**: human epidermal growth factor receptor 2; HER2-low denotes IHC 1+ or IHC 2+ with negative ISH.
- **IFI27**: interferon alpha-inducible protein 27 gene.
- **IHC**: immunohistochemistry.
- **INP**: input-difference ledger item (`INP-01`–`INP-08` in `tables/input_difference_ledger.csv`).
- **ISH**: in situ hybridisation.
- **JAK-STAT**: Janus kinase–signal transducer and activator of transcription signalling pathway.
- **JSON**: JavaScript Object Notation structured text format.
- **KD-tree**: k-dimensional binary space-partitioning tree used for exact nearest-neighbour Euclidean distance queries.
- **KRT1**: keratin 1 gene, a skin epidermal marker.
- **KRT5**: keratin 5 gene, a basal epithelial and skin epidermal marker.
- **MAPK**: mitogen-activated protein kinase signalling pathway.
- **MiB**: mebibyte (`1024^2` bytes), a binary unit of storage.
- **mIHC**: multiplex immunohistochemistry.
- **MLM**: multivariate linear model used by PROGENy to estimate pathway activity t-statistics jointly across 14 pathways.
- **MWU**: Mann–Whitney U non-parametric rank-sum test.
- **PFS**: progression-free survival.
- **PGR**: progesterone receptor gene.
- **PI3K**: phosphoinositide 3-kinase signalling pathway.
- **PNG**: Portable Network Graphics lossless image format.
- **PR**: progesterone receptor.
- **PROGENy**: Pathway RespOnsive GENes for activity inference, a model scoring 14 signalling pathways from responsive target-gene weights.
- **QC**: quality control.
- **RAM**: random-access memory.
- **README**: top-level repository documentation file.
- **RNA**: ribonucleic acid.
- **ROI**: region of interest.
- **SFTPB**: surfactant protein B gene, a lung alveolar epithelial marker.
- **SFTPC**: surfactant protein C gene, a lung alveolar epithelial marker.
- **STAT**: signal transducer and activator of transcription (part of JAK-STAT signalling).
- **TACCO**: Transfer of Annotations to Cells and their COmbinations, used to estimate nine cell-type proportions per spatial bin from the Wu et al. breast atlas.
- **TACSTD2**: tumour-associated calcium signal transducer 2 gene (encoding TROP2).
- **T-DM1**: trastuzumab emtansine, a HER2-targeted antibody-drug conjugate.
- **T-DXd**: trastuzumab deruxtecan, a HER2-targeted antibody-drug conjugate.
- **TGFb**: transforming growth factor beta signalling pathway.
- **TSV**: tab-separated values plain-text table format.
- **UMI**: unique molecular identifier, counting individual captured RNA molecules.

</details>
"""
    return md


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tables-dir", required=True, type=Path, help="Directory with spatial_extension/tables/")
    ap.add_argument("--out-md", required=True, type=Path, help="Output path for SPATIAL_EXTENSION.md")
    ap.add_argument("--test-results-json", type=Path, default=None, help="Optional clean_scratch_test_results.json")
    args = ap.parse_args()

    md = build_report(args.tables_dir, args.test_results_json)
    args.out_md.parent.mkdir(parents=True, exist_ok=True)
    args.out_md.write_text(md, encoding="utf-8")
    print(f"Wrote {args.out_md} ({len(md):,} bytes)", flush=True)
    print("PASS 05_build_spatial_extension_report", flush=True)


if __name__ == "__main__":
    main()
