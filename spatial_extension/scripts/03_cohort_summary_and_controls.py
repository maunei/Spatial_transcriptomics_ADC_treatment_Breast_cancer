#!/usr/bin/env python3
"""Cohort aggregation, PROGENy pathway inference, and all diagnostic controls (Level 3).

Reads uniform per-slide outputs from 02_analyse_slide.py (--slides-dir), Level 1 metadata tables
(--tables-dir), and frozen PROGENy top-500 weights (--progeny-csv) to produce all cohort and
control CSV/JSON tables cleanly in --out-dir.
"""
import argparse
import itertools
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

ALL_11_SLIDES = ["B02", "B09", "B11", "B12", "B10", "B03", "B04", "B06", "B07", "B08", "B01"]
P6_SLIDES = ["B02", "B03", "B04"]

ANCHOR_GENES = {
    "ERBB2":   "ENSG00000141736",
    "GRB7":    "ENSG00000141738",
    "AREG":    "ENSG00000109321",
    "EGFR":    "ENSG00000146648",
    "CTSB":    "ENSG00000164733",
    "CTSL":    "ENSG00000135047",
    "TACSTD2": "ENSG00000184292",
    "MKI67":   "ENSG00000148773",
}
HOST_MARKERS = {
    "ALB":   "ENSG00000163631",
    "APOC3": "ENSG00000110245",
    "SFTPC": "ENSG00000168484",
    "SFTPB": "ENSG00000168878",
    "KRT5":  "ENSG00000186081",
    "KRT1":  "ENSG00000167768",
    "GFAP":  "ENSG00000131095",
    "ESR1":  "ENSG00000091831",
    "PGR":   "ENSG00000082175",
}
COVARIATE_COLS = [
    "Tissue_id", "Patient_id", "HER2_group", "Site", "Biopsy_timing",
    "Months_before_first_TDXd", "Other_treatment_before_TDXd",
    "Months_after_last_TDXd", "Other_treatment_after_TDXd",
    "Response_to_TDXd", "Best_response", "ER_IHC_pct", "PR_IHC_pct",
    "HER2_IHC", "HER2_ISH", "HER2_copy", "HER2_CEP17_ratio",
    "s1_fragments_reported", "spatial_link_certainty",
]


def clinical_group_label(row) -> str:
    her2 = "HER2+" if str(row["HER2_group"]).strip() == "Positive" else "HER2-low"
    time_s = "Pre" if "Pre" in str(row["Biopsy_timing"]) else "Post"
    resp_s = str(row["Response_to_TDXd"]).strip()
    return f"{her2} {time_s}-{resp_s}"


def run_progeny_mlm(expr_df: pd.DataFrame, progeny_df: pd.DataFrame):
    w_mat = progeny_df.pivot(index="target", columns="source", values="weight").fillna(0.0)
    shared = expr_df.index.intersection(w_mat.index)
    W = w_mat.loc[shared].to_numpy(dtype=np.float64)
    Y = expr_df.loc[shared].to_numpy(dtype=np.float64)
    X_des = np.column_stack([np.ones(len(shared), dtype=np.float64), W])
    XtX_inv = np.linalg.pinv(X_des.T @ X_des)
    beta = XtX_inv @ (X_des.T @ Y)
    resid = Y - X_des @ beta
    df_resid = len(shared) - X_des.shape[1]
    s2 = np.sum(resid ** 2, axis=0) / max(df_resid, 1)
    se = np.sqrt(np.outer(np.diag(XtX_inv), s2))
    t_vals = beta[1:, :] / np.where(se[1:, :] > 0, se[1:, :], np.nan)
    return pd.DataFrame(t_vals, index=w_mat.columns, columns=expr_df.columns), int(len(shared))


def locate_slide_file(slides_dir: Path, slide: str, filename: str) -> Path:
    for cand in (slides_dir / slide / filename, slides_dir / filename):
        if cand.is_file():
            return cand
    raise FileNotFoundError(f"Missing {filename} for {slide} under {slides_dir}")


def rename_piece_label(val):
    s = str(val)
    if s.startswith("P") and s[1:].isdigit():
        return f"Piece_{s[1:]}"
    return s


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--slides-dir", required=True, type=Path, help="Directory with per-slide outputs from 02_analyse_slide.py")
    ap.add_argument("--tables-dir", required=True, type=Path, help="Directory with Level 1 tables from 01_rebuild_specimen_table.py")
    ap.add_argument("--progeny-csv", required=True, type=Path, help="Frozen decoupleR PROGENy top-500 weights CSV")
    ap.add_argument("--out-dir", required=True, type=Path, help="Output directory for cohort & control tables")
    args = ap.parse_args()

    t0 = time.time()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    progeny_df = pd.read_csv(args.progeny_csv)
    assert len(progeny_df) == 7000, f"Expected 7,000 PROGENy rows, got {len(progeny_df)}"

    df_meta = pd.read_csv(args.tables_dir / "reconstructed_clinical_metadata.csv")
    df_inv = pd.read_csv(args.tables_dir / "reconstructed_slide_invariants.csv")
    meta11 = df_meta[(df_meta["spatial_link_certainty"] == "determined") & (df_meta["QC"] == "Pass")].set_index("slide")
    assert len(meta11) == 11

    # Load all 11 passing slides
    summaries, tum_vecs, nt_vecs = {}, {}, {}
    pb_frames, scale_rows, piece_frames, micro_frames, lr_frames = [], [], [], [], []
    areg_pos_p6_rows = []

    for s in ALL_11_SLIDES:
        sdata = json.loads(locate_slide_file(args.slides_dir, s, f"{s}_summary.json").read_text(encoding="utf-8"))
        summaries[s] = sdata
        tum_vecs[s] = pd.read_csv(locate_slide_file(args.slides_dir, s, f"{s}_tumour_raw_counts.csv.gz"))
        nt_p = args.slides_dir / s / f"{s}_nontumour_raw_counts.csv.gz"
        if not nt_p.is_file():
            nt_p = args.slides_dir / f"{s}_nontumour_raw_counts.csv.gz"
        if nt_p.is_file():
            nt_vecs[s] = pd.read_csv(nt_p)

        pb_frames.append(pd.read_csv(locate_slide_file(args.slides_dir, s, f"{s}_pseudobulk_grid.csv")))

        sj = json.loads(locate_slide_file(args.slides_dir, s, f"{s}_scale_8um_vs_16um.json").read_text(encoding="utf-8"))
        flat_s = {k: v for k, v in sj.items() if not isinstance(v, dict)}
        for mode in ("cpm_8um_ge10", "cpm_8um_gt10", "cpm_16um_ge10"):
            if mode in sj and isinstance(sj[mode], dict):
                for sym, val in sj[mode].items():
                    flat_s[f"{mode}_{sym}"] = val
        scale_rows.append(flat_s)

        df_p = pd.read_csv(locate_slide_file(args.slides_dir, s, f"{s}_candidate_pieces.csv"))
        df_p["candidate_piece"] = df_p["candidate_piece"].map(rename_piece_label)
        piece_frames.append(df_p)

        df_m = pd.read_csv(locate_slide_file(args.slides_dir, s, f"{s}_areg_egfr_microenv.csv"))
        if "compartment_areg_cpm" not in df_m.columns:
            df_m["compartment_areg_cpm"] = (df_m["areg_umi"].astype(float) * 1e6 / np.maximum(df_m["total_library_umi"].astype(float), 1.0)).round(4)
        micro_frames.append(df_m)

        df_l = pd.read_csv(locate_slide_file(args.slides_dir, s, f"{s}_lr_descriptive.csv"))
        forbidden = [c for c in df_l.columns if any(tok in c.lower() for tok in ("pval", "p_val", "fdr", "qval", "verdict", "sig"))]
        assert not forbidden, f"Forbidden columns in descriptive L-R table for {s}: {forbidden}"
        lr_frames.append(df_l)

        if s in P6_SLIDES and "areg_pos_mean_tacco_raw" in sdata:
            areg_pos_p6_rows.append({
                "slide": s, "n_pos_bins": int(sdata["areg_pos_n_bins"]),
                **{f"mean_{ct}_in_pos": v for ct, v in sdata["areg_pos_mean_tacco_raw"].items()},
            })

    # 1. Enrich reconstructed_clinical_metadata.csv & reconstructed_slide_invariants.csv with slide-derived metrics
    for idx, r in df_meta.iterrows():
        s = r["slide"]
        if s in summaries:
            sd = summaries[s]
            if pd.isna(r["reads_total"]) and sd.get("reads_total") is not None:
                df_meta.at[idx, "reads_total"] = int(sd["reads_total"])
            df_meta.at[idx, "mean_umi_per_retained_bin"] = round(float(sd["total_library_umi_ge10"]) / max(float(sd["n_retained_ge10"]), 1.0), 2)
            n_cand = int(sd["n_candidate_pieces_conservative"])
            df_meta.at[idx, "n_candidate_pieces"] = n_cand
            df_meta.at[idx, "piece_count_matches_s1"] = bool(n_cand == int(r["s1_fragments_reported"]))
    df_meta.to_csv(args.out_dir / "reconstructed_clinical_metadata.csv", index=False)

    for idx, r in df_inv.iterrows():
        s = r["slide"]
        if pd.isna(r["reads_total"]) and s in summaries and summaries[s].get("reads_total") is not None:
            df_inv.at[idx, "reads_total"] = int(summaries[s]["reads_total"])
    df_inv.to_csv(args.out_dir / "reconstructed_slide_invariants.csv", index=False)

    # 2. Unified 11-slide summary table (largest_piece_*, zero P1 collision)
    df_pb = pd.concat(pb_frames, ignore_index=True)
    pb_tum50 = df_pb[
        (df_pb["cutoff"] == "ge10") & (df_pb["image_mask"] == "all_retained")
        & (df_pb["smoothing"] == "raw") & (df_pb["region"] == "tumour_rich") & (df_pb["tumour_rule"] == "0.50")
    ]

    sum_rows = []
    for s in ALL_11_SLIDES:
        mr = meta11.loc[s]
        sd = summaries[s]
        row = {
            "slide": s,
            "Tissue_id": mr["Tissue_id"],
            "Patient_id": mr["Patient_id"],
            "HER2_group": mr["HER2_group"],
            "Site": mr["Site"],
            "Biopsy_timing": mr["Biopsy_timing"],
            "Response_to_TDXd": mr["Response_to_TDXd"],
            "clinical_group": clinical_group_label(mr),
            "Months_before_first_TDXd": mr["Months_before_first_TDXd"],
            "Other_treatment_before_TDXd": mr["Other_treatment_before_TDXd"],
            "Months_after_last_TDXd": mr["Months_after_last_TDXd"],
            "Other_treatment_after_TDXd": mr["Other_treatment_after_TDXd"],
            "ER_IHC_pct": mr["ER_IHC_pct"],
            "PR_IHC_pct": mr["PR_IHC_pct"],
            "HER2_IHC": mr["HER2_IHC"],
            "HER2_copy": mr["HER2_copy"],
            "HER2_CEP17_ratio": mr["HER2_CEP17_ratio"],
            "s1_fragments_reported": int(mr["s1_fragments_reported"]),
            "n_in_tissue_bins": int(sd["n_in_tissue_bins"]),
            "n_retained_ge10": int(sd["n_retained_ge10"]),
            "n_retained_gt10": int(sd["n_retained_gt10"]),
            "n_off_image_ge10": int(sd["n_off_image_ge10"]),
            "total_library_umi_ge10": int(sd["total_library_umi_ge10"]),
            "tumour_rich_ge050_raw_bins": int(sd["tumour_rich_ge050_raw_bins"]),
            "tumour_rich_ge050_raw_umi": int(sd["tumour_rich_ge050_raw_umi"]),
            "n_candidate_pieces_conservative": int(sd["n_candidate_pieces_conservative"]),
            "tacco_mean_cancer_raw": sd["tacco_mean_cancer_raw"],
            "tacco_mean_cafs_raw": sd["tacco_mean_cafs_raw"],
            "tacco_mean_endothelial_raw": sd["tacco_mean_endothelial_raw"],
            "tacco_mean_immune_raw": sd["tacco_mean_immune_raw"],
            "within_piece_vessel_median_um": sd["within_piece_vessel_median_um"],
            "within_piece_vessel_mean_um": sd["within_piece_vessel_mean_um"],
            "largest_piece_erbb2_moran_I_all_bins": sd["largest_piece_erbb2_moran_I_all_bins"],
            "largest_piece_erbb2_moran_I_tumour_ge050": sd["largest_piece_erbb2_moran_I_tumour_ge050"],
            "ov56_tumour_p_ctsb_given_erbb2": sd["ov56_tumour_p_ctsb_given_erbb2"],
            "ov56_tumour_p_ctsl_given_erbb2": sd["ov56_tumour_p_ctsl_given_erbb2"],
        }
        sub_s = pb_tum50[pb_tum50["slide"] == s].set_index("gene")
        for sym in ANCHOR_GENES:
            row[f"tumour_cpm_{sym}"] = float(sub_s.loc[sym, "cpm"])
            row[f"tumour_umi_{sym}"] = int(sub_s.loc[sym, "gene_umi"])
        sum_rows.append(row)
    df_sum = pd.DataFrame(sum_rows)
    df_sum.to_csv(args.out_dir / "ex2_cohort_11slides_summary.csv", index=False)

    # 3. Unified candidate piece table (11 passing slides + explicit B05 & B13-B16 status rows)
    extra_piece_rows = []
    inv_idx = df_inv.set_index("slide")
    for s in ("B05", "B13", "B14", "B15", "B16"):
        ir = inv_idx.loc[s]
        if s == "B05":
            mr = df_meta[df_meta["slide"] == s].iloc[0]
            extra_piece_rows.append({
                "slide": s, **{c: mr[c] for c in COVARIATE_COLS},
                "boundary_variant": "excluded_qc_fail",
                "candidate_piece": "EXCLUDED_QC_FAIL",
                "n_candidate_pieces": 0,
                "piece_count_matches_s1": True,
            })
        else:
            extra_piece_rows.append({
                "slide": s,
                "Tissue_id": ir["specimens_on_slide"],
                "Patient_id": ir["Patient_id"],
                "HER2_group": ir["HER2_group"],
                "Site": ir["Site"],
                "Biopsy_timing": ir["Biopsy_timing"],
                "Response_to_TDXd": ir["Response_to_TDXd"],
                "ER_IHC_pct": ir["ER_IHC_pct"],
                "PR_IHC_pct": ir["PR_IHC_pct"],
                "HER2_IHC": ir["HER2_IHC"],
                "spatial_link_certainty": "indeterminate",
                "boundary_variant": "indeterminate_shared_slide",
                "candidate_piece": "INDETERMINATE_NO_CORE_NAME",
                "n_candidate_pieces": None,
                "piece_count_matches_s1": None,
            })
    df_pieces = pd.concat(piece_frames + [pd.DataFrame(extra_piece_rows)], ignore_index=True)
    df_pieces.to_csv(args.out_dir / "reconstructed_candidate_piece_table.csv", index=False)

    # 4. Unified scale, microenvironment, and descriptive L-R tables
    df_scale = pd.DataFrame(scale_rows).set_index("slide").loc[ALL_11_SLIDES].reset_index()
    df_scale.to_csv(args.out_dir / "ex2_cohort_scale_8um_vs_16um.csv", index=False)

    df_micro = pd.concat(micro_frames, ignore_index=True)
    df_micro.to_csv(args.out_dir / "ex2_cohort_areg_egfr_microenvironment.csv", index=False)

    df_lr = pd.concat(lr_frames, ignore_index=True)
    df_lr.to_csv(args.out_dir / "ex2_cohort_lr_descriptive_effects.csv", index=False)

    # 5. Patient-level small-N exploratory comparison (exact MWU p-value floors; NO verdict column)
    pt_df = df_sum.groupby(["Patient_id", "clinical_group"], as_index=False).agg(
        n_slides=("slide", "size"),
        slides=("slide", lambda x: ",".join(x)),
        **{f"tumour_cpm_{g}": (f"tumour_cpm_{g}", "mean") for g in ANCHOR_GENES},
    )
    pre_all = pt_df[pt_df["clinical_group"] == "HER2+ Pre-Sensitive"]
    post_all = pt_df[pt_df["clinical_group"] == "HER2+ Post-Resistant"]
    pre_ind = pre_all[pre_all["Patient_id"] != "Patient_6"]
    post_ind = post_all[post_all["Patient_id"] != "Patient_6"]
    b10_row = df_sum[df_sum["slide"] == "B10"].iloc[0]
    b01_row = df_sum[df_sum["slide"] == "B01"].iloc[0]

    comp_rows = []
    for g in ANCHOR_GENES:
        col = f"tumour_cpm_{g}"
        v_pre, v_post = pre_all[col].to_numpy(float), post_all[col].to_numpy(float)
        v_pre_i, v_post_i = pre_ind[col].to_numpy(float), post_ind[col].to_numpy(float)
        u_all, p_all = mannwhitneyu(v_post, v_pre, alternative="two-sided", method="exact")
        u_ind, p_ind = mannwhitneyu(v_post_i, v_pre_i, alternative="two-sided", method="exact")
        med_pre, med_post = float(np.median(v_pre)), float(np.median(v_post))
        med_pre_i, med_post_i = float(np.median(v_pre_i)), float(np.median(v_post_i))
        comp_rows.append({
            "gene": g, "ensembl_id": ANCHOR_GENES[g],
            "n_patients_pre_sens": int(len(v_pre)),
            "n_patients_post_res": int(len(v_post)),
            "mwu_exact_p_floor_4v3": round(2.0 / 35.0, 5),
            "median_cpm_her2pos_pre_sens": round(med_pre, 4),
            "median_cpm_her2pos_post_res": round(med_post, 4),
            "log2fc_median_post_vs_pre": round(float(np.log2((med_post + 1.0) / (med_pre + 1.0))), 4),
            "mwu_u_stat_all": float(u_all),
            "mwu_exact_p_all": round(float(p_all), 5),
            "indep_mwu_exact_p_floor_3v2": round(2.0 / 10.0, 5),
            "indep_median_cpm_pre_sens_n3": round(med_pre_i, 4),
            "indep_median_cpm_post_res_n2": round(med_post_i, 4),
            "indep_log2fc_median_post_vs_pre": round(float(np.log2((med_post_i + 1.0) / (med_pre_i + 1.0))), 4),
            "indep_mwu_exact_p": round(float(p_ind), 5),
            "b10_her2pos_pre_res_cpm": round(float(b10_row[col]), 4),
            "b01_her2low_pre_sens_cpm": round(float(b01_row[col]), 4),
            "exploratory_note": "Descriptive small-N comparison; exact MWU minimum p-value is 0.057 (4 vs 3) and 0.200 (independent 3 vs 2). B01 is the sole single-specimen HER2-low slide.",
        })
    df_comp = pd.DataFrame(comp_rows)
    df_comp.to_csv(args.out_dir / "ex2_cohort_patient_level_comparison.csv", index=False)

    # 6. PROGENy 14-pathway MLM across all 11 slides (n=5,383 matched genes) + Patient 6 contrasts (n=5,392 matched genes)
    base_vec = tum_vecs["B02"][["ensembl_id", "symbol"]].copy()
    syms = base_vec["symbol"].astype(str)
    dup_syms = set(syms[syms.duplicated()])
    uniq_mask = ~syms.isin(dup_syms).to_numpy()
    uniq_syms = syms.to_numpy()[uniq_mask]

    logcpm_cols, cpm_full_dict = {}, {}
    for s in ALL_11_SLIDES:
        vec = tum_vecs[s].set_index("ensembl_id").loc[base_vec["ensembl_id"], "tumour_raw_umi"].to_numpy(dtype=np.float64)
        cpm_all = vec * 1e6 / max(float(vec.sum()), 1.0)
        cpm_full_dict[s] = cpm_all
        logcpm_cols[s] = np.log1p(cpm_all[uniq_mask])

    expr_mat = pd.DataFrame(logcpm_cols, index=uniq_syms)
    row_sd = expr_mat.std(axis=1, ddof=1)
    expr_z = expr_mat.loc[row_sd > 1e-8].sub(expr_mat.loc[row_sd > 1e-8].mean(axis=1), axis=0).div(row_sd.loc[row_sd > 1e-8], axis=0)
    prog_scores, n_shared_prog_11 = run_progeny_mlm(expr_z, progeny_df)

    prog_out = prog_scores.copy()
    prog_out.insert(0, "pathway", prog_out.index)
    prog_out["n_matched_progeny_genes"] = int(n_shared_prog_11)
    pre_s_cols, post_r_cols = ["B02", "B09", "B11", "B12"], ["B03", "B04", "B06", "B07", "B08"]
    prog_out["mean_her2pos_pre_sens_4slides"] = prog_out[pre_s_cols].mean(axis=1).round(4)
    prog_out["mean_her2pos_post_res_5slides"] = prog_out[post_r_cols].mean(axis=1).round(4)
    prog_out["delta_post_minus_pre_slides"] = (prog_out["mean_her2pos_post_res_5slides"] - prog_out["mean_her2pos_pre_sens_4slides"]).round(4)
    p_mwu = []
    for _, r in prog_out.iterrows():
        _, pv = mannwhitneyu([0.5 * (r["B03"] + r["B04"]), 0.5 * (r["B06"] + r["B07"]), r["B08"]],
                             [r["B02"], r["B09"], r["B11"], r["B12"]], alternative="two-sided", method="exact")
        p_mwu.append(round(float(pv), 5))
    prog_out["patient_level_mwu_exact_p"] = p_mwu
    for s in ALL_11_SLIDES:
        prog_out[s] = prog_out[s].round(4)
    prog_out = prog_out.sort_values("delta_post_minus_pre_slides", ascending=False).reset_index(drop=True)
    prog_out.to_csv(args.out_dir / "ex2_cohort_progeny_14pathways.csv", index=False)

    # Patient 6 pairwise PROGENy contrasts (log2(CPM+1) difference, n=5,392 matched genes)
    p6_log2 = {s: pd.Series(np.log2(cpm_full_dict[s][uniq_mask] + 1.0), index=uniq_syms) for s in P6_SLIDES}
    p6_contr = pd.DataFrame({
        "log2fc_B03_vs_B02_tumour": p6_log2["B03"] - p6_log2["B02"],
        "log2fc_B04_vs_B02_tumour": p6_log2["B04"] - p6_log2["B02"],
        "log2fc_B04_vs_B03_tumour": p6_log2["B04"] - p6_log2["B03"],
    })
    p6_prog, n_shared_prog_p6 = run_progeny_mlm(p6_contr, progeny_df)
    p6_prog_out = p6_prog.round(4).copy()
    p6_prog_out.insert(0, "pathway", p6_prog_out.index)
    p6_prog_out["n_matched_progeny_genes"] = int(n_shared_prog_p6)
    p6_prog_out.to_csv(args.out_dir / "ex2_p6_progeny_pathway_scores.csv", index=False)
    if areg_pos_p6_rows:
        pd.DataFrame(areg_pos_p6_rows).to_csv(args.out_dir / "ex2_p6_areg_pos_celltypes.csv", index=False)

    # Patient 6 pseudobulk sensitivity table (for self-contained fig05)
    p6_pb_sub = df_pb[(df_pb["slide"].isin(P6_SLIDES)) & (df_pb["gene"].isin(["ERBB2", "AREG"])) & (df_pb["cutoff"] == "ge10") & (df_pb["image_mask"] == "all_retained")].copy()
    p6_pb_sub.to_csv(args.out_dir / "ex2_p6_pseudobulk_sensitivity_grid.csv", index=False)

    # 7. Diagnostic Controls
    # 7a. Control C1: Table S1 vs expression consistency (with BOTH n_slides AND n_patients)
    ens_to_idx = {e: i for i, e in enumerate(base_vec["ensembl_id"].to_numpy())}
    slide_gene_cpm = {
        s: {sym: round(float(cpm_full_dict[s][ens_to_idx[eid]]), 4) for sym, eid in {**ANCHOR_GENES, **HOST_MARKERS}.items()}
        for s in ALL_11_SLIDES
    }
    c1_rows = []
    for s in ALL_11_SLIDES:
        mr = meta11.loc[s]
        c1_rows.append({
            "slide": s, "Tissue_id": mr["Tissue_id"], "Patient_id": mr["Patient_id"],
            "Site": mr["Site"], "Biopsy_timing": mr["Biopsy_timing"],
            "Response_to_TDXd": mr["Response_to_TDXd"], "HER2_group": mr["HER2_group"],
            "ER_IHC_pct": mr["ER_IHC_pct"], "ESR1_tumour_cpm": slide_gene_cpm[s]["ESR1"],
            "PR_IHC_pct": mr["PR_IHC_pct"], "PGR_tumour_cpm": slide_gene_cpm[s]["PGR"],
            "HER2_IHC": mr["HER2_IHC"], "HER2_copy": mr["HER2_copy"],
            "HER2_CEP17_ratio": mr["HER2_CEP17_ratio"], "ERBB2_tumour_cpm": slide_gene_cpm[s]["ERBB2"],
        })
    df_c1 = pd.DataFrame(c1_rows)
    df_c1.to_csv(args.out_dir / "control_s1_vs_expression_consistency.csv", index=False)
    df_c1["HER2_IHC_ord"] = df_c1["HER2_IHC"].map({"0": 0, "1+": 1, "2+": 2, "3+": 3})

    def safe_spearman(col_a, col_b):
        sub = df_c1[["Patient_id", col_a, col_b]].dropna()
        if len(sub) < 3:
            return {"n_slides": int(len(sub)), "n_patients": int(sub["Patient_id"].nunique()), "rho": None, "p": None}
        rho, p = spearmanr(sub[col_a], sub[col_b])
        return {
            "n_slides": int(len(sub)),
            "n_patients": int(sub["Patient_id"].nunique()),
            "rho": round(float(rho), 4),
            "p": round(float(p), 5),
        }

    discordances = []
    for _, r in df_c1.iterrows():
        if pd.notna(r["HER2_copy"]) and r["HER2_copy"] >= 20 and r["ERBB2_tumour_cpm"] < 1500:
            discordances.append(f"{r['slide']} ({r['Tissue_id']}, {r['Site']}): HER2_copy={r['HER2_copy']} but ERBB2={r['ERBB2_tumour_cpm']:.1f} CPM")
        if pd.notna(r["ER_IHC_pct"]) and r["ER_IHC_pct"] >= 50 and r["ESR1_tumour_cpm"] < 20:
            discordances.append(f"{r['slide']} ({r['Tissue_id']}, {r['Site']}): ER_IHC={r['ER_IHC_pct']}% but ESR1={r['ESR1_tumour_cpm']:.1f} CPM")

    c1_json = {
        "n_slides_total": 11,
        "n_patients_total": int(df_c1["Patient_id"].nunique()),
        "correlations": {
            "ER_IHC_pct_vs_ESR1_cpm": safe_spearman("ER_IHC_pct", "ESR1_tumour_cpm"),
            "PR_IHC_pct_vs_PGR_cpm": safe_spearman("PR_IHC_pct", "PGR_tumour_cpm"),
            "HER2_IHC_ord_vs_ERBB2_cpm": safe_spearman("HER2_IHC_ord", "ERBB2_tumour_cpm"),
            "HER2_copy_vs_ERBB2_cpm": safe_spearman("HER2_copy", "ERBB2_tumour_cpm"),
            "HER2_CEP17_ratio_vs_ERBB2_cpm": safe_spearman("HER2_CEP17_ratio", "ERBB2_tumour_cpm"),
        },
        "flagged_discordances": discordances,
        "note": "Slide-level rank correlations include replicate slides from Patient 6 (n=3) and Patient 8 (n=2); both n_slides and n_patients are reported explicitly.",
    }
    (args.out_dir / "control_s1_vs_expression_consistency.json").write_text(json.dumps(c1_json, indent=2) + "\n", encoding="utf-8")

    # 7b. Control A2: Patient 6 AREG compartment baseline, 95% CIs, exact compartment CPM, fold_vs_B02, tumour/non-tumour ratio
    p6_areg = df_micro[df_micro["slide"].isin(P6_SLIDES)].copy()
    b02_comp_cpm = p6_areg[p6_areg["slide"] == "B02"].set_index("compartment")["compartment_areg_cpm"].to_dict()
    p6_areg["fold_vs_B02"] = [
        round(float(r["compartment_areg_cpm"]) / max(float(b02_comp_cpm[r["compartment"]]), 1e-9), 4)
        for _, r in p6_areg.iterrows()
    ]
    nt_fold = p6_areg[p6_areg["compartment"] == "non_tumour_lt050"].set_index("slide")["fold_vs_B02"].to_dict()
    p6_areg["tumour_to_nontumour_fold_ratio"] = [
        round(float(r["fold_vs_B02"]) / max(float(nt_fold[r["slide"]]), 1e-9), 4) if r["compartment"] == "tumour_rich_ge050" else None
        for _, r in p6_areg.iterrows()
    ]
    keep_areg_cols = [
        "slide", "compartment", "n_bins", "pct_bins", "total_library_umi", "pct_total_umi",
        "areg_umi", "slide_total_areg_umi", "compartment_areg_cpm", "fold_vs_B02",
        "tumour_to_nontumour_fold_ratio", "pct_areg_umi", "pct_areg_ci95_low", "pct_areg_ci95_high",
        "areg_enrichment_vs_total_umi", "areg_enrichment_ci95_low", "areg_enrichment_ci95_high",
    ]
    p6_areg[keep_areg_cols].to_csv(args.out_dir / "control_p6_areg_baseline_and_ci.csv", index=False)

    # 7c. Control 2.2: Patient 6 non-tumour all-gene log2FC distribution
    if all(s in nt_vecs for s in P6_SLIDES):
        nt_cpms = {}
        for s in P6_SLIDES:
            v = nt_vecs[s].set_index("ensembl_id").loc[base_vec["ensembl_id"], "nontumour_raw_umi"].to_numpy(dtype=np.float64)
            nt_cpms[s] = v * 1e6 / max(float(v.sum()), 1.0)
        nt_mat = np.column_stack([nt_cpms["B02"], nt_cpms["B03"], nt_cpms["B04"]])
        nt_med = np.median(nt_mat, axis=1)
        expr_m = nt_med >= 1.0
        lfc_b03 = np.log2((nt_cpms["B03"] + 1.0) / (nt_cpms["B02"] + 1.0))
        lfc_b04 = np.log2((nt_cpms["B04"] + 1.0) / (nt_cpms["B02"] + 1.0))
        pd.DataFrame({
            "ensembl_id": base_vec["ensembl_id"].to_numpy(),
            "symbol": base_vec["symbol"].to_numpy(),
            "B02_nontumour_cpm": np.round(nt_cpms["B02"], 4),
            "B03_nontumour_cpm": np.round(nt_cpms["B03"], 4),
            "B04_nontumour_cpm": np.round(nt_cpms["B04"], 4),
            "median_nontumour_cpm": np.round(nt_med, 4),
            "expressed_med_ge1": expr_m,
            "log2fc_B03_vs_B02": np.round(lfc_b03, 4),
            "log2fc_B04_vs_B02": np.round(lfc_b04, 4),
        }).to_csv(args.out_dir / "control_p6_nontumour_fc_dist.csv", index=False)

        def summarize_fc(arr_all, arr_expr):
            anchors = {}
            for sym in ("ERBB2", "GRB7", "AREG", "EGFR", "CTSB", "CTSL"):
                v = float(arr_all[ens_to_idx[ANCHOR_GENES[sym]]])
                anchors[sym] = {"log2fc": round(v, 4), "percentile_in_expressed": round(100.0 * float(np.mean(arr_expr <= v)), 2)}
            return {
                "n_expressed_genes_med_ge1": int(len(arr_expr)),
                "median": round(float(np.median(arr_expr)), 4),
                "mean": round(float(np.mean(arr_expr)), 4),
                "q25": round(float(np.percentile(arr_expr, 25)), 4),
                "q75": round(float(np.percentile(arr_expr, 75)), 4),
                "iqr": round(float(np.percentile(arr_expr, 75) - np.percentile(arr_expr, 25)), 4),
                "p10": round(float(np.percentile(arr_expr, 10)), 4),
                "p90": round(float(np.percentile(arr_expr, 90)), 4),
                "frac_gt_pos05": round(float(np.mean(arr_expr > 0.5)), 4),
                "frac_lt_neg05": round(float(np.mean(arr_expr < -0.5)), 4),
                "anchors": anchors,
            }

        nt_json = {
            "definition": "Non-tumour bins (Cancer_Epithelial < 0.50, raw TACCO, 8 um >=10 UMI); expressed genes have median non-tumour CPM >= 1 across B02, B03, B04",
            "B03_vs_B02": summarize_fc(lfc_b03, lfc_b03[expr_m]),
            "B04_vs_B02": summarize_fc(lfc_b04, lfc_b04[expr_m]),
        }
        (args.out_dir / "control_p6_nontumour_fc_dist.json").write_text(json.dumps(nt_json, indent=2) + "\n", encoding="utf-8")

    # 7d. Control 2.9: Host-organ + hormone-receptor markers across all 11 slides
    host_rows = []
    for s in ALL_11_SLIDES:
        mr = meta11.loc[s]
        row_h = {
            "slide": s, "Tissue_id": mr["Tissue_id"], "Patient_id": mr["Patient_id"],
            "Site": mr["Site"], "HER2_group": mr["HER2_group"],
            "Biopsy_timing": mr["Biopsy_timing"], "Response_to_TDXd": mr["Response_to_TDXd"],
            "ER_IHC_pct": mr["ER_IHC_pct"], "PR_IHC_pct": mr["PR_IHC_pct"],
        }
        for sym in ("ALB", "APOC3", "SFTPC", "SFTPB", "KRT5", "KRT1", "GFAP", "ESR1", "PGR"):
            row_h[f"tumour_cpm_{sym}"] = slide_gene_cpm[s][sym]
        host_rows.append(row_h)
    pd.DataFrame(host_rows).to_csv(args.out_dir / "control_11slides_host_organ_markers.csv", index=False)

    # 7e. Control 2.6: Exact 10 relabellings of the 5 independent patients (P7, P9, P10, P8, P11)
    lfc3_p6 = np.log2((cpm_full_dict["B03"] + 1.0) / (cpm_full_dict["B02"] + 1.0))
    lfc4_p6 = np.log2((cpm_full_dict["B04"] + 1.0) / (cpm_full_dict["B02"] + 1.0))
    min_abs = np.where(np.sign(lfc3_p6) == np.sign(lfc4_p6), np.minimum(np.abs(lfc3_p6), np.abs(lfc4_p6)), 0.0)
    up_mask = (lfc3_p6 > 0) & (lfc4_p6 > 0)
    dn_mask = (lfc3_p6 < 0) & (lfc4_p6 < 0)
    top_up_idx = np.flatnonzero(up_mask)[np.argsort(-min_abs[up_mask])[:15]]
    top_dn_idx = np.flatnonzero(dn_mask)[np.argsort(-min_abs[dn_mask])[:15]]
    top30_idx = np.concatenate([top_up_idx, top_dn_idx])
    top30_dir = np.array([1] * 15 + [-1] * 15, dtype=int)
    anchor_ids = set(ANCHOR_GENES.values())
    ens_arr = base_vec["ensembl_id"].to_numpy()
    non_anchor_mask = np.array([ens_arr[i] not in anchor_ids for i in top30_idx], dtype=bool)

    indep_patients = ["Patient_7", "Patient_9", "Patient_10", "Patient_8", "Patient_11"]
    pat_to_slides = {"Patient_7": ["B09"], "Patient_9": ["B12"], "Patient_10": ["B11"], "Patient_8": ["B06", "B07"], "Patient_11": ["B08"]}
    M_ind = np.column_stack([np.mean([cpm_full_dict[s] for s in pat_to_slides[p]], axis=0) for p in indep_patients])
    expr_ind_mask = np.median(M_ind, axis=1) >= 1.0

    splits_out = []
    obs_post_set = frozenset(["Patient_8", "Patient_11"])
    for post_pair in itertools.combinations(range(5), 2):
        pre_triple = tuple(i for i in range(5) if i not in post_pair)
        lfc_s = np.log2((np.median(M_ind[:, list(post_pair)], axis=1) + 1.0) / (np.median(M_ind[:, list(pre_triple)], axis=1) + 1.0))
        post_names = [indep_patients[i] for i in post_pair]
        pre_names = [indep_patients[i] for i in pre_triple]
        splits_out.append({
            "post_2": post_names, "pre_3": pre_names,
            "is_observed_clinical_split": (frozenset(post_names) == obs_post_set),
            "p6_top30_directional_hits_gt05": int(np.sum((lfc_s[top30_idx] * top30_dir) > 0.5)),
            "p6_top28_non_anchor_directional_hits_gt05": int(np.sum((lfc_s[top30_idx[non_anchor_mask]] * top30_dir[non_anchor_mask]) > 0.5)),
            "genomewide_expr_frac_abs_gt05": round(float(np.mean(np.abs(lfc_s[expr_ind_mask]) > 0.5)), 4),
        })
    obs_rec = [x for x in splits_out if x["is_observed_clinical_split"]][0]
    c28 = [x["p6_top28_non_anchor_directional_hits_gt05"] for x in splits_out]
    c30 = [x["p6_top30_directional_hits_gt05"] for x in splits_out]
    relab_json = {
        "n_splits": 10,
        "independent_patients": indep_patients,
        "n_expressed_genes_med_ge1": int(expr_ind_mask.sum()),
        "observed_p6_top30_hits": obs_rec["p6_top30_directional_hits_gt05"],
        "observed_p6_top28_non_anchor_hits": obs_rec["p6_top28_non_anchor_directional_hits_gt05"],
        "range_10splits_top30": [int(min(c30)), int(max(c30))],
        "range_10splits_top28_non_anchor": [int(min(c28)), int(max(c28))],
        "median_10splits_top28_non_anchor": float(np.median(c28)),
        "mean_genomewide_expr_frac_abs_gt05": round(float(np.mean([x["genomewide_expr_frac_abs_gt05"] for x in splits_out])), 4),
        "splits": splits_out,
    }
    (args.out_dir / "control_indep_10split_relabelling.json").write_text(json.dumps(relab_json, indent=2) + "\n", encoding="utf-8")

    # 7f. Enrich control_paper_s2_s3_comparison.csv with our breast-only & cohort columns
    s3_csv = args.tables_dir / "control_paper_s2_s3_comparison.csv"
    if s3_csv.is_file():
        df_s3 = pd.read_csv(s3_csv)
        comp_idx = df_comp.set_index("gene")
        for idx, r in df_s3.iterrows():
            g = r["gene"]
            b_pre = slide_gene_cpm["B02"][g]
            b_post = round(0.5 * (slide_gene_cpm["B03"][g] + slide_gene_cpm["B04"][g]), 4)
            b_res = slide_gene_cpm["B10"][g]
            df_s3.at[idx, "ours_breast_B02_pre_sens_cpm"] = b_pre
            df_s3.at[idx, "ours_breast_P6_post_res_mean_cpm"] = b_post
            df_s3.at[idx, "ours_breast_B10_pre_res_cpm"] = b_res
            df_s3.at[idx, "ours_breast_P6_log2fc_post_vs_pre"] = round(float(np.log2((b_post + 1.0) / (b_pre + 1.0))), 4)
            df_s3.at[idx, "ours_all_her2pos_log2fc_post_vs_pre_n4v3"] = float(comp_idx.loc[g, "log2fc_median_post_vs_pre"])
            df_s3.at[idx, "ours_indep_her2pos_log2fc_post_vs_pre_n3v2"] = float(comp_idx.loc[g, "indep_log2fc_median_post_vs_pre"])
        df_s3.to_csv(args.out_dir / "control_paper_s2_s3_comparison.csv", index=False)
    for aux in ("control_paper_s2_s3_comparison.json", "authors_workflow_coverage.csv", "input_difference_ledger.csv"):
        src_p = args.tables_dir / aux
        dst_p = args.out_dir / aux
        if src_p.is_file() and src_p.resolve() != dst_p.resolve():
            dst_p.write_text(src_p.read_text(encoding="utf-8"), encoding="utf-8")

    print(
        f"Level 3 complete in {time.time() - t0:.1f}s: 11 slides / 8 patients; "
        f"PROGENy genes: cohort={n_shared_prog_11}, P6={n_shared_prog_p6}; "
        f"relabelling obs={relab_json['observed_p6_top28_non_anchor_hits']}/28 (range {relab_json['range_10splits_top28_non_anchor']})",
        flush=True,
    )
    print("PASS 03_cohort_summary_and_controls", flush=True)


if __name__ == "__main__":
    main()
