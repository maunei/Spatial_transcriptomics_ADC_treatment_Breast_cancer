#!/usr/bin/env python3
"""Regenerate all 7 clean analytical figures from spatial_extension/tables/ (zero deposited images).

Generates:
  - fig05_pseudobulk_sensitivity_p6.png (candidate piece terminology; coordinate-only note)
  - fig06_areg_egfr_and_progeny_p6.png (explicit Patient 6 n=5,392 matched PROGENy genes)
  - fig08_p6_triplet_spaceranger_verification.png (Panel A broken y-axis 0-15% // 95-102.5%, legend clear of bars)
  - fig09_cohort_tumour_rich_markers.png (clean footer without internal terminology)
  - fig10_cohort_progeny_and_spatial.png (largest piece / candidate piece terminology; explicit n=5,383 PROGENy label)
  - fig11_breast_only_and_controls.png (clean suptitle; Panel D biopsy-organ colour legend)
  - fig12_host_organ_and_piece_heterogeneity.png (clean organ legend, candidate-piece terminology)
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
import numpy as np
import pandas as pd

ALL_11_SLIDES = ["B02", "B09", "B11", "B12", "B10", "B03", "B04", "B06", "B07", "B08", "B01"]
P6_SLIDES = ["B02", "B03", "B04"]
GROUP_ORDER = [
    "HER2+ Pre-Sensitive",
    "HER2+ Pre-Resistant",
    "HER2+ Post-Resistant",
    "HER2-low Pre-Sensitive",
]
GROUP_COLORS = {
    "HER2+ Pre-Sensitive":    "#0072B2",
    "HER2+ Pre-Resistant":    "#E69F00",
    "HER2+ Post-Resistant":   "#D55E00",
    "HER2-low Pre-Sensitive": "#009E73",
}
SITE_COLORS = {
    "Breast":   "#0072B2",
    "AxillaLN": "#56B4E9",
    "Lung":     "#009E73",
    "Brain":    "#D55E00",
    "Liver":    "#E69F00",
    "Skin":     "#CC79A7",
}


def plot_fig05(tables_dir: Path, out_png: Path):
    df_pb = pd.read_csv(tables_dir / "ex2_p6_pseudobulk_sensitivity_grid.csv")
    df_scale = pd.read_csv(tables_dir / "ex2_cohort_scale_8um_vs_16um.csv").set_index("slide")
    df_pieces = pd.read_csv(tables_dir / "reconstructed_candidate_piece_table.csv")

    fig, axes = plt.subplots(2, 2, figsize=(15.5, 10.5), dpi=200)
    colors = {"B02": "#0072B2", "B03": "#E69F00", "B04": "#CC79A7"}
    labels = ["Whole slide\n(8 µm)", "Whole slide\n(16 µm)", "Tumour\n≥0.30", "Tumour\n≥0.50", "Tumour\n≥0.70", "Tumour\nOtsu", "Non-tumour\n(<0.50)"]
    x_pos = np.arange(len(labels))
    width = 0.25

    for row_i, gene in enumerate(["ERBB2", "AREG"]):
        ax = axes[row_i, 0]
        ymax = 0.0
        for si, sid in enumerate(P6_SLIDES):
            sub_s = df_pb[(df_pb["slide"] == sid) & (df_pb["gene"] == gene)]
            vals = [
                float(sub_s[(sub_s["region"] == "whole_slide")]["cpm"].iloc[0]),
                float(df_scale.loc[sid, f"cpm_16um_ge10_{gene}"]),
                float(sub_s[(sub_s["smoothing"] == "raw") & (sub_s["region"] == "tumour_rich") & (sub_s["tumour_rule"] == "0.30")]["cpm"].iloc[0]),
                float(sub_s[(sub_s["smoothing"] == "raw") & (sub_s["region"] == "tumour_rich") & (sub_s["tumour_rule"] == "0.50")]["cpm"].iloc[0]),
                float(sub_s[(sub_s["smoothing"] == "raw") & (sub_s["region"] == "tumour_rich") & (sub_s["tumour_rule"] == "0.70")]["cpm"].iloc[0]),
                float(sub_s[(sub_s["smoothing"] == "raw") & (sub_s["region"] == "tumour_rich") & (sub_s["tumour_rule"] == "otsu")]["cpm"].iloc[0]),
                float(sub_s[(sub_s["smoothing"] == "raw") & (sub_s["region"] == "non_tumour") & (sub_s["tumour_rule"] == "0.50")]["cpm"].iloc[0]),
            ]
            ymax = max(ymax, max(vals))
            ax.bar(x_pos + (si - 1) * width, vals, width=width, color=colors[sid], edgecolor="#222222", linewidth=0.5, label=f"{sid} ({'Pre' if sid == 'B02' else 'Post'})")
        ax.set_xticks(x_pos)
        ax.set_xticklabels(labels, fontsize=8.5)
        ax.set_ylim(0, ymax * 1.18)
        ax.set_ylabel(f"{gene} CPM (raw count sum)")
        ax.set_title(f"{gene}: Whole Slide vs. Tumour-Rich Sensitivity Grid", fontsize=11, fontweight="bold")
        ax.legend(loc="upper right", frameon=True, fontsize=8.5)
        ax.grid(axis="y", linestyle=":", alpha=0.45)

        ax2 = axes[row_i, 1]
        ymax2 = 0.0
        for si, sid in enumerate(P6_SLIDES):
            sub_p = df_pieces[(df_pieces["slide"] == sid) & (df_pieces["n_bins_tumour_ge050"] >= 100)]
            for bvar, marker, off in [("frag_conservative", "o", -0.12), ("frag_split", "s", 0.12)]:
                sf = sub_p[sub_p["boundary_variant"] == bvar]
                yv = sf[f"piece_tumour_cpm_{gene}"].to_numpy(dtype=float)
                if len(yv):
                    ymax2 = max(ymax2, float(yv.max()))
                    ax2.scatter(
                        np.full(len(yv), si + off), yv, color=colors[sid], marker=marker, s=70, alpha=0.88,
                        edgecolor="#111111", linewidth=0.7,
                        label=f"{sid} ({'conservative' if bvar == 'frag_conservative' else 'split'})" if row_i == 0 else None,
                    )
        ax2.set_xticks([0, 1, 2])
        ax2.set_xticklabels(["B02 (Pre)", "B03 (Post)", "B04 (Post)"], fontsize=9.5)
        ax2.set_xlim(-0.5, 2.5)
        ax2.set_ylim(0, ymax2 * 1.24)
        ax2.set_ylabel(f"{gene} Tumour-Rich CPM per Candidate Piece")
        ax2.set_title(f"{gene}: Candidate-Piece Spread (o = Conservative, s = Split)", fontsize=11, fontweight="bold")
        ax2.grid(axis="y", linestyle=":", alpha=0.45)
        if row_i == 0:
            ax2.legend(loc="upper right", fontsize=8.0, ncol=2, frameon=True)

    fig.suptitle("Patient 6 Pseudobulk Sensitivity: ERBB2 and AREG Across Tumour Masks, Scales, and Candidate Pieces", fontsize=13, fontweight="bold", y=0.98)
    fig.text(
        0.5, 0.012,
        "Candidate pieces are coordinate-only HDBSCAN and curvature-split proposals (authors' proprietary curvsplit boundaries are not distributed).",
        ha="center", fontsize=8.8, style="italic", color="#444444",
    )
    fig.tight_layout(rect=[0, 0.032, 1, 0.95])
    fig.savefig(out_png, dpi=200)
    plt.close(fig)


def plot_fig06(tables_dir: Path, out_png: Path):
    df_areg = pd.read_csv(tables_dir / "ex2_p6_areg_pos_celltypes.csv")
    df_prog = pd.read_csv(tables_dir / "ex2_p6_progeny_pathway_scores.csv").set_index("pathway")
    n_p6_prog = int(df_prog["n_matched_progeny_genes"].iloc[0])

    fig, axes = plt.subplots(1, 2, figsize=(15.5, 6.4), dpi=200)
    colors = {"B02": "#0072B2", "B03": "#E69F00", "B04": "#CC79A7"}
    cts = ["Cancer_Epithelial", "CAFs", "Myeloid", "T_cells", "Normal_Epithelial", "Endothelial"]
    x_ct = np.arange(len(cts))
    w = 0.25

    for si, sid in enumerate(P6_SLIDES):
        row_a = df_areg[df_areg["slide"] == sid].iloc[0]
        vals = [float(row_a[f"mean_{ct}_in_pos"]) for ct in cts]
        axes[0].bar(x_ct + (si - 1) * w, vals, width=w, color=colors[sid], edgecolor="#222222", linewidth=0.5,
                    label=f"{sid} AREG+ (n={int(row_a['n_pos_bins']):,})")
    axes[0].set_xticks(x_ct)
    axes[0].set_xticklabels([c.replace("_", "\n") for c in cts], fontsize=9)
    axes[0].set_ylim(0, 0.72)
    axes[0].set_ylabel("Mean Raw TACCO Cell-Type Fraction in AREG+ Bins")
    axes[0].set_title("A. Cellular Composition of AREG-Positive 8 µm Bins", fontsize=11, fontweight="bold")
    axes[0].legend(loc="upper right", frameon=True, fontsize=8.5)
    axes[0].grid(axis="y", linestyle=":", alpha=0.45)

    p_order = df_prog[["log2fc_B03_vs_B02_tumour", "log2fc_B04_vs_B02_tumour"]].mean(axis=1).sort_values().index
    y_p = np.arange(len(p_order))
    axes[1].barh(y_p - 0.18, df_prog.loc[p_order, "log2fc_B03_vs_B02_tumour"], height=0.35, color=colors["B03"], edgecolor="#222222", linewidth=0.5, label="B03 vs B02 (tumour-rich)")
    axes[1].barh(y_p + 0.18, df_prog.loc[p_order, "log2fc_B04_vs_B02_tumour"], height=0.35, color=colors["B04"], edgecolor="#222222", linewidth=0.5, label="B04 vs B02 (tumour-rich)")
    axes[1].axvline(0, color="#222222", lw=0.9)
    axes[1].set_yticks(y_p)
    axes[1].set_yticklabels(p_order, fontsize=9)
    axes[1].set_xlabel("PROGENy MLM Activity t-Statistic (Post vs. Pre log2FC)")
    axes[1].set_title(f"B. PROGENy Pathway Shifts — Patient 6 (n={n_p6_prog:,} matched PROGENy genes)", fontsize=10.5, fontweight="bold")
    axes[1].legend(loc="lower right", frameon=True, fontsize=8.5)
    axes[1].grid(axis="x", linestyle=":", alpha=0.45)

    fig.suptitle("Patient 6 Microenvironment & Pathway Exploration (Single-Patient Paired Comparison)", fontsize=13, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0, 0.01, 1, 0.94])
    fig.savefig(out_png, dpi=200)
    plt.close(fig)


def plot_fig08(tables_dir: Path, out_png: Path):
    df_trip = pd.read_csv(tables_dir / "ex1_triplet_verification.csv").set_index("slide")
    df_fc = pd.read_csv(tables_dir / "ex1_p6_triplet_fold_changes.csv")
    df_g = pd.read_csv(tables_dir / "ex1_b03_b04_raw_gene_sums.csv.gz")

    slides_order = ["B02", "B03", "B04"]
    x_s = np.arange(3)

    fig = plt.figure(figsize=(16.5, 11.8), dpi=200)
    outer = GridSpec(2, 2, figure=fig, wspace=0.25, hspace=0.30, left=0.07, right=0.97, top=0.90, bottom=0.07)

    # Panel A: Broken y-axis (95-102.6% top, 0-15% bottom) with diagonal break marks & legend clear of all bars
    gs_a = GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[0, 0], height_ratios=[3.3, 1.0], hspace=0.08)
    ax_top = fig.add_subplot(gs_a[0])
    ax_bot = fig.add_subplot(gs_a[1], sharex=ax_top)

    raw_pcts = [float(df_trip.loc[s, "raw_exact_match_nonzero_pct"]) for s in slides_order]
    flt_pcts = [float(df_trip.loc[s, "filt_exact_match_nonzero_pct"]) for s in slides_order]

    for ax_p in (ax_top, ax_bot):
        b1 = ax_p.bar(x_s - 0.18, raw_pcts, width=0.34, color="#0072B2", edgecolor="#222222", linewidth=0.6, label="Unfiltered raw (37,082 genes)")
        b2 = ax_p.bar(x_s + 0.18, flt_pcts, width=0.34, color="#009E73", edgecolor="#222222", linewidth=0.6, label="Filtered shared bins (18,085 genes)")
        ax_p.grid(axis="y", linestyle=":", alpha=0.45)

    for xi, (rv, fv) in enumerate(zip(raw_pcts, flt_pcts)):
        ax_top.text(xi - 0.18, rv + 0.12, f"{rv:.2f}%", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
        ax_top.text(xi + 0.18, fv + 0.12, f"{fv:.2f}%", ha="center", va="bottom", fontsize=8.5, fontweight="bold")

    ax_top.set_ylim(95.0, 102.6)
    ax_bot.set_ylim(0.0, 15.0)
    ax_bot.set_yticks([0, 10])
    ax_top.spines["bottom"].set_visible(False)
    ax_bot.spines["top"].set_visible(False)
    ax_top.tick_params(labelbottom=False, bottom=False)
    ax_bot.set_xticks(x_s)
    ax_bot.set_xticklabels(slides_order, fontsize=10, fontweight="bold")

    # Diagonal break marks
    d = 0.015
    kw = dict(transform=ax_top.transAxes, color="#222222", clip_on=False, lw=1.2)
    ax_top.plot((-d, +d), (-d, +d), **kw)
    ax_top.plot((1 - d, 1 + d), (-d, +d), **kw)
    kw_b = dict(transform=ax_bot.transAxes, color="#222222", clip_on=False, lw=1.2)
    ax_bot.plot((-d, +d), (1 - 3.3 * d, 1 + 3.3 * d), **kw_b)
    ax_bot.plot((1 - d, 1 + d), (1 - 3.3 * d, 1 + 3.3 * d), **kw_b)

    ax_top.set_ylabel("Exact nonzero entry match (%)", fontsize=9.5)
    ax_top.set_title("A. Entrywise Sparse Matrix Recovery (Broken Y-Axis: 0–15% // 95–102.6%)", fontsize=10.5, fontweight="bold")
    ax_top.legend(loc="upper center", ncol=2, fontsize=8.3, framealpha=0.95, bbox_to_anchor=(0.5, 0.99))

    # Panel B: B03 & B04 unfiltered per-gene log10 UMI scatter
    ax_b = fig.add_subplot(outer[0, 1])
    r3 = float(df_trip.loc["B03", "raw_per_gene_r"])
    r4 = float(df_trip.loc["B04", "raw_per_gene_r"])
    ax_b.scatter(np.log10(df_g["B03_authors_umi"] + 1), np.log10(df_g["B03_ours_umi"] + 1), s=4, alpha=0.42, color="#E69F00",
                 label=f"B03 (r = {r3:.8f})", rasterized=True)
    ax_b.scatter(np.log10(df_g["B04_authors_umi"] + 1), np.log10(df_g["B04_ours_umi"] + 1), s=4, alpha=0.42, color="#CC79A7",
                 label=f"B04 (r = {r4:.8f})", rasterized=True)
    lim = max(float(np.log10(df_g["B03_authors_umi"].max() + 1)), float(np.log10(df_g["B04_authors_umi"].max() + 1))) + 0.25
    ax_b.plot([0, lim], [0, lim], color="#222222", ls="--", lw=1.1, label="y = x")
    ax_b.set_xlabel("Authors Space Ranger 3.0.1 log10(Gene UMI + 1)")
    ax_b.set_ylabel("Ours Space Ranger 4.1.0 log10(Gene UMI + 1)")
    ax_b.set_title("B. Unfiltered 8 µm Per-Gene UMIs (B03 & B04, n=37,082)", fontsize=10.5, fontweight="bold")
    ax_b.legend(loc="lower right", fontsize=8.5, framealpha=0.95)
    ax_b.grid(True, linestyle=":", alpha=0.45)

    # Panel C: Automatic CytAssist mask retention vs Authors' 100%-grid manual selection
    ax_c = fig.add_subplot(outer[1, 0])
    jacc = [100.0 * float(df_trip.loc[s, "in_tissue_jaccard"]) for s in slides_order]
    ge10_ret = [float(df_trip.loc[s, "ge10_bins_pct_inside_cyta"]) for s in slides_order]
    umi_ret = [float(df_trip.loc[s, "raw_umi_pct_inside_cyta"]) for s in slides_order]
    w = 0.25
    ax_c.bar(x_s - w, jacc, width=w, color="#56B4E9", edgecolor="#222222", linewidth=0.5, label="Grid Jaccard (% of 702K bins)")
    ax_c.bar(x_s, ge10_ret, width=w, color="#E69F00", edgecolor="#222222", linewidth=0.5, label="≥10 UMI bins retained (%)")
    ax_c.bar(x_s + w, umi_ret, width=w, color="#0072B2", edgecolor="#222222", linewidth=0.5, label="Raw UMI mass retained (%)")
    for xi, (j, g, u) in enumerate(zip(jacc, ge10_ret, umi_ret)):
        ax_c.text(xi - w, j + 1.2, f"{j:.1f}%", ha="center", va="bottom", fontsize=7.8)
        ax_c.text(xi, g + 1.2, f"{g:.1f}%", ha="center", va="bottom", fontsize=7.8)
        ax_c.text(xi + w, u + 1.2, f"{u:.1f}%", ha="center", va="bottom", fontsize=7.8)
    ax_c.set_xticks(x_s); ax_c.set_xticklabels(slides_order, fontsize=10, fontweight="bold")
    ax_c.set_ylim(0, 122)
    ax_c.set_ylabel("Percentage (%)")
    ax_c.set_title("C. Automatic CytAssist Mask Retention vs. Manual 100% Grid", fontsize=10.5, fontweight="bold")
    ax_c.legend(loc="upper center", ncol=2, fontsize=8.0, framealpha=0.95)
    ax_c.grid(axis="y", linestyle=":", alpha=0.45)

    # Panel D: End-to-end Patient 6 fold-change recovery (log2FC B03/B02 and B04/B02) on raw>=10
    ax_d = fig.add_subplot(outer[1, 1])
    genes_p = ["ERBB2", "AREG", "CTSB", "CTSL"]
    xg = np.arange(len(genes_p))
    sub_fc = df_fc[df_fc["mask"] == "raw_ge10_all_bins"]
    w = 0.2
    specs = [
        ("authors_sr301", "log2fc_B03_vs_B02", "B03/B02 Authors 3.0.1", "#0072B2"),
        ("ours_sr410", "log2fc_B03_vs_B02", "B03/B02 Ours 4.1.0", "#56B4E9"),
        ("authors_sr301", "log2fc_B04_vs_B02", "B04/B02 Authors 3.0.1", "#D55E00"),
        ("ours_sr410", "log2fc_B04_vs_B02", "B04/B02 Ours 4.1.0", "#E69F00"),
    ]
    for oi, (src, col, lbl, color) in enumerate(specs):
        s_src = sub_fc[sub_fc["source"] == src].set_index("gene")
        vals = [float(s_src.loc[g, col]) for g in genes_p]
        ax_d.bar(xg + (oi - 1.5) * w, vals, width=w, color=color, edgecolor="#222222", linewidth=0.5, label=lbl)
    ax_d.axhline(0, color="#222222", lw=0.8)
    ax_d.set_xticks(xg); ax_d.set_xticklabels(genes_p, fontsize=10, fontweight="bold")
    ax_d.set_ylim(-3.5, 6.2)
    ax_d.set_ylabel("log2 Fold-Change (Post vs. Pre B02, raw ≥10)")
    ax_d.set_title("D. End-to-End Patient 6 Fold-Change Recovery (3.0.1 vs. 4.1.0)", fontsize=10.5, fontweight="bold")
    ax_d.legend(loc="upper right", fontsize=8.0, framealpha=0.95, ncol=2)
    ax_d.grid(axis="y", linestyle=":", alpha=0.45)

    fig.suptitle("Read-Level Patient 6 Triplet Verification: Reconstructed FASTQs + Space Ranger 4.1.0 vs. Deposited 3.0.1", fontsize=13.5, fontweight="bold", y=0.965)
    fig.savefig(out_png, dpi=200)
    plt.close(fig)


def plot_fig09(tables_dir: Path, out_png: Path):
    df_sum = pd.read_csv(tables_dir / "ex2_cohort_11slides_summary.csv").set_index("slide").loc[ALL_11_SLIDES].reset_index()
    genes_plot = ["ERBB2", "GRB7", "AREG", "CTSL", "CTSB", "TACSTD2"]
    x = np.arange(len(df_sum))
    labels = [f"{r['slide']}\n({r['Patient_id'].replace('Patient_', 'P')})" for _, r in df_sum.iterrows()]
    colors = [GROUP_COLORS[g] for g in df_sum["clinical_group"]]

    fig, axes = plt.subplots(2, 3, figsize=(18.5, 10.6), dpi=200)
    for ax, gene in zip(axes.ravel(), genes_plot):
        vals = df_sum[f"tumour_cpm_{gene}"].to_numpy(dtype=float)
        bars = ax.bar(x, vals, color=colors, edgecolor="#222222", linewidth=0.7, width=0.72)
        bars[-1].set_hatch("//")
        bars[-1].set_edgecolor("#111111")
        for sep in (3.5, 4.5, 9.5):
            ax.axvline(sep, color="#888888", linestyle="--", linewidth=0.8, alpha=0.65)
        ymax = float(np.nanmax(vals)) if len(vals) else 1.0
        ax.set_ylim(0.0, ymax * 1.24 if ymax > 0 else 1.0)
        for xi, v in zip(x, vals):
            fmt = f"{v:,.0f}" if v >= 100 else (f"{v:.1f}" if v >= 10 else f"{v:.2f}")
            ax.text(xi, v + ymax * 0.025, fmt, ha="center", va="bottom", fontsize=7.5)
        ax.set_title(f"{gene} (Tumour-Rich CPM, ≥0.50 Raw TACCO)", fontsize=11, fontweight="bold")
        ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8)
        ax.set_ylabel("Counts Per Million (CPM)", fontsize=9)
        ax.grid(axis="y", linestyle=":", alpha=0.45)

    handles = [
        plt.Rectangle((0, 0), 1, 1, facecolor=GROUP_COLORS[g], edgecolor="#222222", hatch=("//" if "HER2-low" in g else None), label=g)
        for g in GROUP_ORDER
    ]
    fig.legend(handles=handles, loc="upper center", ncol=4, frameon=True, fontsize=10,
               bbox_to_anchor=(0.5, 0.945), title="Clinical Stratum (All 11 Passing Single-Specimen Slides · 8 Patients)", title_fontsize=10.5)
    fig.suptitle("Single-Specimen Cohort: Tumour-Rich Raw-Count Expression of ADC Target, Amphiregulin, and Cathepsin Markers",
                 fontsize=13.5, fontweight="bold", y=0.985)
    fig.text(
        0.5, 0.012,
        "Every slide is shown separately (Patient 6 contributes Pre B02 and Post B03/B04; Patient 8 contributes Post B06/B07). "
        "B01 (hatched) is the only single-specimen HER2-low slide (Pre-Sensitive); all resistant HER2-low specimens sit on shared slides (B13–B15).",
        ha="center", fontsize=8.8, style="italic", color="#333333",
    )
    fig.tight_layout(rect=[0, 0.035, 1, 0.885])
    fig.savefig(out_png, dpi=200)
    plt.close(fig)


def plot_fig10(tables_dir: Path, out_png: Path):
    df_sum = pd.read_csv(tables_dir / "ex2_cohort_11slides_summary.csv").set_index("slide").loc[ALL_11_SLIDES].reset_index()
    df_prog = pd.read_csv(tables_dir / "ex2_cohort_progeny_14pathways.csv")
    n_coh_prog = int(df_prog["n_matched_progeny_genes"].iloc[0])

    slide_cols = [s for s in ALL_11_SLIDES if s in df_prog.columns]
    prog_mat = df_prog.set_index("pathway")[slide_cols]
    delta = prog_mat[["B03", "B04", "B06", "B07", "B08"]].mean(axis=1) - prog_mat[["B02", "B09", "B11", "B12"]].mean(axis=1)
    prog_mat = prog_mat.loc[delta.sort_values(ascending=False).index]

    fig = plt.figure(figsize=(18.5, 9.8), dpi=200)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.30, 1.0], wspace=0.28, hspace=0.40)

    ax_hm = fig.add_subplot(gs[:, 0])
    vals = prog_mat.to_numpy(dtype=float)
    vmax = max(2.5, float(np.nanpercentile(np.abs(vals), 98)))
    im = ax_hm.imshow(vals, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
    for i in range(vals.shape[0]):
        for j in range(vals.shape[1]):
            v = vals[i, j]
            ax_hm.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=7.8, color=("white" if abs(v) > 0.58 * vmax else "#111111"))
    for sep in (3.5, 4.5, 9.5):
        ax_hm.axvline(sep, color="#111111", linewidth=1.2, linestyle="--")

    s_to_p = df_sum.set_index("slide")["Patient_id"].to_dict()
    xlabels_hm = [f"{s}\n({s_to_p[s].replace('Patient_', 'P')})" for s in slide_cols]
    ax_hm.set_xticks(np.arange(len(slide_cols))); ax_hm.set_xticklabels(xlabels_hm, fontsize=8.5)
    ax_hm.set_yticks(np.arange(len(prog_mat.index))); ax_hm.set_yticklabels(prog_mat.index, fontsize=9.5, fontweight="bold")
    ax_hm.set_title(f"A. PROGENy 14-Pathway MLM t-Statistics (from gene-wise z-scored log1p(CPM), n={n_coh_prog:,} genes)", fontsize=10.2, fontweight="bold", pad=10)
    cbar = fig.colorbar(im, ax=ax_hm, fraction=0.035, pad=0.02)
    cbar.set_label(f"MLM t-statistic (gene-wise z-scored log1p(CPM), n={n_coh_prog:,})", fontsize=8.5)

    x = np.arange(len(df_sum))
    xlabels_r = [f"{r['slide']}\n({r['Patient_id'].replace('Patient_', 'P')})" for _, r in df_sum.iterrows()]
    colors = [GROUP_COLORS[g] for g in df_sum["clinical_group"]]

    ax_m = fig.add_subplot(gs[0, 1])
    m_all = df_sum["largest_piece_erbb2_moran_I_all_bins"].fillna(0.0).to_numpy(dtype=float)
    m_tum = df_sum["largest_piece_erbb2_moran_I_tumour_ge050"].fillna(0.0).to_numpy(dtype=float)
    w = 0.36
    ax_m.bar(x - w / 2, m_all, width=w, color=colors, edgecolor="#222222", linewidth=0.6, label="All largest-piece bins")
    ax_m.bar(x + w / 2, m_tum, width=w, color=colors, edgecolor="#222222", linewidth=0.6, alpha=0.45, hatch="..", label="Tumour-rich (≥0.50)")
    for sep in (3.5, 4.5, 9.5):
        ax_m.axvline(sep, color="#888888", linestyle="--", linewidth=0.8, alpha=0.65)
    ymax_m = max(float(np.nanmax(m_all)), float(np.nanmax(m_tum)), 0.1)
    ax_m.set_ylim(min(0.0, float(np.nanmin(m_tum)) - 0.03), ymax_m * 1.28)
    ax_m.set_xticks(x); ax_m.set_xticklabels(xlabels_r, fontsize=8)
    ax_m.set_ylabel("Moran's I (8-connected)", fontsize=9)
    ax_m.set_title("B. ERBB2 Spatial Autocorrelation (Largest Candidate Piece)", fontsize=11, fontweight="bold")
    ax_m.legend(loc="upper right", frameon=True, fontsize=8.3, ncol=2)
    ax_m.grid(axis="y", linestyle=":", alpha=0.45)

    ax_d = fig.add_subplot(gs[1, 1])
    d_med = df_sum["within_piece_vessel_median_um"].fillna(0.0).to_numpy(dtype=float)
    bars_d = ax_d.bar(x, d_med, color=colors, edgecolor="#222222", linewidth=0.7, width=0.68)
    bars_d[-1].set_hatch("//")
    for sep in (3.5, 4.5, 9.5):
        ax_d.axvline(sep, color="#888888", linestyle="--", linewidth=0.8, alpha=0.65)
    ymax_d = max(float(np.nanmax(d_med)), 10.0)
    ax_d.set_ylim(0.0, ymax_d * 1.25)
    for xi, v in zip(x, d_med):
        ax_d.text(xi, v + ymax_d * 0.025, f"{v:.1f}", ha="center", va="bottom", fontsize=8)
    ax_d.set_xticks(x); ax_d.set_xticklabels(xlabels_r, fontsize=8)
    ax_d.set_ylabel("Median Distance (µm)", fontsize=9)
    ax_d.set_title("C. Within-Candidate-Piece Tumour (≥0.50) to Vessel-Edge (≥0.10) Distance", fontsize=10.5, fontweight="bold")
    ax_d.grid(axis="y", linestyle=":", alpha=0.45)

    handles = [
        plt.Rectangle((0, 0), 1, 1, facecolor=GROUP_COLORS[g], edgecolor="#222222", hatch=("//" if "HER2-low" in g else None), label=g)
        for g in GROUP_ORDER
    ]
    fig.legend(handles=handles, loc="upper center", ncol=4, frameon=True, fontsize=9.5, bbox_to_anchor=(0.5, 0.945))
    fig.suptitle("Single-Specimen Cohort: PROGENy Pathway Activity and Spatial Architecture (11 Slides · 8 Patients)",
                 fontsize=13.5, fontweight="bold", y=0.985)
    fig.subplots_adjust(left=0.08, right=0.97, bottom=0.08, top=0.86)
    fig.savefig(out_png, dpi=200)
    plt.close(fig)


def plot_fig11(tables_dir: Path, out_png: Path):
    coh11 = pd.read_csv(tables_dir / "ex2_cohort_11slides_summary.csv").set_index("slide")
    nt_df = pd.read_csv(tables_dir / "control_p6_nontumour_fc_dist.csv")
    nt_js = json.loads((tables_dir / "control_p6_nontumour_fc_dist.json").read_text(encoding="utf-8"))
    areg_ci = pd.read_csv(tables_dir / "control_p6_areg_baseline_and_ci.csv")
    c1_df = pd.read_csv(tables_dir / "control_s1_vs_expression_consistency.csv")
    c1_js = json.loads((tables_dir / "control_s1_vs_expression_consistency.json").read_text(encoding="utf-8"))

    fig, axes = plt.subplots(2, 2, figsize=(16.5, 11.6), dpi=200)

    # Panel A: Breast-only slides
    ax = axes[0, 0]
    b_slides = ["B02", "B03", "B04", "B10"]
    b_labels = ["B02 (P6)\nPre-Sens", "B03 (P6)\nPost-Res", "B04 (P6)\nPost-Res", "B10 (P5)\nPre-Res"]
    x, w = np.arange(4), 0.36
    erbb2_v = [float(coh11.loc[s, "tumour_cpm_ERBB2"]) for s in b_slides]
    areg_v = [float(coh11.loc[s, "tumour_cpm_AREG"]) for s in b_slides]
    b1 = ax.bar(x - w / 2, erbb2_v, width=w, color="#0072B2", edgecolor="#222222", label="ERBB2 (tumour-rich CPM)")
    b2 = ax.bar(x + w / 2, areg_v, width=w, color="#D55E00", edgecolor="#222222", label="AREG (tumour-rich CPM)")
    ax.set_yscale("log"); ax.set_ylim(5, 28000)
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2, h * 1.18, f"{h:,.0f}" if h >= 100 else f"{h:.1f}", ha="center", va="bottom", fontsize=8.2, fontweight="bold")
    ax.set_xticks(x); ax.set_xticklabels(b_labels, fontsize=9)
    ax.set_ylabel("Tumour-Rich CPM (log scale)")
    ax.set_title("A. Breast-Only Organ-Matched Slides (B02, B03, B04, B10)", fontsize=11, fontweight="bold")
    ax.legend(loc="upper left", frameon=True, fontsize=8.8)
    ax.grid(axis="y", linestyle=":", alpha=0.45)

    # Panel B: Patient 6 non-tumour all-gene shift control
    ax = axes[0, 1]
    expr_m = nt_df["expressed_med_ge1"].to_numpy(dtype=bool)
    f3 = nt_df.loc[expr_m, "log2fc_B03_vs_B02"].to_numpy(dtype=float)
    f4 = nt_df.loc[expr_m, "log2fc_B04_vs_B02"].to_numpy(dtype=float)
    bins = np.linspace(-4.5, 4.5, 75)
    ax.hist(f3, bins=bins, density=True, alpha=0.48, color="#0072B2", label=f"B03 vs B02 (med={nt_js['B03_vs_B02']['median']:+.2f})")
    ax.hist(f4, bins=bins, density=True, alpha=0.42, color="#E69F00", label=f"B04 vs B02 (med={nt_js['B04_vs_B02']['median']:+.2f})")
    ax.axvline(0.0, color="#333333", linestyle="--", linewidth=0.9)
    a_b03 = nt_js["B03_vs_B02"]["anchors"]["AREG"]["log2fc"]
    e_b03 = nt_js["B03_vs_B02"]["anchors"]["ERBB2"]["log2fc"]
    ax.axvline(a_b03, color="#D55E00", linewidth=2.0, label=f"AREG ({a_b03:+.2f}, 99.98th pct)")
    ax.axvline(e_b03, color="#009E73", linewidth=2.0, label=f"ERBB2 ({e_b03:+.2f}, 3.4th pct)")
    ax.set_xlim(-4.5, 4.5)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.28)
    ax.set_xlabel("Non-Tumour log2((CPM_post + 1) / (CPM_pre + 1))")
    ax.set_ylabel("Density (16,422 Expressed Genes)")
    ax.set_title("B. Patient 6 Non-Tumour All-Gene Shift Control (<0.50 Cancer)", fontsize=11, fontweight="bold")
    ax.legend(loc="upper left", frameon=True, fontsize=8.0)
    ax.grid(axis="y", linestyle=":", alpha=0.45)

    # Panel C: AREG enrichment vs total-UMI baseline + Clopper-Pearson 95% CIs
    ax = axes[1, 0]
    tr = areg_ci[areg_ci["compartment"] == "tumour_rich_ge050"].set_index("slide").loc[P6_SLIDES]
    nt_c = areg_ci[areg_ci["compartment"] == "non_tumour_lt050"].set_index("slide").loc[P6_SLIDES]
    xs = np.arange(3)
    y_tr = tr["areg_enrichment_vs_total_umi"].to_numpy(dtype=float)
    err_tr = np.vstack([y_tr - tr["areg_enrichment_ci95_low"].to_numpy(), tr["areg_enrichment_ci95_high"].to_numpy() - y_tr])
    y_nt = nt_c["areg_enrichment_vs_total_umi"].to_numpy(dtype=float)
    err_nt = np.vstack([y_nt - nt_c["areg_enrichment_ci95_low"].to_numpy(), nt_c["areg_enrichment_ci95_high"].to_numpy() - y_nt])

    ax.bar(xs - 0.18, y_tr, width=0.34, color="#D55E00", edgecolor="#222222", yerr=err_tr, capsize=4, label="Tumour-rich (≥0.50)")
    ax.bar(xs + 0.18, y_nt, width=0.34, color="#56B4E9", edgecolor="#222222", yerr=err_nt, capsize=4, label="Non-tumour (<0.50)")
    ax.axhline(1.0, color="#222222", linestyle="--", linewidth=1.0, label="Total-UMI null (1.0×)")
    for xi, yt, yn, et_hi, en_hi, raw_a in zip(xs, y_tr, y_nt, err_tr[1], err_nt[1], tr["areg_umi"].to_numpy()):
        ax.text(xi - 0.18, yt + et_hi + 0.04, f"{yt:.2f}×\n({int(raw_a):,})", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
        ax.text(xi + 0.18, yn + en_hi + 0.04, f"{yn:.2f}×", ha="center", va="bottom", fontsize=8.0)
    ax.set_xticks(xs); ax.set_xticklabels(["B02 (Pre)\nn=525 AREG", "B03 (Post)\nn=14,419 AREG", "B04 (Post)\nn=15,240 AREG"], fontsize=9)
    ax.set_ylim(0.0, 1.96)
    ax.set_ylabel("AREG Enrichment vs. Total-UMI Baseline (95% CI)")
    ax.set_title("C. AREG Tumour Enrichment Relative to Total UMI Mass", fontsize=11, fontweight="bold")
    ax.legend(loc="upper left", frameon=True, fontsize=8.2, ncol=2)
    ax.grid(axis="y", linestyle=":", alpha=0.45)

    # Panel D: Table S1 HER2 copy vs ERBB2 CPM WITH explicit Biopsy Organ colour legend
    ax = axes[1, 1]
    sub_h = c1_df.dropna(subset=["HER2_copy", "ERBB2_tumour_cpm"])
    offsets_d = {"B01": (-1.2, 1.48), "B03": (1.6, 1.28), "B04": (1.6, 0.72), "B07": (1.2, 0.76), "B09": (-11.0, 1.02), "B10": (-11.0, 0.88)}
    for _, r in sub_h.iterrows():
        c_col = SITE_COLORS.get(str(r["Site"]), "#333333")
        ax.scatter(r["HER2_copy"], r["ERBB2_tumour_cpm"], s=90, color=c_col, edgecolor="#111111", linewidth=0.8, zorder=4)
        dx, fy = offsets_d.get(str(r["slide"]), (1.1, 1.06))
        ax.annotate(f"{r['slide']} ({r['Site']})", (r["HER2_copy"], r["ERBB2_tumour_cpm"]), xytext=(r["HER2_copy"] + dx, r["ERBB2_tumour_cpm"] * fy), fontsize=8.0)
    organ_handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=SITE_COLORS[org], markeredgecolor="#111111", markersize=7.5, label=org)
        for org in ("Breast", "AxillaLN", "Lung", "Brain", "Liver")
    ]
    ax.legend(handles=organ_handles, title="Biopsy Organ", title_fontsize=8.2, loc="lower right", ncol=2, frameon=True, fontsize=8.0)
    ax.set_yscale("log"); ax.set_xlim(-1, 52); ax.set_ylim(150, 30000)
    ax.set_xlabel("Table S1 HER2 Copy Number (ISH)")
    ax.set_ylabel("Tumour-Rich ERBB2 CPM (log scale)")
    hc = c1_js["correlations"]["HER2_copy_vs_ERBB2_cpm"]
    ec = c1_js["correlations"]["ER_IHC_pct_vs_ESR1_cpm"]
    ax.set_title(
        f"D. Table S1 vs. Expression\n"
        f"HER2 copy vs. ERBB2: ρ = {hc['rho']:.2f} ({hc['n_slides']} slides, {hc['n_patients']} patients); "
        f"ER % vs. ESR1: ρ = {ec['rho']:.2f} ({ec['n_slides']} slides, {ec['n_patients']} patients)",
        fontsize=8.6, fontweight="bold",
    )
    ax.grid(True, linestyle=":", alpha=0.45)

    fig.suptitle("Diagnostic Controls and Organ-Matched Breast-Only Synthesis", fontsize=13.5, fontweight="bold", y=0.985)
    fig.tight_layout(rect=[0, 0.01, 1, 0.955])
    fig.savefig(out_png, dpi=200)
    plt.close(fig)


def plot_fig12(tables_dir: Path, out_png: Path):
    host_df = pd.read_csv(tables_dir / "control_11slides_host_organ_markers.csv").set_index("slide").loc[ALL_11_SLIDES]
    df_pieces = pd.read_csv(tables_dir / "reconstructed_candidate_piece_table.csv")
    df_scale = pd.read_csv(tables_dir / "ex2_cohort_scale_8um_vs_16um.csv").set_index("slide").loc[ALL_11_SLIDES]

    markers = ["ALB", "APOC3", "SFTPC", "SFTPB", "KRT5", "KRT1", "GFAP", "ESR1", "PGR"]
    mat = np.log10(host_df[[f"tumour_cpm_{m}" for m in markers]].to_numpy(dtype=float) + 1.0)

    fig = plt.figure(figsize=(18, 9.4), dpi=200)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.12, 1.0], wspace=0.28, hspace=0.42)

    ax_h = fig.add_subplot(gs[:, 0])
    im = ax_h.imshow(mat, cmap="YlGnBu", aspect="auto", vmin=0.0, vmax=3.2)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            raw_v = float(host_df.iloc[i][f"tumour_cpm_{markers[j]}"])
            lbl = f"{raw_v:.0f}" if raw_v >= 10 else f"{raw_v:.1f}"
            ax_h.text(j, i, lbl, ha="center", va="center", fontsize=7.5, color=("white" if mat[i, j] > 1.85 else "#111111"))
    ylabels = [f"{s} ({host_df.loc[s, 'Site']}, {host_df.loc[s, 'Response_to_TDXd'][:4]})" for s in ALL_11_SLIDES]
    ax_h.set_xticks(np.arange(len(markers))); ax_h.set_xticklabels(markers, fontsize=9, fontweight="bold")
    ax_h.set_yticks(np.arange(len(ALL_11_SLIDES))); ax_h.set_yticklabels(ylabels, fontsize=8.5)
    ax_h.set_title("A. Host-Organ & Hormone-Receptor Markers in Tumour-Rich Bins (CPM)", fontsize=10.5, fontweight="bold", pad=10)
    cb = fig.colorbar(im, ax=ax_h, fraction=0.038, pad=0.02)
    cb.set_label("log10(CPM + 1)", fontsize=9)

    ax_p = fig.add_subplot(gs[0, 1])
    sub_p = df_pieces[(df_pieces["boundary_variant"] == "frag_conservative") & (df_pieces["n_bins_tumour_ge050"] >= 100)].copy()
    for site_name in ("Breast", "AxillaLN", "Lung", "Brain", "Liver", "Skin"):
        grp = sub_p[sub_p["Site"] == site_name]
        if len(grp):
            ax_p.scatter(grp["piece_tumour_cpm_ERBB2"] + 1.0, grp["piece_tumour_cpm_AREG"] + 1.0,
                         s=65, color=SITE_COLORS[site_name], edgecolor="#111111", linewidth=0.6, alpha=0.88, label=site_name)
    ax_p.set_xscale("log"); ax_p.set_yscale("log")
    ax_p.set_xlim(100, 22000); ax_p.set_ylim(0.7, 28000)
    ax_p.set_xlabel("Candidate Piece Tumour-Rich ERBB2 CPM + 1 (log)")
    ax_p.set_ylabel("Candidate Piece Tumour-Rich AREG CPM + 1 (log)")
    ax_p.set_title("B. Per-Candidate-Piece ERBB2 vs. AREG Spread Annotated by Biopsy Organ", fontsize=10.5, fontweight="bold")
    ax_p.legend(loc="upper center", ncol=6, fontsize=7.6, frameon=True)
    ax_p.grid(True, linestyle=":", alpha=0.45)

    ax_s = fig.add_subplot(gs[1, 1])
    ax_s.scatter(df_scale["cpm_8um_ge10_ERBB2"], df_scale["cpm_16um_ge10_ERBB2"], s=65, color="#0072B2", edgecolor="#111111", label="ERBB2 (11 slides)")
    ax_s.scatter(df_scale["cpm_8um_ge10_AREG"], df_scale["cpm_16um_ge10_AREG"], s=65, marker="s", color="#D55E00", edgecolor="#111111", label="AREG (11 slides)")
    ax_s.plot([1, 10000], [1, 10000], "--", color="#555555", linewidth=1.0, label="y = x (exact)")
    ax_s.set_xscale("log"); ax_s.set_yscale("log"); ax_s.set_xlim(1, 12000); ax_s.set_ylim(1, 12000)
    min_r, max_r = float(df_scale["umi_conservation_16_over_8"].min()), float(df_scale["umi_conservation_16_over_8"].max())
    ax_s.set_xlabel("8 µm Whole-Slide CPM (≥10 UMI)")
    ax_s.set_ylabel("16 µm Whole-Slide CPM (≥10 UMI)")
    ax_s.set_title(f"C. 8 µm vs. 16 µm Concordance (11-Slide UMI Conservation: {min_r:.6f}–{max_r:.6f})", fontsize=10.2, fontweight="bold")
    ax_s.legend(loc="upper left", fontsize=8.5, frameon=True)
    ax_s.grid(True, linestyle=":", alpha=0.45)

    fig.suptitle("Host-Organ Context, Candidate-Piece Heterogeneity, and Spatial-Scale Stability Across All 11 Passing Slides", fontsize=13, fontweight="bold", y=0.985)
    fig.subplots_adjust(left=0.14, right=0.97, top=0.89, bottom=0.09)
    fig.savefig(out_png, dpi=200)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tables-dir", required=True, type=Path, help="Directory with spatial_extension tables")
    ap.add_argument("--out-dir", required=True, type=Path, help="Output directory for PNG figures")
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    plot_fig05(args.tables_dir, args.out_dir / "fig05_pseudobulk_sensitivity_p6.png")
    plot_fig06(args.tables_dir, args.out_dir / "fig06_areg_egfr_and_progeny_p6.png")
    plot_fig08(args.tables_dir, args.out_dir / "fig08_p6_triplet_spaceranger_verification.png")
    plot_fig09(args.tables_dir, args.out_dir / "fig09_cohort_tumour_rich_markers.png")
    plot_fig10(args.tables_dir, args.out_dir / "fig10_cohort_progeny_and_spatial.png")
    plot_fig11(args.tables_dir, args.out_dir / "fig11_breast_only_and_controls.png")
    plot_fig12(args.tables_dir, args.out_dir / "fig12_host_organ_and_piece_heterogeneity.png")

    print(f"Generated all 7 analytical figures in {args.out_dir}", flush=True)
    print("PASS redraw_public_figures", flush=True)


if __name__ == "__main__":
    main()
