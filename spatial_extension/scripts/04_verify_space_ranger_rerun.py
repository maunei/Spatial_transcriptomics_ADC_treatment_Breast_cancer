#!/usr/bin/env python3
"""Optional Level 4: Verify Space Ranger 4.1.0 rerun against deposited Space Ranger 3.0.1 outputs.

Supports two modes:
  1. Single-slide mode (--slide, --authors-raw, --authors-filt, --authors-pos, --authors-metrics, --ours-outs, --out-dir):
     Computes exact sparse-matrix entrywise comparison (unfiltered raw & filtered), metrics deltas,
     CytAssist tissue-mask retention, and matched-denominator anchor CPMs.
  2. Triplet aggregation mode (--multi-manifest <JSON>, --out-dir <DIR>):
     Runs single-slide verification for each slide listed in the manifest (or aggregates precomputed
     per-slide JSON/CSV outputs when --triplet-dir is provided) to write:
       - ex1_triplet_verification.csv
       - ex1_p6_triplet_fold_changes.csv
       - ex1_b03_b04_raw_gene_sums.csv.gz
"""
import argparse
import gc
import json
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import pearsonr, spearmanr

ANCHOR_GENES = {
    "ERBB2": "ENSG00000141736",
    "AREG":  "ENSG00000109321",
    "EGFR":  "ENSG00000146648",
    "CTSB":  "ENSG00000164733",
    "CTSL":  "ENSG00000135047",
}


def read_10x_h5(path: Path):
    with h5py.File(path, "r") as f:
        g = f["matrix"]
        data = g["data"][:].astype(np.int64)
        indices = g["indices"][:]
        indptr = g["indptr"][:]
        shape = tuple(g["shape"][:])
        barcodes = np.array([b.decode("utf-8") for b in g["barcodes"][:]])
        gene_ids = np.array([b.decode("utf-8") for b in g["features/id"][:]])
        gene_names = np.array([b.decode("utf-8") for b in g["features/name"][:]])
    mat = sp.csc_matrix((data, indices, indptr), shape=shape).T.tocsr()
    assert len(gene_ids) == len(set(gene_ids)) and len(barcodes) == len(set(barcodes))
    return mat, barcodes, gene_ids, gene_names


def align_and_compare_matrices(label: str, path_a: Path, path_o: Path):
    Xa, bca, gida, gna = read_10x_h5(path_a)
    Xo, bco, gido, _ = read_10x_h5(path_o)

    map_ga = {g: i for i, g in enumerate(gida)}
    map_go = {g: i for i, g in enumerate(gido)}
    shared_genes = [g for g in gida if g in map_go]

    map_ba = {b: i for i, b in enumerate(bca)}
    map_bo = {b: i for i, b in enumerate(bco)}
    shared_bcs = [b for b in bca if b in map_bo]

    idx_ba = np.array([map_ba[b] for b in shared_bcs], dtype=np.int64)
    idx_bo = np.array([map_bo[b] for b in shared_bcs], dtype=np.int64)
    idx_ga = np.array([map_ga[g] for g in shared_genes], dtype=np.int64)
    idx_go = np.array([map_go[g] for g in shared_genes], dtype=np.int64)

    Sa = Xa[idx_ba, :][:, idx_ga].tocsr()
    So = Xo[idx_bo, :][:, idx_go].tocsr()
    Sa.eliminate_zeros()
    So.eliminate_zeros()

    diff = (So - Sa).tocsr()
    diff.eliminate_zeros()
    abs_diff = np.abs(diff.data) if diff.nnz > 0 else np.array([0], dtype=np.int64)

    nz_union = ((Sa != 0) + (So != 0)).tocoo()
    va = np.asarray(Sa[nz_union.row, nz_union.col]).ravel().astype(np.float64)
    vo = np.asarray(So[nz_union.row, nz_union.col]).ravel().astype(np.float64)
    n_union_nz = int(len(va))
    n_exact_nz = int(np.sum(va == vo))
    both_nz = (va > 0) & (vo > 0)
    n_both_nz = int(np.sum(both_nz))

    ga_tot = np.asarray(Sa.sum(axis=0)).ravel().astype(np.int64)
    go_tot = np.asarray(So.sum(axis=0)).ravel().astype(np.int64)
    g_abs = np.abs(go_tot - ga_tot)
    g_nz = (ga_tot > 0) | (go_tot > 0)
    gene_r = float(pearsonr(ga_tot[g_nz], go_tot[g_nz])[0]) if g_nz.sum() > 2 else float("nan")
    gene_rho = float(spearmanr(ga_tot[g_nz], go_tot[g_nz])[0]) if g_nz.sum() > 2 else float("nan")

    ba_tot = np.asarray(Sa.sum(axis=1)).ravel().astype(np.int64)
    bo_tot = np.asarray(So.sum(axis=1)).ravel().astype(np.int64)
    b_nz = (ba_tot > 0) | (bo_tot > 0)
    bin_r = float(pearsonr(ba_tot[b_nz], bo_tot[b_nz])[0]) if b_nz.sum() > 2 else float("nan")

    top50_a, top50_o = set(np.argsort(-ga_tot)[:50]), set(np.argsort(-go_tot)[:50])
    top500_a, top500_o = set(np.argsort(-ga_tot)[:500]), set(np.argsort(-go_tot)[:500])

    summary = {
        "matrix_type": label,
        "authors_shape": [int(Xa.shape[0]), int(Xa.shape[1])],
        "ours_shape": [int(Xo.shape[0]), int(Xo.shape[1])],
        "shared_genes": len(shared_genes),
        "shared_barcodes": len(shared_bcs),
        "shared_authors_total_umi": int(Sa.sum()),
        "shared_ours_total_umi": int(So.sum()),
        "shared_delta_umi": int(So.sum() - Sa.sum()),
        "shared_rel_diff_pct": round(100.0 * (So.sum() - Sa.sum()) / max(1, Sa.sum()), 6),
        "union_nonzero_entries": n_union_nz,
        "both_nonzero_entries": n_both_nz,
        "exact_match_nonzero_entries": n_exact_nz,
        "exact_match_nonzero_pct": round(100.0 * n_exact_nz / max(1, n_union_nz), 6),
        "max_single_entry_abs_diff": int(abs_diff.max()),
        "per_gene_nonzero_pearson_r": round(gene_r, 8),
        "per_gene_nonzero_spearman_rho": round(gene_rho, 8),
        "top50_gene_overlap": len(top50_a & top50_o),
        "top500_gene_overlap": len(top500_a & top500_o),
        "per_bin_nonzero_pearson_r": round(bin_r, 8),
    }
    gene_df = pd.DataFrame({
        "ensembl_id": shared_genes,
        "symbol": [str(gna[map_ga[g]]) for g in shared_genes],
        "authors_umi": ga_tot,
        "ours_umi": go_tot,
    })
    return summary, gene_df, (Xa, bca, gida), (Xo, bco, gido)


def biological_summaries(X, gene_ids, label: str, mask_name: str, mask: np.ndarray):
    tot = np.asarray(X.sum(axis=1)).ravel().astype(np.int64)
    lib = int(tot[mask].sum())
    n_bins = int(mask.sum())
    gmap = {g: i for i, g in enumerate(gene_ids)}
    rows = []
    for sym, eid in ANCHOR_GENES.items():
        vals = X[mask, gmap[eid]].toarray().ravel()
        cnt = int(vals.sum())
        rows.append({
            "source": label, "mask": mask_name, "gene": sym, "ensembl_id": eid,
            "n_bins": n_bins, "total_library_umi": lib, "gene_umi": cnt,
            "cpm": round(cnt * 1e6 / lib, 4) if lib > 0 else 0.0,
            "pct_bins_pos": round(100.0 * float((vals > 0).mean()), 4) if n_bins else 0.0,
        })
    return rows


def verify_single_slide(slide: str, authors_raw: Path, authors_filt: Path, authors_pos: Path,
                        authors_metrics: Path, ours_outs: Path, out_dir: Path):
    t0 = time.time()
    out_dir.mkdir(parents=True, exist_ok=True)
    s_low = slide.lower()

    ours_raw = ours_outs / "binned_outputs/square_008um/raw_feature_bc_matrix.h5"
    ours_filt = ours_outs / "binned_outputs/square_008um/filtered_feature_bc_matrix.h5"
    ours_pos = ours_outs / "binned_outputs/square_008um/spatial/tissue_positions.parquet"
    ours_metrics = ours_outs / "metrics_summary.csv"

    ma, mo = pd.read_csv(authors_metrics), pd.read_csv(ours_metrics)
    ra_d, ro_d = ma.iloc[0].to_dict(), mo.iloc[0].to_dict()
    met_rows = []
    for col in list(dict.fromkeys(list(ma.columns) + list(mo.columns))):
        va, vo = ra_d.get(col, None), ro_d.get(col, None)
        delta = None
        try:
            fa = float(va) if va is not None and pd.notna(va) else None
            fo = float(vo) if vo is not None and pd.notna(vo) else None
            if fa is not None and fo is not None:
                delta = round(fo - fa, 8)
        except Exception:
            pass
        met_rows.append({"metric": col, "authors_sr301": None if pd.isna(va) else va, "ours_sr410": None if pd.isna(vo) else vo, "delta_ours_minus_authors": delta})
    pd.DataFrame(met_rows).to_csv(out_dir / f"{s_low}_metrics_comparison.csv", index=False)

    vb_a = float(ra_d["Valid Barcodes"])
    vb_o = float(ro_d["Valid Barcodes"])
    n_reads_a = int(float(ra_d["Number of Reads"]))
    n_reads_o = int(float(ro_d["Number of Reads"]))

    raw_sum, raw_gene_df, raw_a, raw_o = align_and_compare_matrices("raw_feature_bc_matrix", authors_raw, ours_raw)
    filt_sum, _, filt_a, filt_o = align_and_compare_matrices("filtered_feature_bc_matrix", authors_filt, ours_filt)
    raw_gene_df.to_csv(out_dir / f"{s_low}_raw_gene_sums.csv.gz", index=False, compression="gzip")

    pa = pd.read_parquet(authors_pos).set_index("barcode")
    po = pd.read_parquet(ours_pos).set_index("barcode")
    shared_bc = pa.index.intersection(po.index)
    in_a = pa.loc[shared_bc, "in_tissue"].to_numpy() == 1
    in_o = po.loc[shared_bc, "in_tissue"].to_numpy() == 1
    both_in = in_a & in_o

    Xa_raw, bca_raw, gida_raw = raw_a
    Xo_raw, bco_raw, gido_raw = raw_o
    tot_a_raw = np.asarray(Xa_raw.sum(axis=1)).ravel()
    tot_o_raw = np.asarray(Xo_raw.sum(axis=1)).ravel()
    in_o_set = set(po.index[po["in_tissue"] == 1])
    in_o_a = np.array([b in in_o_set for b in bca_raw])
    in_o_o = np.array([b in in_o_set for b in bco_raw])

    reg = {
        "authors_in_tissue_count": int(in_a.sum()),
        "ours_in_tissue_count": int(in_o.sum()),
        "both_in_tissue_count": int(both_in.sum()),
        "in_tissue_jaccard": round(float(both_in.sum() / max(1, (in_a | in_o).sum())), 6),
        "authors_raw_umi_pct_inside_ours_mask": round(100.0 * tot_a_raw[in_o_a].sum() / max(1, tot_a_raw.sum()), 4),
        "authors_ge10_bins_pct_inside_ours_mask": round(100.0 * ((tot_a_raw >= 10) & in_o_a).sum() / max(1, (tot_a_raw >= 10).sum()), 4),
    }

    Xa_f, _, gida_f = filt_a
    Xo_f, _, gido_f = filt_o
    tot_a_f = np.asarray(Xa_f.sum(axis=1)).ravel()
    tot_o_f = np.asarray(Xo_f.sum(axis=1)).ravel()
    bio_rows = []
    bio_rows += biological_summaries(Xa_raw, gida_raw, "authors_sr301", "raw_ge10_all_bins", tot_a_raw >= 10)
    bio_rows += biological_summaries(Xo_raw, gido_raw, "ours_sr410", "raw_ge10_all_bins", tot_o_raw >= 10)
    bio_rows += biological_summaries(Xa_raw, gida_raw, "authors_sr301", "shared_cyta_mask_ge10", (tot_a_raw >= 10) & in_o_a)
    bio_rows += biological_summaries(Xo_raw, gido_raw, "ours_sr410", "shared_cyta_mask_ge10", (tot_o_raw >= 10) & in_o_o)
    bio_rows += biological_summaries(Xa_f, gida_f, "authors_sr301", "own_filtered_ge10", tot_a_f >= 10)
    bio_rows += biological_summaries(Xo_f, gido_f, "ours_sr410", "own_filtered_ge10", tot_o_f >= 10)
    bio_df = pd.DataFrame(bio_rows)
    bio_df.to_csv(out_dir / f"{s_low}_biological_summaries.csv", index=False)

    summary = {
        "slide": slide,
        "reads_authors": n_reads_a,
        "reads_ours": n_reads_o,
        "valid_barcodes_authors": round(vb_a, 6),
        "valid_barcodes_ours": round(vb_o, 6),
        "valid_barcodes_abs_lift": round(vb_o - vb_a, 6),
        "valid_barcodes_rel_lift_pct": round(100.0 * (vb_o - vb_a) / max(vb_a, 1e-12), 4),
        "raw_matrix_comparison": raw_sum,
        "filtered_matrix_comparison": filt_sum,
        "spatial_registration": reg,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    (out_dir / f"{s_low}_verification_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    del Xa_raw, Xo_raw, Xa_f, Xo_f
    gc.collect()
    print(f"[{slide}] Verified in {summary['elapsed_sec']}s: raw_exact_nz={raw_sum['exact_match_nonzero_pct']:.2f}%, gene_r={raw_sum['per_gene_nonzero_pearson_r']:.8f}", flush=True)
    return summary, bio_df, raw_gene_df


def aggregate_triplet(summaries: dict, bios: dict, raw_gene_dfs: dict, out_dir: Path):
    slides_order = ["B02", "B03", "B04"]
    rows = []
    for s in slides_order:
        sm = summaries[s]
        rc, fc, rg = sm["raw_matrix_comparison"], sm["filtered_matrix_comparison"], sm["spatial_registration"]
        rows.append({
            "slide": s,
            "reads_exact_match": sm["reads_authors"],
            "valid_barcodes_authors_sr301": sm["valid_barcodes_authors"],
            "valid_barcodes_ours_sr410": sm["valid_barcodes_ours"],
            "valid_barcodes_rel_lift_pct": sm["valid_barcodes_rel_lift_pct"],
            "raw_shared_genes": rc["shared_genes"],
            "filt_shared_genes": fc["shared_genes"],
            "raw_exact_match_nonzero_pct": rc["exact_match_nonzero_pct"],
            "filt_exact_match_nonzero_pct": fc["exact_match_nonzero_pct"],
            "raw_per_gene_r": rc["per_gene_nonzero_pearson_r"],
            "raw_per_bin_r": rc["per_bin_nonzero_pearson_r"],
            "raw_rel_diff_pct": rc["shared_rel_diff_pct"],
            "in_tissue_jaccard": rg["in_tissue_jaccard"],
            "raw_umi_pct_inside_cyta": rg["authors_raw_umi_pct_inside_ours_mask"],
            "ge10_bins_pct_inside_cyta": rg["authors_ge10_bins_pct_inside_ours_mask"],
        })
    pd.DataFrame(rows).to_csv(out_dir / "ex1_triplet_verification.csv", index=False)

    fc_rows = []
    for mask_key in ("raw_ge10_all_bins", "shared_cyta_mask_ge10", "own_filtered_ge10"):
        for src in ("authors_sr301", "ours_sr410"):
            for gene in ("ERBB2", "AREG", "EGFR", "CTSB", "CTSL"):
                c02 = float(bios["B02"][(bios["B02"]["source"] == src) & (bios["B02"]["mask"] == mask_key) & (bios["B02"]["gene"] == gene)]["cpm"].iloc[0])
                c03 = float(bios["B03"][(bios["B03"]["source"] == src) & (bios["B03"]["mask"] == mask_key) & (bios["B03"]["gene"] == gene)]["cpm"].iloc[0])
                c04 = float(bios["B04"][(bios["B04"]["source"] == src) & (bios["B04"]["mask"] == mask_key) & (bios["B04"]["gene"] == gene)]["cpm"].iloc[0])
                fc_rows.append({
                    "mask": mask_key, "source": src, "gene": gene,
                    "B02_cpm": round(c02, 4), "B03_cpm": round(c03, 4), "B04_cpm": round(c04, 4),
                    "fold_B03_over_B02": round(c03 / c02, 4) if c02 > 0 else None,
                    "fold_B04_over_B02": round(c04 / c02, 4) if c02 > 0 else None,
                    "log2fc_B03_vs_B02": round(float(np.log2(c03 / c02)), 4) if (c02 > 0 and c03 > 0) else None,
                    "log2fc_B04_vs_B02": round(float(np.log2(c04 / c02)), 4) if (c02 > 0 and c04 > 0) else None,
                })
    pd.DataFrame(fc_rows).to_csv(out_dir / "ex1_p6_triplet_fold_changes.csv", index=False)

    if "B03" in raw_gene_dfs and "B04" in raw_gene_dfs:
        b3 = raw_gene_dfs["B03"].rename(columns={"authors_umi": "B03_authors_umi", "ours_umi": "B03_ours_umi"})
        b4 = raw_gene_dfs["B04"][["ensembl_id", "authors_umi", "ours_umi"]].rename(columns={"authors_umi": "B04_authors_umi", "ours_umi": "B04_ours_umi"})
        b3.merge(b4, on="ensembl_id", how="inner").to_csv(out_dir / "ex1_b03_b04_raw_gene_sums.csv.gz", index=False, compression="gzip")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", required=True, type=Path, help="Output directory")
    ap.add_argument("--multi-manifest", type=Path, default=None, help="JSON manifest listing B02, B03, B04 paths for triplet mode")
    ap.add_argument("--slide", default=None, help="Single-slide code (e.g. B02)")
    ap.add_argument("--authors-raw", type=Path, default=None)
    ap.add_argument("--authors-filt", type=Path, default=None)
    ap.add_argument("--authors-pos", type=Path, default=None)
    ap.add_argument("--authors-metrics", type=Path, default=None)
    ap.add_argument("--ours-outs", type=Path, default=None)
    args = ap.parse_args()

    if args.multi_manifest is not None:
        manifest = json.loads(args.multi_manifest.read_text(encoding="utf-8"))
        summaries, bios, raw_dfs = {}, {}, {}
        for entry in manifest["slides"]:
            s = entry["slide"]
            sm, bdf, rdf = verify_single_slide(
                s, Path(entry["authors_raw"]), Path(entry["authors_filt"]),
                Path(entry["authors_pos"]), Path(entry["authors_metrics"]),
                Path(entry["ours_outs"]), args.out_dir,
            )
            summaries[s], bios[s], raw_dfs[s] = sm, bdf, rdf
        aggregate_triplet(summaries, bios, raw_dfs, args.out_dir)
        print("PASS 04_verify_space_ranger_rerun_triplet", flush=True)
    else:
        assert args.slide and args.authors_raw and args.authors_filt and args.authors_pos and args.authors_metrics and args.ours_outs
        verify_single_slide(
            args.slide, args.authors_raw, args.authors_filt,
            args.authors_pos, args.authors_metrics, args.ours_outs, args.out_dir,
        )
        print(f"PASS 04_verify_space_ranger_rerun_{args.slide}", flush=True)


if __name__ == "__main__":
    main()
