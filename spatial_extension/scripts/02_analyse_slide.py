#!/usr/bin/env python3
"""Self-contained single-slide Visium HD spatial analysis pipeline (Level 2).

Runs all per-slide analyses from a single Zenodo .tar.gz archive (or extracted slide directory)
plus the Wu et al. GSE176078 single-cell reference (.h5ad) and the Level 1 clinical metadata table:
  1. 8 um & 16 um Ensembl-keyed int32 loading, image-bounds audit, >=10 & >10 filtering, 8 vs 16 um scale conservation.
  2. TACCO 0.3.0 cell-type deconvolution (raw + 3x3 median smoothed, string columns).
  3. Coordinate-only conservative & curvature-split candidate pieces (named Piece_1, Piece_2, ...).
  4. Per-piece & slide-level within-piece tumour-to-vessel distance, ERBB2 Moran's I & Geary's C
     (8-connected, 199 permutations, fixed seed), and 56 um (7x7) ERBB2-cathepsin co-detection.
  5. Descriptive unsupervised Leiden clustering (r=0.4, r=0.8; explicitly NOT cell types).
  6. 8-gene raw-count pseudobulk sensitivity grid (>=10/>10, raw/3x3, 0.30/0.50/0.70/Otsu, image masks).
  7. AREG-EGFR microenvironment breakdown with total-UMI baseline, Clopper-Pearson 95% CIs, and compartment AREG CPM.
  8. Descriptive 16-pair spatial ligand-receptor effect-size scan (effect sizes ONLY; no p-values, no verdict).
  9. Full 18,085-gene tumour-rich and non-tumour raw-count vectors (.csv.gz).
"""
import argparse
import gc
import json
import os
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

import anndata as ad
import h5py
import hdbscan
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from PIL import Image
from scipy import ndimage
from scipy.ndimage import binary_erosion
from scipy.spatial import cKDTree
from scipy.stats import beta as beta_dist
from scipy.stats import spearmanr
from skimage.feature import peak_local_max
from skimage.filters import threshold_otsu
from skimage.segmentation import watershed
import tacco as tc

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
TUMOUR_GRID = ["0.30", "0.50", "0.70", "otsu"]
IMMUNE_COLS = ["T_cells", "Myeloid", "B_cells", "Plasmablasts"]
LR_PAIRS = [
    ("AREG", "EGFR"), ("HBEGF", "EGFR"), ("EGF", "EGFR"), ("TGFA", "EGFR"), ("BTC", "EGFR"),
    ("NRG1", "ERBB3"), ("ERBB2", "ERBB3"), ("CXCL12", "CXCR4"), ("TGFB1", "TGFBR1"),
    ("VEGFA", "KDR"), ("SPP1", "CD44"), ("FN1", "ITGB1"), ("CCL5", "CCR5"),
    ("CD274", "PDCD1"), ("LGALS9", "HAVCR2"), ("MIF", "CD74"),
]
COVARIATE_COLS = [
    "Tissue_id", "Patient_id", "HER2_group", "Site", "Biopsy_timing",
    "Months_before_first_TDXd", "Other_treatment_before_TDXd",
    "Months_after_last_TDXd", "Other_treatment_after_TDXd",
    "Response_to_TDXd", "Best_response", "ER_IHC_pct", "PR_IHC_pct",
    "HER2_IHC", "HER2_ISH", "HER2_copy", "HER2_CEP17_ratio",
    "s1_fragments_reported", "spatial_link_certainty",
]


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05):
    if n <= 0:
        return (float("nan"), float("nan"))
    lo = 0.0 if k == 0 else float(beta_dist.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(beta_dist.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return lo, hi


def extract_needed_from_archive(archive: Path, dest_dir: Path) -> Path:
    """Extract only 8 um, 16 um, spatial images, and metrics_summary.csv from a Visium HD archive."""
    decomp = "pigz -dc" if shutil.which("pigz") else "gzip -dc"
    cmd = (
        f"{decomp} '{archive}' | tar -xf - -C '{dest_dir}' --wildcards "
        "'*/metrics_summary.csv' '*/spatial/tissue_*_image.png' "
        "'*/binned_outputs/square_008um/filtered_feature_bc_matrix.h5' "
        "'*/binned_outputs/square_008um/spatial/*' "
        "'*/binned_outputs/square_016um/filtered_feature_bc_matrix.h5' "
        "'*/binned_outputs/square_016um/spatial/*'"
    )
    subprocess.run(["bash", "-c", cmd], check=True)
    hits = list(dest_dir.glob("*/binned_outputs/square_008um"))
    if hits:
        return hits[0].parent.parent
    if (dest_dir / "binned_outputs/square_008um").is_dir():
        return dest_dir
    raise FileNotFoundError(f"Could not find binned_outputs/square_008um inside {archive}")


def load_binned_h5(bin_dir: Path, img_root: Path, expected_um: int):
    with h5py.File(bin_dir / "filtered_feature_bc_matrix.h5", "r") as h:
        m = h["matrix"]
        symbols = pd.Index(m["features/name"].asstr()[:])
        ens_ids = pd.Index(m["features/id"].asstr()[:])
        barcodes = pd.Index(m["barcodes"].asstr()[:])
        X = sp.csr_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=tuple(m["shape"][:][::-1]))
    assert X.shape == (len(barcodes), 18085), f"Unexpected matrix shape {X.shape}"
    assert X.has_canonical_format and ens_ids.is_unique and barcodes.is_unique
    assert X.data.min() >= 0 and np.array_equal(X.data, X.data.astype("int32"))
    X = X.astype("int32")

    positions = pd.read_parquet(bin_dir / "spatial/tissue_positions.parquet")
    tissue = positions.loc[positions["in_tissue"] == 1].set_index("barcode")
    obs = tissue.loc[barcodes].copy()
    obs.index.name = "barcode"

    sf = json.loads((bin_dir / "spatial/scalefactors_json.json").read_text(encoding="utf-8"))
    assert int(round(sf["bin_size_um"])) == expected_um
    xy_full = obs[["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy(dtype=float)
    obs["x_um"] = xy_full[:, 0] * float(sf["microns_per_pixel"])
    obs["y_um"] = xy_full[:, 1] * float(sf["microns_per_pixel"])

    inside = np.ones(len(obs), dtype=bool)
    for res in ("hires", "lowres"):
        img_p = img_root / "spatial" / f"tissue_{res}_image.png"
        if not img_p.is_file():
            img_p = bin_dir / "spatial" / f"tissue_{res}_image.png"
        with Image.open(img_p) as im:
            scaled = xy_full * float(sf[f"tissue_{res}_scalef"])
            inside &= ((scaled >= 0) & (scaled < np.array(im.size))).all(axis=1)
    obs["inside_both_images"] = inside
    obs["total_counts"] = np.asarray(X.sum(axis=1)).ravel().astype("int32")
    obs["n_genes_by_counts"] = np.diff(X.indptr).astype("int32")
    var = pd.DataFrame({"symbol": symbols.to_numpy(), "ensembl_id": ens_ids.to_numpy()}, index=ens_ids)
    var.index.name = "ensembl_id"
    return ad.AnnData(X=X, obs=obs, var=var), sf


def smooth_3x3_median(obs: pd.DataFrame, df_prop: pd.DataFrame) -> pd.DataFrame:
    row = obs["array_row"].to_numpy(dtype=int)
    col = obs["array_col"].to_numpy(dtype=int)
    r_max, c_max = int(row.max()) + 1, int(col.max()) + 1
    out = {}
    for colname in df_prop.columns:
        vals = df_prop[colname].to_numpy(dtype=np.float32)
        grid = np.full((r_max, c_max), np.nan, dtype=np.float32)
        grid[row, col] = vals
        win = np.lib.stride_tricks.sliding_window_view(np.pad(grid, 1, constant_values=np.nan), (3, 3))
        sm = np.nanmedian(win[row, col], axis=(1, 2)).astype(np.float32)
        assert np.isfinite(sm).all()
        out[colname] = sm
    return pd.DataFrame(out, index=df_prop.index)


def run_tacco(adata: ad.AnnData, ref: ad.AnnData, seed: int):
    np.random.seed(seed)
    qry = ad.AnnData(
        X=adata.X.copy(),
        obs=pd.DataFrame(index=adata.obs_names.copy()),
        var=pd.DataFrame(index=adata.var["symbol"].astype(str).to_numpy()),
    )
    qry.var_names_make_unique()
    overlap = len(qry.var_names.intersection(ref.var_names))
    assert overlap > 15000, f"Low gene overlap with Wu reference: {overlap}"
    labels = tc.tl.annotate(qry, ref, annotation_key="celltype_major")
    prop = labels.loc[adata.obs_names].astype(np.float32)
    prop.columns = pd.Index([str(c) for c in prop.columns])
    assert np.isfinite(prop.values).all() and prop.values.min() >= -1e-6
    prop = prop.clip(lower=0.0)
    assert np.allclose(prop.sum(axis=1), 1.0, atol=1e-5, rtol=0)
    return prop, int(overlap)


def propose_candidate_pieces(obs_ret: pd.DataFrame):
    """Coordinate-only conservative & curvature-split candidate pieces named Piece_1, Piece_2, ..."""
    rows = obs_ret["array_row"].to_numpy(dtype=int)
    cols = obs_ret["array_col"].to_numpy(dtype=int)
    xy = obs_ret[["x_um", "y_um"]].to_numpy(dtype=float)
    r2, c2 = rows // 2, cols // 2
    coarse = pd.DataFrame({"r2": r2, "c2": c2, "x_um": xy[:, 0], "y_um": xy[:, 1]}).groupby(["r2", "c2"], as_index=False).agg(
        x_um=("x_um", "mean"), y_um=("y_um", "mean")
    )
    pts_c = coarse[["x_um", "y_um"]].to_numpy(dtype=float)
    n_c = len(pts_c)
    if n_c < 100:
        one = np.full(len(obs_ret), "Piece_1", dtype=object)
        return one, one.copy()

    mcs_cons = 625 if n_c >= 1500 else max(50, n_c // 10)
    ms_cons = 15 if n_c >= 1500 else min(15, max(5, mcs_cons // 5))
    mcs_fine = 250 if n_c >= 700 else max(30, n_c // 15)
    ms_fine = 10 if n_c >= 700 else min(10, max(5, mcs_fine // 5))

    cl_cons_c = hdbscan.HDBSCAN(min_cluster_size=mcs_cons, min_samples=ms_cons, algorithm="boruvka_kdtree", core_dist_n_jobs=4).fit_predict(pts_c)
    cl_fine_c = hdbscan.HDBSCAN(min_cluster_size=mcs_fine, min_samples=ms_fine, algorithm="boruvka_kdtree", core_dist_n_jobs=4).fit_predict(pts_c)

    key_c = coarse["r2"].to_numpy(dtype=np.int64) * 100000 + coarse["c2"].to_numpy(dtype=np.int64)
    key_b = r2.astype(np.int64) * 100000 + c2.astype(np.int64)

    def canonicalize(arr):
        valid = arr[arr >= 0]
        if len(valid) == 0:
            return np.full(len(arr), "Piece_1", dtype=object)
        vals, cnts = np.unique(valid, return_counts=True)
        order = vals[np.argsort(-cnts)]
        remap = {int(old): f"Piece_{i + 1}" for i, old in enumerate(order)}
        return np.array([remap.get(int(v), "unassigned") for v in arr], dtype=object)

    raw_cons = pd.Series(cl_cons_c, index=key_c).loc[key_b].to_numpy(dtype=int)

    r2_max, c2_max = int(r2.max()) + 3, int(c2.max()) + 3
    grid_fine = np.full((r2_max, c2_max), -1, dtype=int)
    grid_fine[coarse["r2"].to_numpy(), coarse["c2"].to_numpy()] = cl_fine_c
    split_grid = np.full_like(grid_fine, -1)
    next_id = 0
    for cid in sorted(set(cl_fine_c) - {-1}):
        mask = grid_fine == cid
        closed = ndimage.binary_closing(mask, iterations=1)
        dist = ndimage.distance_transform_edt(closed)
        coords = peak_local_max(dist, min_distance=25, threshold_abs=10.0, labels=closed.astype(int))
        if len(coords) >= 2:
            pvals = [dist[r, c] for r, c in coords]
            coords = coords[np.argsort(pvals)[::-1][:6]]
            markers = np.zeros_like(grid_fine, dtype=int)
            for idx_m, (rr, cc) in enumerate(coords, 1):
                markers[rr, cc] = idx_m
            ws = watershed(-dist, markers, mask=closed)
            kept = 0
            for idx_m in range(1, len(coords) + 1):
                sub_m = (ws == idx_m) & mask
                if int(sub_m.sum()) >= mcs_fine:
                    split_grid[sub_m] = next_id
                    next_id += 1
                    kept += 1
            if kept == 0:
                split_grid[mask] = next_id
                next_id += 1
        else:
            split_grid[mask] = next_id
            next_id += 1

    cl_split_c = split_grid[coarse["r2"].to_numpy(), coarse["c2"].to_numpy()]
    raw_split = pd.Series(cl_split_c, index=key_c).loc[key_b].to_numpy(dtype=int)
    return canonicalize(raw_cons), canonicalize(raw_split)


def threshold_mask(vals: np.ndarray, rule: str):
    if rule == "otsu":
        if np.ptp(vals) <= 1e-12:
            return np.zeros(len(vals), dtype=bool), float("nan")
        cut = float(threshold_otsu(vals.astype(float), nbins=256))
        return vals > cut, cut
    cut = float(rule)
    return vals >= cut, cut


def extract_edges(row: np.ndarray, col: np.ndarray, mask: np.ndarray) -> np.ndarray:
    if not mask.any():
        return np.zeros(len(mask), dtype=bool)
    r_max, c_max = int(row.max()) + 1, int(col.max()) + 1
    grid = np.zeros((r_max, c_max), dtype=bool)
    grid[row[mask], col[mask]] = True
    edge_grid = grid & (~binary_erosion(grid))
    edge = np.zeros(len(mask), dtype=bool)
    edge[mask] = edge_grid[row[mask], col[mask]]
    return edge if edge.any() else mask.copy()


def build_8conn_weights(row: np.ndarray, col: np.ndarray) -> sp.csr_matrix:
    n = len(row)
    coord_to_idx = {(int(r), int(c)): i for i, (r, c) in enumerate(zip(row, col))}
    src, dst = [], []
    offsets = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]
    for i, (r, c) in enumerate(zip(row, col)):
        ri, ci = int(r), int(c)
        for dr, dc in offsets:
            j = coord_to_idx.get((ri + dr, ci + dc))
            if j is not None:
                src.append(i)
                dst.append(j)
    if not src:
        return sp.csr_matrix((n, n), dtype=np.float64)
    W = sp.csr_matrix((np.ones(len(src), dtype=np.float64), (src, dst)), shape=(n, n))
    deg = np.asarray(W.sum(axis=1)).ravel()
    inv_deg = np.where(deg > 0, 1.0 / deg, 0.0)
    return (sp.diags(inv_deg) @ W).tocsr()


def moran_geary_perm(x: np.ndarray, W: sp.csr_matrix, n_perm: int, rng: np.random.Generator):
    n = len(x)
    s0 = float(W.sum())
    if n < 10 or s0 <= 0:
        return None
    z = x.astype(np.float64) - float(x.mean())
    denom = float(np.dot(z, z))
    if denom <= 1e-12:
        return None
    Wz = W @ z
    moran_obs = (n / s0) * float(np.dot(z, Wz)) / denom
    rs = np.asarray(W.sum(axis=1)).ravel()
    cs = np.asarray(W.sum(axis=0)).ravel()
    geary_obs = ((n - 1.0) / (2.0 * s0)) * float(np.dot(rs + cs, z * z) - 2.0 * np.dot(z, Wz)) / denom
    perm_m = np.empty(n_perm, dtype=np.float64)
    perm_g = np.empty(n_perm, dtype=np.float64)
    for k in range(n_perm):
        zp = rng.permutation(z)
        Wzp = W @ zp
        dp = float(np.dot(zp, Wzp))
        perm_m[k] = (n / s0) * dp / denom
        perm_g[k] = ((n - 1.0) / (2.0 * s0)) * float(np.dot(rs + cs, zp * zp) - 2.0 * dp) / denom
    return {
        "moran_I": round(moran_obs, 6),
        "moran_perm_p": round(float((np.sum(perm_m >= moran_obs) + 1) / (n_perm + 1)), 5),
        "geary_C": round(geary_obs, 6),
        "geary_perm_p": round(float((np.sum(perm_g <= geary_obs) + 1) / (n_perm + 1)), 5),
    }


def overlap_stats(a: np.ndarray, b: np.ndarray):
    a_pos, b_pos = a > 0, b > 0
    both = a_pos & b_pos
    union = a_pos | b_pos
    na, nb, nboth, nunion = int(a_pos.sum()), int(b_pos.sum()), int(both.sum()), int(union.sum())
    rho = float(spearmanr(a, b)[0]) if (na > 2 and nb > 2) else float("nan")
    return {
        "n_bins": int(len(a)),
        "n_a_pos": na,
        "n_b_pos": nb,
        "n_copos": nboth,
        "p_b_given_a": round(nboth / na, 4) if na > 0 else 0.0,
        "jaccard": round(nboth / nunion, 4) if nunion > 0 else 0.0,
        "spearman_rho": round(rho, 4) if np.isfinite(rho) else None,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--slide", required=True, help="Slide code (e.g. B01, B02, ...)")
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--archive", type=Path, help="Zenodo .tar.gz archive for this slide")
    src.add_argument("--slide-dir", type=Path, help="Already-extracted Space Ranger slide directory")
    ap.add_argument("--bin16-dir", type=Path, default=None, help="Optional separate path to binned_outputs/square_016um")
    ap.add_argument("--wu-h5ad", required=True, type=Path, help="Wu et al. GSE176078 single-cell reference .h5ad")
    ap.add_argument("--tables-dir", required=True, type=Path, help="Directory with Level 1 reconstructed_clinical_metadata.csv")
    ap.add_argument("--out-dir", required=True, type=Path, help="Output directory for this slide's records")
    ap.add_argument("--seed", type=int, default=800, help="Random seed (default: 800)")
    args = ap.parse_args()

    t0 = time.time()
    slide_code = args.slide.strip()
    rng = np.random.default_rng(args.seed)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    meta_df = pd.read_csv(args.tables_dir / "reconstructed_clinical_metadata.csv")
    sub_m = meta_df[meta_df["slide"] == slide_code]
    assert len(sub_m) == 1, f"Expected 1 clinical row for single-specimen slide {slide_code}, got {len(sub_m)}"
    cov = {c: sub_m[c].iloc[0] for c in COVARIATE_COLS}
    for k, v in list(cov.items()):
        if isinstance(v, (np.integer, np.floating)):
            cov[k] = v.item()

    tmp_dir = None
    try:
        if args.archive is not None:
            tmp_base = Path(os.environ.get("TMPDIR", str(args.out_dir)))
            tmp_dir = Path(tempfile.mkdtemp(prefix=f"se_{slide_code}_", dir=tmp_base))
            slide_root = extract_needed_from_archive(args.archive, tmp_dir)
        else:
            slide_root = args.slide_dir

        bin8_dir = slide_root / "binned_outputs/square_008um"
        bin16_dir = args.bin16_dir if args.bin16_dir is not None else (slide_root / "binned_outputs/square_016um")
        met_path = slide_root / "metrics_summary.csv"
        reads_total = int(float(pd.read_csv(met_path)["Number of Reads"].iloc[0])) if met_path.is_file() else None

        # 1. Load 8 um & 16 um counts + scale conservation
        ad8_all, _ = load_binned_h5(bin8_dir, slide_root, 8)
        ad16_all, _ = load_binned_h5(bin16_dir, slide_root, 16)

        umi8_all = int(ad8_all.obs["total_counts"].sum())
        umi16_all = int(ad16_all.obs["total_counts"].sum())
        conservation_ratio = round(umi16_all / max(umi8_all, 1), 8)

        m8_ge10 = (ad8_all.obs["total_counts"] >= 10).to_numpy(dtype=bool)
        m8_gt10 = (ad8_all.obs["total_counts"] > 10).to_numpy(dtype=bool)
        m16_ge10 = (ad16_all.obs["total_counts"] >= 10).to_numpy(dtype=bool)
        n_in_tissue = int(ad8_all.n_obs)
        n_off_img_ge10 = int((m8_ge10 & (~ad8_all.obs["inside_both_images"].to_numpy())).sum())

        ad8 = ad8_all[m8_ge10].copy()
        ad16 = ad16_all[m16_ge10].copy()

        def whole_cpms(ad_sub):
            lib = float(ad_sub.obs["total_counts"].sum())
            return {
                sym: round(int(ad_sub.X[:, ad_sub.var_names.get_loc(eid)].sum()) * 1e6 / max(lib, 1.0), 4)
                for sym, eid in ANCHOR_GENES.items()
            }

        scale_rec = {
            "slide": slide_code, **cov,
            "umi_8um_all_tissue": umi8_all,
            "umi_16um_all_tissue": umi16_all,
            "umi_conservation_16_over_8": conservation_ratio,
            "bins_8um_in_tissue": n_in_tissue,
            "bins_8um_ge10": int(m8_ge10.sum()),
            "bins_8um_gt10": int(m8_gt10.sum()),
            "bins_8um_eq10_removed": int(m8_ge10.sum() - m8_gt10.sum()),
            "bins_16um_in_tissue": int(ad16_all.n_obs),
            "bins_16um_ge10": int(m16_ge10.sum()),
            "mean_genes_8um_ge10": round(float(ad8.obs["n_genes_by_counts"].mean()), 2),
            "mean_genes_16um_ge10": round(float(ad16.obs["n_genes_by_counts"].mean()), 2),
            "cpm_8um_ge10": whole_cpms(ad8),
            "cpm_8um_gt10": whole_cpms(ad8_all[m8_gt10]),
            "cpm_16um_ge10": whole_cpms(ad16),
        }
        (args.out_dir / f"{slide_code}_scale_8um_vs_16um.json").write_text(json.dumps(scale_rec, indent=2) + "\n", encoding="utf-8")
        del ad8_all, ad16_all, ad16
        gc.collect()
    finally:
        if tmp_dir is not None and tmp_dir.exists():
            shutil.rmtree(tmp_dir, ignore_errors=True)

    # 2. TACCO 0.3.0 cell-type deconvolution + 3x3 median smoothing
    ref = ad.read_h5ad(args.wu_h5ad)
    ref.obs["celltype_major"] = (
        ref.obs["celltype_major"].astype(str).str.replace(r"[ -]", "_", regex=True).astype("category")
    )
    assert ref.n_obs == 100064 and ref.obs["celltype_major"].nunique() == 9
    p_raw, overlap_wu = run_tacco(ad8, ref, args.seed)
    p_sm = smooth_3x3_median(ad8.obs, p_raw)
    p_raw.to_parquet(args.out_dir / f"{slide_code}_tacco_raw.parquet")
    p_sm.to_parquet(args.out_dir / f"{slide_code}_tacco_smooth3x3.parquet")
    del ref
    gc.collect()

    # 3. Candidate pieces (conservative & curvature-split; named Piece_1, Piece_2, ...)
    frags_cons, frags_split = propose_candidate_pieces(ad8.obs)

    tot8 = ad8.obs["total_counts"].to_numpy(dtype=np.int64)
    in8 = ad8.obs["inside_both_images"].to_numpy(dtype=bool)
    row8 = ad8.obs["array_row"].to_numpy(dtype=int)
    col8 = ad8.obs["array_col"].to_numpy(dtype=int)
    xy8 = ad8.obs[["x_um", "y_um"]].to_numpy(dtype=float)
    ce_raw = p_raw["Cancer_Epithelial"].to_numpy(dtype=float)
    ev_raw = p_raw["Endothelial"].to_numpy(dtype=float)
    ce_sm = p_sm["Cancer_Epithelial"].to_numpy(dtype=float)
    ev_sm = p_sm["Endothelial"].to_numpy(dtype=float)
    g8 = {sym: ad8.X[:, ad8.var_names.get_loc(eid)].toarray().ravel().astype(np.int32) for sym, eid in ANCHOR_GENES.items()}
    erbb2_ln = np.log1p(1e4 * g8["ERBB2"] / np.maximum(tot8, 1))

    # 4. Per-candidate-piece metrics + pooled within-piece vessel distance + largest-piece Moran's I
    piece_rows = []
    pooled_dist_raw = []
    largest_m_all = None
    largest_m_tum = None
    s1_f = int(cov["s1_fragments_reported"])

    for bvar, farr in [("frag_conservative", frags_cons), ("frag_split", frags_split)]:
        n_pieces = len([k for k in set(farr) if k != "unassigned"])
        tm_sm_otsu, _ = threshold_mask(ce_sm, "otsu")
        vm_sm_otsu, _ = threshold_mask(ev_sm, "otsu")
        for flab in sorted(f for f in set(farr) if f != "unassigned"):
            fm = farr == flab
            tm = fm & (ce_raw >= 0.50)
            nb = int(fm.sum())
            lib_all = int(tot8[fm].sum())
            nb_tum = int(tm.sum())
            lib_tum = int(tot8[tm].sum()) if nb_tum else 0

            d_raw_med = None
            v_f = fm & (ev_raw >= 0.10)
            if nb_tum >= 20 and int(v_f.sum()) >= 5:
                vedge = extract_edges(row8, col8, v_f)
                d_vals = cKDTree(xy8[vedge]).query(xy8[tm], k=1)[0]
                d_raw_med = round(float(np.median(d_vals)), 2)
                if bvar == "frag_conservative":
                    pooled_dist_raw.append(d_vals)

            d_sm_med = None
            t_sm_f = fm & tm_sm_otsu
            v_sm_f = fm & vm_sm_otsu
            if int(t_sm_f.sum()) >= 20 and int(v_sm_f.sum()) >= 5:
                vedge_s = extract_edges(row8, col8, v_sm_f)
                d_sm_med = round(float(np.median(cKDTree(xy8[vedge_s]).query(xy8[t_sm_f], k=1)[0])), 2)

            ac_all = moran_geary_perm(erbb2_ln[fm], build_8conn_weights(row8[fm], col8[fm]), 199, rng) if nb >= 50 else None
            ac_tum = moran_geary_perm(erbb2_ln[tm], build_8conn_weights(row8[tm], col8[tm]), 199, rng) if nb_tum >= 50 else None

            if bvar == "frag_conservative" and flab == "Piece_1":
                largest_m_all = ac_all["moran_I"] if ac_all else None
                largest_m_tum = ac_tum["moran_I"] if ac_tum else None

            prow = {
                "slide": slide_code, **cov,
                "boundary_variant": bvar,
                "candidate_piece": flab,
                "n_candidate_pieces": n_pieces,
                "piece_count_matches_s1": bool(n_pieces == s1_f),
                "n_bins_all": nb, "total_umi_all": lib_all,
                "n_bins_tumour_ge050": nb_tum, "total_umi_tumour_ge050": lib_tum,
                "mean_cancer_raw": round(float(ce_raw[fm].mean()), 4),
                "vessel_median_um_raw": d_raw_med,
                "vessel_median_um_smooth_otsu": d_sm_med,
                "erbb2_moran_I_all": ac_all["moran_I"] if ac_all else None,
                "erbb2_geary_C_all": ac_all["geary_C"] if ac_all else None,
                "erbb2_moran_I_tumour": ac_tum["moran_I"] if ac_tum else None,
                "erbb2_geary_C_tumour": ac_tum["geary_C"] if ac_tum else None,
            }
            for sym in ANCHOR_GENES:
                prow[f"piece_all_cpm_{sym}"] = round(int(g8[sym][fm].sum()) * 1e6 / max(lib_all, 1), 4)
                prow[f"piece_tumour_cpm_{sym}"] = round(int(g8[sym][tm].sum()) * 1e6 / max(lib_tum, 1), 4) if lib_tum > 0 else 0.0
            piece_rows.append(prow)

    pd.DataFrame(piece_rows).to_csv(args.out_dir / f"{slide_code}_candidate_pieces.csv", index=False)

    # 56 um (7x7) ERBB2-CTSB/CTSL overlap
    df56 = pd.DataFrame({
        "r56": row8 // 7, "c56": col8 // 7,
        "ERBB2": g8["ERBB2"], "CTSB": g8["CTSB"], "CTSL": g8["CTSL"],
        "cancer_raw": ce_raw,
    }).groupby(["r56", "c56"], as_index=False).agg(
        ERBB2=("ERBB2", "sum"), CTSB=("CTSB", "sum"), CTSL=("CTSL", "sum"), cancer_mean=("cancer_raw", "mean"),
    )
    m56_tum = (df56["cancer_mean"] >= 0.50).to_numpy()
    ov_ctsb = overlap_stats(df56["ERBB2"].to_numpy()[m56_tum], df56["CTSB"].to_numpy()[m56_tum])
    ov_ctsl = overlap_stats(df56["ERBB2"].to_numpy()[m56_tum], df56["CTSL"].to_numpy()[m56_tum])

    # 5. Descriptive unsupervised Leiden clustering (NOT cell types)
    ad_expr = ad.AnnData(X=ad8.X.astype(np.float32).copy(), obs=pd.DataFrame(index=ad8.obs_names.copy()), var=ad8.var.copy())
    sc.pp.normalize_total(ad_expr, target_sum=1e4)
    sc.pp.log1p(ad_expr)
    sc.pp.highly_variable_genes(ad_expr, n_top_genes=2000, flavor="seurat")
    ad_hvg = ad_expr[:, ad_expr.var["highly_variable"]].copy()
    sc.tl.pca(ad_hvg, n_comps=30, random_state=args.seed)
    sc.pp.neighbors(ad_hvg, n_neighbors=15, n_pcs=30, random_state=args.seed)
    sc.tl.leiden(ad_hvg, resolution=0.4, random_state=args.seed, key_added="leiden_r04")
    sc.tl.leiden(ad_hvg, resolution=0.8, random_state=args.seed, key_added="leiden_r08")
    leiden_summary = {
        "slide": slide_code,
        "analysis_label": "descriptive_expression_clusters_not_cell_types",
        "seed": args.seed,
        "pca_top5_var_pct": [round(float(v) * 100.0, 2) for v in ad_hvg.uns["pca"]["variance_ratio"][:5]],
        "n_leiden_r04": int(ad_hvg.obs["leiden_r04"].nunique()),
        "n_leiden_r08": int(ad_hvg.obs["leiden_r08"].nunique()),
    }
    (args.out_dir / f"{slide_code}_leiden_descriptive.json").write_text(json.dumps(leiden_summary, indent=2) + "\n", encoding="utf-8")
    del ad_expr, ad_hvg
    gc.collect()

    # 6. 8-gene raw-count pseudobulk sensitivity grid
    pb_rows = []

    def record_pb(cutoff_s, im_s, sm_s, region_s, t_rule_s, mask_arr):
        n_b = int(mask_arr.sum())
        lib = int(tot8[mask_arr].sum()) if n_b else 0
        for sym, eid in ANCHOR_GENES.items():
            vals = g8[sym][mask_arr]
            g_sum = int(vals.sum()) if n_b else 0
            cpm = (g_sum * 1e6 / lib) if lib > 0 else 0.0
            pct_p = (100.0 * float((vals > 0).mean())) if n_b else 0.0
            pb_rows.append({
                "slide": slide_code, "scale": "8um", "cutoff": cutoff_s, "image_mask": im_s,
                "smoothing": sm_s, "region": region_s, "tumour_rule": t_rule_s,
                "gene": sym, "ensembl_id": eid, "n_bins": n_b, "total_library_umi": lib,
                "gene_umi": g_sum, "cpm": round(cpm, 4), "pct_bins_pos": round(pct_p, 4),
            })

    for cutoff_s, cut_m in [("ge10", tot8 >= 10), ("gt10", tot8 > 10)]:
        im_list = [("all_retained", np.ones(len(tot8), dtype=bool))]
        if n_off_img_ge10 > 0:
            im_list.append(("both_images", in8))
        for im_s, im_m in im_list:
            base_m = cut_m & im_m
            record_pb(cutoff_s, im_s, "none", "whole_slide", "none", base_m)
            for sm_s, p_df in [("raw", p_raw), ("smooth3x3", p_sm)]:
                cv = p_df["Cancer_Epithelial"].to_numpy(dtype=float)
                for t_rule in TUMOUR_GRID:
                    tm, _ = threshold_mask(cv, t_rule)
                    record_pb(cutoff_s, im_s, sm_s, "tumour_rich", t_rule, base_m & tm)
                    record_pb(cutoff_s, im_s, sm_s, "non_tumour", t_rule, base_m & (~tm))
    pd.DataFrame(pb_rows).to_csv(args.out_dir / f"{slide_code}_pseudobulk_grid.csv", index=False)

    # 7. AREG-EGFR microenvironment breakdown + compartment AREG CPM + Clopper-Pearson 95% CIs
    dom = p_raw.idxmax(axis=1).to_numpy(dtype=str)
    all_bins, all_umi = int(len(tot8)), int(tot8.sum())
    areg_v, egfr_v = g8["AREG"], g8["EGFR"]
    all_areg, all_egfr = int(areg_v.sum()), int(egfr_v.sum())

    d_ae_list, d_bg_list = [], []
    if (areg_v > 0).any() and (egfr_v > 0).any():
        for flab in sorted(f for f in set(frags_cons) if f != "unassigned"):
            fm = frags_cons == flab
            ap, ep = (areg_v > 0) & fm, (egfr_v > 0) & fm
            if int(ap.sum()) >= 5 and int(ep.sum()) >= 5:
                tree_e = cKDTree(xy8[ep])
                d_ae_list.append(tree_e.query(xy8[ap], k=1)[0])
                bg_idx = rng.choice(np.flatnonzero(fm), size=min(int(ap.sum()), int(fm.sum())), replace=False)
                d_bg_list.append(tree_e.query(xy8[bg_idx], k=1)[0])
    med_d_ae = round(float(np.median(np.concatenate(d_ae_list))), 2) if d_ae_list else None
    med_d_bg = round(float(np.median(np.concatenate(d_bg_list))), 2) if d_bg_list else None

    micro_rows = []
    for cname, cmask in [
        ("tumour_rich_ge050", ce_raw >= 0.50),
        ("non_tumour_lt050", ce_raw < 0.50),
        ("Cancer_Epithelial_dominant", dom == "Cancer_Epithelial"),
        ("CAFs_dominant", dom == "CAFs"),
        ("Immune_dominant", np.isin(dom, IMMUNE_COLS)),
        ("Other_dominant", ~np.isin(dom, ["Cancer_Epithelial", "CAFs"] + IMMUNE_COLS)),
    ]:
        nb = int(cmask.sum())
        c_umi = int(tot8[cmask].sum())
        c_areg = int(areg_v[cmask].sum())
        c_egfr = int(egfr_v[cmask].sum())
        pct_b = 100.0 * nb / max(all_bins, 1)
        pct_u = 100.0 * c_umi / max(all_umi, 1)
        pct_a = 100.0 * c_areg / max(all_areg, 1) if all_areg > 0 else 0.0
        comp_cpm = c_areg * 1e6 / max(c_umi, 1)
        ci_lo, ci_hi = clopper_pearson_ci(c_areg, all_areg) if all_areg > 0 else (float("nan"), float("nan"))
        enr = (pct_a / pct_u) if (pct_u > 0 and all_areg > 0) else float("nan")
        enr_lo = (100.0 * ci_lo / pct_u) if (pct_u > 0 and all_areg > 0) else float("nan")
        enr_hi = (100.0 * ci_hi / pct_u) if (pct_u > 0 and all_areg > 0) else float("nan")
        micro_rows.append({
            "slide": slide_code, **cov,
            "compartment": cname,
            "n_bins": nb, "pct_bins": round(pct_b, 3),
            "total_library_umi": c_umi, "pct_total_umi": round(pct_u, 3),
            "areg_umi": c_areg, "slide_total_areg_umi": all_areg,
            "compartment_areg_cpm": round(comp_cpm, 4),
            "pct_areg_umi": round(pct_a, 3),
            "pct_areg_ci95_low": round(100.0 * ci_lo, 3) if np.isfinite(ci_lo) else None,
            "pct_areg_ci95_high": round(100.0 * ci_hi, 3) if np.isfinite(ci_hi) else None,
            "areg_enrichment_vs_total_umi": round(enr, 4) if np.isfinite(enr) else None,
            "areg_enrichment_ci95_low": round(enr_lo, 4) if np.isfinite(enr_lo) else None,
            "areg_enrichment_ci95_high": round(enr_hi, 4) if np.isfinite(enr_hi) else None,
            "egfr_umi": c_egfr, "slide_total_egfr_umi": all_egfr,
            "pct_egfr_umi": round(100.0 * c_egfr / max(all_egfr, 1), 3) if all_egfr > 0 else 0.0,
            "median_dist_areg_to_egfr_um": med_d_ae,
            "median_dist_bg_to_egfr_um": med_d_bg,
        })
    pd.DataFrame(micro_rows).to_csv(args.out_dir / f"{slide_code}_areg_egfr_microenv.csv", index=False)

    # 8. Descriptive 16-pair spatial L-R effect sizes (ZERO p-values, ZERO verdict column)
    sym_to_idx = {}
    for idx_g, sym in enumerate(ad8.var["symbol"].astype(str).to_numpy()):
        if sym not in sym_to_idx:
            sym_to_idx[sym] = idx_g
    W_all = build_8conn_weights(row8, col8)
    tm50 = ce_raw >= 0.50
    nt50 = ~tm50
    tum_lib = max(int(tot8[tm50].sum()), 1)
    lr_rows = []
    for lig, rec in LR_PAIRS:
        if lig not in sym_to_idx or rec not in sym_to_idx:
            continue
        vl = ad8.X[:, sym_to_idx[lig]].toarray().ravel().astype(np.float64)
        vr = ad8.X[:, sym_to_idx[rec]].toarray().ravel().astype(np.float64)
        vl_ln = np.log1p(1e4 * vl / np.maximum(tot8, 1))
        vr_ln = np.log1p(1e4 * vr / np.maximum(tot8, 1))
        vr_nbr = W_all @ vr_ln
        rho_val = float(spearmanr(vl_ln, vr_nbr)[0]) if (np.ptp(vl_ln) > 0 and np.ptp(vr_nbr) > 0) else 0.0
        lr_rows.append({
            "slide": slide_code, **cov,
            "analysis_label": "descriptive_effect_size_only",
            "ligand": lig, "receptor": rec,
            "ligand_tumour_cpm": round(float(vl[tm50].sum()) * 1e6 / tum_lib, 4),
            "receptor_tumour_cpm": round(float(vr[tm50].sum()) * 1e6 / tum_lib, 4),
            "pct_bins_ligand_pos": round(100.0 * float((vl > 0).mean()), 4),
            "pct_bins_receptor_pos": round(100.0 * float((vr > 0).mean()), 4),
            "spearman_8nbr_lig_to_rec": round(rho_val, 5) if np.isfinite(rho_val) else None,
        })
    pd.DataFrame(lr_rows).to_csv(args.out_dir / f"{slide_code}_lr_descriptive.csv", index=False)

    # 9. Full 18,085-gene tumour-rich & non-tumour raw-count vectors
    tum_vec = np.asarray(ad8.X[tm50].sum(axis=0)).ravel().astype(np.int64)
    nt_vec = np.asarray(ad8.X[nt50].sum(axis=0)).ravel().astype(np.int64)
    assert int(tum_vec.sum()) == int(tot8[tm50].sum())
    assert int(nt_vec.sum()) == int(tot8[nt50].sum())
    pd.DataFrame({
        "ensembl_id": ad8.var["ensembl_id"].to_numpy(),
        "symbol": ad8.var["symbol"].to_numpy(),
        "tumour_raw_umi": tum_vec,
    }).to_csv(args.out_dir / f"{slide_code}_tumour_raw_counts.csv.gz", index=False, compression="gzip")
    pd.DataFrame({
        "ensembl_id": ad8.var["ensembl_id"].to_numpy(),
        "symbol": ad8.var["symbol"].to_numpy(),
        "nontumour_raw_umi": nt_vec,
    }).to_csv(args.out_dir / f"{slide_code}_nontumour_raw_counts.csv.gz", index=False, compression="gzip")

    # Summary JSON
    areg_pos_mask = areg_v > 0
    areg_pos_means = {
        ct: round(float(p_raw.loc[areg_pos_mask, ct].mean()), 5) if areg_pos_mask.any() else 0.0
        for ct in sorted(p_raw.columns)
    }
    med_dist = round(float(np.median(np.concatenate(pooled_dist_raw))), 2) if pooled_dist_raw else None
    mean_dist = round(float(np.mean(np.concatenate(pooled_dist_raw))), 2) if pooled_dist_raw else None

    summary = {
        "slide": slide_code,
        "seed": args.seed,
        "reads_total": reads_total,
        "n_in_tissue_bins": n_in_tissue,
        "n_retained_ge10": int(ad8.n_obs),
        "n_retained_gt10": int((tot8 > 10).sum()),
        "n_off_image_ge10": n_off_img_ge10,
        "total_library_umi_ge10": int(tot8.sum()),
        "tumour_rich_ge050_raw_bins": int(tm50.sum()),
        "tumour_rich_ge050_raw_umi": int(tot8[tm50].sum()),
        "n_candidate_pieces_conservative": len([k for k in set(frags_cons) if k != "unassigned"]),
        "n_candidate_pieces_split": len([k for k in set(frags_split) if k != "unassigned"]),
        "tacco_gene_overlap_wu": overlap_wu,
        "tacco_mean_cancer_raw": round(float(p_raw["Cancer_Epithelial"].mean()), 5),
        "tacco_mean_cafs_raw": round(float(p_raw["CAFs"].mean()), 5),
        "tacco_mean_endothelial_raw": round(float(p_raw["Endothelial"].mean()), 5),
        "tacco_mean_immune_raw": round(float(p_raw[IMMUNE_COLS].sum(axis=1).mean()), 5),
        "within_piece_vessel_median_um": med_dist,
        "within_piece_vessel_mean_um": mean_dist,
        "largest_piece_erbb2_moran_I_all_bins": largest_m_all,
        "largest_piece_erbb2_moran_I_tumour_ge050": largest_m_tum,
        "ov56_tumour_p_ctsb_given_erbb2": ov_ctsb["p_b_given_a"],
        "ov56_tumour_p_ctsl_given_erbb2": ov_ctsl["p_b_given_a"],
        "areg_pos_n_bins": int(areg_pos_mask.sum()),
        "areg_pos_mean_tacco_raw": areg_pos_means,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    (args.out_dir / f"{slide_code}_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"[{slide_code}] Level 2 complete in {summary['elapsed_sec']}s (ge10={summary['n_retained_ge10']:,}, tum_ge050={summary['tumour_rich_ge050_raw_bins']:,})", flush=True)
    print(f"PASS 02_analyse_slide_{slide_code}", flush=True)


if __name__ == "__main__":
    main()
