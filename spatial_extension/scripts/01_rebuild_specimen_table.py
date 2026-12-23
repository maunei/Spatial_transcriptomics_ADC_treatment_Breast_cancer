#!/usr/bin/env python3
"""Rebuild the 20-specimen clinical table, 16-slide invariants, Table S2/S3 comparison,
workflow coverage summary, and input-difference ledger from the published supplementary files.

Inputs:
  --supp-dir   Directory containing mmc2.xlsx (Table S1), mmc3.xlsx (Table S2), mmc4.xlsx (Table S3).
  --out-dir    Output directory for reconstructed CSV/JSON tables.
  --slides-tsv Optional TSV mapping slide -> Zenodo record/file (defaults to built-in mapping).
  --metrics-dir Optional directory containing per-slide metrics_summary.csv (e.g. <dir>/<SLIDE>/metrics_summary.csv).
"""
import argparse
import json
import re
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd

# Exact 20-specimen -> 16-slide mapping from the deposited Zenodo archive names and Table S1
TISSUE_TO_SLIDE = {
    "Patient_1_1":  ("B01", "single"),
    "Patient_6_1":  ("B02", "single"),
    "Patient_6_2":  ("B03", "single"),
    "Patient_6_3":  ("B04", "single"),
    "Patient_8_1":  ("B05", "single"),
    "Patient_8_2":  ("B06", "single"),
    "Patient_8_3":  ("B07", "single"),
    "Patient_11_2": ("B08", "single"),
    "Patient_7":    ("B09", "single"),
    "Patient_5":    ("B10", "single"),
    "Patient_10":   ("B11", "single"),
    "Patient_9":    ("B12", "single"),
    "Patient_12_1": ("B13", "shared"),
    "Patient_12_2": ("B13", "shared"),
    "Patient_1_2":  ("B14", "shared"),
    "Patient_3":    ("B14", "shared"),
    "Patient_11_1": ("B15", "shared"),
    "Patient_13":   ("B15", "shared"),
    "Patient_2":    ("B16", "shared"),
    "Patient_4":    ("B16", "shared"),
}

DEFAULT_SLIDE_ARCHIVES = {
    "B01": ("18603581", "Patient_1_1.tar.gz"),
    "B02": ("18603620", "Patient_6_1.tar.gz"),
    "B03": ("18603623", "Patient_6_2.tar.gz"),
    "B04": ("18603637", "Patient_6_3.tar.gz"),
    "B05": ("18603825", "Patient_8_1.tar.gz"),
    "B06": ("18604238", "Patient_8_2.tar.gz"),
    "B07": ("18603614", "Patient_8_3.tar.gz"),
    "B08": ("18603825", "Patient_11_2.tar.gz"),
    "B09": ("18603637", "Patient_7.tar.gz"),
    "B10": ("18603614", "Patient_5.tar.gz"),
    "B11": ("18603581", "Patient_10.tar.gz"),
    "B12": ("18603620", "Patient_9.tar.gz"),
    "B13": ("18603825", "Patient_12_1-Patient_12_2.tar.gz"),
    "B14": ("18603581", "Patient_1_2-Patient_3.tar.gz"),
    "B15": ("18603825", "Patient_11_1-Patient_13.tar.gz"),
    "B16": ("18603825", "Patient_2-Patient_4.tar.gz"),
}

ALL_16_SLIDES = [f"B{i:02d}" for i in range(1, 17)]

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


def col_to_idx(col_str: str) -> int:
    idx = 0
    for ch in col_str:
        idx = idx * 26 + (ord(ch) - ord("A") + 1)
    return idx - 1


def read_xlsx_sheet(path: Path, sheet_idx: int = 0):
    """Parse an .xlsx worksheet using only the Python standard library."""
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(path) as z:
        sst = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in root.findall("m:si", ns):
                sst.append("".join(t.text or "" for t in si.findall(".//m:t", ns)))
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rid_to_target = {rel.attrib["Id"]: rel.attrib["Target"] for rel in rels}
        sheets = wb.findall(".//m:sheet", ns)
        sh = sheets[sheet_idx]
        rid = sh.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]
        target = "xl/" + rid_to_target[rid].lstrip("/")
        if target.startswith("xl/xl/"):
            target = target[3:]
        sroot = ET.fromstring(z.read(target))
        rows = []
        for row_el in sroot.findall(".//m:sheetData/m:row", ns):
            rvals = {}
            for c in row_el.findall("m:c", ns):
                ref = c.attrib.get("r", "")
                m = re.match(r"([A-Z]+)", ref)
                ci = col_to_idx(m.group(1)) if m else len(rvals)
                t = c.attrib.get("t", "")
                if t == "s":
                    v = c.find("m:v", ns)
                    val = sst[int(v.text)] if v is not None else ""
                elif t == "inlineStr":
                    val = "".join(te.text or "" for te in c.findall(".//m:t", ns))
                else:
                    v = c.find("m:v", ns)
                    val = v.text if v is not None else ""
                rvals[ci] = val
            if rvals:
                mx = max(rvals) + 1
                rows.append([rvals.get(i, "") for i in range(mx)])
    return sh.attrib["name"], rows


def clean_str(x) -> str:
    return re.sub(r"\s+", " ", str(x).strip()) if x is not None else ""


def to_float_or_none(x):
    if x is None:
        return None
    s = str(x).strip()
    if s == "" or s.upper() in ("NA", "NAN", "NONE"):
        return None
    try:
        return float(s)
    except ValueError:
        return None


def fmt_num(val, dec=2):
    v = to_float_or_none(val)
    return None if v is None else round(v, dec)


def load_slide_archive_map(slides_tsv: Path = None):
    mapping = dict(DEFAULT_SLIDE_ARCHIVES)
    if slides_tsv is not None and slides_tsv.is_file():
        df = pd.read_csv(slides_tsv, sep="\t", comment="#")
        for _, r in df.iterrows():
            mapping[str(r["slide"]).strip()] = (str(r["record"]).strip(), str(r["file"]).strip())
    return mapping


def read_optional_metrics(metrics_dir: Path, slide: str):
    if metrics_dir is None:
        return None, f"P-1S-R-3K-{slide}-54-D"
    candidates = [
        metrics_dir / slide / "metrics_summary.csv",
        metrics_dir / f"{slide}_metrics_summary.csv",
        metrics_dir / f"P-1S-R-3K-{slide}-54-D" / "metrics_summary.csv",
    ]
    for p in candidates:
        if p.is_file():
            dfm = pd.read_csv(p)
            return int(float(dfm["Number of Reads"].iloc[0])), str(dfm["Sample ID"].iloc[0])
    return None, f"P-1S-R-3K-{slide}-54-D"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--supp-dir", required=True, type=Path, help="Directory with mmc2.xlsx, mmc3.xlsx, mmc4.xlsx")
    ap.add_argument("--out-dir", required=True, type=Path, help="Directory for output tables")
    ap.add_argument("--slides-tsv", type=Path, default=None, help="Optional config/slides.tsv")
    ap.add_argument("--metrics-dir", type=Path, default=None, help="Optional directory containing per-slide metrics_summary.csv")
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    archive_map = load_slide_archive_map(args.slides_tsv)

    # 1. Table S1 (mmc2.xlsx) -> exact 20-row clinical metadata table
    _, s1_rows = read_xlsx_sheet(args.supp_dir / "mmc2.xlsx", 0)
    s1_header = [clean_str(x) for x in s1_rows[1]]
    s1_data = s1_rows[2:]
    assert len(s1_data) == 20, f"Expected 20 specimens in mmc2.xlsx, got {len(s1_data)}"

    slide_reads = {}
    slide_sample_ids = {}
    for s in ALL_16_SLIDES:
        rd, sid = read_optional_metrics(args.metrics_dir, s)
        slide_reads[s] = rd
        slide_sample_ids[s] = sid

    meta_rows = []
    for raw in s1_data:
        r = {s1_header[i]: (raw[i] if i < len(raw) else "") for i in range(len(s1_header))}
        tid = clean_str(r["Tissue_id"])
        pid = clean_str(r["Patient_id"])
        slide, assignment = TISSUE_TO_SLIDE[tid]
        zen_record, zen_archive = archive_map[slide]
        is_single = assignment == "single"
        certainty = "determined" if is_single else "indeterminate"
        qc_s = clean_str(r["QC"])
        s1_frags = int(float(r["Fragment number included for analysis"])) if to_float_or_none(r["Fragment number included for analysis"]) is not None else 0

        if is_single and qc_s == "Pass":
            ev = f"Table S1 (mmc2.xlsx) + 1:1 Zenodo archive {zen_archive} (record {zen_record}) + 8 um counts"
        elif is_single and qc_s != "Pass":
            ev = f"Table S1 (mmc2.xlsx) + 1:1 Zenodo archive {zen_archive} (record {zen_record}); excluded by authors (QC Fail)"
        else:
            ev = f"Table S1 (mmc2.xlsx) clinical row determined; spatial region on multi-specimen archive {zen_archive} (record {zen_record}) lacks core_name"

        meta_rows.append({
            "Tissue_id": tid,
            "Patient_id": pid,
            "slide": slide,
            "zen_archive": zen_archive,
            "Age": int(float(r["Age"])),
            "Prior_lines_chemo": int(float(r["Prior lines (chemotherapy)"])),
            "TDXd_dose": clean_str(r["T-DXd dose (Same doses unless specified)"]),
            "TDXd_duration_months": fmt_num(r["T-DXd duration (Months from first to last dose)"], 2),
            "TDXd_cycles": int(float(r["T-DXd total number of cycles"])),
            "Best_response": clean_str(r["Best response"]),
            "Reason_discontinuation": clean_str(r["Reason for discontinuation of T-DXd"]),
            "PFS_months": fmt_num(r["PFS (months)"], 2),
            "HER2_group": clean_str(r["HER2 group"]),
            "Biopsy_timing": clean_str(r["Biopsy timing"]),
            "Months_before_first_TDXd": fmt_num(r["Months before first T-DXd"], 2),
            "Other_treatment_before_TDXd": clean_str(r["Other treatment between biopsy and T-DXd"]),
            "Months_after_last_TDXd": fmt_num(r["Months after last T-DXd"], 2),
            "Other_treatment_after_TDXd": clean_str(r["Other treatment between T-DXd and biopsy"]),
            "Response_to_TDXd": clean_str(r["Response to T-Dxd"]),
            "ER_IHC_pct": fmt_num(r["ER IHC (%)"], 1),
            "PR_IHC_pct": fmt_num(r["PR IHC (%)"], 1),
            "HER2_IHC": clean_str(r["HER2 IHC"]),
            "HER2_ISH": clean_str(r["HER2 ISH"]),
            "HER2_copy": fmt_num(r["HER2 copy"], 2),
            "CEP17_copy": fmt_num(r["CEP17 copy"], 2),
            "HER2_CEP17_ratio": fmt_num(r["HER2/CEP17 ratio"], 2),
            "QC": qc_s,
            "Site": clean_str(r["Site"]),
            "s1_fragments_reported": s1_frags,
            "Included_Principal_Analysis": clean_str(r["Included for Principal Analysis"]),
            "Reason_Exclusion": clean_str(r["Reason for Exclusion"]),
            "reads_total": slide_reads[slide],
            "mean_umi_per_retained_bin": None,
            "n_candidate_pieces": None,
            "piece_count_matches_s1": None,
            "spatial_link_certainty": certainty,
            "evidence_source": ev,
        })

    df_meta = pd.DataFrame(meta_rows)
    assert len(df_meta) == 20
    assert (df_meta["spatial_link_certainty"] == "determined").sum() == 12
    assert (df_meta["spatial_link_certainty"] == "indeterminate").sum() == 8
    df_meta.to_csv(args.out_dir / "reconstructed_clinical_metadata.csv", index=False)

    # 2. Programmatically derived 16-slide invariants table
    inv_cols = [
        "Patient_id", "HER2_group", "Biopsy_timing", "Response_to_TDXd",
        "Site", "QC", "Included_Principal_Analysis", "ER_IHC_pct", "PR_IHC_pct", "HER2_IHC",
    ]
    inv_rows = []
    for slide in ALL_16_SLIDES:
        sub = df_meta[df_meta["slide"] == slide]
        n_spec = len(sub)
        _, zen_archive = archive_map[slide]
        row_inv = {
            "slide": slide,
            "zen_archive": zen_archive,
            "sample_id": slide_sample_ids[slide],
            "reads_total": slide_reads[slide],
            "n_specimens_on_slide": n_spec,
            "specimens_on_slide": "; ".join(sub["Tissue_id"].tolist()),
            "spatial_link_certainty": "determined" if n_spec == 1 else "indeterminate",
        }
        for col in inv_cols:
            vals = ["NA" if pd.isna(v) or str(v).strip() == "" else str(v) for v in sub[col].tolist()]
            uniq = list(dict.fromkeys(vals))
            row_inv[col] = uniq[0] if len(uniq) == 1 else f"VARIES_ON_SLIDE ({' | '.join(uniq)})"
        row_inv["deposit_core_ordering_check"] = "SINGLE_SPECIMEN_SLIDE" if n_spec == 1 else "NONE_FOUND_IN_DEPOSIT"
        inv_rows.append(row_inv)
    df_inv = pd.DataFrame(inv_rows)
    assert len(df_inv) == 16
    df_inv.to_csv(args.out_dir / "reconstructed_slide_invariants.csv", index=False)

    # 3. Parse Table S2 (mmc3.xlsx) and Table S3 (mmc4.xlsx)
    _, s2_rows = read_xlsx_sheet(args.supp_dir / "mmc3.xlsx", 0)
    s2_ds, s2_gee, mode = [], [], None
    for r in s2_rows:
        c0 = clean_str(r[0]) if r else ""
        if c0 == "Cap":
            mode = "ds"
            continue
        if c0 == "Stratum" and len(r) >= 8 and clean_str(r[1]) == "beta":
            mode = "gee"
            continue
        if mode == "ds" and c0.isdigit():
            s2_ds.append({
                "cap_rois_per_patient": int(c0), "stratum": clean_str(r[1]),
                "n_Sensitive": int(float(r[2])), "n_Resistant": int(float(r[3])),
                "median_p": round(float(r[4]), 5), "IQR_low": round(float(r[5]), 5),
                "IQR_high": round(float(r[6]), 5), "pct_sig": round(float(r[7]), 2),
            })
        elif mode == "gee" and c0 in ("Total", "HER2 positive"):
            s2_gee.append({
                "stratum": c0, "beta": round(float(r[1]), 4),
                "SE_robust": round(float(r[2]), 4), "p_robust": round(float(r[3]), 4),
                "SE_MD": round(float(r[4]), 4), "p_MD": round(float(r[5]), 4),
                "working_corr": round(float(r[6]), 4), "n_clusters": int(float(r[7])),
            })

    _, s3_rows = read_xlsx_sheet(args.supp_dir / "mmc4.xlsx", 0)
    s3_hdr = [clean_str(x) for x in s3_rows[1]]
    s3_df = pd.DataFrame(s3_rows[2:], columns=s3_hdr)
    for num_c in ("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"):
        s3_df[num_c] = pd.to_numeric(s3_df[num_c], errors="coerce")
    s3_df["HER2 IHC"] = s3_df["HER2 IHC"].astype(str).str.strip()
    assert len(s3_df) == 36170, f"Expected 36,170 rows in mmc4.xlsx, got {len(s3_df)}"

    s3_strata_summary = {}
    for st_name, grp in s3_df.groupby("HER2 IHC"):
        s3_strata_summary[st_name] = {
            "n_genes": int(len(grp)),
            "n_adj_p_lt_005": int((grp["adj.P.Val"] < 0.05).sum()),
            "n_adj_p_lt_010": int((grp["adj.P.Val"] < 0.10).sum()),
            "n_p_lt_005": int((grp["P.Value"] < 0.05).sum()),
            "min_adj_p": round(float(grp["adj.P.Val"].min()), 6),
        }

    s3_comp_rows = []
    for g in ("ERBB2", "GRB7", "AREG", "EGFR", "CTSB", "CTSL", "TACSTD2", "MKI67"):
        for st_name in sorted(s3_df["HER2 IHC"].unique()):
            hit = s3_df[(s3_df["GeneID"] == g) & (s3_df["HER2 IHC"] == st_name)]
            if len(hit) == 1:
                hr = hit.iloc[0]
                s3_lfc = round(float(hr["logFC"]), 4)
                s3_ave = round(float(hr["AveExpr"]), 4)
                s3_p = round(float(hr["P.Value"]), 6)
                s3_adjp = round(float(hr["adj.P.Val"]), 6)
            else:
                s3_lfc = s3_ave = s3_p = s3_adjp = "no comparable number"
            s3_comp_rows.append({
                "gene": g,
                "ensembl_id": ANCHOR_GENES[g],
                "s3_her2_stratum": st_name,
                "s3_sign_convention": "Resistant minus Sensitive (Sensitive is reference; logFC > 0 is higher in Resistant)",
                "s3_contrast": "Paper Table S3: Resistant vs Sensitive (limma cancer pseudobulk across all specimens, not paired pre-vs-post within one patient)",
                "s3_logFC": s3_lfc,
                "s3_AveExpr": s3_ave,
                "s3_P_Value": s3_p,
                "s3_adj_P_Val": s3_adjp,
                "ours_breast_B02_pre_sens_cpm": None,
                "ours_breast_P6_post_res_mean_cpm": None,
                "ours_breast_B10_pre_res_cpm": None,
                "ours_breast_P6_log2fc_post_vs_pre": None,
                "ours_all_her2pos_log2fc_post_vs_pre_n4v3": None,
                "ours_indep_her2pos_log2fc_post_vs_pre_n3v2": None,
                "reproducibility_level_note": "Related contrast (not identical design: S3 pools all specimens Resistant vs Sensitive including shared slides B13-B16)",
            })
    pd.DataFrame(s3_comp_rows).to_csv(args.out_dir / "control_paper_s2_s3_comparison.csv", index=False)

    s2_s3_json = {
        "table_s2_mihc_downsampling": s2_ds,
        "table_s2_mihc_gee": s2_gee,
        "table_s2_takeaway": "Authors' Table S2 is for mIHC ROIs (not Visium), confirming patients as the clustering unit (GEE robust p=0.124 across 10 clusters Total; p=0.437 across 7 clusters HER2-positive).",
        "table_s3_total_rows": int(len(s3_df)),
        "table_s3_sign_convention": "Resistant minus Sensitive (Sensitive is the reference group; logFC > 0 indicates higher expression in Resistant, verified in authors' 9_pseudobulk_cancer_decoupler.R).",
        "table_s3_strata_summary": s3_strata_summary,
    }
    (args.out_dir / "control_paper_s2_s3_comparison.json").write_text(json.dumps(s2_s3_json, indent=2) + "\n", encoding="utf-8")

    # 4. Authors' workflow coverage table (Notebooks 1-11 + Space Ranger upstream)
    coverage_rows = [
        {"stage_id": "0_SpaceRanger", "authors_notebook_or_step": "Upstream 10x Space Ranger 3.0.1 count (Zenodo deposit)", "status": "run with our substitute", "scope_covered": "Patient 6 triplet (B02, B03, B04)", "reason_or_missing_input": "Reconstructed 100% of FASTQ read pairs via bamtofastq v1.4.1 and reran Space Ranger 4.1.0 in CytAssist-only mode; full-resolution microscope H&E TIFF and manual Loupe alignment JSON are absent from Zenodo."},
        {"stage_id": "1_QC_Filtering", "authors_notebook_or_step": "1_Quality control and filtering.ipynb (8 um >=10 UMI filtering & QC curves)", "status": "run as authors did", "scope_covered": "All 11 passing single-specimen slides (B01-B04, B06-B12) + B05 QC-fail audit", "reason_or_missing_input": "Exact 8 um filtering (>=10 & >10 sensitivity + 8 vs 16 um scale check); B13-B16 multi-specimen core_name is absent from the deposit (spatial link indeterminate)."},
        {"stage_id": "2_Fragment_Seg", "authors_notebook_or_step": "2_Tissue fragment and segmentation.ipynb (Portrai curvsplit + manual curation)", "status": "run with our substitute", "scope_covered": "All 11 passing single-specimen slides", "reason_or_missing_input": "Proprietary Portrai Inc. curvsplit package and authors' manually curated fragment labels are not distributed; substituted coordinate-only HDBSCAN conservative + curvature-split candidate pieces (matched Table S1 count in 3/11 slides)."},
        {"stage_id": "3_TACCO_Median", "authors_notebook_or_step": "3_median_filtering.ipynb & processing.py (TACCO Wu reference + 3x3 median smoothing)", "status": "run as authors did", "scope_covered": "All 11 passing single-specimen slides (8 um; plus 16 um on Patient 6)", "reason_or_missing_input": "Ran TACCO 0.3.0 against verified Wu et al. GSE176078 reference + 3x3 median spatial smoothing, preserving both raw and smoothed probabilities."},
        {"stage_id": "4_ERBB2_Autocorr", "authors_notebook_or_step": "4_Cancer_area_detection_and_Spatial_autocorrelation.ipynb (ERBB2 Moran's I & Geary's C)", "status": "run with our substitute", "scope_covered": "All 11 passing single-specimen slides (per candidate piece)", "reason_or_missing_input": "Computed 8-connected Moran's I and Geary's C (199 permutations, seed 800) on our coordinate-only candidate pieces because authors' fragment boundaries are absent."},
        {"stage_id": "5_Cancer_Vessel", "authors_notebook_or_step": "5_Calculate the cancer vessel diatance.ipynb (KD-tree tumour-to-vessel-edge distance)", "status": "run with our substitute", "scope_covered": "All 11 passing single-specimen slides (within candidate pieces)", "reason_or_missing_input": "Computed KD-tree tumour-to-vessel-edge distances strictly within candidate pieces across fixed raw and 3x3-smooth Otsu thresholds."},
        {"stage_id": "6_55um_Fragments", "authors_notebook_or_step": "6_Tissue fragment and segmentation.ipynb (55 um pseudo-Visium fragment assignment)", "status": "run with our substitute", "scope_covered": "All 11 passing single-specimen slides (56 um 7x7 grid aggregation)", "reason_or_missing_input": "Used exact 7x7 aggregation of 8 um bins (56 um) as a transparent substitute; authors' PBPK 55 um fragment files are absent."},
        {"stage_id": "7_STopover", "authors_notebook_or_step": "7_stopover_pseudovisium.ipynb (STopover topological ERBB2-cathepsin colocalization)", "status": "run with our substitute", "scope_covered": "All 11 passing single-specimen slides (8 um, 16 um, 56 um co-detection/Jaccard/Spearman)", "reason_or_missing_input": "Substituted multi-scale (8/16/56 um) co-positivity, conditional P(cathepsin+|ERBB2+), Jaccard, and Spearman metrics instead of installing external STopover."},
        {"stage_id": "8_PBPK_Model", "authors_notebook_or_step": "8_PBPK_55um.ipynb & Generate_55um_pseudovisium.py (Portrai pbpk_st / TME-PK PDE simulation)", "status": "not run", "scope_covered": "None", "reason_or_missing_input": "Proprietary Portrai Inc. pbpk_st (PBPKSimulation_ADC / TME-PK) software is not publicly distributed."},
        {"stage_id": "9_DE_PROGENy", "authors_notebook_or_step": "9_pseudobulk_cancer_decoupler.R (limma DE Resistant vs Sensitive + decoupleR PROGENy MLM)", "status": "run with our substitute", "scope_covered": "All 11 passing single-specimen slides (raw-count pseudobulk + PROGENy MLM)", "reason_or_missing_input": "Ran Ensembl-keyed raw-count tumour-rich pseudobulks + PROGENy 14-pathway MLM on 11 single-specimen slides; limma across all 18 passing specimens cannot be matched identically because B13-B16 lack core_name (all resistant HER2-low specimens sit on B13-B15)."},
        {"stage_id": "10_COMMOT_LR", "authors_notebook_or_step": "10_commot.ipynb & 10_commat_rra_result.R (COMMOT peritumoral L-R optimal transport + RRA)", "status": "run with our substitute", "scope_covered": "All 11 passing single-specimen slides (curated descriptive L-R 8-neighbour effect-size scan)", "reason_or_missing_input": "COMMOT optimal-transport & CellChatDB RRA not installed; substituted descriptive 8-neighbour spatial correlation & tumour-rich CPM effect-size scan (no p-values, no verdict column)."},
        {"stage_id": "11_GEE_Stats", "authors_notebook_or_step": "11_statistical_anslysis.ipynb (GEE exchangeable working correlation across fragments)", "status": "not run", "scope_covered": "Descriptive patient-level summaries reported instead", "reason_or_missing_input": "Authors' fragment definitions and shared-slide B13-B16 core_name assignments are absent; with only 7 HER2+ single-specimen patient-timepoints (n=4 vs n=3), small-N patient-level summaries and exact MWU reference ranks are reported descriptively rather than GEE."},
    ]
    pd.DataFrame(coverage_rows).to_csv(args.out_dir / "authors_workflow_coverage.csv", index=False)

    # 5. Input-difference ledger (INP-01..INP-08 defined here)
    ledger_rows = [
        {"item_id": "INP-01", "category": "Software version", "authors_input_or_setting": "Space Ranger 3.0.1", "our_input_or_setting": "Space Ranger 4.1.0", "impact_on_outputs": "delta=0.0 on all read/probe-mapping metrics; +0.0020 to +0.0023 Valid Barcodes lift (+0.22% to +0.25% relative) consistent with a barcode-correction change, alongside +0.23% to +0.27% uniform raw UMI increase; 3-4 sig-fig biological fold-change parity."},
        {"item_id": "INP-02", "category": "Microscope image", "authors_input_or_setting": "Full-res 200x H&E TIFF (e.g. P-1S-R-3K-B02-54-DH_200x.tif)", "our_input_or_setting": "Absent from Zenodo; used deposited spatial/cytassist_image.tiff + tissue_hires/lowres_image.png", "impact_on_outputs": "Space Ranger 4.1.0 rerun executed in CytAssist-only mode; unfiltered raw_feature_bc_matrix counts are 100% independent of image registration."},
        {"item_id": "INP-03", "category": "Tissue alignment", "authors_input_or_setting": "Manual Loupe alignment JSON (marked 100% of 702,244 bins in-tissue on B02-B04)", "our_input_or_setting": "Absent from Zenodo; automatic CytAssist mask in 4.1.0", "impact_on_outputs": "Automatic mask selects 42%-72% of grid bins (retaining 96.4%-97.9% of raw UMI mass); decoupled via matched-denominator comparisons."},
        {"item_id": "INP-04", "category": "Fragment boundaries", "authors_input_or_setting": "Proprietary Portrai curvsplit + manual curation (Table S1 fragment counts)", "our_input_or_setting": "Coordinate-only HDBSCAN conservative + curvature-split candidate pieces", "impact_on_outputs": "Matches Table S1 fragment count in 3 of 11 single-specimen slides; touching cores merge under coordinate-only clustering."},
        {"item_id": "INP-05", "category": "Shared-slide core mapping", "authors_input_or_setting": "core_name column mapping 8 specimens onto slides B13, B14, B15, B16", "our_input_or_setting": "Absent from Zenodo deposit (verified empirically across B13-B16 metadata and archive members)", "impact_on_outputs": "Spatial region assignment on B13-B16 is indeterminate; excludes all resistant HER2-low specimens from single-specimen spatial analysis."},
        {"item_id": "INP-06", "category": "PBPK software", "authors_input_or_setting": "Proprietary Portrai pbpk_st (TME-PK PDE simulator)", "our_input_or_setting": "Not publicly distributed", "impact_on_outputs": "Step 8 payload diffusion simulation cannot be executed."},
        {"item_id": "INP-07", "category": "scRNA-seq & PROGENy refs", "authors_input_or_setting": "Wu et al. GSE176078 breast atlas + decoupleR PROGENy top-500 weights", "our_input_or_setting": "Identical verified GSE176078 h5ad (100,064 cells) + verified frozen progeny.csv (7,000 rows)", "impact_on_outputs": "Exact reference match (0 input discrepancy)."},
        {"item_id": "INP-08", "category": "Clinical metadata", "authors_input_or_setting": "data/clinical.csv (Supplementary Data 1 / Table S1)", "our_input_or_setting": "Parsed directly from SUPP/mmc2.xlsx (20 specimens) + SUPP/mmc3.xlsx + SUPP/mmc4.xlsx", "impact_on_outputs": "Exact match to published clinical table; preserves all covariates (Site, timing, intervening treatment, ER/PR/HER2 IHC/ISH/copy/ratio)."},
    ]
    pd.DataFrame(ledger_rows).to_csv(args.out_dir / "input_difference_ledger.csv", index=False)

    print(f"Level 1 complete: wrote 6 metadata/control tables to {args.out_dir}", flush=True)
    print("PASS 01_rebuild_specimen_table", flush=True)


if __name__ == "__main__":
    main()
