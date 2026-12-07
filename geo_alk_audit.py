"""Four-cohort human ALK+ bulk RNA-seq & CellGemma empirical perturbation audit (NSCLC TRI-611 degrader, NSCLC in vivo alectinib, NB in vivo lorlatinib/crizotinib, ALCL crizotinib)."""

import csv
import gzip
import json
import ssl
import tarfile
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "geo"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
TRACKED_CELLGEMMA = BASE_DIR / "cellgemma_alk_predictions.json"
PHASE1_CACHE = BASE_DIR / ".cache" / "phase1_mcp_summary.json"

GEO_URLS = {
    "GSE329452_TPM_values.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE329nnn/GSE329452/suppl/GSE329452_TPM_values.csv.gz",
    "GSE296572_fpkm_hg38.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE296nnn/GSE296572/suppl/GSE296572_fpkm_hg38.txt.gz",
    "GSE273349_raw_counts.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE273nnn/GSE273349/suppl/GSE273349_raw_counts.txt.gz",
    "GSE212071_RAW.tar": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE212nnn/GSE212071/suppl/GSE212071_RAW.tar",
}

# Curated 69-gene panel spanning:
#  - Canonical ALK/MAPK/ETS/Cell-cycle/STAT3/MYCN signaling & bypass RTKs
#  - Apoptosis/survival & adaptive stress/lipogenesis genes
#  - Every major CellGemma top-up / top-down prediction across all 5 cached runs (including RPL/RPS & MT-OXPHOS)
AUDIT_GENES = [
    # Primary ALK / Fusion / Core Proximal Signaling
    "ALK", "EML4", "SHC1", "PTPN11", "GRB2", "GAB1", "IRS2", "STAT3",
    # Canonical MAPK / ETS / Immediate-Early / Cell-Cycle Axis
    "DUSP6", "DUSP4", "ETV5", "ETV4", "ETV1", "SPRY2", "SPRY4", "FOSL1", "EGR1", "IER3",
    "MYC", "MYCN", "CCND1", "CDK4", "CCNB2", "CDKN1B", "MKI67", "TOP2A",
    # ALCL Core Transcriptional Regulatory Circuitry & Immune Checkpoint
    "IRF4", "JUNB", "BATF3", "SOCS3", "IL2RA", "CD274",
    # RTK / EMT / Persister Bypass & Survival
    "EGFR", "MET", "ERBB3", "AXL", "IGF1R", "ERRFI1", "AREG", "EREG",
    "VIM", "CDH1", "TXNIP", "BCL2", "BCL2L1", "MCL1", "BCL2L11",
    # Metabolic / Lipogenesis / Stress / Autophagy (CellGemma alectinib/PROTAC claims)
    "ATF4", "DDIT4", "SQSTM1", "FASN", "LDLR", "FADS2", "GPX4",
    # Ribosomal / Chaperone / OXPHOS Hallucination Audit Controls (CellGemma lorlatinib/alectinib/CRISPR/PROTAC)
    "RPL9", "RPS17", "RPL3", "RPL37A", "RPS6", "HSPA8", "HSP90AB1", "NPM1", "ENO1",
    "MT-CYB", "MT-ND1", "MT-ND3", "MT-CO2", "MT-CO3", "MT-ATP6",
]
# Deduplicate preserving order
AUDIT_GENES = list(dict.fromkeys(AUDIT_GENES))

# Fallback Ensembl mappings for any gene absent in one annotation table
FALLBACK_ENSG_TO_SYM = {
    "ENSG00000171094": "ALK",
    "ENSG00000143924": "EML4",
    "ENSG00000136997": "MYC",
    "ENSG00000134323": "MYCN",
    "ENSG00000139318": "DUSP6",
    "ENSG00000120875": "DUSP4",
    "ENSG00000244405": "ETV5",
    "ENSG00000175832": "ETV4",
    "ENSG00000006468": "ETV1",
    "ENSG00000136158": "SPRY2",
    "ENSG00000187678": "SPRY4",
    "ENSG00000175592": "FOSL1",
    "ENSG00000120738": "EGR1",
    "ENSG00000137331": "IER3",
    "ENSG00000110092": "CCND1",
    "ENSG00000148773": "MKI67",
    "ENSG00000131747": "TOP2A",
    "ENSG00000198804": "MT-CO1",
    "ENSG00000198712": "MT-CO2",
    "ENSG00000198938": "MT-CO3",
    "ENSG00000198888": "MT-ND1",
    "ENSG00000198840": "MT-ND3",
    "ENSG00000198727": "MT-CYB",
    "ENSG00000198899": "MT-ATP6",
}


def make_ssl_context():
    try:
        import certifi
        return ssl.create_default_context(cafile=certifi.where())
    except Exception:
        return ssl.create_default_context()


SSL_CTX = make_ssl_context()


def ensure_file(fname: str) -> Path:
    p = CACHE_DIR / fname
    if not p.exists():
        req = urllib.request.Request(GEO_URLS[fname], headers={"User-Agent": "jmbailey-bio-alk/1.0"})
        with urllib.request.urlopen(req, timeout=90, context=SSL_CTX) as r:
            p.write_bytes(r.read())
    return p


def run_contrast(
    expr_df: pd.DataFrame,
    treated_cols: list[str],
    ctrl_cols: list[str],
    cohort_id: str,
    pmid: str,
    lineage: str,
    model: str,
    drug: str,
    duration: str,
    norm_method: str,
    contrast_id: str,
) -> list[dict]:
    rows = []
    pvals = []
    for gene in AUDIT_GENES:
        if gene not in expr_df.index:
            continue
        tr = expr_df.loc[gene, treated_cols].astype(float).values
        ct = expr_df.loc[gene, ctrl_cols].astype(float).values
        m_tr = float(np.mean(tr))
        m_ct = float(np.mean(ct))
        lfc = m_tr - m_ct
        if np.std(tr) == 0 and np.std(ct) == 0:
            pval = 1.0
        else:
            _, pval = ttest_ind(tr, ct, equal_var=False)
            if not np.isfinite(pval):
                pval = 1.0
        pvals.append(float(pval))
        rows.append({
            "cohort_gse": cohort_id,
            "pmid": pmid,
            "lineage": lineage,
            "model": model,
            "drug": drug,
            "exposure_duration": duration,
            "norm_method": norm_method,
            "contrast": contrast_id,
            "n_treated": len(treated_cols),
            "n_ctrl": len(ctrl_cols),
            "gene": gene,
            "mean_log2_ctrl": round(m_ct, 4),
            "mean_log2_treated": round(m_tr, 4),
            "log2fc": round(lfc, 4),
            "welch_p": float(pval),
        })
    if pvals:
        _, q_within, _, _ = multipletests(pvals, method="fdr_bh")
        for r, q in zip(rows, q_within):
            r["bh_fdr_within_contrast"] = float(q)
    return rows


def main():
    # 1. Load Cohort 1: GSE329452 (Aug 2026, Nature Oct 2026 PMID 42717093; n = 18 unique profiles)
    # Exact GSM->column mapping verified from GEO SOFT:
    #  X1-X3: SNU2535 DMSO; X4-X6: SNU2535 TRI-611 3 uM (3 h)
    #  X7-X9: NCI-H3122 DMSO; X10-X12: NCI-H3122 TRI-611 3 uM (3 h)
    #  X13-X15: NCI-H2228 DMSO; X16-X18: NCI-H2228 TRI-611 3 uM (3 h)
    df1_raw = pd.read_csv(ensure_file("GSE329452_TPM_values.csv.gz"))
    ensg_to_sym = dict(FALLBACK_ENSG_TO_SYM)
    for eid, gnm in zip(df1_raw["ID"].astype(str), df1_raw["Gene.name"].astype(str)):
        eid_clean = eid.split(".")[0]
        if gnm and gnm != "nan":
            ensg_to_sym[eid_clean] = gnm
    sample_cols_1 = [f"X{i}" for i in range(1, 19)]
    df1 = df1_raw.dropna(subset=["Gene.name"]).groupby("Gene.name")[sample_cols_1].sum()
    df1_log = np.log2(df1 + 1.0)

    # 2. Load Cohort 2: GSE296572 (Apr 2026, Nat Commun May 2026 PMID 42215447; n = 22 unique profiles)
    # Human-mapped hg38 FPKM from in vivo NCI-H3122 NSG & hHGF-NSG xenografts (2w & 6w alectinib)
    df2_raw = pd.read_csv(ensure_file("GSE296572_fpkm_hg38.txt.gz"), sep="\t")
    for eid, gnm in zip(df2_raw["gene_id"].astype(str), df2_raw["gene_name"].astype(str)):
        eid_clean = eid.split(".")[0]
        if gnm and gnm != "nan":
            ensg_to_sym.setdefault(eid_clean, gnm)
    sample_cols_2 = [
        "N_ctrl1", "N_ctrl2", "N_ctrl3", "N_ctrl4",
        "N_2W_A1", "N_2W_A2", "N_2W_A3", "N_2W_A4",
        "N_6W_A1", "N_6W_A2", "N_6W_A3", "N_6W_A4",
        "h_ctrl1", "h_ctrl2", "h_ctrl3",
        "h_2W_A1", "h_2W_A2", "h_2W_A3", "h_2W_A4",
        "h_6W_A1", "h_6W_A2", "h_6W_A3",
    ]
    df2 = df2_raw.dropna(subset=["gene_name"]).groupby("gene_name")[sample_cols_2].sum()
    df2_log = np.log2(df2 + 1.0)

    # 3. Load Cohort 3: GSE273349 (Jul 2024, Mol Cancer Ther Sep 2025 PMID 39907037; n = 20 unique profiles)
    # In vivo NB-1643 (ALK R1275Q CDX) and COG-N-453 (ALK F1174L PDX) treated 2 days (48 h) w/ lorlatinib or crizotinib
    df3_raw = pd.read_csv(ensure_file("GSE273349_raw_counts.txt.gz"), sep="\t", index_col=0)
    df3_cpm = df3_raw.div(df3_raw.sum(axis=0), axis=1) * 1e6
    df3_cpm["symbol"] = [ensg_to_sym.get(str(ix).split(".")[0], "") for ix in df3_cpm.index]
    df3 = df3_cpm[df3_cpm["symbol"] != ""].groupby("symbol").sum()
    df3_log = np.log2(df3 + 1.0)

    # 4. Load Cohort 4: GSE212071 (Aug 2022, PMID 38508140; n = 6 analyzed ALK+ JB6 ALCL profiles out of 12 series GSMs)
    # JB6 NPM1-ALK+ ALCL treated 24 h with 1 uM crizotinib vs DMSO (excluding 6 ALK-negative MAC2A ruxolitinib profiles)
    tar_p = ensure_file("GSE212071_RAW.tar")
    jb6_cols = {}
    with tarfile.open(tar_p, "r") as tf:
        for m in tf.getmembers():
            if "JB6_" in m.name and m.name.endswith(".counts.txt.gz"):
                short = m.name.split("_MWZ")[0].split("_", 1)[1] + "_" + m.name.split("_")[-1].split(".")[0]
                with gzip.open(tf.extractfile(m), "rt") as gz:
                    s = pd.read_csv(gz, sep="\t", header=None, names=["gene", "cnt"]).set_index("gene")["cnt"]
                jb6_cols[short] = s
    df4_raw = pd.DataFrame(jb6_cols)
    df4_raw = df4_raw[~df4_raw.index.astype(str).str.startswith("__")]
    df4_cpm = df4_raw.div(df4_raw.sum(axis=0), axis=1) * 1e6
    df4_log = np.log2(df4_cpm + 1.0)

    all_rows = []
    # Cohort 1 contrasts (3 h TRI-611 molecular glue degrader across 3 EML4-ALK NSCLC lines)
    all_rows += run_contrast(df1_log, ["X10", "X11", "X12"], ["X7", "X8", "X9"],
                             "GSE329452", "42717093", "EML4-ALK NSCLC", "NCI-H3122", "TRI-611 (3 uM ALK glue degrader)",
                             "3 h", "log2(TPM+1)", "H3122_TRI611_3h")
    all_rows += run_contrast(df1_log, ["X16", "X17", "X18"], ["X13", "X14", "X15"],
                             "GSE329452", "42717093", "EML4-ALK NSCLC", "NCI-H2228", "TRI-611 (3 uM ALK glue degrader)",
                             "3 h", "log2(TPM+1)", "H2228_TRI611_3h")
    all_rows += run_contrast(df1_log, ["X4", "X5", "X6"], ["X1", "X2", "X3"],
                             "GSE329452", "42717093", "EML4-ALK NSCLC", "SNU2535", "TRI-611 (3 uM ALK glue degrader)",
                             "3 h", "log2(TPM+1)", "SNU2535_TRI611_3h")

    # Cohort 2 contrasts (in vivo NCI-H3122 alectinib 2 wk & 6 wk in NSG and hHGF-NSG xenografts)
    all_rows += run_contrast(df2_log, ["N_2W_A1", "N_2W_A2", "N_2W_A3", "N_2W_A4"], ["N_ctrl1", "N_ctrl2", "N_ctrl3", "N_ctrl4"],
                             "GSE296572", "42215447", "EML4-ALK NSCLC (in vivo)", "NCI-H3122 NSG", "Alectinib",
                             "2 wk", "log2(FPKM+1)", "H3122_NSG_Alec_2w")
    all_rows += run_contrast(df2_log, ["N_6W_A1", "N_6W_A2", "N_6W_A3", "N_6W_A4"], ["N_ctrl1", "N_ctrl2", "N_ctrl3", "N_ctrl4"],
                             "GSE296572", "42215447", "EML4-ALK NSCLC (in vivo)", "NCI-H3122 NSG", "Alectinib",
                             "6 wk", "log2(FPKM+1)", "H3122_NSG_Alec_6w")
    all_rows += run_contrast(df2_log, ["h_2W_A1", "h_2W_A2", "h_2W_A3", "h_2W_A4"], ["h_ctrl1", "h_ctrl2", "h_ctrl3"],
                             "GSE296572", "42215447", "EML4-ALK NSCLC (in vivo)", "NCI-H3122 hHGF-NSG", "Alectinib (hHGF niche)",
                             "2 wk", "log2(FPKM+1)", "H3122_hHGF_Alec_2w")
    all_rows += run_contrast(df2_log, ["h_6W_A1", "h_6W_A2", "h_6W_A3"], ["h_ctrl1", "h_ctrl2", "h_ctrl3"],
                             "GSE296572", "42215447", "EML4-ALK NSCLC (in vivo)", "NCI-H3122 hHGF-NSG", "Alectinib (hHGF niche)",
                             "6 wk", "log2(FPKM+1)", "H3122_hHGF_Alec_6w")

    # Cohort 3 contrasts (in vivo NB-1643 ALK R1275Q CDX & COG-N-453 ALK F1174L PDX: lorlatinib vs crizotinib 48 h)
    all_rows += run_contrast(df3_log, ["NB1643_Lorlatinib_1", "NB1643_Lorlatinib_2", "NB1643_Lorlatinib_3", "NB1643_Lorlatinib_4"],
                             ["NB1643_Vehicle_1", "NB1643_Vehicle_2", "NB1643_Vehicle_3"],
                             "GSE273349", "39907037", "ALK-Mutant Neuroblastoma (in vivo)", "NB-1643 (R1275Q CDX)", "Lorlatinib",
                             "48 h (2 d)", "log2(CPM+1)", "NB1643_R1275Q_Lorla_48h")
    all_rows += run_contrast(df3_log, ["NB1643_Crizotinib_1", "NB1643_Crizotinib_2", "NB1643_Crizotinib_3"],
                             ["NB1643_Vehicle_1", "NB1643_Vehicle_2", "NB1643_Vehicle_3"],
                             "GSE273349", "39907037", "ALK-Mutant Neuroblastoma (in vivo)", "NB-1643 (R1275Q CDX)", "Crizotinib",
                             "48 h (2 d)", "log2(CPM+1)", "NB1643_R1275Q_Criz_48h")
    all_rows += run_contrast(df3_log, ["COG-N-453_Lorlatinib_1", "COG-N-453_Lorlatinib_2", "COG-N-453_Lorlatinib_3", "COG-N-453_Lorlatinib_4"],
                             ["COG-N-453_Vehicle_1", "COG-N-453_Vehicle_2", "COG-N-453_Vehicle_3"],
                             "GSE273349", "39907037", "ALK-Mutant Neuroblastoma (in vivo)", "COG-N-453 (F1174L PDX)", "Lorlatinib",
                             "48 h (2 d)", "log2(CPM+1)", "COGN453_F1174L_Lorla_48h")
    all_rows += run_contrast(df3_log, ["COG-N-453_Crizotinib_1", "COG-N-453_Crizotinib_2", "COG-N-453_Crizotinib_3"],
                             ["COG-N-453_Vehicle_1", "COG-N-453_Vehicle_2", "COG-N-453_Vehicle_3"],
                             "GSE273349", "39907037", "ALK-Mutant Neuroblastoma (in vivo)", "COG-N-453 (F1174L PDX)", "Crizotinib",
                             "48 h (2 d)", "log2(CPM+1)", "COGN453_F1174L_Criz_48h")

    # Cohort 4 contrast (in vitro JB6 NPM1-ALK ALCL: 1 uM crizotinib 24 h)
    all_rows += run_contrast(df4_log, ["JB6_Criz_1", "JB6_Criz_2", "JB6_Criz_3"], ["JB6_DMSO_1", "JB6_DMSO_2", "JB6_DMSO_3"],
                             "GSE212071", "38508140", "NPM1-ALK ALCL", "JB6", "Crizotinib (1 uM)",
                             "24 h", "log2(CPM+1)", "JB6_ALCL_Criz_24h")

    # Compute global BH-FDR across all tested (contrast, gene) pairs
    _, q_global, _, _ = multipletests([r["welch_p"] for r in all_rows], method="fdr_bh")
    for r, qg in zip(all_rows, q_global):
        r["welch_p"] = f"{r['welch_p']:.3e}"
        r["bh_fdr_within_contrast"] = f"{r['bh_fdr_within_contrast']:.3e}"
        r["bh_fdr_global"] = f"{qg:.3e}"

    out_csv = BASE_DIR / "geo_alk_audit_results.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)
    print(f"Saved {out_csv} ({len(all_rows)} contrast-gene rows across 12 contrasts; N = 66 analyzed ALK+ profiles / 72 total series GSMs)")

    # Build lookup (contrast, gene) -> log2fc
    lfc_map = {(r["contrast"], r["gene"]): r["log2fc"] for r in all_rows}
    q_map = {(r["contrast"], r["gene"]): float(r["bh_fdr_within_contrast"]) for r in all_rows}

    # Print key canonical gene summary across 6 flagship contrasts
    key_contrasts = [
        "H3122_TRI611_3h",
        "H2228_TRI611_3h",
        "H3122_NSG_Alec_2w",
        "NB1643_R1275Q_Lorla_48h",
        "COGN453_F1174L_Lorla_48h",
        "JB6_ALCL_Criz_24h",
    ]
    key_genes = [
        "DUSP6", "ETV5", "ETV4", "SPRY2", "SPRY4", "FOSL1", "EGR1", "MYC", "MYCN",
        "CCND1", "MKI67", "TOP2A", "CDK4", "CDKN1B", "STAT3", "SOCS3", "IRF4", "JUNB",
        "BATF3", "IL2RA", "CD274", "BCL2L1", "MCL1", "BCL2L11", "ERRFI1", "TXNIP",
        "VIM", "CDH1", "FASN", "LDLR", "ATF4", "DDIT4", "RPL9", "RPS17", "RPS6", "HSPA8", "HSP90AB1", "MT-CO2", "MT-ND1",
    ]
    print("\n=== KEY GENE LOG2FC MATRIX ACROSS 6 FLAGSHIP CONTRASTS ===")
    hdr = f"{'Gene':9s} | " + " | ".join(f"{c[:12]:>12s}" for c in key_contrasts)
    print(hdr)
    print("-" * len(hdr))
    for g in key_genes:
        vals = []
        for c in key_contrasts:
            v = lfc_map.get((c, g))
            q = q_map.get((c, g), 1.0)
            star = "*" if q < 0.05 else " "
            vals.append(f"{v:+11.2f}{star}" if v is not None else f"{'NA':>12s}")
        print(f"{g:9s} | " + " | ".join(vals))

    # Empirical CellGemma audit across all 5 cached runs (prefers tracked cellgemma_alk_predictions.json for fresh-checkout reproducibility)
    cg_source = TRACKED_CELLGEMMA if TRACKED_CELLGEMMA.exists() else PHASE1_CACHE
    if cg_source.exists():
        p1 = json.loads(cg_source.read_text(encoding="utf-8"))
        # Map each CellGemma perturbation to its best-matched empirical contrasts
        cg_eval_map = {
            "lorlatinib": ["NB1643_R1275Q_Lorla_48h", "COGN453_F1174L_Lorla_48h", "H3122_TRI611_3h"],
            "alectinib": ["H3122_NSG_Alec_2w", "H3122_NSG_Alec_6w", "H3122_hHGF_Alec_2w"],
            "brigatinib": ["H3122_TRI611_3h", "H3122_NSG_Alec_2w", "NB1643_R1275Q_Lorla_48h"],
            "ALK CRISPR KO": ["H3122_TRI611_3h", "NB1643_R1275Q_Lorla_48h", "JB6_ALCL_Criz_24h"],
            "ALK PROTAC degrader": ["H3122_TRI611_3h", "H2228_TRI611_3h", "SNU2535_TRI611_3h"],
        }
        # Evaluate on full matrices (df1_log, df2_log, df3_log, df4_log) so EVERY CellGemma predicted gene is audited!
        full_lfc = {}
        def calc_full(df_l, tr_c, ct_c, cid):
            diff = df_l[tr_c].mean(axis=1) - df_l[ct_c].mean(axis=1)
            full_lfc[cid] = diff.to_dict()

        calc_full(df1_log, ["X10", "X11", "X12"], ["X7", "X8", "X9"], "H3122_TRI611_3h")
        calc_full(df1_log, ["X16", "X17", "X18"], ["X13", "X14", "X15"], "H2228_TRI611_3h")
        calc_full(df1_log, ["X4", "X5", "X6"], ["X1", "X2", "X3"], "SNU2535_TRI611_3h")
        calc_full(df2_log, ["N_2W_A1", "N_2W_A2", "N_2W_A3", "N_2W_A4"], ["N_ctrl1", "N_ctrl2", "N_ctrl3", "N_ctrl4"], "H3122_NSG_Alec_2w")
        calc_full(df2_log, ["N_6W_A1", "N_6W_A2", "N_6W_A3", "N_6W_A4"], ["N_ctrl1", "N_ctrl2", "N_ctrl3", "N_ctrl4"], "H3122_NSG_Alec_6w")
        calc_full(df2_log, ["h_2W_A1", "h_2W_A2", "h_2W_A3", "h_2W_A4"], ["h_ctrl1", "h_ctrl2", "h_ctrl3"], "H3122_hHGF_Alec_2w")
        calc_full(df3_log, ["NB1643_Lorlatinib_1", "NB1643_Lorlatinib_2", "NB1643_Lorlatinib_3", "NB1643_Lorlatinib_4"], ["NB1643_Vehicle_1", "NB1643_Vehicle_2", "NB1643_Vehicle_3"], "NB1643_R1275Q_Lorla_48h")
        calc_full(df3_log, ["COG-N-453_Lorlatinib_1", "COG-N-453_Lorlatinib_2", "COG-N-453_Lorlatinib_3", "COG-N-453_Lorlatinib_4"], ["COG-N-453_Vehicle_1", "COG-N-453_Vehicle_2", "COG-N-453_Vehicle_3"], "COGN453_F1174L_Lorla_48h")
        calc_full(df4_log, ["JB6_Criz_1", "JB6_Criz_2", "JB6_Criz_3"], ["JB6_DMSO_1", "JB6_DMSO_2", "JB6_DMSO_3"], "JB6_ALCL_Criz_24h")

        cg_summary = []
        print("\n=== EMPIRICAL AUDIT OF ALL 5 CACHED CELLGEMMA RUNS (|log2FC| >= 0.25 threshold) ===")
        for run in p1["cellgemma_runs"]:
            pert = run["perturbation"]
            up_genes = run["top_up"]
            dn_genes = run["top_down"]
            for cid in cg_eval_map[pert]:
                mp = full_lfc[cid]
                n_eval, n_dir_match, n_sig_match, n_sig_invert = 0, 0, 0, 0
                inversions = []
                matches = []
                for g in up_genes:
                    if g in mp:
                        v = float(mp[g])
                        n_eval += 1
                        if v > 0: n_dir_match += 1
                        if v >= 0.25:
                            n_sig_match += 1
                            matches.append(f"+{g}({v:+.2f})")
                        elif v <= -0.25:
                            n_sig_invert += 1
                            inversions.append(f"pred+{g}/emp{v:+.2f}")
                for g in dn_genes:
                    if g in mp:
                        v = float(mp[g])
                        n_eval += 1
                        if v < 0: n_dir_match += 1
                        if v <= -0.25:
                            n_sig_match += 1
                            matches.append(f"-{g}({v:+.2f})")
                        elif v >= 0.25:
                            n_sig_invert += 1
                            inversions.append(f"pred-{g}/emp{v:+.2f}")
                rec = {
                    "perturbation": pert,
                    "benchmark_contrast": cid,
                    "n_evaluated": n_eval,
                    "n_sign_concordant": n_dir_match,
                    "pct_sign_concordant": round(100.0 * n_dir_match / n_eval, 1) if n_eval else 0.0,
                    "n_threshold_match_0p25": n_sig_match,
                    "n_threshold_invert_0p25": n_sig_invert,
                    "matches": matches,
                    "inversions": inversions,
                }
                cg_summary.append(rec)
                print(
                    f"  {pert:20s} vs {cid:24s} | sign={n_dir_match:2d}/{n_eval:2d} ({rec['pct_sign_concordant']:5.1f}%) | "
                    f"|LFC|>=0.25 match={n_sig_match:2d}, invert={n_sig_invert:2d} | inv={inversions[:4]}"
                )
        (CACHE_DIR / "cellgemma_vs_geo_audit.json").write_text(json.dumps(cg_summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
