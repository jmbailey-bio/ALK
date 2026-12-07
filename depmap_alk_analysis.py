"""Reproducible Broad DepMap 24Q4 CRISPR co-dependency, fusion-breakpoint sgRNA blindspot, and pan-essentiality control audit for ALK (ENSG00000171094)."""

import csv
import json
import math
import ssl
import statistics
import urllib.request
from pathlib import Path

import pandas as pd
from scipy.stats import mannwhitneyu

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "depmap"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

# Verified Ensembl IDs via Open Targets Platform GraphQL v4
GENES = {
    "ALK":    "ENSG00000171094",
    "EML4":   "ENSG00000143924",
    "NPM1":   "ENSG00000181163",
    "SHC1":   "ENSG00000160691",
    "PTPN11": "ENSG00000179295",
    "GRB2":   "ENSG00000177885",
    "GAB1":   "ENSG00000109458",
    "IRS1":   "ENSG00000169047",
    "IRS2":   "ENSG00000185950",
    "STAT3":  "ENSG00000168610",
    "MYCN":   "ENSG00000134323",
    "BCL2":   "ENSG00000171791",
    "BCL2L1": "ENSG00000171552",
    "MCL1":   "ENSG00000143384",
    "MYC":    "ENSG00000136997",
    "MTOR":   "ENSG00000198793",
    "PIK3CA": "ENSG00000121879",
    "AKT1":   "ENSG00000142208",
    "MAPK1":  "ENSG00000100030",
    "KRAS":   "ENSG00000133703",
    "SOS1":   "ENSG00000115904",
    "EGFR":   "ENSG00000146648",
    "MET":    "ENSG00000105976",
    "IGF1R":  "ENSG00000140443",
    "PTK2":   "ENSG00000169398",
    "YAP1":   "ENSG00000137693",
    "CDK4":   "ENSG00000135446",
    "IRF4":   "ENSG00000137265",
    "BATF3":  "ENSG00000123685",
    "JUNB":   "ENSG00000171223",
}

DEPMAP_24Q4_FILES = {
    "Model.csv": "https://ndownloader.figshare.com/files/51065297",
    "OmicsFusionFiltered.csv": "https://ndownloader.figshare.com/files/51065693",
    "OmicsSomaticMutationsMatrixHotspot.csv": "https://ndownloader.figshare.com/files/51065750",
    "AvanaGuideMap.csv": "https://ndownloader.figshare.com/files/51063575",
    "HumagneGuideMap.csv": "https://ndownloader.figshare.com/files/51065234",
    "KYGuideMap.csv": "https://ndownloader.figshare.com/files/51065258",
    "CRISPRInferredCommonEssentials.csv": "https://ndownloader.figshare.com/files/51064916",
}

# Canonical GRCh38 minus-strand exon-20 fusion junction coordinate in EML4--ALK and NPM1--ALK
ALK_EXON20_BREAKPOINT_GRCH38 = 29223528

OT_QUERY = """
query($id: String!) {
  target(ensemblId: $id) {
    approvedSymbol
    depMapEssentiality {
      tissueName
      screens {
        depmapId
        cellLineName
        diseaseFromSource
        geneEffect
        expression
      }
    }
  }
}
"""


def make_ssl_context():
    try:
        import certifi
        return ssl.create_default_context(cafile=certifi.where())
    except Exception:
        return ssl.create_default_context()


SSL_CTX = make_ssl_context()


def ensure_depmap_file(fname: str) -> Path:
    p = CACHE_DIR / fname
    if not p.exists():
        req = urllib.request.Request(DEPMAP_24Q4_FILES[fname], headers={"User-Agent": "jmbailey-bio-alk/1.0"})
        with urllib.request.urlopen(req, timeout=90, context=SSL_CTX) as r:
            p.write_bytes(r.read())
    return p


def ot_depmap_query(sym: str, ensg: str) -> list:
    cache_p = CACHE_DIR / f"{sym}_{ensg}.json"
    if cache_p.exists():
        return json.loads(cache_p.read_text(encoding="utf-8"))
    payload = json.dumps({"query": OT_QUERY, "variables": {"id": ensg}}).encode()
    req = urllib.request.Request(
        "https://api.platform.opentargets.org/api/v4/graphql",
        data=payload,
        headers={"Content-Type": "application/json", "User-Agent": "jmbailey-bio-alk/1.0"},
    )
    with urllib.request.urlopen(req, timeout=30, context=SSL_CTX) as r:
        t = json.loads(r.read().decode())["data"]["target"]
    assert t["approvedSymbol"] == sym, f"Open Targets symbol mismatch: expected {sym}, got {t['approvedSymbol']}"
    data = t["depMapEssentiality"] or []
    cache_p.write_text(json.dumps(data), encoding="utf-8")
    return data


def pearson(xs: list[float], ys: list[float]) -> float:
    n = len(xs)
    if n < 3:
        return 0.0
    mx, my = sum(xs) / n, sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
    return num / den if den else 0.0


def mwu_p(a: list[float], b: list[float]) -> float:
    if len(a) < 2 or len(b) < 2:
        return 1.0
    return float(mannwhitneyu(a, b, alternative="two-sided").pvalue)


def audit_sgrna_breakpoint() -> dict:
    """Verify exact GRCh38 alignment positions of all ALK (238) CRISPR guides across Avana, Humagne, and KY."""
    out = {"breakpoint_grch38": ALK_EXON20_BREAKPOINT_GRCH38, "libraries": {}, "total_guides": 0, "total_upstream_ecd": 0}
    for lib, fn in [("Avana", "AvanaGuideMap.csv"), ("Humagne", "HumagneGuideMap.csv"), ("KY", "KYGuideMap.csv")]:
        df = pd.read_csv(ensure_depmap_file(fn))
        sub = df[df["Gene"].astype(str).str.startswith("ALK (238)")]
        guides = []
        n_up = 0
        for _, r in sub.iterrows():
            al = str(r.get("GenomeAlignment", ""))
            pos = int(al.split("_")[1]) if "_" in al else 0
            upstream = pos > ALK_EXON20_BREAKPOINT_GRCH38
            if upstream:
                n_up += 1
            guides.append({
                "sgRNA": str(r["sgRNA"]),
                "alignment": al,
                "pos_grch38": pos,
                "kb_upstream_of_exon20": round((pos - ALK_EXON20_BREAKPOINT_GRCH38) / 1000.0, 2),
                "deleted_in_exon20_fusion": upstream,
            })
        out["libraries"][lib] = {"n_guides": len(guides), "n_upstream_ecd": n_up, "guides": guides}
        out["total_guides"] += len(guides)
        out["total_upstream_ecd"] += n_up
    return out


def main():
    # 1. Audit ALK exon-20 sgRNA blindspot
    sgrna_audit = audit_sgrna_breakpoint()
    print(
        f"ALK sgRNA Breakpoint Audit: {sgrna_audit['total_upstream_ecd']}/{sgrna_audit['total_guides']} "
        f"guides map upstream of exon-20 breakpoint chr2:{ALK_EXON20_BREAKPOINT_GRCH38} (minus strand)!"
    )

    # 2. Load DepMap 24Q4 metadata & common essentials
    models = pd.read_csv(ensure_depmap_file("Model.csv")).set_index("ModelID")
    fusions = pd.read_csv(ensure_depmap_file("OmicsFusionFiltered.csv"))
    hotspots = pd.read_csv(ensure_depmap_file("OmicsSomaticMutationsMatrixHotspot.csv"), index_col=0)
    ce_df = pd.read_csv(ensure_depmap_file("CRISPRInferredCommonEssentials.csv"))
    common_essentials = {str(x).split(" ")[0] for x in ce_df.iloc[:, 0].dropna()}

    # 3. Fetch CRISPR geneEffect scores for all 30 genes via Open Targets
    gene_scores = {}
    cell_meta = {}
    alk_expr = {}
    for sym, ensg in GENES.items():
        smap = {}
        for t in ot_depmap_query(sym, ensg):
            tname = t.get("tissueName") or ""
            for sc in t.get("screens") or []:
                ge = sc.get("geneEffect")
                if ge is None:
                    continue
                cid = sc["depmapId"]
                # Keep deterministic average if duplicate screen rows exist for same ModelID
                smap.setdefault(cid, []).append(float(ge))
                if sym == "ALK" and sc.get("expression") is not None:
                    alk_expr[cid] = float(sc["expression"])
                if cid not in cell_meta:
                    cell_meta[cid] = (
                        sc.get("cellLineName") or (models.loc[cid, "CellLineName"] if cid in models.index else ""),
                        tname,
                        sc.get("diseaseFromSource") or (models.loc[cid, "OncotreePrimaryDisease"] if cid in models.index else ""),
                    )
        gene_scores[sym] = {cid: sum(vs) / len(vs) for cid, vs in smap.items()}

    alk = gene_scores["ALK"]
    all_screened = sorted(alk.keys())

    # 4. Identify genomically stratified ALK cohorts
    npm1_alk_ids = sorted({
        mid for mid in fusions[fusions["FusionName"] == "NPM1--ALK"]["ModelID"].unique()
        if mid in alk and cell_meta[mid][2] == "Mature T and NK Neoplasms"
    })
    eml4_alk_nsclc_ids = sorted({
        mid for mid in fusions[fusions["FusionName"] == "EML4--ALK"]["ModelID"].unique()
        if mid in alk and "Non-Small Cell Lung" in cell_meta[mid][2]
    })
    eml4_alk_all_ids = sorted({
        mid for mid in fusions[fusions["FusionName"] == "EML4--ALK"]["ModelID"].unique()
        if mid in alk
    })
    nb_all_ids = sorted([c for c in all_screened if cell_meta[c][2] == "Neuroblastoma"])
    nb_alk_dep_ids = sorted([c for c in nb_all_ids if alk[c] < -0.5], key=lambda c: alk[c])
    nb_nondep_ids = sorted([c for c in nb_all_ids if alk[c] >= -0.5])

    alk_col = [c for c in hotspots.columns if c.startswith("ALK ")][0]
    alk_hotspot_nb_ids = sorted([
        mid for mid in hotspots[hotspots[alk_col] > 0].index
        if mid in alk and cell_meta[mid][2] == "Neuroblastoma"
    ])

    alk_canonical_driven = sorted(set(nb_alk_dep_ids) | set(npm1_alk_ids) | set(eml4_alk_nsclc_ids))
    non_alk_pancancer = sorted([c for c in all_screened if c not in set(alk_canonical_driven) and c not in set(eml4_alk_all_ids)])
    non_alk_lymphoid = sorted([c for c in all_screened if "lymphoid" in cell_meta[c][1].lower() and c not in set(npm1_alk_ids)])
    non_alk_nsclc = sorted([c for c in all_screened if "Non-Small Cell Lung" in cell_meta[c][2] and c not in set(eml4_alk_nsclc_ids)])

    print(f"Total screened unique ModelIDs with ALK score: {len(all_screened)}")
    print(f"Neuroblastoma screened: {len(nb_all_ids)} (ALK-dep < -0.5: {len(nb_alk_dep_ids)}; hotspot-mutated: {len(alk_hotspot_nb_ids)})")
    print(f"NPM1--ALK ALCL screened: {len(npm1_alk_ids)} ({[cell_meta[c][0] for c in npm1_alk_ids]})")
    print(f"EML4--ALK NSCLC screened: {len(eml4_alk_nsclc_ids)} ({[cell_meta[c][0] for c in eml4_alk_nsclc_ids]}; all EML4--ALK incl CRC: {len(eml4_alk_all_ids)})")
    print(f"Pooled canonical ALK-driven (NB-dep + NPM1-ALK ALCL + EML4-ALK NSCLC): {len(alk_canonical_driven)}")

    # 5. Compute lineage-stratified metrics + Mann-Whitney U pan-essentiality controls
    rows = []
    for sym in GENES:
        smap = gene_scores[sym]

        def stats_for(cids):
            vals = [smap[c] for c in cids if c in smap]
            n = len(vals)
            n_ess = sum(1 for v in vals if v < -0.5)
            pct = 100.0 * n_ess / n if n else 0.0
            med = statistics.median(vals) if vals else 0.0
            return vals, n, n_ess, round(pct, 1), round(med, 3)

        nb_dep_v, n_nbd, e_nbd, p_nbd, m_nbd = stats_for(nb_alk_dep_ids)
        nb_non_v, _, _, _, m_nbnon = stats_for(nb_nondep_ids)
        alcl_v, n_alcl, e_alcl, p_alcl, m_alcl = stats_for(npm1_alk_ids)
        lym_non_v, _, _, _, m_lymnon = stats_for(non_alk_lymphoid)
        nsclc_v, n_nsclc, e_nsclc, p_nsclc, m_nsclc = stats_for(eml4_alk_nsclc_ids)
        nsclc_non_v, _, _, _, m_nsclcnon = stats_for(non_alk_nsclc)
        pool_v, n_pool, e_pool, p_pool, m_pool = stats_for(alk_canonical_driven)
        pan_non_v, n_pannon, e_pannon, p_pannon, m_pannon = stats_for(non_alk_pancancer)

        c_nb = [c for c in nb_all_ids if c in smap]
        r_nb = pearson([alk[c] for c in c_nb], [smap[c] for c in c_nb])
        c_pan = [c for c in all_screened if c in smap]
        r_pan = pearson([alk[c] for c in c_pan], [smap[c] for c in c_pan])

        p_mwu_nb_vs_nb = mwu_p(nb_dep_v, nb_non_v)
        p_mwu_nb_vs_pan = mwu_p(nb_dep_v, pan_non_v)
        p_mwu_alcl_vs_lym = mwu_p(alcl_v, lym_non_v)
        p_mwu_alcl_vs_pan = mwu_p(alcl_v, pan_non_v)
        p_mwu_pool_vs_pan = mwu_p(pool_v, pan_non_v)

        is_ce = sym in common_essentials
        # Classify selectivity vs pan-essential background
        if sym == "ALK":
            cls = "Primary_Target_Exon20_Guide_Blindspot"
        elif (is_ce or p_pannon >= 50.0) and (m_pool - m_pannon <= -0.30 and p_mwu_pool_vs_pan < 0.01):
            cls = "Hyper_Essential_Above_PanBg"
        elif is_ce or p_pannon >= 50.0:
            cls = "Pan_Essential_Control"
        elif (m_alcl <= -0.5 and m_alcl - m_pannon <= -0.35 and p_mwu_alcl_vs_pan < 0.01) or (
            m_nbd <= -0.5 and m_nbd - m_pannon <= -0.35 and p_mwu_nb_vs_pan < 0.01
        ) or (m_nsclc <= -0.5 and m_nsclc - m_pannon <= -0.35):
            cls = "ALK_Lineage_Enriched"
        elif (m_pool - m_pannon <= -0.15 and p_mwu_pool_vs_pan < 0.05) or (m_nbd - m_nbnon <= -0.25 and p_mwu_nb_vs_nb < 0.05):
            cls = "ALK_Modestly_Enriched"
        else:
            cls = "Non_Selective_or_Bypass"

        rows.append({
            "gene": sym,
            "ensembl_id": GENES[sym],
            "dependency_class": cls,
            "is_depmap_common_essential": is_ce,
            "n_alk_driven_pooled": n_pool,
            "pct_ess_pooled": p_pool,
            "median_pooled": m_pool,
            "pct_ess_nonalk_pan": p_pannon,
            "median_nonalk_pan": m_pannon,
            "delta_med_pooled_vs_pan": round(m_pool - m_pannon, 3),
            "mwu_p_pooled_vs_pan": f"{p_mwu_pool_vs_pan:.3e}",
            "n_nb_dep": n_nbd,
            "pct_ess_nb_dep": p_nbd,
            "median_nb_dep": m_nbd,
            "median_nb_nondep": m_nbnon,
            "delta_med_nb_vs_nb": round(m_nbd - m_nbnon, 3),
            "mwu_p_nb_vs_nb": f"{p_mwu_nb_vs_nb:.3e}",
            "mwu_p_nb_vs_pan": f"{p_mwu_nb_vs_pan:.3e}",
            "r_neuroblastoma": round(r_nb, 3),
            "n_neuroblastoma": len(c_nb),
            "n_alcl_npm1_alk": n_alcl,
            "pct_ess_alcl": p_alcl,
            "median_alcl": m_alcl,
            "median_nonalk_lymphoid": m_lymnon,
            "delta_med_alcl_vs_pan": round(m_alcl - m_pannon, 3),
            "mwu_p_alcl_vs_lym": f"{p_mwu_alcl_vs_lym:.3e}",
            "mwu_p_alcl_vs_pan": f"{p_mwu_alcl_vs_pan:.3e}",
            "n_nsclc_eml4_alk": n_nsclc,
            "pct_ess_nsclc_eml4": p_nsclc,
            "median_nsclc_eml4": m_nsclc,
            "median_nonalk_nsclc": m_nsclcnon,
            "delta_med_nsclc_vs_pan": round(m_nsclc - m_pannon, 3),
            "r_pancancer": round(r_pan, 3),
            "n_pancancer": len(c_pan),
        })

    rows.sort(key=lambda r: (r["gene"] != "ALK", r["is_depmap_common_essential"], r["delta_med_pooled_vs_pan"]))

    out_csv = BASE_DIR / "depmap_alk_codependencies.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # Save detailed line-level JSON & sgRNA audit for downstream verification
    line_table = []
    for cohort_lbl, cids in [
        ("ALK_Dep_Neuroblastoma", nb_alk_dep_ids),
        ("NPM1_ALK_ALCL", npm1_alk_ids),
        ("EML4_ALK_NSCLC", eml4_alk_nsclc_ids),
        ("EML4_ALK_CRC", [c for c in eml4_alk_all_ids if c not in eml4_alk_nsclc_ids]),
    ]:
        for c in cids:
            entry = {
                "cohort": cohort_lbl,
                "depmapId": c,
                "cellLineName": cell_meta[c][0],
                "disease": cell_meta[c][2],
                "alk_expr_log2tpm": round(alk_expr[c], 3) if c in alk_expr else None,
            }
            for g in ["ALK", "EML4", "NPM1", "SOS1", "SHC1", "PTPN11", "GRB2", "GAB1", "IRS1", "IRS2", "STAT3", "MYCN", "BCL2", "BCL2L1", "MCL1", "BATF3", "IRF4", "JUNB", "MYC", "MTOR"]:
                entry[g] = round(gene_scores[g][c], 4) if c in gene_scores[g] else None
            line_table.append(entry)

    audit_json = {
        "counts": {
            "total_screened": len(all_screened),
            "neuroblastoma_total": len(nb_all_ids),
            "neuroblastoma_alk_dep": len(nb_alk_dep_ids),
            "neuroblastoma_alk_hotspot": len(alk_hotspot_nb_ids),
            "npm1_alk_alcl_screened": len(npm1_alk_ids),
            "eml4_alk_nsclc_screened": len(eml4_alk_nsclc_ids),
            "eml4_alk_all_screened": len(eml4_alk_all_ids),
            "pooled_canonical_alk_driven": len(alk_canonical_driven),
            "non_alk_pancancer": len(non_alk_pancancer),
            "non_alk_lymphoid": len(non_alk_lymphoid),
            "non_alk_nsclc": len(non_alk_nsclc),
        },
        "sgrna_breakpoint_audit": sgrna_audit,
        "alk_driven_lines": line_table,
    }
    (CACHE_DIR / "alk_depmap_audit_summary.json").write_text(json.dumps(audit_json, indent=2), encoding="utf-8")

    print(f"\nSaved {out_csv} ({len(rows)} genes)")
    print(f"{'Gene':7s} | {'CE':3s} | {'NB-dep(7)':11s} | {'ALCL(7)':11s} | {'NSCLC(3)':11s} | {'PanBg':9s} | {'dPool':7s} | {'pPool':9s} | {'rNB':6s} | Class")
    print("-" * 116)
    for r in rows:
        print(
            f"{r['gene']:7s} | {'YES' if r['is_depmap_common_essential'] else 'no ':3s} | "
            f"{r['median_nb_dep']:+6.3f}({r['pct_ess_nb_dep']:4.0f}%) | "
            f"{r['median_alcl']:+6.3f}({r['pct_ess_alcl']:4.0f}%) | "
            f"{r['median_nsclc_eml4']:+6.3f}({r['pct_ess_nsclc_eml4']:4.0f}%) | "
            f"{r['median_nonalk_pan']:+6.3f}   | {r['delta_med_pooled_vs_pan']:+7.3f} | "
            f"{r['mwu_p_pooled_vs_pan']:>9s} | {r['r_neuroblastoma']:+6.3f} | {r['dependency_class']}"
        )


if __name__ == "__main__":
    main()
