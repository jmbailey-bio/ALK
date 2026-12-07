"""Generate 300-DPI CSV-driven Figures 1-3 for the ALK Verified AI Target-Triage preprint."""

from pathlib import Path

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
    "xtick.color": "#1e293b",
    "ytick.color": "#1e293b",
    "text.color": "#0f172a",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})


def _parse_p(val) -> float:
    s = str(val).strip()
    if s.startswith("<"):
        return 0.0
    return float(s)


def make_figure1():
    """Figure 1: Open Targets 26.09 / DepMap 24Q4 Exon-20 Blindspot & Lineage Co-Dependencies (A) + 4-Cohort GEO RNA-Seq Heatmap (B)."""
    dm = pd.read_csv(BASE_DIR / "depmap_alk_codependencies.csv").set_index("gene")
    geo = pd.read_csv(BASE_DIR / "geo_alk_audit_results.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 6.1), gridspec_kw={"width_ratios": [1.08, 1.12]})
    fig.subplots_adjust(left=0.10, right=0.96, top=0.88, bottom=0.15, wspace=0.33)

    # Panel A: Bounded 0-100% essentiality rate across 3 ALK-driven strata vs Non-ALK Pan-Cancer background (N=1,189)
    panel_a_genes = [
        "ALK", "EML4", "SOS1", "GRB2", "PTPN11",
        "STAT3", "JUNB", "IRF4", "BATF3",
        "IRS2", "GAB1", "MYC", "MTOR",
    ]
    y = np.arange(len(panel_a_genes))[::-1]
    h = 0.25

    nb_vals = [float(dm.loc[g, "pct_ess_nb_dep"]) for g in panel_a_genes]
    alcl_vals = [float(dm.loc[g, "pct_ess_alcl"]) for g in panel_a_genes]
    nsclc_vals = [float(dm.loc[g, "pct_ess_nsclc_eml4"]) for g in panel_a_genes]
    bg_vals = [float(dm.loc[g, "pct_ess_nonalk_pan"]) for g in panel_a_genes]

    ax1.barh(y + h, nb_vals, height=h, color="#1d4ed8", edgecolor="white", linewidth=0.5, label="ALK-Dep Neuroblastoma (N = 7)")
    ax1.barh(y, alcl_vals, height=h, color="#dc2626", edgecolor="white", linewidth=0.5, label="NPM1–ALK ALCL (N = 7)")
    ax1.barh(y - h, nsclc_vals, height=h, color="#059669", edgecolor="white", linewidth=0.5, label="EML4–ALK NSCLC (N = 3)")
    # clip_on=False prevents left-axis clipping of near-0% pan-cancer diamonds (ALK 0.3%, BATF3 0.4%)
    ax1.scatter(bg_vals, y, marker="D", s=34, color="#0f172a", zorder=6, clip_on=False, label="Non-ALK Pan-Cancer Bg (N = 1,189)")

    # Highlight pan-essentiality controls & exon-20 blindspot
    ax1.axhspan(y[-1] - 0.48, y[-2] + 0.48, color="#f1f5f9", alpha=0.85, zorder=0)
    ax1.axhline(y[-2] + 0.50, color="#64748b", linestyle="--", linewidth=0.85)
    ax1.text(105.0, y[-2] + 0.57, "Pan-Essential Controls (below)", ha="right", va="bottom", fontsize=7.0, style="italic", color="#475569")

    # Clean callout for ALK 0% ALCL/NSCLC (100% false-negative rate) exon-20 guide blindspot
    ax1.annotate(
        "0% sensitivity (100% FNR): 13/13 guides\nupstream of Exon 20 (≥8.82 kb)",
        xy=(2.5, y[0] - 0.15), xytext=(20.0, y[0] - 0.48),
        fontsize=7.2, fontweight="bold", color="#b91c1c",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fef2f2", ec="#fca5a5", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=0.9),
    )

    ylabels = []
    for g in panel_a_genes:
        ce = bool(dm.loc[g, "is_depmap_common_essential"])
        ylabels.append(f"{g}†" if ce else g)
    ax1.set_yticks(y)
    ax1.set_yticklabels(ylabels, fontsize=8.8, fontweight="bold")
    ax1.set_xlim(0, 106)
    ax1.set_xticks([0, 20, 40, 60, 80, 100])
    ax1.set_xticklabels(["0%", "20%", "40%", "60%", "80%", "100%"], fontsize=8.5)
    ax1.set_xlabel("CRISPR Essentiality Rate (Chronos Gene Effect < −0.5; †Common Essential)", fontsize=8.4, fontweight="bold")
    ax1.set_title("A. Open Targets 26.09 / DepMap 24Q4 Essentiality & Guide Blindspot", fontsize=9.6, fontweight="bold", loc="left", pad=8)
    ax1.grid(axis="x", linestyle=":", alpha=0.5, color="#94a3b8")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="lower center", bbox_to_anchor=(0.48, -0.24), ncol=2, frameon=False, fontsize=7.5)

    # Panel B: 4-Cohort Empirical Bulk RNA-Seq Heatmap (6 flagship contrasts x 18 key genes) with zero-centered TwoSlopeNorm!
    contrasts = [
        ("H3122_TRI611_3h",          "H3122\nTRI-611\n(3 h glue)"),
        ("H2228_TRI611_3h",          "H2228\nTRI-611\n(3 h glue)"),
        ("H3122_NSG_Alec_2w",        "H3122\nAlectinib\n(2 wk vivo)"),
        ("NB1643_R1275Q_Lorla_48h",  "NB-1643\nLorlatinib\n(48 h R1275Q)"),
        ("COGN453_F1174L_Lorla_48h", "COG-N-453\nLorlatinib\n(48 h F1174L)"),
        ("JB6_ALCL_Criz_24h",        "JB6 ALCL\nCrizotinib\n(24 h NPM1–ALK)"),
    ]
    hm_genes = [
        "DUSP6", "SPRY4", "ETV5", "FOSL1",
        "MYC", "MYCN", "CCND1", "MKI67",
        "STAT3", "SOCS3", "CD274",
        "MCL1", "BCL2L1", "ERRFI1",
        "LDLR", "FASN",
        "RPL9", "HSPA8",
    ]
    lfc_map = {(r["contrast"], r["gene"]): float(r["log2fc"]) for _, r in geo.iterrows()}
    q_map = {(r["contrast"], r["gene"]): float(r["bh_fdr_within_contrast"]) for _, r in geo.iterrows()}

    mat = np.zeros((len(hm_genes), len(contrasts)))
    for i, g in enumerate(hm_genes):
        for j, (cid, _) in enumerate(contrasts):
            mat[i, j] = lfc_map.get((cid, g), np.nan)

    norm = TwoSlopeNorm(vmin=-4.0, vcenter=0.0, vmax=2.0)
    im = ax2.imshow(mat, cmap="RdBu_r", norm=norm, aspect="auto")
    for i, g in enumerate(hm_genes):
        for j, (cid, _) in enumerate(contrasts):
            val = mat[i, j]
            if np.isnan(val):
                continue
            q = q_map.get((cid, g), 1.0)
            star = "*" if q < 0.05 else ""
            txt_c = "white" if (val <= -2.0 or val >= 0.90) else "#0f172a"
            ax2.text(j, i, f"{val:+.2f}{star}", ha="center", va="center", fontsize=6.9, fontweight="bold" if star else "normal", color=txt_c)

    for sep in (3.5, 7.5, 10.5, 13.5, 15.5):
        ax2.axhline(sep, color="white", linewidth=1.6)

    ax2.set_xticks(range(len(contrasts)))
    ax2.set_xticklabels([lbl for _, lbl in contrasts], fontsize=7.5, fontweight="bold")
    ax2.set_yticks(range(len(hm_genes)))
    ax2.set_yticklabels(hm_genes, fontsize=8.3, fontweight="bold")
    ax2.set_title("B. Four-Cohort Human ALK+ Bulk RNA-Seq (log2FC; *BH-FDR q < 0.05)", fontsize=9.6, fontweight="bold", loc="left", pad=8)

    cbar = fig.colorbar(im, ax=ax2, fraction=0.042, pad=0.025, ticks=[-4, -3, -2, -1, 0, 1, 2])
    cbar.set_label("Empirical log2FC (Treated vs. Control; White = 0)", fontsize=8.0, fontweight="bold")
    cbar.ax.tick_params(labelsize=7.5)

    out = FIG_DIR / "Figure1_ALK_DepMap_and_GEO_Audit.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


def make_figure2():
    """Figure 2: Strictly NSCLC-Only Active-Comparator FAERS Forest Plot (A) & Strictly Disjoint Fisher DDIs (B)."""
    df = pd.read_csv(BASE_DIR / "faers_alk_results.csv")
    nsclc = df[(df["section"] == "disproportionality") & (df["cohort"] == "NSCLC_Only")]
    ddi = df[df["section"] == "ddi_fisher"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 6.2), gridspec_kw={"width_ratios": [1.06, 1.04]})
    fig.subplots_adjust(left=0.14, right=0.97, top=0.88, bottom=0.14, wspace=0.49)

    # Panel A: NSCLC_Only ROR forest across 7 signature AEs x 5 drugs (4 ALK TKIs + Osimertinib; Ceritinib in Table 3)
    ae_specs = [
        ("Hyperlipidemia",                 "Hyperlipidemia"),
        ("Psychiatric_Mood_Hallucination", "Psychiatric / Mood"),
        ("CNS_Cognitive_Speech",           "CNS Cognitive / Speech"),
        ("Weight_Gain_Edema",              "Weight Gain / Edema"),
        ("Hemolytic_Anemia",               "Hemolytic Anemia"),
        ("AV_Block_Bradycardia",           "AV Block / Bradycardia"),
        ("Myalgia_CPK_Rhabdomyolysis",     "Myalgia / CPK / Rhabdo"),
    ]
    drug_specs = [
        ("lorlatinib",  "Lorlatinib (3rd-Gen)", "#dc2626", "o", +0.28),
        ("alectinib",   "Alectinib (2nd-Gen)",  "#1d4ed8", "s", +0.14),
        ("brigatinib",  "Brigatinib (2nd-Gen)", "#d97706", "^",  0.00),
        ("crizotinib",  "Crizotinib (1st-Gen)", "#7c3aed", "D", -0.14),
        ("osimertinib", "Osimertinib (EGFR Ctrl)", "#64748b", "v", -0.28),
    ]

    ax1.axvline(1.0, color="#334155", linestyle="--", linewidth=1.0, zorder=1)
    y_centers = np.arange(len(ae_specs))[::-1]
    for i in range(len(ae_specs)):
        if i % 2 == 1:
            ax1.axhspan(y_centers[i] - 0.48, y_centers[i] + 0.48, color="#f8fafc", zorder=0)

    for dkey, dlbl, col, mk, dy in drug_specs:
        xs, ys, xlo, xhi = [], [], [], []
        for idx, (aekey, _) in enumerate(ae_specs):
            r = nsclc[(nsclc["drug"] == dkey) & (nsclc["ae"] == aekey)].iloc[0]
            ror = float(r["ror_or_or"])
            lo = float(r["ci_lo"])  # Unclamped lower CI
            hi = float(r["ci_hi"])
            xs.append(ror)
            ys.append(y_centers[idx] + dy)
            xlo.append(max(0.0, ror - lo))
            xhi.append(max(0.0, hi - ror))
        ax1.errorbar(
            xs, ys, xerr=[xlo, xhi], fmt=mk, color=col, ecolor=col,
            elinewidth=1.2, capsize=2.2, markersize=5.2, label=dlbl, zorder=4,
        )

    r_hl = nsclc[(nsclc["drug"] == "lorlatinib") & (nsclc["ae"] == "Hyperlipidemia")].iloc[0]
    ax1.text(float(r_hl["ci_lo"]) * 0.86, y_centers[0] + 0.28, f"ROR {float(r_hl['ror_or_or']):.1f} ({float(r_hl['pct']):.1f}%)",
             ha="right", va="center", fontsize=7.0, fontweight="bold", color="#b91c1c")
    r_ps = nsclc[(nsclc["drug"] == "lorlatinib") & (nsclc["ae"] == "Psychiatric_Mood_Hallucination")].iloc[0]
    ax1.text(float(r_ps["ci_hi"]) * 1.15, y_centers[1] + 0.28, f"ROR {float(r_ps['ror_or_or']):.1f} ({float(r_ps['pct']):.1f}%)",
             ha="left", va="center", fontsize=7.0, fontweight="bold", color="#b91c1c")
    r_ha = nsclc[(nsclc["drug"] == "alectinib") & (nsclc["ae"] == "Hemolytic_Anemia")].iloc[0]
    ax1.text(float(r_ha["ci_hi"]) * 1.15, y_centers[4] + 0.14, f"ROR {float(r_ha['ror_or_or']):.2f} ({float(r_ha['pct']):.2f}%)",
             ha="left", va="center", fontsize=7.0, fontweight="bold", color="#1d4ed8")

    ax1.set_xscale("log")
    ax1.set_xlim(0.025, 380)
    ax1.set_xticks([0.03, 0.1, 0.3, 1, 3, 10, 30, 100, 300])
    ax1.set_xticklabels(["0.03", "0.1", "0.3", "1", "3", "10", "30", "100", "300"], fontsize=7.9)
    ax1.set_yticks(y_centers)
    ax1.set_yticklabels([lbl for _, lbl in ae_specs], fontsize=8.5, fontweight="bold")
    n_nsclc_tot = int(nsclc["n_cohort_or_comp_n"].iloc[0])
    ax1.set_xlabel(f"Strictly NSCLC-Only Suspect ROR (95% CI, Log Scale; N = {n_nsclc_tot:,})", fontsize=8.5, fontweight="bold")
    ax1.set_title("A. Strictly NSCLC-Only Active-Comparator FAERS Signals", fontsize=9.8, fontweight="bold", loc="left", pad=8)
    ax1.grid(axis="x", linestyle=":", alpha=0.45, color="#94a3b8")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="lower center", bbox_to_anchor=(0.48, -0.24), ncol=3, frameon=False, fontsize=7.4)

    # Panel B: Strictly Disjoint (0-overlap) Fisher Real-World DDIs (NSCLC_Only primary, N = 128,595) — sorted by OR
    ddi_specs = [
        ("NSCLC_Only", "alectinib+Bradycardic_Agent",   "AV_Block_Bradycardia",       "Alectinib + Bradycardic → AV/Brady"),
        ("NSCLC_Only", "All_ALK+Bradycardic_Agent",     "AV_Block_Bradycardia",       "All ALK + Bradycardic → AV/Brady"),
        ("NSCLC_Only", "brigatinib+AntiHTN",            "Hypertension",               "Brigatinib + Anti-HTN → HTN"),
        ("NSCLC_Only", "lorlatinib+Any_Lipid_Drug",     "Myalgia_CPK_Rhabdomyolysis", "Lorlatinib + Lipid Drug → Myalgia/CPK"),
        ("NSCLC_Only", "All_ALK+Strong_CYP3A_Inh",      "ILD_Pneumonitis",            "All ALK + Strong CYP3A Inh → ILD"),
        ("NSCLC_Only", "crizotinib+Bradycardic_Agent",  "AV_Block_Bradycardia",       "Crizotinib + Bradycardic → AV/Brady"),
        ("NSCLC_Only", "alectinib+Steroid",             "CNS_Cognitive_Speech",       "Alectinib + Steroid → CNS (BM Ctrl)"),
        ("NSCLC_Only", "lorlatinib+CNS_Psychotropic",   "CNS_Cognitive_Speech",       "Lorlatinib + Psychotropic → CNS"),
        ("NSCLC_Only", "crizotinib+ICI",                "Hepatotoxicity_DILI",        "Crizotinib + ICI → Hepatotoxicity"),
        ("NSCLC_Only", "lorlatinib+Any_Lipid_Drug",     "Hepatotoxicity_DILI",        "Lorlatinib + Lipid Drug → DILI"),
        ("NSCLC_Only", "lorlatinib+CYP3A_Statin",       "Myalgia_CPK_Rhabdomyolysis", "Lorla + CYP3A vs Non-CYP Statin (NS)"),
    ]

    ax2.axvline(1.0, color="#334155", linestyle="--", linewidth=1.0, zorder=1)
    yd = np.arange(len(ddi_specs))[::-1]
    for idx, (coh, dname, aekey, lbl) in enumerate(ddi_specs):
        r = ddi[(ddi["cohort"] == coh) & (ddi["drug"] == dname) & (ddi["ae"] == aekey)].iloc[0]
        orr = float(r["ror_or_or"])
        lo = float(r["ci_lo"])
        hi = float(r["ci_hi"])
        pval = _parse_p(r["fisher_p"])
        sig = pval < 0.05
        col = "#dc2626" if (sig and orr >= 3.0) else ("#1d4ed8" if sig else "#64748b")
        ax2.errorbar(
            orr, yd[idx], xerr=[[max(0.0, orr - lo)], [max(0.0, hi - orr)]],
            fmt="o" if sig else "s", color=col, ecolor=col, elinewidth=1.6, capsize=3.0, markersize=6.0, zorder=4,
        )
        p_txt = "<1e-300" if str(r["fisher_p"]).startswith("<") else (f"p={pval:.1e}" if pval < 0.001 else f"p={pval:.3f}")
        ax2.text(
            min(hi, 32.0) * 1.12, yd[idx],
            f"OR {orr:.2f} ({p_txt})",
            va="center", ha="left", fontsize=7.2, fontweight="bold" if sig else "normal", color=col,
        )

    ax2.set_xscale("log")
    ax2.set_xlim(0.10, 125)
    ax2.set_xticks([0.2, 0.5, 1, 2, 5, 10, 25])
    ax2.set_xticklabels(["0.2", "0.5", "1", "2", "5", "10", "25"], fontsize=8.0)
    ax2.set_yticks(yd)
    ax2.set_yticklabels([x[3] for x in ddi_specs], fontsize=8.0, fontweight="bold")
    ax2.set_xlabel("Disjoint Two-Sided Fisher Odds Ratio (95% CI, NSCLC-Only)", fontsize=8.5, fontweight="bold")
    ax2.set_title("B. Strictly Disjoint (0-Overlap) Real-World Fisher DDIs", fontsize=9.8, fontweight="bold", loc="left", pad=8)
    ax2.grid(axis="x", linestyle=":", alpha=0.45, color="#94a3b8")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    p_hi = mpatches.Patch(color="#dc2626", label="Significant DDI (OR ≥ 3.0, p < 0.05)")
    p_md = mpatches.Patch(color="#1d4ed8", label="Significant DDI (OR 1.5–3.0, p < 0.05)")
    p_ns = mpatches.Patch(color="#64748b", label="Non-Significant Control (p ≥ 0.05)")
    ax2.legend(handles=[p_hi, p_md, p_ns], loc="lower center", bbox_to_anchor=(0.45, -0.24), ncol=2, frameon=False, fontsize=7.4)

    out = FIG_DIR / "Figure2_ALK_Stratified_FAERS_Forest_Plot.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


def make_figure3():
    """Figure 3: 3D G1202R/L1196M Atomic Steric Clearance Atlas (A) + RDKit TPSA vs cLogP & CNS/Peripheral Degrader Space (B)."""
    sasa = pd.read_csv(BASE_DIR / "alk_pdb_sasa_summary.csv")
    cand = pd.read_csv(BASE_DIR / "alk_protac_candidates.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.6, 5.9))
    fig.subplots_adjust(left=0.07, right=0.97, top=0.88, bottom=0.14, wspace=0.26)

    # Panel A: 3D Superposition Clash Map (d_Arg1202 vs d_Met1196 across all 10 ATP-site PDBs + 9XZG callout)
    atp = sasa[sasa["site_class"] != "Allosteric_Glue"].copy()
    glue = sasa[sasa["site_class"] == "Allosteric_Glue"].iloc[0]

    ax1.axvspan(0.4, 3.0, color="#fee2e2", alpha=0.45, zorder=0)
    ax1.axhspan(0.6, 3.0, color="#fee2e2", alpha=0.35, zorder=0)
    ax1.add_patch(mpatches.Rectangle((3.2, 3.2), 0.95, 0.95, facecolor="#dcfce7", edgecolor="#16a34a", linestyle="--", linewidth=1.0, alpha=0.65, zorder=1))
    ax1.axvline(3.0, color="#dc2626", linestyle=":", linewidth=1.0, zorder=2)
    ax1.axhline(3.0, color="#dc2626", linestyle=":", linewidth=1.0, zorder=2)
    ax1.text(3.675, 4.09, "Dual G1202R + L1196M\nClean Clearance Zone", ha="center", va="top", fontsize=7.4, fontweight="bold", color="#15803d")
    ax1.text(0.55, 0.72, "Severe Dual Steric Clash (< 3.0 Å)", ha="left", va="bottom", fontsize=7.5, fontweight="bold", color="#b91c1c")

    cls_colors = {
        "ATP_4thGen": "#16a34a",
        "ATP_3rdGen": "#2563eb",
        "ATP_2ndGen": "#d97706",
        "ATP_1stGen": "#64748b",
    }
    cls_labels = {
        "ATP_4thGen": "4th-Gen Macrocycle (NVL-655)",
        "ATP_3rdGen": "3rd-Gen Macrocycle (Lorlatinib)",
        "ATP_2ndGen": "2nd-Gen TKI (Alec/Brig/Ceri)",
        "ATP_1stGen": "1st-Gen TKI (Crizotinib)",
    }

    # Explicit collision-free label positions (ZERO crossings of red dotted lines x=3.0 or y=3.0!)
    abs_pos = {
        "9GBE": (3.64, 3.44, "center"),
        "4CLI": (2.44, 3.41, "right"),
        "5AA8": (2.46, 3.79, "center"),
        "3AOX": (1.66, 1.07, "left"),
        "6MX8": (1.84, 2.24, "left"),
        "4MKC": (2.56, 1.72, "right"),   # Placed cleanly left/below of x=3.0 dotted line!
        "2XP2": (0.94, 2.70, "left"),
        "2YFX": (1.14, 3.21, "left"),
    }
    short_names = {
        "9GBE": "9GBE NVL-655\n(3.53, 3.74 Å)",
        "4CLI": "4CLI Lorla WT (2.68, 3.35 Å)",
        "5AA8": "5AA8 Lorla\n(C1156Y/L1198F)",
        "3AOX": "3AOX Alectinib (1.56, 1.05 Å)",
        "6MX8": "6MX8 Brigatinib (1.73, 2.11 Å)",
        "4MKC": "4MKC Ceritinib (2.67, 2.03 Å)",
        "2XP2": "2XP2 Criz WT (0.85, 2.95 Å)",
        "2YFX": "2YFX Criz L1196M (1.05, 3.04 Å)",
    }

    seen_cls = set()
    for _, r in atp.iterrows():
        pid = r["pdb_id"]
        sc = r["site_class"]
        x = float(r["d_9GBE_Arg1202_clash_A"])
        y = float(r["d_9GBE_Met1196_clash_A"])
        sz = 130 if pid == "9GBE" else 75
        lbl = cls_labels[sc] if sc not in seen_cls else None
        seen_cls.add(sc)
        ax1.scatter(x, y, s=sz, color=cls_colors[sc], edgecolor="#0f172a", linewidth=0.9, label=lbl, zorder=5)
        if pid in ("4CLJ", "5A9U"):
            continue
        tx, ty, ha = abs_pos[pid]
        ax1.annotate(
            short_names[pid],
            xy=(x, y), xytext=(tx, ty),
            ha=ha, va="center", fontsize=7.0, fontweight="bold" if pid == "9GBE" else "normal",
            color="#15803d" if pid == "9GBE" else "#1e293b",
            arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.7),
            zorder=6,
        )

    # Clustered 4CLJ/5A9U label positioned cleanly BELOW y=3.0 & LEFT of x=3.0 with leader line to 4CLJ (2.67, 3.25)
    ax1.annotate(
        "4CLJ/5A9U Lorla\n(2.67–2.68, 3.25–3.40 Å)",
        xy=(2.67, 3.25), xytext=(2.88, 2.74),
        ha="right", va="center", fontsize=6.8, color="#1e3a8a",
        arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.7),
        zorder=6,
    )

    # Callout box for 9XZG Allosteric C-Lobe Glue TRI-611 (off-scale ~30 Å away)
    ax1.text(
        0.52, 4.08,
        f"Off-Scale ATP-Orthogonal Glue:\n9XZG TRI-611 (2.70 Å Cryo-EM, CRBN+ALK)\n"
        f"d(R1202)={float(glue['d_9GBE_Arg1202_clash_A']):.1f} Å, d(M1196)={float(glue['d_9GBE_Met1196_clash_A']):.1f} Å (sup.)\n"
        f"C-lobe Arg1382–Pro1390 (2.91 Å)",
        ha="left", va="top", fontsize=6.7, fontweight="bold", color="#4c1d95",
        bbox=dict(boxstyle="round,pad=0.30", fc="#f5f3ff", ec="#a78bfa", lw=1.0),
        zorder=6,
    )

    ax1.set_xlim(0.45, 4.18)
    ax1.set_ylim(0.65, 4.18)
    ax1.set_xlabel("Min Heavy-Atom Distance to 9GBE Arg1202 (G1202R) [Å]", fontsize=8.5, fontweight="bold")
    ax1.set_ylabel("Min Heavy-Atom Distance to 9GBE Met1196 (L1196M) [Å]", fontsize=8.5, fontweight="bold")
    ax1.set_title("A. 3D Atomic Compound-Mutant (G1202R/L1196M) Clearance Atlas", fontsize=9.6, fontweight="bold", loc="left", pad=8)
    ax1.grid(linestyle=":", alpha=0.45, color="#94a3b8")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="lower center", bbox_to_anchor=(0.48, -0.23), ncol=2, frameon=False, fontsize=7.4)

    # Panel B: RDKit Exact TPSA vs Crippen cLogP & CNS vs Peripheral Degrader Prioritization Map
    # Shrunk green Ro5 box x=[1.5, 4.95], y=[65, 125] strictly excludes Crizotinib (5.04) & Brigatinib (5.09)!
    ax2.add_patch(mpatches.Rectangle((1.5, 65), 3.45, 60, facecolor="#dcfce7", edgecolor="#16a34a", linestyle="--", linewidth=0.95, alpha=0.45, zorder=0))
    ax2.text(1.62, 68.5, "CNS-Penetrant Ro5 Zone\n(cLogP < 5.0, TPSA ≤ 125 Å²)", fontsize=7.0, fontweight="bold", color="#15803d")

    ax2.add_patch(mpatches.Rectangle((2.30, 154), 2.30, 56, facecolor="#dbeafe", edgecolor="#1d4ed8", linestyle="--", linewidth=0.95, alpha=0.48, zorder=0))
    ax2.text(2.40, 157.5, "Compact bRo5 CRBN\n(BasN = 0, MW < 800 Da)", fontsize=7.0, fontweight="bold", color="#1d4ed8")

    ax2.add_patch(mpatches.Rectangle((4.88, 186), 2.02, 46, facecolor="#f3e8ff", edgecolor="#7c3aed", linestyle="--", linewidth=0.95, alpha=0.45, zorder=0))
    ax2.text(6.82, 229.5, "Peripheral VHL Zone\n(TPSA ≥ 195 Å², HBD = 4)", ha="right", va="top", fontsize=7.0, fontweight="bold", color="#6d28d9")

    series_style = {
        "Ref 2026 Molecular Glue":       ("#7c3aed", "P", 130, "2026 Allosteric Glue (TRI-611)"),
        "Ref Clinical (FDA 4th-Gen)":    ("#16a34a", "*", 175, "4th-Gen Macrocycle (NVL-655)"),
        "Ref Clinical (FDA 3rd-Gen)":    ("#0284c7", "o", 85,  "FDA Clinical ALK TKIs"),
        "Ref Clinical (FDA 2nd-Gen)":    ("#0284c7", "o", 85,  None),
        "Ref Clinical (FDA 1st-Gen)":    ("#0284c7", "o", 85,  None),
        "Series 1 (4th-Gen NVL-655)":    ("#1d4ed8", "D", 120, "Series 1: NVL-655 PROTACs (BasN = 0)"),
        "Series 2 (3rd-Gen Lorlatinib)": ("#0d9488", "s", 95,  "Series 2: Lorlatinib PROTACs (BasN = 0)"),
        "Series 3 (2nd-Gen Brigatinib)": ("#dc2626", "^", 110, "Series 3: Brigatinib PROTACs (BasN = 2)"),
    }

    # Explicit absolute label placements guaranteeing ZERO collisions with dashed zone borders or markers!
    lbl_abs = {
        "NVL-655 / Neladalkib (9GBE)": (4.48, 91.5,  "right", True),
        "TRI-611 Glue (9XZG, 2026)":   (2.38, 134.5, "left",  True),   # Lifted cleanly above y=125 green border!
        "Lorlatinib (Ref, 4CLI)":      (2.96, 108.5, "left",  False),
        "Alectinib (Ref, 3AOX)":       (4.56, 70.5,  "right", False),
        "Brigatinib (Ref, 6MX8)":      (5.26, 91.5,  "left",  False),
        "Ceritinib (Ref, 4MKC)":       (6.52, 108.0, "left",  False),
        "Crizotinib (Ref, 2XP2)":      (5.22, 74.0,  "left",  False),
        "ALK-PROTAC-1 (NVL-CRBN)":     (3.60, 185.0, "right", True),   # Completely INSIDE blue box [2.30..4.60, 154..210]!
        "ALK-PROTAC-2 (NVL-VHL)":      (5.86, 208.5, "center", True),  # Completely INSIDE purple box [4.88..6.90, 186..232]!
        "ALK-PROTAC-3 (Lorla-CRBN)":   (2.92, 200.5, "left",  False),  # Completely INSIDE blue box!
        "ALK-PROTAC-4 (Lorla-VHL)":    (4.78, 223.5, "right", True),   # Completely LEFT of purple box border x=4.88!
        "ALK-PROTAC-5 (Brig-CRBN)":    (5.52, 169.5, "left",  True),   # Completely BELOW purple box & RIGHT of blue box!
        "ALK-PROTAC-6 (Brig-VHL)":     (7.88, 180.5, "right", True),   # Completely RIGHT of purple box border x=6.90!
    }
    short_c = {
        "NVL-655 / Neladalkib (9GBE)": "NVL-655",
        "TRI-611 Glue (9XZG, 2026)":   "TRI-611 Glue",
        "Lorlatinib (Ref, 4CLI)":      "Lorlatinib",
        "Alectinib (Ref, 3AOX)":       "Alectinib",
        "Brigatinib (Ref, 6MX8)":      "Brigatinib",
        "Ceritinib (Ref, 4MKC)":       "Ceritinib",
        "Crizotinib (Ref, 2XP2)":      "Crizotinib",
        "ALK-PROTAC-1 (NVL-CRBN)":     "PROTAC-1\n(NVL-CRBN, 787 Da)",
        "ALK-PROTAC-2 (NVL-VHL)":      "PROTAC-2\n(NVL-VHL, 889 Da)",
        "ALK-PROTAC-3 (Lorla-CRBN)":   "PROTAC-3 (Lorla-CRBN)",
        "ALK-PROTAC-4 (Lorla-VHL)":    "PROTAC-4\n(Lorla-VHL)",
        "ALK-PROTAC-5 (Brig-CRBN)":    "PROTAC-5 (Brig-CRBN)",
        "ALK-PROTAC-6 (Brig-VHL)":     "PROTAC-6\n(Brig-VHL, 1069 Da)",
    }

    added_lbls = set()
    for _, r in cand.iterrows():
        nm = r["name"]
        ser = r["series"]
        col, mk, sz, lg = series_style[ser]
        use_lg = lg if (lg and lg not in added_lbls) else None
        if use_lg:
            added_lbls.add(use_lg)
        x = float(r["clogp"])
        y = float(r["tpsa"])
        ax2.scatter(x, y, s=sz, c=col, marker=mk, edgecolor="#0f172a", linewidth=0.85, label=use_lg, zorder=5)
        tx, ty, ha, use_arr = lbl_abs[nm]
        ax2.annotate(
            short_c[nm], xy=(x, y), xytext=(tx, ty),
            ha=ha, va="center", fontsize=6.8,
            fontweight="bold" if ("PROTAC-1" in nm or "PROTAC-2" in nm or "NVL-655" in nm or "TRI-611" in nm) else "normal",
            color=col if ("PROTAC-1" in nm or "PROTAC-2" in nm or "TRI-611" in nm) else "#1e293b",
            arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.65) if use_arr else None,
            zorder=6,
        )

    ax2.set_xlim(1.5, 8.0)
    ax2.set_ylim(58, 240)
    ax2.set_xlabel("RDKit Exact Crippen cLogP", fontsize=8.5, fontweight="bold")
    ax2.set_ylabel("RDKit Topological Polar Surface Area (TPSA, Å²)", fontsize=8.5, fontweight="bold")
    ax2.set_title("B. RDKit Physicochemical Space & CNS vs. Peripheral Degrader Map", fontsize=9.6, fontweight="bold", loc="left", pad=8)
    ax2.grid(linestyle=":", alpha=0.45, color="#94a3b8")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="lower center", bbox_to_anchor=(0.48, -0.24), ncol=2, frameon=False, fontsize=7.2)

    out = FIG_DIR / "Figure3_ALK_3D_Resistance_and_Degrader_Map.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


def main():
    make_figure1()
    make_figure2()
    make_figure3()


if __name__ == "__main__":
    main()
