"""Compile ALK_Translational_Pharmacology_Preprint.md into a typeset 300-DPI preprint PDF."""

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "ALK_Translational_Pharmacology_Preprint.md"
PDF_PATH = BASE_DIR / "ALK_Translational_Pharmacology_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

FIGURE_CAPTIONS = {
    "figures/Figure1_ALK_DepMap_and_GEO_Audit.png": (
        "Figure 1. Open Targets 26.09 / Broad DepMap 24Q4 Exon-20 CRISPR Guide Blindspot, Lineage-Stratified Co-Dependencies, "
        "and Four-Cohort Human ALK+ RNA-Seq Audit. (A) CRISPR essentiality rates (Chronos geneEffect < −0.5; bounded 0–100% axis; "
        "† = DepMap Common Essential) across ALK-dependent neuroblastoma (N = 7), NPM1–ALK ALCL (N = 7), and EML4–ALK NSCLC "
        "(N = 3) versus non-ALK pan-cancer background (N = 1,189, C10 CRC and SCC-3 TFG–ALK excluded; black diamonds, unclipped), "
        "revealing the 100% false-negative rate (0% sensitivity) in ALCL/NSCLC driven by 13/13 ALK guide entries (Avana 4 + "
        "Humagne 4 incl. sgRNA2 + KY 5) mapping ≥8.817 kb upstream of exon 20 (chr2:29,223,528), variant-1 EML4 positive control "
        "(67%; misses exon-6 v3a/b SNU-2292), shared SOS1/GRB2/PTPN11† RAS-GEF signaling, ALCL-enriched STAT3/JUNB/BATF3 vs. "
        "lymphoid-shared IRF4, NSCLC-enriched GAB1, and pan-neuroblastoma IRS2 cleanly separated from pan-essential controls MYC† "
        "and MTOR†. (B) Zero-centered (TwoSlopeNorm, white = 0) empirical log2FC heatmap across four peer-reviewed human cohorts "
        "(N = 66 analyzed ALK+ profiles: GSE329452 3 h TRI-611 glue, GSE296572 in vivo 2 wk H3122 alectinib, GSE273349 in vivo "
        "~48 h NB-1643/COG-N-453 lorlatinib, and GSE212071 24 h JB6 ALCL crizotinib; *within-contrast BH-FDR q < 0.05), "
        "confirming conserved DUSP6/SPRY4/ETV5 and tumor-intrinsic LDLR/FASN suppression, adaptive in vivo BCL2L1 (+0.96*) "
        "upregulation and ERRFI1 (−2.60*) downregulation, acute MKI67 transcript uptick, and CellGemma controls (RPL9, HSPA8)."
    ),
    "figures/Figure2_ALK_Stratified_FAERS_Forest_Plot.png": (
        "Figure 2. Strictly NSCLC-Only Active-Comparator OpenFDA FAERS Signals and Strictly Disjoint Real-World Fisher DDIs. "
        "(A) Strictly NSCLC-only (N = 128,595; live-verified 0 SCLC/lung neoplasm leakage; each drug vs. all other NSCLC-only "
        "reports) primary-suspect ROR (unclamped 95% CI, log scale) across lorlatinib, alectinib, brigatinib, crizotinib, and "
        "osimertinib (active EGFR NSCLC comparator; ceritinib tabulated in Table 3), demonstrating lorlatinib's extreme "
        "hyperlipidemia (17.94%, ROR 192.93), psychiatric/mood (14.90%, ROR 22.73), and CNS cognitive (12.05%, ROR 6.48) "
        "enrichment versus alectinib-specific hemolytic anemia (2.06%, ROR 9.57; 0.0% all-cause death across 71 Global FAERS "
        "clusters), alectinib/crizotinib AV block/bradycardia (ROR 6.75/7.79), and brigatinib myalgia/CPK (8.23%, ROR 5.37). "
        "(B) Strictly mutually exclusive (0 shared reports) two-sided Fisher DDIs inside NSCLC-only plotting all 11 audited bars "
        "top-to-bottom: alectinib + bradycardic → AV/bradycardia (OR 7.80, q = 3.58e-04), all ALK + bradycardic → AV/bradycardia "
        "(OR 5.53, q = 5.26e-09), brigatinib + anti-HTN → hypertension (OR 4.92, q = 1.57e-02), lorlatinib + lipid drug → "
        "myalgia/CPK (OR 4.38, q = 6.48e-04), all ALK + strong CYP3A inhibitor → ILD (OR 4.27, nominal p = 0.044, q = 0.132), "
        "crizotinib + bradycardic → AV/bradycardia (OR 3.88, q = 2.78e-04), alectinib + steroid → CNS brain-metastasis control "
        "(OR 3.05, p = 0.055 NS, q = 0.151), lorlatinib + psychotropic → CNS protopathic control (OR 2.57, q = 8.48e-04), "
        "crizotinib + ICI → hepatotoxicity (OR 1.97, q = 3.65e-02), lorlatinib + lipid drug → DILI (OR 1.94, nominal p = 0.028, "
        "q = 0.091), and non-significant CYP3A vs. non-CYP3A statin comparison (OR 1.10, p = 1.00; 7.6:1 non-CYP3A preference)."
    ),
    "figures/Figure3_ALK_3D_Resistance_and_Degrader_Map.png": (
        "Figure 3. 1.58–2.70 Å 3D Compound-Mutant Resistance-Clearance Atlas and RDKit CNS vs. Peripheral Degrader Space. "
        "(A) Kabsch-superimposed minimum heavy-atom distances to 9GBE Arg1202 (G1202R, x-axis) and Met1196 (L1196M, y-axis) "
        "across 10 ATP-site human ALK crystal structures plus off-scale callout for the Oct 2026 Cryo-EM allosteric CRBN molecular "
        "glue TRI-611 (9XZG, 2.70 Å, deposited CRBN + ALK coordinates with DDB1 absent; ligand heavy atoms 29.5 Å / 34.0 Å from "
        "superposed Arg1202 / Met1196; binds C-lobe Arg1382–Pro1390), confirming that only fourth-generation NVL-655 (9GBE, "
        "3.53/3.74 Å; 5AA8-superposed Phe1198 = 3.51 Å) clears both G1202R and L1196M inside the ATP pocket while lorlatinib "
        "clashes on G1202R (2.58–2.68 Å) and 1st/2nd-gen TKIs suffer severe steric collisions (0.85–2.67 Å). (B) RDKit exact TPSA "
        "vs. Crippen cLogP map separating CNS-penetrant Ro5 agents (cLogP < 5.0, TPSA ≤ 125 Å²: NVL-655, TRI-611, lorlatinib, "
        "alectinib; strictly excluding P-gp efflux-limited crizotinib and bRo5 brigatinib/ceritinib) from compact BasN = 0 bRo5 "
        "starting topology ALK-PROTAC-1 (NVL-CRBN, 786.9 Da, cLogP 3.78, TPSA 173.8 Å²), CRBN-orthogonal non-IMiD peripheral "
        "starting topology ALK-PROTAC-2 (NVL-VHL, 889.1 Da, TPSA 195.4 Å², HBD = 4, BasN = 0), and BasN = 2 brigatinib controls."
    ),
    "figures/Figure4_ALK_PROTAC_2D_Structures.png": (
        "Figure 4. Standalone Bond-Order-Strict RDKit-Validated 2D Structures of Fourth-Gen Macrocycle (NVL-655 / Nelkarmi), "
        "Allosteric CRBN Glue (TRI-611), Clinical ALK TKIs, and Six Official-CCD-Verified ALK PROTAC Starting Topologies. "
        "(A) Top row displays official RCSB CCD free-drug references preserving exact crystal bond orders and stereochemistry: "
        "NVL-655 (9GBE, R), TRI-611 glue (9XZG, S), lorlatinib (4CLI, 10R), and alectinib (3AOX). (B) Bottom three rows show "
        "horizontally aligned, chemically stable (0 hemiaminal ethers, verified SINGLE exit bonds) PROTACs anchored at 9GBE C32 "
        "(replacing CL33; Series 1 NVL-655 G1202R/L1196M-active minimal-MW starting topologies ALK-PROTAC-1 CRBN and "
        "CRBN-orthogonal non-IMiD ALK-PROTAC-2 VHL, blue border), 4CLI C25 all-carbon lorlatinib controls (ALK-PROTAC-3/4, "
        "BasN = 0), and 6MX8 C28 brigatinib terminal-piperazine tail controls (ALK-PROTAC-5/6, BasN = 2)."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str, max_h_in: float) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{img_to_data_uri(rel_path)}" style="max-height:{max_h_in}in;" alt="{cap[:60]}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    reps = [
        (
            r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>Figure1_ALK_DepMap_and_GEO_Audit\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure1_ALK_DepMap_and_GEO_Audit.png", 3.55),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>Figure2_ALK_Stratified_FAERS_Forest_Plot\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure2_ALK_Stratified_FAERS_Forest_Plot.png", 3.65),
        ),
        (
            r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>Figure3_ALK_3D_Resistance_and_Degrader_Map\.png</a>, and <strong>Figure 4</strong>, <a[^>]*>Figure4_ALK_PROTAC_2D_Structures\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure3_ALK_3D_Resistance_and_Degrader_Map.png", 3.55),
        ),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"

    marker = "<h3>4.3 Dual-Track Degrader Strategy"
    assert marker in html, "Missing Section 4.3 marker for Figure 4 placement"
    fig4_html = make_figure_html("figures/Figure4_ALK_PROTAC_2D_Structures.png", 4.95)
    html = html.replace(marker, fig4_html + "\n" + marker, 1)
    return html


def postprocess_html(html: str) -> str:
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>(\*?Source:|\*?Strict|\*?Within-contrast|\*?Exact RDKit)", r'<p class="table-footnote"><em>\1', html)
    html = re.sub(r"(<h2>5\. Data &amp; Code Availability</h2>\s*)<p>", r'\1<p class="left-p">', html, count=1)
    html = re.sub(r'(<p class="left-p">.*?</p>\s*)<ul>', r'\1<ul class="data-list">', html, count=1, flags=re.DOTALL)
    html = re.sub(r"(<h2>6\. References</h2>\s*)<ol>", r'\1<ol class="refs-list">', html, count=1)

    idx = [0]

    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'

    html = re.sub(r"<table>", repl_tbl, html)

    # Prevent mid-CI wrapping inside Table 3 by wrapping every (lo–hi) CI in white-space:nowrap
    def fix_tbl3(m):
        block = m.group(0)
        block = re.sub(
            r"\((\d+\.\d+[–-]\d+\.\d+)\)",
            r'<span class="ci-nowrap">(\1)</span>',
            block,
        )
        return block

    html = re.sub(r'<table class="tbl tbl-3">.*?</table>', fix_tbl3, html, flags=re.DOTALL)

    # Prevent awkward unit/metric line breaks
    html = re.sub(r"(\d)\s+(Å²|Å|Da|nM|µM|kb|wk|d\b)", r"\1&nbsp;\2", html)
    html = re.sub(r"\b(ROR|OR)\s+(<strong>)?(\d)", r"\1&nbsp;\2\3", html)
    html = html.replace("BasN = 0", "BasN&nbsp;=&nbsp;0").replace("BasN = 2", "BasN&nbsp;=&nbsp;2")
    html = html.replace("HBD = 4", "HBD&nbsp;=&nbsp;4").replace("HBD = 1", "HBD&nbsp;=&nbsp;1").replace("HBD = 2", "HBD&nbsp;=&nbsp;2")

    # Keep short <code> pills, p-values, PMIDs, exponents, and signed tokens non-wrapping
    def wrap_short_code(m):
        inner = m.group(1)
        if len(inner) <= 28 and (
            " " not in inner.replace("\u00a0", "").replace("&nbsp;", "")
            or re.match(r"^(p\s*=|q|r_|N\s*=|n\s*=|OR[\s&]|ROR[\s&]|IC025|PMID:|MW\s|cLogP|TPSA|BasN|HBD|HBA|Rot|95%|median|Δ)", inner)
        ):
            return f'<code class="nowrap">{inner}</code>'
        if ", " in inner and len(inner) <= 90:
            parts = [f'<span class="ci-nowrap">{p.strip()}</span>' for p in inner.split(",")]
            return "<code>" + ", ".join(parts) + "</code>"
        return f"<code>{inner}</code>"

    html = re.sub(r"<code>([^<]+)</code>", wrap_short_code, html)
    return html


CSS = """
@page {
  size: letter;
  margin: 0.48in 0.50in 0.54in 0.50in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 8.55pt;
  line-height: 1.35;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 12.6pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 7pt 0;
  padding-bottom: 5.5pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 10.5pt;
  color: #0f172a;
  margin: 10pt 0 4.2pt 0;
  padding-bottom: 2.2pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 9.2pt;
  color: #1e3a8a;
  margin: 8pt 0 3.2pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
h3 code {
  color: inherit;
  background: #eff6ff;
}
p { margin: 0 0 5.4pt 0; text-align: justify; hyphens: auto; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.42; font-size: 8.4pt; }
p.left-p { text-align: left; hyphens: none; }
p.table-title { margin: 7.5pt 0 2.8pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; }
p.table-footnote { font-size: 7.15pt; line-height: 1.30; color: #334155; text-align: left; hyphens: none; margin: -4.5pt 0 7.5pt 0; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 7pt 0; }
ul, ol { margin: 2.2pt 0 5.0pt 0; padding-left: 15pt; }
li { margin-bottom: 2.2pt; text-align: justify; hyphens: auto; }
ul.data-list li { text-align: left; hyphens: none; }
ol.refs-list { font-size: 6.85pt; line-height: 1.16; margin-top: 2pt; }
ol.refs-list li { margin-bottom: 0.9pt; text-align: left; hyphens: none; }
ol.refs-list code { font-size: 6.1pt; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 7.1pt;
  background: #f1f5f9;
  padding: 0.35pt 1.6pt;
  border-radius: 2pt;
  color: #0f172a;
  overflow-wrap: anywhere;
  hyphens: none;
}
code.nowrap {
  white-space: nowrap;
  overflow-wrap: normal;
  hyphens: none;
}
span.ci-nowrap { white-space: nowrap; }
a { color: #1d4ed8; text-decoration: none; hyphens: none; }
table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 3.5pt 0 8.5pt 0;
  font-size: 6.75pt;
  line-height: 1.24;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 3.0pt 3.2pt;
  border-top: 1.2pt solid #334155;
  border-bottom: 0.9pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl th code { white-space: normal; }
table.tbl td {
  padding: 2.6pt 3.2pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: anywhere;
  word-break: break-word;
  hyphens: none;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }
table.tbl td em { white-space: nowrap; }

/* Table 1: 8 columns (DepMap) */
table.tbl-1 { font-size: 6.35pt; }
table.tbl-1 th:nth-child(1) { width: 8.5%; }
table.tbl-1 th:nth-child(2) { width: 7.5%; }
table.tbl-1 th:nth-child(3) { width: 12.2%; }
table.tbl-1 th:nth-child(4) { width: 12.2%; }
table.tbl-1 th:nth-child(5) { width: 12.2%; }
table.tbl-1 th:nth-child(6) { width: 12.4%; }
table.tbl-1 th:nth-child(7) { width: 14.0%; }
table.tbl-1 th:nth-child(8) { width: 21.0%; }

/* Table 2: 7 columns (GEO RNA-Seq) */
table.tbl-2 { font-size: 6.45pt; }
table.tbl-2 th, table.tbl-2 td { padding: 1.55pt 3.0pt; }
table.tbl-2 th:nth-child(1) { width: 20.5%; }
table.tbl-2 th:nth-child(n+2) { width: 13.25%; text-align: right; }
table.tbl-2 td:nth-child(n+2) { text-align: right; white-space: nowrap; }

/* Table 3: 7 columns (FAERS NSCLC_Only) */
table.tbl-3 { font-size: 6.1pt; break-inside: avoid; page-break-inside: avoid; }
table.tbl-3 th:nth-child(1) { width: 13.0%; }
table.tbl-3 th:nth-child(n+2) { width: 14.5%; }

/* Table 4: 10 columns (RDKit PROTACs + SMILES) */
table.tbl-4 { font-size: 5.75pt; line-height: 1.19; }
table.tbl-4 th, table.tbl-4 td { padding: 1.9pt 2.1pt; }
table.tbl-4 code { font-size: 5.4pt; padding: 0.2pt 0.7pt; white-space: normal; overflow-wrap: anywhere; }
table.tbl-4 td:nth-child(3) code { word-break: break-all; }
table.tbl-4 th:nth-child(1) { width: 12.2%; }
table.tbl-4 th:nth-child(2) { width: 10.6%; }
table.tbl-4 th:nth-child(3) { width: 27.6%; }
table.tbl-4 th:nth-child(4) { width: 5.8%; text-align: right; }
table.tbl-4 th:nth-child(5) { width: 4.8%; text-align: right; }
table.tbl-4 th:nth-child(6) { width: 5.4%; text-align: right; }
table.tbl-4 th:nth-child(7) { width: 3.8%; text-align: right; }
table.tbl-4 th:nth-child(8) { width: 3.8%; text-align: right; }
table.tbl-4 th:nth-child(9) { width: 4.2%; text-align: right; }
table.tbl-4 th:nth-child(10) { width: 21.8%; }
table.tbl-4 td:nth-child(2),
table.tbl-4 th:nth-child(n+4):nth-child(-n+9),
table.tbl-4 td:nth-child(n+4):nth-child(-n+9) { white-space: nowrap; }
table.tbl-4 td:nth-child(n+4):nth-child(-n+9) { text-align: right; }

figure.pub-fig {
  margin: 6pt 0 8pt 0;
  padding: 4.8pt 5.8pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { max-width: 100%; height: auto; display: block; margin: 0 auto 3.8pt auto; }
figure.pub-fig figcaption { font-size: 7.15pt; line-height: 1.30; color: #334155; text-align: left; hyphens: none; }
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise FileNotFoundError("Google Chrome / Chromium not found.")


def main():
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = inject_figures(body)
    body = postprocess_html(body)
    TMP_HTML.write_text(
        f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8" />'
        f'<meta name="author" content="Jacob M. Bailey" />'
        f"<title>ALK Verified AI Target-Triage Preprint</title><style>{CSS}</style></head>"
        f"<body>{body}</body></html>",
        encoding="utf-8",
    )
    cmd = [
        find_chrome(), "--headless=new", "--disable-gpu", "--no-sandbox",
        "--no-pdf-header-footer", f"--print-to-pdf={PDF_PATH}", TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)
    try:
        import pymupdf
        doc = pymupdf.open(PDF_PATH)
        doc.set_metadata({
            "title": "Verified AI Target-Triage of Anaplastic Lymphoma Kinase (ALK)",
            "author": "Jacob M. Bailey",
            "subject": "ALK Exon-20 DepMap Guide Blindspot, Multi-Cohort RNA-Seq, Strictly NSCLC-Stratified FAERS & 3D Compound-Mutant Degrader Blueprint",
            "keywords": "ALK, NSCLC, ALCL, neuroblastoma, G1202R, L1196M, lorlatinib, alectinib, brigatinib, NVL-655, TRI-611, OpenFDA FAERS, PROTAC",
        })
        tmp_pdf = PDF_PATH.with_suffix(".meta.pdf")
        doc.save(tmp_pdf, deflate=True)
        doc.close()
        tmp_pdf.replace(PDF_PATH)
    except Exception:
        pass
    print(f"Compiled PDF: {PDF_PATH} ({PDF_PATH.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
