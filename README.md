# Exon-20 CRISPR Blindspots, Multi-Cohort Transcriptomics, NSCLC-Stratified FAERS Pharmacovigilance, and 3D Degrader Blueprints for `ALK` (`ENSG00000171094`)

Not yet passed internal AI review.

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Author:** Jacob M. Bailey (`Independent Researcher`; ORCID: [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772)) | **Zenodo DOI:** [10.5281/zenodo.24916712](https://doi.org/10.5281/zenodo.24916712)  
**Preprint:** [ALK_Translational_Pharmacology_Preprint.pdf](ALK_Translational_Pharmacology_Preprint.pdf) | [ALK_Translational_Pharmacology_Preprint.md](ALK_Translational_Pharmacology_Preprint.md)

## Executive Summary

A primary-source-verified multi-modal translational oncology audit of `ALK` (`ENSG00000171094`, UniProt `Q9UM73`) across `EML4–ALK` NSCLC, `NPM1–ALK` ALCL, and `ALK`-mutant/amplified neuroblastoma (Open Targets Platform `26.09` direct association scores: neuroblastoma `0.8375`, NSCLC `0.7571`, ALCL `0.5146`):

1. **Open Targets `26.09` / Broad DepMap 24Q4 100% Exon-20 CRISPR Guide Blindspot (`depmap_alk_analysis.py`):**
   - **13/13 (`100%`)** `ALK (238)` guide entries across `Avana` (`4/4`), `Humagne` (`4/4` across 2 dual-guide constructs including `sgRNA2`), and `KY` (`5/5`) map exclusively upstream of the canonical minus-strand exon-20 splice junction (`chr2:29,223,528`; nearest alignment `chr2:29,232,345`, `8.817 kb` upstream), causing a **100% false-negative rate (`0%` sensitivity; `0/7` `NPM1–ALK` ALCL and `0/3` `EML4–ALK` NSCLC scoring `< −0.5`)** while preserving lethality in full-length `ALK`-dependent neuroblastoma (`7/41`: `4` hotspot + `1` amplified `NB-1` + `2` WT `IMR-32`/`LS`, down to `−1.760`). Similarly, `EML4` misses exon-6 variant 3a/b `SNU-2292` (`−0.129`) because `3/4` Avana, `2/2` Humagne constructs, and `4/5` KY `EML4` guides cut downstream of exon 6.
   - Within-lineage and pan-cancer Mann–Whitney U controls (`N = 1,189` non-`ALK` pan-cancer, excluding `C10` CRC and `SCC-3` `TFG–ALK`) distinguish genuinely `ALK`-enriched dependencies (`SOS1` pooled `p = 4.47e-05`, `NSCLC p = 1.62e-03`, `ALCL p = 2.98e-06`; `GRB2` `NB vs. NB p = 1.99e-03`, `ALCL p = 5.07e-07`; `PTPN11` `ALCL p = 1.84e-06`; ALCL `STAT3`/`BATF3`/`JUNB`; NSCLC `GAB1` `p = 6.02e-03`) from lineage-shared neuroblastoma `IRS2` (`NB vs. NB p = 0.116 NS`) and lymphoid `IRF4` (`ALCL vs. lymphoid p = 0.480 NS`) as well as pan-essential controls (`MYC`, `MTOR`, `BCL2L1`).
2. **Four-Cohort Human `ALK+` Bulk RNA-Seq & Tracked `CellGemma` Audit (`geo_alk_audit.py`, `cellgemma_alk_predictions.json`):**
   - Across `N = 66` analyzed unique `ALK+` profiles (`GSE329452` 3 h `TRI-611` glue, `GSE296572` in vivo 2–6 wk `H3122` alectinib, `GSE273349` in vivo `2–2.5 d` `NB-1643`/`COG-N-453` lorlatinib/crizotinib, `GSE212071` 24 h `JB6` ALCL crizotinib), conserved MAPK/ETS (`DUSP6`, `SPRY4`, `ETV5`) and tumor-intrinsic SREBP lipogenesis (`LDLR`, `FASN`) suppression plus adaptive in vivo `BCL2L1` (`+0.96` to `+1.37`) induction and `ERRFI1` (`−1.69` to `−2.62`) downregulation contrast with `33.3%–69.2%` directional concordance across five tracked `CellGemma` runs (which match `alectinib` lipogenesis/glycolysis and `NB-1643` `MT-*`/`RPL*` subsets yet omit canonical MAPK/ETS collapse and invert `+MYC` in NSCLC/ALCL, `+FASN` brigatinib, `+DDIT4`/`+VIM` alectinib, and `+HK2` CRISPR).
3. **Global (`N = 21,054,159`) & Strictly `NSCLC_Only` (`N = 128,595`; `0` SCLC/lung neoplasm leakage live-verified) OpenFDA FAERS, Order-Invariant Deduplication, Disjoint Fisher+BH-FDR DDIs & 2026 Labels (`faers_alk_analysis.py`):**
   - Audits the five mature legacy ALK TKIs plus `osimertinib` comparator (contextualizing late-2026 approvals `ensartinib` Dec 2024 [`n = 45`] and `neladalkib`/`NVL-655` Nov 2026 [`n = 0`]) with live-verified zero-leakage SCLC/lung-neoplasm exclusion guards, FDA-strict strong CYP3A4 inducers (excluding moderate inducers `phenobarbital`/`primidone`/`rifabutin`), order-invariant heuristic Union-Find clustering + inline unit tests, BH-FDR `q`-values across all 36 testable `NSCLC_Only` DDIs (`ALK + bradycardic OR 5.53, q = 5.26e-09`; `lorlatinib + lipid myalgia/CPK OR 4.38, q = 6.48e-04`; `crizotinib + ICI DILI OR 1.97, q = 3.65e-02`), exact `log10_p`, and verbatim 2026 FDA labels (`Lorbrena`, `Alecensa` incl. §5.7 `57%`/`7%` hypertriglyceridemia, `Alunbrig` incl. §5.1 `2-day` median ILD onset, `Zykadia`, `Xalkori`, `Tagrisso`).
4. **11-Structure 3D Compound-Mutant Clearance & 100% Standalone Bond-Order-Strict RDKit PROTAC Blueprint (`pdb_alk_structure_sasa.py`, `validate_alk_protacs_rdkit.py`):**
   - Only `NVL-655` (`9GBE`, `1.58 Å`) clears co-crystallized `Arg1202` (`3.53 Å`) and `Met1196` (`3.74 Å`) plus `5AA8`-superposed `Phe1198` (`3.51 Å`), while `TRI-611` (`9XZG`, `2.70 Å` Cryo-EM, `CRBN + ALK` coordinates with DDB1 absent) binds the distal C-lobe `Arg1382–Pro1390` hairpin (`29.46–33.96 Å` from superposed mutants).
   - Six chemically stable (`0` hemiaminal ethers), bond-order- and regioisomer-strict PROTAC starting topologies verified in a 100% standalone script with four automated negative-control assertions, led by compact `BasN = 0` `ALK-PROTAC-1` (`NVL-CRBN`, `786.9 Da`) and CRBN-loss-orthogonal non-IMiD `ALK-PROTAC-2` (`NVL-VHL`, `889.1 Da`, `TPSA 195.4 Å²`, `HBD = 4`, `BasN = 0`).

## Reproducing All Analyses

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install rdkit scipy statsmodels matplotlib pandas numpy pymupdf markdown pillow certifi

python3 depmap_alk_analysis.py
python3 geo_alk_audit.py
python3 faers_alk_analysis.py   # optional: OPENFDA_API_KEY=<key> for 120,000 req/day quota
python3 pdb_alk_structure_sasa.py
python3 validate_alk_protacs_rdkit.py
python3 make_alk_figures.py
python3 build_pdf.py
```

## Repository Contents

| File | Description |
|---|---|
| `ALK_Translational_Pharmacology_Preprint.pdf` | Typeset 300-DPI preprint manuscript |
| `ALK_Translational_Pharmacology_Preprint.md` | Markdown source manuscript (33 bijective live-verified PMIDs) |
| `depmap_alk_analysis.py` / `depmap_alk_codependencies.csv` | Open Targets `26.09` / DepMap 24Q4 `13/13` exon-20 guide audit & within-lineage co-dependencies |
| `geo_alk_audit.py` / `cellgemma_alk_predictions.json` / `geo_alk_audit_results.csv` | 4-cohort human `ALK+` RNA-seq (`N = 66`) & fresh-checkout reproducible `CellGemma` audit |
| `faers_alk_analysis.py` / `faers_alk_results.csv` | Global & strict `NSCLC_Only` FAERS, order-invariant Union-Find, disjoint Fisher+BH-FDR DDIs & 2026 labels |
| `pdb_alk_structure_sasa.py` / `alk_pdb_sasa_summary.csv` / `alk_pdb_lysines.csv` | 11-structure ALK resistance superposition & 160-pt Shrake–Rupley SASA |
| `validate_alk_protacs_rdkit.py` / `alk_protac_candidates.csv` | 100% standalone bond-order-strict RDKit PROTAC validation, negative controls & Figure 4 renderer |
| `make_alk_figures.py` / `build_pdf.py` | 300-DPI CSV-driven Figures 1–3 & Chrome headless PDF compiler |
| `figures/Figure1..4_*.png` | Publication-ready 300-DPI figures |
