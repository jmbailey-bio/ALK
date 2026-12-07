# Verified AI Target-Triage of Anaplastic Lymphoma Kinase (`ALK`, `ENSG00000171094`)

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Author:** Jacob M. Bailey (`Independent Researcher`; ORCID: [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Preprint:** [ALK_Verified_AI_Target_Triage_Preprint.pdf](ALK_Verified_AI_Target_Triage_Preprint.pdf) | [ALK_Verified_AI_Target_Triage_Preprint.md](ALK_Verified_AI_Target_Triage_Preprint.md)

## Executive Summary

A primary-source-verified multi-modal translational oncology audit of `ALK` (`ENSG00000171094`, UniProt `Q9UM73`) across `EML4–ALK` NSCLC, `NPM1–ALK` ALCL, and `ALK`-mutant/amplified neuroblastoma:

1. **Broad DepMap 24Q4 100% Exon-20 CRISPR Guide Blindspot (`depmap_alk_analysis.py`):**
   - **11/11 (`100%`)** `ALK (238)` sgRNAs across `Avana` (`4/4`), `Humagne` (`2/2`), and `KY` (`5/5`) map exclusively upstream of the canonical exon-20 translocation breakpoint (`chr2:29,223,528`, minus strand), yielding a `0%` false-negative rate on `NPM1–ALK` ALCL (`0/7`) and `EML4–ALK` NSCLC (`0/3`) while preserving full lethality in full-length `ALK`-mutant neuroblastoma (`7/41`, down to `-1.760`).
   - Genomic fusion stratification plus Mann–Whitney U pan-essentiality controls (`MYC`, `MTOR`, `BCL2L1`) recovers shared `SOS1`/`GRB2`/`PTPN11` RAS-GEF dependency (`SOS1` pooled `p = 4.58e-05`), ALCL `STAT3`/`JUNB`/`IRF4`/`BATF3` (`STAT3 ALCL p = 2.42e-12`), NSCLC `EML4`/`GAB1`, and neuroblastoma `IRS2` (`NB p = 6.86e-08`).
2. **Four-Cohort Human `ALK+` Bulk RNA-Seq & `CellGemma` Audit (`geo_alk_audit.py`):**
   - Across `N = 66` analyzed unique `ALK+` profiles (`GSE329452` 3 h `TRI-611` glue, `GSE296572` in vivo 2–6 wk `H3122` alectinib, `GSE273349` in vivo 48 h `NB-1643`/`COG-N-453` lorlatinib/crizotinib, `GSE212071` 24 h `JB6` ALCL crizotinib), universal MAPK/ETS (`DUSP6`, `SPRY4`, `ETV5`) and `LDLR`/`FASN` suppression plus adaptive in vivo `BCL2L1` (`+0.96` to `+1.37`) rewiring contrast with `33.3%–69.2%` concordance and sign inversions (`+MYC`, `+FASN`, `+RPL*/RPS*`, `-MT-CO*/ND*`) across five cached `CellGemma` runs.
3. **Global (`N = 21,054,159`) & Strictly `NSCLC_Only` (`N = 129,214`) FAERS, Disjoint DDIs & 2026 FDA Labels (`faers_alk_analysis.py`):**
   - Sharply differentiates lorlatinib hyperlipidemia (`18.04%`, `ROR 193.78`), psychiatric (`14.96%`, `ROR 21.91`), and CNS cognitive (`12.14%`, `ROR 6.50`) toxicity from alectinib DAT-negative hemolytic anemia (`2.04%`, `ROR 9.37`, `0.0%` fatal across `71` Union-Find clusters), brigatinib early-onset ILD (`median start-to-stop/receipt duration 7.0 days`, `n = 71/127`, `58.3%` hospitalized) and CPK/myalgia (`8.35%`, `ROR 5.44`), ceritinib GI/DILI (`30.32%`/`16.06%`), and strictly disjoint (`0`-overlap) DDIs (`ALK + bradycardic agents OR 5.58`, `p = 5.36e-11`; `crizotinib + ICI DILI OR 1.97`, `p = 8.08e-03`; `lorlatinib + lipid drug myalgia/CPK OR 3.87`, `p = 2.35e-04`).
4. **11-Structure 3D Compound-Mutant Clearance & Self-Contained RDKit PROTAC Blueprint (`pdb_alk_structure_sasa.py`, `validate_alk_protacs_rdkit.py`):**
   - Only `NVL-655` (`9GBE`, `1.58 Å`) clears `Arg1202` (`3.53 Å`), `Met1196` (`3.74 Å`), and `Phe1198` (`3.51 Å`) simultaneously, while `TRI-611` (`9XZG`, `2.70 Å` Cryo-EM) binds the ATP-orthogonal C-lobe `Arg1382–Pro1390` hairpin (`29.5–34.0 Å` away).
   - Six chemically stable (`0` hemiaminal ethers), official-RCSB-CCD regioisomer-verified PROTACs led by compact `BasN = 0` `ALK-PROTAC-1` (`NVL-CRBN`, `786.9 Da`, `cLogP 3.78`) and peripherally restricted, CNS-sparing non-IMiD `ALK-PROTAC-2` (`NVL-VHL`, `889.1 Da`, `TPSA 195.4 Å²`, `HBD = 4`, `BasN = 0`).

## Reproducing All Analyses

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install rdkit scipy statsmodels matplotlib pandas numpy pymupdf markdown pillow certifi

python3 depmap_alk_analysis.py
python3 geo_alk_audit.py
python3 faers_alk_analysis.py
python3 pdb_alk_structure_sasa.py
python3 validate_alk_protacs_rdkit.py
python3 make_alk_figures.py
python3 build_pdf.py
```

## Repository Contents

| File | Description |
|---|---|
| `ALK_Verified_AI_Target_Triage_Preprint.pdf` | Typeset 12-page 300-DPI preprint manuscript |
| `ALK_Verified_AI_Target_Triage_Preprint.md` | Markdown source manuscript (30 bijective live-verified PMIDs) |
| `depmap_alk_analysis.py` / `depmap_alk_codependencies.csv` | Broad DepMap 24Q4 exon-20 guide audit & lineage co-dependencies |
| `geo_alk_audit.py` / `geo_alk_audit_results.csv` | 4-cohort human ALK+ RNA-seq (`N = 66`) & CellGemma empirical audit |
| `faers_alk_analysis.py` / `faers_alk_results.csv` | Global & strict `NSCLC_Only` FAERS, Union-Find dedup, disjoint DDIs & 2026 labels |
| `pdb_alk_structure_sasa.py` / `alk_pdb_sasa_summary.csv` / `alk_pdb_lysines.csv` | 11-structure ALK resistance superposition & 160-pt Shrake–Rupley SASA |
| `validate_alk_protacs_rdkit.py` / `alk_protac_candidates.csv` | Self-contained official-CCD RDKit PROTAC validation & Figure 4 renderer |
| `make_alk_figures.py` / `build_pdf.py` | 300-DPI CSV-driven Figures 1–3 & Chrome headless PDF compiler |
| `figures/Figure1..4_*.png` | Publication-ready 300-DPI figures |
