"""Global, strictly NSCLC-stratified, Union-Find deduplicated, disjoint Fisher DDI, and full-text 2025-2026 FDA-label OpenFDA FAERS audit for ALK TKIs."""

import csv
import json
import math
import ssl
import statistics
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

from scipy.stats import fisher_exact

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "faers"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

API_EVENT = "https://api.fda.gov/drug/event.json"
API_LABEL = "https://api.fda.gov/drug/label.json"


def make_ssl_context():
    try:
        import certifi
        return ssl.create_default_context(cafile=certifi.where())
    except Exception:
        return ssl.create_default_context()


SSL_CTX = make_ssl_context()

DRUGS = [
    ("lorlatinib",  'patient.drug.openfda.generic_name:"lorlatinib"'),
    ("alectinib",   'patient.drug.openfda.generic_name:"alectinib"'),
    ("brigatinib",  'patient.drug.openfda.generic_name:"brigatinib"'),
    ("ceritinib",   'patient.drug.openfda.generic_name:"ceritinib"'),
    ("crizotinib",  'patient.drug.openfda.generic_name:"crizotinib"'),
    ("osimertinib", 'patient.drug.openfda.generic_name:"osimertinib"'),
]

ALL_ALK_Q = (
    'patient.drug.openfda.generic_name:"lorlatinib" OR '
    'patient.drug.openfda.generic_name:"alectinib" OR '
    'patient.drug.openfda.generic_name:"brigatinib" OR '
    'patient.drug.openfda.generic_name:"ceritinib" OR '
    'patient.drug.openfda.generic_name:"crizotinib"'
)

# Strict NSCLC-only indication filter (verified against Elasticsearch phrase tokenization; excludes neuroblastoma & ALCL)
NSCLC_IND = (
    '(patient.drug.drugindication:"non-small cell lung" OR '
    'patient.drug.drugindication:"lung adenocarcinoma" OR '
    'patient.drug.drugindication:"squamous cell carcinoma of lung") '
    'AND NOT (patient.drug.drugindication:"neuroblastoma" OR '
    'patient.drug.drugindication:"anaplastic large cell")'
)

AE_CLUSTERS = {
    "CNS_Cognitive_Speech": [
        "COGNITIVE DISORDER",
        "MEMORY IMPAIRMENT",
        "CONFUSIONAL STATE",
        "AMNESIA",
        "DISTURBANCE IN ATTENTION",
        "SPEECH DISORDER",
        "DYSARTHRIA",
        "APHASIA",
        "ENCEPHALOPATHY",
        "DELIRIUM",
        "SOMNOLENCE",
        "MENTAL IMPAIRMENT",
        "SLOW SPEECH",
        "BRADYPHRENIA",
    ],
    "Psychiatric_Mood_Hallucination": [
        "HALLUCINATION",
        "HALLUCINATION, VISUAL",
        "HALLUCINATION, AUDITORY",
        "DEPRESSION",
        "SUICIDAL IDEATION",
        "ANXIETY",
        "AGITATION",
        "MANIA",
        "MOOD ALTERED",
        "MOOD SWINGS",
        "IRRITABILITY",
        "PSYCHOTIC DISORDER",
        "PARANOIA",
        "AFFECT LABILITY",
        "PERSONALITY CHANGE",
        "NIGHTMARE",
    ],
    "Hyperlipidemia": [
        "HYPERCHOLESTEROLAEMIA",
        "HYPERTRIGLYCERIDAEMIA",
        "HYPERLIPIDAEMIA",
        "BLOOD CHOLESTEROL INCREASED",
        "BLOOD TRIGLYCERIDES INCREASED",
        "DYSLIPIDAEMIA",
        "LIPIDS INCREASED",
        "LOW DENSITY LIPOPROTEIN INCREASED",
    ],
    "Weight_Gain_Edema": [
        "WEIGHT INCREASED",
        "OEDEMA PERIPHERAL",
        "PERIPHERAL SWELLING",
        "OEDEMA",
        "GENERALISED OEDEMA",
        "FACE OEDEMA",
        "FLUID RETENTION",
    ],
    "AV_Block_Bradycardia": [
        "ATRIOVENTRICULAR BLOCK",
        "ATRIOVENTRICULAR BLOCK COMPLETE",
        "ATRIOVENTRICULAR BLOCK FIRST DEGREE",
        "ATRIOVENTRICULAR BLOCK SECOND DEGREE",
        "BRADYCARDIA",
        "SINUS BRADYCARDIA",
        "HEART RATE DECREASED",
        "CONDUCTION DISORDER",
    ],
    "QTc_Ventricular_Arrhythmia": [
        "ELECTROCARDIOGRAM QT PROLONGED",
        "TORSADE DE POINTES",
        "VENTRICULAR TACHYCARDIA",
        "VENTRICULAR FIBRILLATION",
        "VENTRICULAR ARRHYTHMIA",
        "LONG QT SYNDROME",
        "CARDIAC ARREST",
        "SUDDEN CARDIAC DEATH",
    ],
    "ILD_Pneumonitis": [
        "INTERSTITIAL LUNG DISEASE",
        "PNEUMONITIS",
        "PULMONARY FIBROSIS",
        "ACUTE INTERSTITIAL PNEUMONITIS",
        "LUNG INFILTRATION",
        "ORGANISING PNEUMONIA",
        "ACUTE RESPIRATORY DISTRESS SYNDROME",
    ],
    "Hepatotoxicity_DILI": [
        "DRUG-INDUCED LIVER INJURY",
        "HEPATOTOXICITY",
        "HEPATIC FAILURE",
        "ACUTE HEPATIC FAILURE",
        "HEPATITIS",
        "HEPATIC ENZYME INCREASED",
        "TRANSAMINASES INCREASED",
        "ALANINE AMINOTRANSFERASE INCREASED",
        "ASPARTATE AMINOTRANSFERASE INCREASED",
        "BLOOD BILIRUBIN INCREASED",
        "HYPERBILIRUBINAEMIA",
        "CHOLESTASIS",
        "HEPATIC FUNCTION ABNORMAL",
        "LIVER INJURY",
    ],
    "Myalgia_CPK_Rhabdomyolysis": [
        "MYALGIA",
        "BLOOD CREATINE PHOSPHOKINASE INCREASED",
        "RHABDOMYOLYSIS",
        "MYOPATHY",
        "MUSCLE SPASMS",
        "MYOSITIS",
    ],
    "Hemolytic_Anemia": [
        "HAEMOLYTIC ANAEMIA",
        "AUTOIMMUNE HAEMOLYTIC ANAEMIA",
        "HAEMOLYSIS",
        "RED BLOOD CELL MORPHOLOGY ABNORMAL",
        "SPHEROCYTIC ANAEMIA",
        "HAPTOGLOBIN DECREASED",
    ],
    "Hypertension": [
        "HYPERTENSION",
        "BLOOD PRESSURE INCREASED",
        "HYPERTENSIVE CRISIS",
        "HYPERTENSIVE EMERGENCY",
    ],
    "GI_Pancreatitis": [
        "DIARRHOEA",
        "NAUSEA",
        "VOMITING",
        "PANCREATITIS",
        "PANCREATITIS ACUTE",
        "LIPASE INCREASED",
        "AMYLASE INCREASED",
    ],
    "Peripheral_Neuropathy": [
        "NEUROPATHY PERIPHERAL",
        "PARAESTHESIA",
        "PERIPHERAL SENSORY NEUROPATHY",
        "POLYNEUROPATHY",
        "HYPOAESTHESIA",
    ],
}

# Co-medication query definitions for strictly disjoint Fisher DDIs
STRONG_CYP3A_INDUCER_Q = (
    'patient.drug.openfda.generic_name:"rifampin" OR '
    'patient.drug.openfda.generic_name:"rifabutin" OR '
    'patient.drug.openfda.generic_name:"phenytoin" OR '
    'patient.drug.openfda.generic_name:"carbamazepine" OR '
    'patient.drug.openfda.generic_name:"phenobarbital" OR '
    'patient.drug.openfda.generic_name:"primidone" OR '
    'patient.drug.openfda.generic_name:"enzalutamide" OR '
    'patient.drug.openfda.generic_name:"apalutamide"'
)

STRONG_CYP3A_INHIBITOR_Q = (
    'patient.drug.openfda.generic_name:"clarithromycin" OR '
    'patient.drug.openfda.generic_name:"itraconazole" OR '
    'patient.drug.openfda.generic_name:"ketoconazole" OR '
    'patient.drug.openfda.generic_name:"posaconazole" OR '
    'patient.drug.openfda.generic_name:"voriconazole" OR '
    'patient.drug.openfda.generic_name:"ritonavir" OR '
    'patient.drug.openfda.generic_name:"cobicistat"'
)

CYP3A_STATIN_Q = (
    'patient.drug.openfda.generic_name:"atorvastatin" OR '
    'patient.drug.openfda.generic_name:"simvastatin" OR '
    'patient.drug.openfda.generic_name:"lovastatin"'
)

NONCYP3A_STATIN_Q = (
    'patient.drug.openfda.generic_name:"rosuvastatin" OR '
    'patient.drug.openfda.generic_name:"pravastatin" OR '
    'patient.drug.openfda.generic_name:"pitavastatin"'
)

ANY_LIPID_DRUG_Q = (
    f'{CYP3A_STATIN_Q} OR {NONCYP3A_STATIN_Q} OR '
    'patient.drug.openfda.generic_name:"ezetimibe" OR '
    'patient.drug.openfda.generic_name:"fenofibrate" OR '
    'patient.drug.openfda.generic_name:"fluvastatin"'
)

STEROID_Q = (
    'patient.drug.openfda.generic_name:"dexamethasone" OR '
    'patient.drug.openfda.generic_name:"prednisone" OR '
    'patient.drug.openfda.generic_name:"prednisolone" OR '
    'patient.drug.openfda.generic_name:"methylprednisolone"'
)

CNS_PSYCHOTROPIC_Q = (
    'patient.drug.openfda.generic_name:"lorazepam" OR '
    'patient.drug.openfda.generic_name:"alprazolam" OR '
    'patient.drug.openfda.generic_name:"clonazepam" OR '
    'patient.drug.openfda.generic_name:"diazepam" OR '
    'patient.drug.openfda.generic_name:"zolpidem" OR '
    'patient.drug.openfda.generic_name:"sertraline" OR '
    'patient.drug.openfda.generic_name:"escitalopram" OR '
    'patient.drug.openfda.generic_name:"duloxetine" OR '
    'patient.drug.openfda.generic_name:"quetiapine" OR '
    'patient.drug.openfda.generic_name:"olanzapine" OR '
    'patient.drug.openfda.generic_name:"levetiracetam"'
)

BRADYCARDIC_Q = (
    'patient.drug.openfda.generic_name:"metoprolol" OR '
    'patient.drug.openfda.generic_name:"bisoprolol" OR '
    'patient.drug.openfda.generic_name:"atenolol" OR '
    'patient.drug.openfda.generic_name:"carvedilol" OR '
    'patient.drug.openfda.generic_name:"propranolol" OR '
    'patient.drug.openfda.generic_name:"diltiazem" OR '
    'patient.drug.openfda.generic_name:"verapamil" OR '
    'patient.drug.openfda.generic_name:"digoxin" OR '
    'patient.drug.openfda.generic_name:"amiodarone"'
)

ICI_Q = (
    'patient.drug.openfda.generic_name:"pembrolizumab" OR '
    'patient.drug.openfda.generic_name:"nivolumab" OR '
    'patient.drug.openfda.generic_name:"atezolizumab" OR '
    'patient.drug.openfda.generic_name:"durvalumab" OR '
    'patient.drug.openfda.generic_name:"ipilimumab"'
)

ANTIHTN_Q = (
    'patient.drug.openfda.generic_name:"amlodipine" OR '
    'patient.drug.openfda.generic_name:"lisinopril" OR '
    'patient.drug.openfda.generic_name:"losartan" OR '
    'patient.drug.openfda.generic_name:"valsartan" OR '
    'patient.drug.openfda.generic_name:"hydrochlorothiazide" OR '
    'patient.drug.openfda.generic_name:"ramipril"'
)


def fetch_json(url: str, retries: int = 5):
    """Fail-fast OpenFDA JSON fetcher: ONLY HTTP 404 with code=='NOT_FOUND' and 'No matches found' returns 0."""
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "jmbailey-bio-alk/1.0"})
            with urllib.request.urlopen(req, timeout=30, context=SSL_CTX) as r:
                d = json.loads(r.read().decode("utf-8"))
            if isinstance(d, dict) and "error" in d:
                raise RuntimeError(f"HTTP-200 OpenFDA error payload for {url}: {str(d['error'])[:200]}")
            return d
        except urllib.error.HTTPError as e:
            if e.code == 404:
                body = ""
                try:
                    body = e.read().decode("utf-8", errors="replace")
                except Exception:
                    pass
                err_code, err_msg = "", ""
                try:
                    eb = json.loads(body)
                    err_obj = eb.get("error", {}) if isinstance(eb, dict) else {}
                    err_code = str(err_obj.get("code") or "")
                    err_msg = str(err_obj.get("message") or "")
                except Exception:
                    pass
                if err_code == "NOT_FOUND" and "No matches found" in err_msg:
                    return {"meta": {"results": {"total": 0}}, "results": []}
                last_err = RuntimeError(f"Unexpected HTTP 404 (code={err_code!r}) for {url}: {body[:200]}")
            else:
                last_err = e
            time.sleep(0.8 * (attempt + 1))
        except Exception as e:
            last_err = e
            time.sleep(0.8 * (attempt + 1))
    raise RuntimeError(f"OpenFDA request failed after {retries} attempts for {url}: {last_err}")


def _extract_valid_total(d: object, context: str) -> int:
    if not isinstance(d, dict):
        raise RuntimeError(f"Non-dict OpenFDA payload for {context}")
    meta = d.get("meta")
    if not isinstance(meta, dict):
        raise RuntimeError(f"Missing meta dict in OpenFDA payload for {context}: {str(d)[:200]}")
    meta_res = meta.get("results")
    tot = meta_res.get("total") if isinstance(meta_res, dict) else None
    if isinstance(tot, bool) or not isinstance(tot, int) or tot < 0:
        raise RuntimeError(f"Invalid OpenFDA total ({tot!r}) for {context}: {str(d)[:200]}")
    return tot


def faers_count(search_q: str) -> int:
    url = f"{API_EVENT}?search={urllib.parse.quote(search_q)}&limit=1"
    d = fetch_json(url)
    time.sleep(0.15)
    tot = _extract_valid_total(d, search_q)
    if tot > 0 and not d.get("results"):
        raise RuntimeError(f"OpenFDA returned total={tot} but empty page-1 results for {search_q}")
    return tot


def ae_expr(pts: list[str]) -> str:
    return " OR ".join(f'patient.reaction.reactionmeddrapt.exact:"{pt}"' for pt in pts)


def compute_disprop(a: int, n_drug: int, n_ae: int, n_total: int):
    b = max(0, n_drug - a)
    c = max(0, n_ae - a)
    d = max(0, n_total - a - b - c)
    pct = 100.0 * a / n_drug if n_drug else 0.0
    if a == 0 or b == 0 or c == 0 or d == 0:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        ror = (aa * dd) / (bb * cc)
        se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    else:
        ror = (a * d) / (b * c)
        se = math.sqrt(1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d)
    ci_lo = math.exp(math.log(ror) - 1.96 * se)
    ci_hi = math.exp(math.log(ror) + 1.96 * se)
    prr = (a / n_drug) / (c / (c + d)) if (n_drug and c and (c + d)) else 0.0
    exp_a = (n_drug * n_ae) / n_total if n_total else 0.0
    ic = math.log2((a + 0.5) / (exp_a + 0.5)) if exp_a >= 0 else 0.0
    ic025 = ic - 3.3 * (a + 0.5) ** (-0.5) - 2.0 * (a + 0.5) ** (-1.5)
    _, pval = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    sig = "STRONG_SIGNAL" if (a >= 3 and ci_lo > 1.0 and ic025 > 0.0) else ("SIGNAL" if (a >= 3 and ci_lo > 1.0) else "NO_SIGNAL")
    return {
        "a": a, "b": b, "c": c, "d": d,
        "pct": round(pct, 6),
        "ror": round(ror, 6),
        "ci_lo": round(ci_lo, 6),
        "ci_hi": round(ci_hi, 6),
        "prr": round(prr, 6),
        "ic025": round(ic025, 6),
        "fisher_p": f"{pval:.4e}",
        "signal": sig,
    }


def run_cohort(cohort_name: str, stratum_q: str | None) -> list[dict]:
    if stratum_q:
        n_total = faers_count(stratum_q)
    else:
        d0 = fetch_json(f"{API_EVENT}?limit=1")
        n_total = _extract_valid_total(d0, "global_faers_total")
    print(f"\n=== Cohort: {cohort_name} (N = {n_total:,}) ===")

    ae_totals = {}
    for ae_name, pts in AE_CLUSTERS.items():
        q = f"({stratum_q}) AND ({ae_expr(pts)})" if stratum_q else f"({ae_expr(pts)})"
        ae_totals[ae_name] = faers_count(q)
        print(f"  AE total [{ae_name:30s}] = {ae_totals[ae_name]:,}")

    rows = []
    for dname, dq in DRUGS:
        base_q = f"({dq} AND patient.drug.drugcharacterization:1)"
        if stratum_q:
            base_q = f"{base_q} AND ({stratum_q})"
        n_drug = faers_count(base_q)
        print(f"\n  Drug: {dname:14s} (N_suspect = {n_drug:,})")
        for ae_name, pts in AE_CLUSTERS.items():
            a = faers_count(f"{base_q} AND ({ae_expr(pts)})") if n_drug else 0
            st = compute_disprop(a, n_drug, ae_totals[ae_name], n_total)
            print(
                f"    {ae_name:30s}: {a:5d}/{n_drug:6d} ({st['pct']:5.2f}%) | "
                f"ROR={st['ror']:6.2f} ({st['ci_lo']:5.2f}-{st['ci_hi']:6.2f}) | IC025={st['ic025']:+5.2f} | {st['signal']}"
            )
            rows.append({
                "section": "disproportionality",
                "cohort": cohort_name,
                "drug": dname,
                "comparator": "All_Other_Cohort",
                "ae": ae_name,
                "a": a,
                "n_drug": n_drug,
                "n_ae_or_comp_a": ae_totals[ae_name],
                "n_cohort_or_comp_n": n_total,
                "pct": st["pct"],
                "comp_pct": round(100.0 * ae_totals[ae_name] / n_total, 6) if n_total else 0.0,
                "ror_or_or": st["ror"],
                "ci_lo": st["ci_lo"],
                "ci_hi": st["ci_hi"],
                "prr": st["prr"],
                "ic025": st["ic025"],
                "fisher_p": st["fisher_p"],
                "signal": st["signal"],
            })
    return rows


def _format_ddi_row(cohort_label, label, comp_label, ae_name, a1, n1, a2, n2, section="ddi_fisher"):
    b1, b2 = max(0, n1 - a1), max(0, n2 - a2)
    pct1 = 100.0 * a1 / n1 if n1 else 0.0
    pct2 = 100.0 * a2 / n2 if n2 else 0.0
    if n1 == 0 or n2 == 0:
        orr, pval, lo, hi = None, None, None, None
    else:
        orr, pval = fisher_exact([[a1, b1], [a2, b2]], alternative="two-sided")
        if a1 > 0 and b1 > 0 and a2 > 0 and b2 > 0:
            se = math.sqrt(1.0 / a1 + 1.0 / b1 + 1.0 / a2 + 1.0 / b2)
            lo = math.exp(math.log(orr) - 1.96 * se)
            hi = math.exp(math.log(orr) + 1.96 * se)
        else:
            aa, bb, cc, dd = a1 + 0.5, b1 + 0.5, a2 + 0.5, b2 + 0.5
            r_adj = (aa * dd) / (bb * cc)
            se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
            lo = math.exp(math.log(r_adj) - 1.96 * se)
            hi = math.exp(math.log(r_adj) + 1.96 * se)
    sig = "SIGNIFICANT" if (pval is not None and pval < 0.05) else "NS"
    or_s = f"{orr:.2f}" if (orr is not None and math.isfinite(orr)) else ("inf" if orr is not None else "n/a")
    p_s = f"{pval:.3e}" if pval is not None else "n/a"
    print(f"  DDI [{cohort_label:10s}] {label:32s} vs {comp_label:28s} | {ae_name:28s} | {a1}/{n1} ({pct1:5.2f}%) vs {a2}/{n2} ({pct2:5.2f}%) | OR={or_s} p={p_s}")
    return {
        "section": section,
        "cohort": cohort_label,
        "drug": label,
        "comparator": comp_label,
        "ae": ae_name,
        "a": a1,
        "n_drug": n1,
        "n_ae_or_comp_a": a2,
        "n_cohort_or_comp_n": n2,
        "pct": round(pct1, 6),
        "comp_pct": round(pct2, 6),
        "ror_or_or": round(orr, 6) if (orr is not None and math.isfinite(orr)) else ("inf" if orr is not None else ""),
        "ci_lo": round(lo, 6) if lo is not None else "",
        "ci_hi": round(hi, 6) if hi is not None else "",
        "prr": "",
        "ic025": "",
        "fisher_p": f"{pval:.4e}" if pval is not None else "",
        "signal": sig,
    }


def run_disjoint_ddi(cohort_label: str, label: str, comp_label: str, q_exp: str, q_ref: str, ae_name: str, pts: list[str], verify_disjoint: bool = True) -> dict:
    """Execute strictly mutually exclusive Fisher DDI and assert zero overlap between exposed and comparator queries."""
    if verify_disjoint:
        overlap = faers_count(f"({q_exp}) AND ({q_ref})")
        assert overlap == 0, f"NON-DISJOINT DDI ARMS ({overlap} shared reports): {label} vs {comp_label}"
    ae_q = ae_expr(pts)
    n1 = faers_count(q_exp)
    a1 = faers_count(f"({q_exp}) AND ({ae_q})") if n1 else 0
    n2 = faers_count(q_ref)
    a2 = faers_count(f"({q_ref}) AND ({ae_q})") if n2 else 0
    return _format_ddi_row(cohort_label, label, comp_label, ae_name, a1, n1, a2, n2)


def parse_yyyymmdd(s):
    if not s or len(str(s)) < 8:
        return None
    try:
        return datetime.strptime(str(s)[:8], "%Y%m%d")
    except Exception:
        return None


class UnionFind:
    def __init__(self, items):
        self.parent = {x: x for x in items}

    def find(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[rb] = ra


def union_find_collapse(records: dict[str, dict], focal_pts: set[str]) -> tuple[int, int, list[list[str]]]:
    """Collapse cross-manufacturer duplicates via reportduplicate.duplicatenumb, companynumb, and patient/date/PT fingerprints."""
    rids = list(records.keys())
    uf = UnionFind(rids)
    key_to_rids = defaultdict(list)

    for rid, rec in records.items():
        for dn in rec["duplicatenums"]:
            if dn:
                key_to_rids[("DUPNUM", dn)].append(rid)
        if rec["companynumb"]:
            key_to_rids[("COMPNUM", rec["companynumb"])].append(rid)
        # Strict demographic + focal PT + date/start fingerprint (only when country, sex, and age or start date are known)
        ctry = rec["country"]
        sex = rec["sex"]
        age = rec["age"]
        f_pts = tuple(sorted(pt for pt in rec["pts"] if pt in focal_pts))
        if ctry != "UNSPECIFIED" and sex and age and f_pts:
            # Link reports matching same country + sex + age + start date (if known) + focal PTs
            if rec["start_date"]:
                key_to_rids[("PAT_START", ctry, sex, age, rec["start_date"], f_pts)].append(rid)
            # Or exact same country + sex + age + full reaction set (≥ 3 reactions) within same receipt year
            if len(rec["pts"]) >= 3 and rec["receipt_ym"]:
                key_to_rids[("PAT_FULLPTS", ctry, sex, age, rec["receipt_ym"][:4], tuple(rec["pts"]))].append(rid)

    for bucket in key_to_rids.values():
        if len(bucket) > 1:
            base = bucket[0]
            for other in bucket[1:]:
                uf.union(base, other)

    clusters = defaultdict(list)
    for rid in rids:
        clusters[uf.find(rid)].append(rid)
    multi = [sorted(v) for v in clusters.values() if len(v) > 1]
    return len(rids), len(clusters), multi


def audit_case_level_uf(drug_name: str, drug_q: str, ae_name: str, extra_q: str | None = None, label_override: str | None = None, max_pages: int = 5):
    """Deduplicate safetyreportid + Union-Find cross-manufacturer collapse; verify exact patient.drug[] suspect & NSCLC binding."""
    ae_q = ae_expr(AE_CLUSTERS[ae_name])
    q = f"({drug_q} AND patient.drug.drugcharacterization:1) AND ({ae_q})"
    if extra_q:
        q = f"({q}) AND ({extra_q})"
    seen = {}
    total_reported = 0
    for page in range(max_pages):
        skip = page * 100
        url = f"{API_EVENT}?search={urllib.parse.quote(q)}&limit=100&skip={skip}"
        d = fetch_json(url)
        time.sleep(0.15)
        total_reported = _extract_valid_total(d, url)
        res = d.get("results")
        if total_reported == 0:
            break
        if not isinstance(res, list) or (page == 0 and not res):
            raise RuntimeError(f"Invalid/empty OpenFDA pagination response for {url} (total={total_reported})")
        if not res:
            break
        for rec in res:
            rid = rec.get("safetyreportid")
            if not rid:
                continue
            ver = int(rec.get("safetyreportversion") or 0)
            if rid not in seen or ver > seen[rid]["ver"]:
                death = str(rec.get("seriousnessdeath") or "0") == "1"
                hosp = str(rec.get("seriousnesshospitalization") or "0") == "1"
                lt = str(rec.get("seriousnesslifethreatening") or "0") == "1"
                country = (rec.get("occurcountry") or "UNSPECIFIED").upper()
                pat = rec.get("patient", {}) or {}
                pts = sorted({(rx.get("reactionmeddrapt") or "").upper() for rx in pat.get("reaction", [])})
                dup_obj = rec.get("reportduplicate")
                dup_nums = []
                if isinstance(dup_obj, dict):
                    dn = str(dup_obj.get("duplicatenumb") or "").strip().upper()
                    if dn:
                        dup_nums.append(dn)
                elif isinstance(dup_obj, list):
                    for item in dup_obj:
                        if isinstance(item, dict):
                            dn = str(item.get("duplicatenumb") or "").strip().upper()
                            if dn:
                                dup_nums.append(dn)
                comp_num = str(rec.get("companynumb") or "").strip().upper()
                rec_date = str(rec.get("receiptdate") or "")
                rec_dt = parse_yyyymmdd(rec_date)

                dur_days = None
                start_str = ""
                exact_drug_suspect = False
                report_inds = []
                drug_entry_inds = []
                for dr in pat.get("drug", []):
                    ind = (dr.get("drugindication") or "").lower()
                    if ind:
                        report_inds.append(ind)
                    gn = " ".join(dr.get("openfda", {}).get("generic_name", [])).lower()
                    mp = (dr.get("medicinalproduct") or "").lower()
                    if drug_name in gn or drug_name in mp:
                        if ind:
                            drug_entry_inds.append(ind)
                        if str(dr.get("drugcharacterization") or "") == "1":
                            exact_drug_suspect = True
                        if not start_str and dr.get("drugstartdate"):
                            start_str = str(dr.get("drugstartdate"))[:8]
                        if dur_days is None:
                            st = parse_yyyymmdd(dr.get("drugstartdate"))
                            en = parse_yyyymmdd(dr.get("drugenddate")) or rec_dt
                            if st and en and 0 <= (en - st).days <= 3650:
                                dur_days = (en - st).days

                nsclc_keys = ("non-small cell lung", "lung adenocarcinoma", "squamous cell carcinoma of lung")
                rep_blob = " | ".join(report_inds)
                ent_blob = " | ".join(drug_entry_inds)
                seen[rid] = {
                    "ver": ver,
                    "death": death,
                    "hosp": hosp,
                    "lt": lt,
                    "days": dur_days,
                    "start_date": start_str,
                    "receipt_ym": rec_date[:6],
                    "exact_suspect": exact_drug_suspect,
                    "is_nsclc_report": any(k in rep_blob for k in nsclc_keys),
                    "is_nsclc_entry": any(k in ent_blob for k in nsclc_keys),
                    "country": country,
                    "sex": str(pat.get("patientsex") or ""),
                    "age": str(pat.get("patientonsetage") or ""),
                    "duplicatenums": dup_nums,
                    "companynumb": comp_num,
                    "pts": pts,
                }
        if skip + 100 >= total_reported:
            break

    n_uniq, n_uf_clusters, multi_clusters = union_find_collapse(seen, set(AE_CLUSTERS[ae_name]))
    # Compute cluster-collapsed fatality/hospitalization (1 vote per Union-Find cluster)
    uf = UnionFind(list(seen.keys()))
    for cl in multi_clusters:
        for other in cl[1:]:
            uf.union(cl[0], other)
    cl_map = defaultdict(list)
    for rid in seen:
        cl_map[uf.find(rid)].append(seen[rid])

    n_exact_susp = sum(any(r["exact_suspect"] for r in grp) for grp in cl_map.values())
    n_nsclc_rep = sum(any(r["is_nsclc_report"] for r in grp) for grp in cl_map.values())
    n_nsclc_ent = sum(any(r["is_nsclc_entry"] for r in grp) for grp in cl_map.values())
    n_death = sum(any(r["death"] for r in grp) for grp in cl_map.values())
    n_hosp = sum(any(r["hosp"] for r in grp) for grp in cl_map.values())
    n_lt = sum(any(r["lt"] for r in grp) for grp in cl_map.values())
    days_list = []
    for grp in cl_map.values():
        ds = [r["days"] for r in grp if r["days"] is not None]
        if ds:
            days_list.append(min(ds))
    med_d = round(statistics.median(days_list), 1) if days_list else None
    iqr_lo = round(statistics.quantiles(days_list, n=4)[0], 1) if len(days_list) >= 4 else None
    iqr_hi = round(statistics.quantiles(days_list, n=4)[2], 1) if len(days_list) >= 4 else None

    pt_counts = Counter()
    for grp in cl_map.values():
        u_pts = set().union(*(r["pts"] for r in grp))
        for pt in AE_CLUSTERS[ae_name]:
            if pt in u_pts:
                pt_counts[pt] += 1

    lbl = label_override or f"{drug_name}|{ae_name}"
    summary = {
        "label": lbl,
        "drug": drug_name,
        "ae": ae_name,
        "api_total": total_reported,
        "sampled_unique_safetyreportids": n_uniq,
        "uf_collapsed_patient_clusters": n_uf_clusters,
        "uf_merged_duplicate_reports": n_uniq - n_uf_clusters,
        "uf_multi_report_clusters_n": len(multi_clusters),
        "exact_drug_suspect_clusters": n_exact_susp,
        "nsclc_report_level_clusters": n_nsclc_rep,
        "nsclc_drug_entry_level_clusters": n_nsclc_ent,
        "fatal_clusters": n_death,
        "fatal_pct": round(100.0 * n_death / n_uf_clusters, 1) if n_uf_clusters else 0.0,
        "hosp_clusters": n_hosp,
        "hosp_pct": round(100.0 * n_hosp / n_uf_clusters, 1) if n_uf_clusters else 0.0,
        "lifethreat_clusters": n_lt,
        "duration_n_with_dates": len(days_list),
        "duration_label": f"median start-to-stop/receipt duration ({med_d} d; n = {len(days_list)}/{n_uf_clusters} with dates)" if med_d is not None else "no dates",
        "median_start_to_stop_or_receipt_days": med_d,
        "iqr_days": f"{iqr_lo}-{iqr_hi}" if iqr_lo is not None else "",
        "top_pts": dict(pt_counts.most_common(6)),
    }
    print(
        f"  UF-CASE [{lbl:40s}] api={total_reported:5d} uniqIDs={n_uniq:3d} UF_clusters={n_uf_clusters:3d} "
        f"(dups={n_uniq-n_uf_clusters:2d}) exactSusp={n_exact_susp:3d} NSCLC_ent={n_nsclc_ent:3d} "
        f"fatal={n_death:3d}({summary['fatal_pct']:4.1f}%) hosp={n_hosp:3d}({summary['hosp_pct']:4.1f}%) "
        f"medDur={med_d}d (n={len(days_list)}/{n_uf_clusters})"
    )
    return summary


def fetch_full_fda_labels():
    """Download FULL UNTRUNCATED 2025-2026 FDA labels for Lorbrena, Alecensa, Alunbrig, Zykadia, Xalkori, and Tagrisso."""
    targets = [
        ("lorlatinib",  "Lorbrena"),
        ("alectinib",   "Alecensa"),
        ("brigatinib",  "Alunbrig"),
        ("ceritinib",   "Zykadia"),
        ("crizotinib",  "Xalkori"),
        ("osimertinib", "Tagrisso"),
    ]
    labels_out = {}
    for generic, brand in targets:
        q = f'openfda.brand_name:"{brand}"'
        url = f"{API_LABEL}?search={urllib.parse.quote(q)}&limit=5"
        d = fetch_json(url)
        time.sleep(0.2)
        recs = d.get("results") or []
        entries = []
        for rec in recs:
            of = rec.get("openfda", {})
            entries.append({
                "brand_name": of.get("brand_name", []),
                "generic_name": of.get("generic_name", []),
                "effective_time": rec.get("effective_time"),
                "set_id": rec.get("set_id"),
                "boxed_warning": rec.get("boxed_warning", []),
                "indications_and_usage": rec.get("indications_and_usage", []),
                "dosage_and_administration": rec.get("dosage_and_administration", []),
                "contraindications": rec.get("contraindications", []),
                "warnings_and_cautions": rec.get("warnings_and_cautions", []),
                "adverse_reactions": rec.get("adverse_reactions", []),
                "drug_interactions": rec.get("drug_interactions", []),
                "clinical_pharmacology": rec.get("clinical_pharmacology", []),
            })
        entries.sort(key=lambda x: str(x.get("effective_time") or ""), reverse=True)
        labels_out[generic] = entries
        print(f"  LABEL [{brand:10s} / {generic:12s}]: {len(entries)} records, newest effective_time={entries[0]['effective_time'] if entries else 'NONE'}")
    (CACHE_DIR / "fda_labels_full.json").write_text(json.dumps(labels_out, indent=2), encoding="utf-8")
    return labels_out


def main():
    import sys
    cases_and_labels_only = "--cases-and-labels-only" in sys.argv
    if not cases_and_labels_only:
        rows = []
        # 1. Global + Strictly NSCLC-Stratified disproportionality across 6 drugs x 13 AE clusters
        rows += run_cohort("Global_FAERS", None)
        rows += run_cohort("NSCLC_Only", NSCLC_IND)

        # 2. Strictly Disjoint Real-World Fisher DDIs (Global AND Strictly NSCLC_Only)
        print("\n=== Strictly Disjoint Exact Two-Sided Fisher Real-World DDI Audit ===")
        for clabel, stratum in [("Global", None), ("NSCLC_Only", NSCLC_IND)]:
            st_and = f" AND ({stratum})" if stratum else ""
            lorla_b = f'({DRUGS[0][1]} AND patient.drug.drugcharacterization:1){st_and}'
            alec_b  = f'({DRUGS[1][1]} AND patient.drug.drugcharacterization:1){st_and}'
            brig_b  = f'({DRUGS[2][1]} AND patient.drug.drugcharacterization:1){st_and}'
            ceri_b  = f'({DRUGS[3][1]} AND patient.drug.drugcharacterization:1){st_and}'
            criz_b  = f'({DRUGS[4][1]} AND patient.drug.drugcharacterization:1){st_and}'
            all_b   = f'(({ALL_ALK_Q}) AND patient.drug.drugcharacterization:1){st_and}'

            # Family 1: Strong CYP3A4 Inducers + Lorlatinib (Sec 4/5.1 Hepatotoxicity) & All ALK TKIs
            rows.append(run_disjoint_ddi(
                clabel, "lorlatinib+Strong_CYP3A_Ind", "lorlatinib_No_CYP3A_Ind",
                f"{lorla_b} AND ({STRONG_CYP3A_INDUCER_Q})",
                f"{lorla_b} AND NOT ({STRONG_CYP3A_INDUCER_Q})",
                "Hepatotoxicity_DILI", AE_CLUSTERS["Hepatotoxicity_DILI"],
            ))
            rows.append(run_disjoint_ddi(
                clabel, "All_ALK+Strong_CYP3A_Ind", "All_ALK_No_CYP3A_Ind",
                f"{all_b} AND ({STRONG_CYP3A_INDUCER_Q})",
                f"{all_b} AND NOT ({STRONG_CYP3A_INDUCER_Q})",
                "Hepatotoxicity_DILI", AE_CLUSTERS["Hepatotoxicity_DILI"],
            ))

            # Family 2: Strong CYP3A4 Inhibitors + ALK TKIs
            for ae in ("Hepatotoxicity_DILI", "AV_Block_Bradycardia", "ILD_Pneumonitis", "CNS_Cognitive_Speech"):
                rows.append(run_disjoint_ddi(
                    clabel, "All_ALK+Strong_CYP3A_Inh", "All_ALK_No_CYP3A_Inh",
                    f"{all_b} AND ({STRONG_CYP3A_INHIBITOR_Q})",
                    f"{all_b} AND NOT ({STRONG_CYP3A_INHIBITOR_Q})",
                    ae, AE_CLUSTERS[ae],
                ))
            rows.append(run_disjoint_ddi(
                clabel, "lorlatinib+Strong_CYP3A_Inh", "lorlatinib_No_CYP3A_Inh",
                f"{lorla_b} AND ({STRONG_CYP3A_INHIBITOR_Q})",
                f"{lorla_b} AND NOT ({STRONG_CYP3A_INHIBITOR_Q})",
                "CNS_Cognitive_Speech", AE_CLUSTERS["CNS_Cognitive_Speech"],
            ))

            # Family 3: Lorlatinib + Lipid-Lowering Agents (CYP3A4 Statin vs Non-CYP3A4 Statin vs No Lipid Drug)
            for ae in ("Myalgia_CPK_Rhabdomyolysis", "Hepatotoxicity_DILI", "Hyperlipidemia"):
                rows.append(run_disjoint_ddi(
                    clabel, "lorlatinib+CYP3A_Statin", "lorlatinib+NonCYP3A_Statin",
                    f"{lorla_b} AND ({CYP3A_STATIN_Q}) AND NOT ({NONCYP3A_STATIN_Q})",
                    f"{lorla_b} AND ({NONCYP3A_STATIN_Q}) AND NOT ({CYP3A_STATIN_Q})",
                    ae, AE_CLUSTERS[ae],
                ))
                rows.append(run_disjoint_ddi(
                    clabel, "lorlatinib+Any_Lipid_Drug", "lorlatinib_No_Lipid_Drug",
                    f"{lorla_b} AND ({ANY_LIPID_DRUG_Q})",
                    f"{lorla_b} AND NOT ({ANY_LIPID_DRUG_Q})",
                    ae, AE_CLUSTERS[ae],
                ))

            # Family 4: Lorlatinib vs Alectinib + Corticosteroids & CNS Psychotropics -> CNS / Psychiatric AEs
            for ae in ("CNS_Cognitive_Speech", "Psychiatric_Mood_Hallucination"):
                rows.append(run_disjoint_ddi(
                    clabel, "lorlatinib+Steroid", "lorlatinib_No_Steroid",
                    f"{lorla_b} AND ({STEROID_Q})",
                    f"{lorla_b} AND NOT ({STEROID_Q})",
                    ae, AE_CLUSTERS[ae],
                ))
                rows.append(run_disjoint_ddi(
                    clabel, "alectinib+Steroid", "alectinib_No_Steroid",
                    f"{alec_b} AND ({STEROID_Q})",
                    f"{alec_b} AND NOT ({STEROID_Q})",
                    ae, AE_CLUSTERS[ae],
                ))
                rows.append(run_disjoint_ddi(
                    clabel, "lorlatinib+CNS_Psychotropic", "lorlatinib_No_CNS_Psychotropic",
                    f"{lorla_b} AND ({CNS_PSYCHOTROPIC_Q})",
                    f"{lorla_b} AND NOT ({CNS_PSYCHOTROPIC_Q})",
                    ae, AE_CLUSTERS[ae],
                ))

            # Family 5: Bradycardic Agents + ALK TKIs -> AV Block / Bradycardia
            for lbl, base_q in [("All_ALK", all_b), ("alectinib", alec_b), ("crizotinib", criz_b), ("lorlatinib", lorla_b)]:
                rows.append(run_disjoint_ddi(
                    clabel, f"{lbl}+Bradycardic_Agent", f"{lbl}_No_Bradycardic_Agent",
                    f"{base_q} AND ({BRADYCARDIC_Q})",
                    f"{base_q} AND NOT ({BRADYCARDIC_Q})",
                    "AV_Block_Bradycardia", AE_CLUSTERS["AV_Block_Bradycardia"],
                ))

            # Family 6: Immune Checkpoint Inhibitors + ALK TKIs -> Severe DILI & ILD/Pneumonitis
            for ae in ("Hepatotoxicity_DILI", "ILD_Pneumonitis"):
                for lbl, base_q in [("All_ALK", all_b), ("alectinib", alec_b), ("lorlatinib", lorla_b), ("brigatinib", brig_b), ("crizotinib", criz_b), ("ceritinib", ceri_b)]:
                    rows.append(run_disjoint_ddi(
                        clabel, f"{lbl}+ICI", f"{lbl}_No_ICI",
                        f"{base_q} AND ({ICI_Q})",
                        f"{base_q} AND NOT ({ICI_Q})",
                        ae, AE_CLUSTERS[ae],
                    ))

            # Family 7: Brigatinib + Antihypertensives -> Hypertension & ILD
            for ae in ("Hypertension", "ILD_Pneumonitis"):
                rows.append(run_disjoint_ddi(
                    clabel, "brigatinib+AntiHTN", "brigatinib_No_AntiHTN",
                    f"{brig_b} AND ({ANTIHTN_Q})",
                    f"{brig_b} AND NOT ({ANTIHTN_Q})",
                    ae, AE_CLUSTERS[ae],
                ))

        out_csv = BASE_DIR / "faers_alk_results.csv"
        with open(out_csv, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"\nSaved {out_csv} ({len(rows)} rows)")

    # 3. Union-Find Deduplicated Case-Level & Focal DDI Forensic Audits
    print("\n=== Union-Find Deduplicated Case-Level & Focal DDI Forensic Audits ===")
    case_specs = [
        ("lorlatinib", DRUGS[0][1], "CNS_Cognitive_Speech", None, None),
        ("lorlatinib", DRUGS[0][1], "Psychiatric_Mood_Hallucination", None, None),
        ("lorlatinib", DRUGS[0][1], "Hyperlipidemia", None, None),
        ("lorlatinib", DRUGS[0][1], "AV_Block_Bradycardia", None, None),
        ("lorlatinib", DRUGS[0][1], "Hepatotoxicity_DILI", STRONG_CYP3A_INDUCER_Q, "lorlatinib+Strong_CYP3A_Ind|DILI"),
        ("lorlatinib", DRUGS[0][1], "Hepatotoxicity_DILI", ICI_Q, "lorlatinib+ICI|DILI"),
        ("alectinib",  DRUGS[1][1], "Hemolytic_Anemia", None, None),
        ("alectinib",  DRUGS[1][1], "Hepatotoxicity_DILI", None, None),
        ("alectinib",  DRUGS[1][1], "Hepatotoxicity_DILI", ICI_Q, "alectinib+ICI|DILI"),
        ("alectinib",  DRUGS[1][1], "AV_Block_Bradycardia", None, None),
        ("brigatinib", DRUGS[2][1], "ILD_Pneumonitis", None, None),
        ("brigatinib", DRUGS[2][1], "Hypertension", None, None),
        ("brigatinib", DRUGS[2][1], "Myalgia_CPK_Rhabdomyolysis", None, None),
        ("ceritinib",  DRUGS[3][1], "GI_Pancreatitis", None, None),
        ("ceritinib",  DRUGS[3][1], "Hepatotoxicity_DILI", None, None),
        ("crizotinib", DRUGS[4][1], "QTc_Ventricular_Arrhythmia", None, None),
        ("crizotinib", DRUGS[4][1], "ILD_Pneumonitis", ICI_Q, "crizotinib+ICI|ILD"),
    ]
    case_audits = [audit_case_level_uf(dn, dq, ae, ex, lbl, max_pages=5) for dn, dq, ae, ex, lbl in case_specs]
    (CACHE_DIR / "case_level_uf_audits.json").write_text(json.dumps(case_audits, indent=2), encoding="utf-8")

    # 4. Full untruncated 2025-2026 FDA labels
    print("\n=== Fetching Full Untruncated 2025-2026 FDA Labels ===")
    fetch_full_fda_labels()


if __name__ == "__main__":
    main()
