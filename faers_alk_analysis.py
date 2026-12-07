"""Global, strictly NSCLC-stratified, order-invariant heuristic Union-Find deduplicated, disjoint Fisher+BH-FDR DDI, and full-text 2026 FDA-label OpenFDA FAERS audit for ALK TKIs."""

import csv
import hashlib
import json
import math
import os
import ssl
import statistics
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "faers"
API_CACHE_DIR = CACHE_DIR / "api_cache"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
API_CACHE_DIR.mkdir(parents=True, exist_ok=True)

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

# Strictly NSCLC-only indication filter:
#  - Matches phrase-tokenized NSCLC / lung adenocarcinoma / squamous cell carcinoma of lung
#  - Explicitly excludes neuroblastoma, ALCL, Small cell lung cancer (+ metastatic), and nonspecific Lung neoplasm / Lung neoplasm malignant
NSCLC_EXCLUDED_EXACT_LEAKS = [
    "Small cell lung cancer",
    "Small cell lung cancer metastatic",
    "Lung neoplasm malignant",
    "Lung neoplasm",
]

NSCLC_IND = (
    '(patient.drug.drugindication:"non-small cell lung" OR '
    'patient.drug.drugindication:"lung adenocarcinoma" OR '
    'patient.drug.drugindication:"squamous cell carcinoma of lung") '
    'AND NOT (patient.drug.drugindication:"neuroblastoma" OR '
    'patient.drug.drugindication:"anaplastic large cell" OR '
    'patient.drug.drugindication.exact:"Small cell lung cancer" OR '
    'patient.drug.drugindication.exact:"Small cell lung cancer metastatic" OR '
    'patient.drug.drugindication.exact:"Lung neoplasm malignant" OR '
    'patient.drug.drugindication.exact:"Lung neoplasm")'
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
# Strictly FDA-classified STRONG CYP3A4 inducers (phenobarbital, primidone, and rifabutin excluded: FDA classifies all three as moderate CYP3A inducers)
STRONG_CYP3A_INDUCER_Q = (
    'patient.drug.openfda.generic_name:"rifampin" OR '
    'patient.drug.openfda.generic_name:"phenytoin" OR '
    'patient.drug.openfda.generic_name:"carbamazepine" OR '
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


def _with_optional_api_key(url: str) -> str:
    api_key = os.environ.get("OPENFDA_API_KEY") or os.environ.get("FDA_API_KEY")
    if api_key and "api_key=" not in url:
        sep = "&" if "?" in url else "?"
        return f"{url}{sep}api_key={urllib.parse.quote(api_key.strip())}"
    return url


def fetch_json(url: str, retries: int = 5, use_cache: bool = True):
    """Fail-fast OpenFDA JSON fetcher: ONLY HTTP 404 with code=='NOT_FOUND' and 'No matches found' returns 0."""
    cache_p = API_CACHE_DIR / f"{hashlib.sha256(url.encode('utf-8')).hexdigest()[:28]}.json"
    if use_cache and cache_p.exists():
        return json.loads(cache_p.read_text(encoding="utf-8"))

    req_url = _with_optional_api_key(url)
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(req_url, headers={"User-Agent": "jmbailey-bio-alk/1.1"})
            with urllib.request.urlopen(req, timeout=30, context=SSL_CTX) as r:
                d = json.loads(r.read().decode("utf-8"))
            if isinstance(d, dict) and "error" in d:
                raise RuntimeError(f"HTTP-200 OpenFDA error payload for {url}: {str(d['error'])[:200]}")
            if use_cache:
                cache_p.write_text(json.dumps(d), encoding="utf-8")
            time.sleep(0.26)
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
                    empty = {"meta": {"results": {"total": 0}}, "results": []}
                    if use_cache:
                        cache_p.write_text(json.dumps(empty), encoding="utf-8")
                    time.sleep(0.26)
                    return empty
                last_err = RuntimeError(f"Unexpected HTTP 404 (code={err_code!r}) for {url}: {body[:200]}")
            elif e.code == 429:
                retry_after = e.headers.get("retry-after") if e.headers else None
                last_err = RuntimeError(f"OpenFDA HTTP 429 OVER_RATE_LIMIT (retry-after={retry_after}s) for {url}")
                if retry_after and retry_after.isdigit() and int(retry_after) > 120:
                    raise last_err from e
            else:
                last_err = e
            time.sleep(1.0 * (attempt + 1))
        except Exception as e:
            last_err = e
            time.sleep(1.0 * (attempt + 1))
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


def fetch_global_total(fetcher=fetch_json) -> int:
    """Fetch and strictly validate the Global FAERS total (rejects empty results when total > 0)."""
    url = f"{API_EVENT}?limit=1"
    d = fetcher(url)
    tot = _extract_valid_total(d, "global_faers_total")
    res = d.get("results")
    if tot > 0 and (not isinstance(res, list) or len(res) == 0):
        raise RuntimeError(f"OpenFDA returned global total={tot} but empty results for {url}")
    return tot


def faers_count(search_q: str, fetcher=fetch_json) -> int:
    url = f"{API_EVENT}?search={urllib.parse.quote(search_q)}&limit=1"
    d = fetcher(url)
    tot = _extract_valid_total(d, search_q)
    res = d.get("results")
    if tot > 0 and (not isinstance(res, list) or len(res) == 0):
        raise RuntimeError(f"OpenFDA returned total={tot} but empty page-1 results for {search_q}")
    return tot


def ae_expr(pts: list[str]) -> str:
    return " OR ".join(f'patient.reaction.reactionmeddrapt.exact:"{pt}"' for pt in pts)


def _log_hypergeom_pmf(k: int, n1: int, n2: int, m1: int) -> float:
    """Natural-log exact hypergeometric PMF for 2x2 table [[k, n1-k], [m1-k, n2-m1+k]]."""
    N = n1 + n2
    m2 = N - m1
    return (
        math.lgamma(n1 + 1) + math.lgamma(n2 + 1)
        + math.lgamma(m1 + 1) + math.lgamma(m2 + 1)
        - math.lgamma(N + 1)
        - math.lgamma(k + 1) - math.lgamma(n1 - k + 1)
        - math.lgamma(m1 - k + 1) - math.lgamma(n2 - m1 + k + 1)
    )


def exact_fisher_log10_p(a: int, b: int, c: int, d: int, pval: float) -> float:
    """Return exact log10(p) without underflow to -inf/0.0 for extreme 2x2 tables."""
    if pval > 1e-300:
        return round(math.log10(pval), 3)
    n1 = a + b
    n2 = c + d
    m1 = a + c
    k_lo = max(0, m1 - n2)
    k_hi = min(n1, m1)
    lp_obs = _log_hypergeom_pmf(a, n1, n2, m1)
    # Sum probabilities in log space for all outcomes with PMF <= PMF(obs) (two-sided exact Fisher)
    log_terms = []
    # For extreme enrichment/depletion, scan both tails around the extremes quickly
    mean_k = (n1 * m1) / (n1 + n2) if (n1 + n2) else 0.0
    if a >= mean_k:
        # Upper tail from a..k_hi, plus matching lower tail from k_lo upward while pmf <= lp_obs
        for k in range(a, k_hi + 1):
            lp = _log_hypergeom_pmf(k, n1, n2, m1)
            if lp <= lp_obs + 1e-12:
                log_terms.append(lp)
            if lp < lp_obs - 40.0:
                break
        for k in range(k_lo, a):
            lp = _log_hypergeom_pmf(k, n1, n2, m1)
            if lp <= lp_obs + 1e-12:
                log_terms.append(lp)
            else:
                break
    else:
        for k in range(a, k_lo - 1, -1):
            lp = _log_hypergeom_pmf(k, n1, n2, m1)
            if lp <= lp_obs + 1e-12:
                log_terms.append(lp)
            if lp < lp_obs - 40.0:
                break
        for k in range(k_hi, a, -1):
            lp = _log_hypergeom_pmf(k, n1, n2, m1)
            if lp <= lp_obs + 1e-12:
                log_terms.append(lp)
            else:
                break
    if not log_terms:
        return round(lp_obs / math.log(10.0), 3)
    m_lp = max(log_terms)
    ln_p = m_lp + math.log(sum(math.exp(x - m_lp) for x in log_terms))
    return round(min(0.0, ln_p / math.log(10.0)), 3)


def format_fisher_p(pval: float) -> str:
    """Format Fisher p-value avoiding literal 0.0000e+00 underflow."""
    if pval == 0.0 or pval < 1e-300:
        return "<1e-300"
    return f"{pval:.4e}"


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
    log10_p = exact_fisher_log10_p(a, b, c, d, float(pval))
    sig = "STRONG_SIGNAL" if (a >= 3 and ci_lo > 1.0 and ic025 > 0.0) else ("SIGNAL" if (a >= 3 and ci_lo > 1.0) else "NO_SIGNAL")
    return {
        "a": a, "b": b, "c": c, "d": d,
        "pct": round(pct, 6),
        "ror": round(ror, 6),
        "ci_lo": round(ci_lo, 6),
        "ci_hi": round(ci_hi, 6),
        "prr": round(prr, 6),
        "ic025": round(ic025, 6),
        "fisher_p": format_fisher_p(float(pval)),
        "log10_p": log10_p,
        "bh_fdr_q": "",
        "signal": sig,
    }


def verify_nsclc_zero_leakage() -> dict:
    """Live-assert 0 leakage of SCLC, nonspecific Lung neoplasm, neuroblastoma, and ALCL inside NSCLC_IND."""
    checks = {}
    for exact_term in NSCLC_EXCLUDED_EXACT_LEAKS:
        cnt = faers_count(f'({NSCLC_IND}) AND patient.drug.drugindication.exact:"{exact_term}"')
        checks[exact_term] = cnt
        assert cnt == 0, f"NSCLC_Only indication leakage detected for {exact_term!r}: {cnt} reports!"
    for phrase in ("neuroblastoma", "anaplastic large cell"):
        cnt = faers_count(f'({NSCLC_IND}) AND patient.drug.drugindication:"{phrase}"')
        checks[phrase] = cnt
        assert cnt == 0, f"NSCLC_Only indication leakage detected for {phrase!r}: {cnt} reports!"
    print(f"Verified 0 NSCLC_Only indication leakage across all 6 exclusion guards: {checks}")
    return checks


def run_cohort(cohort_name: str, stratum_q: str | None) -> list[dict]:
    if stratum_q:
        n_total = faers_count(stratum_q)
    else:
        n_total = fetch_global_total()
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
                "log10_p": st["log10_p"],
                "bh_fdr_q": "",
                "signal": st["signal"],
            })
    return rows


def _format_ddi_row(cohort_label, label, comp_label, ae_name, a1, n1, a2, n2, section="ddi_fisher"):
    b1, b2 = max(0, n1 - a1), max(0, n2 - a2)
    pct1 = 100.0 * a1 / n1 if n1 else 0.0
    pct2 = 100.0 * a2 / n2 if n2 else 0.0
    if n1 == 0 or n2 == 0:
        orr, pval, lo, hi, log10_p = None, None, None, None, ""
    else:
        orr, pval = fisher_exact([[a1, b1], [a2, b2]], alternative="two-sided")
        pval = float(pval)
        log10_p = exact_fisher_log10_p(a1, b1, a2, b2, pval)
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
    p_s = format_fisher_p(pval) if pval is not None else "n/a"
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
        "fisher_p": format_fisher_p(pval) if pval is not None else "",
        "log10_p": log10_p,
        "bh_fdr_q": "",
        "signal": sig,
        "_raw_p": pval,
    }


def apply_ddi_bh_fdr(rows: list[dict]) -> None:
    """Compute Benjamini-Hochberg FDR q-values separately within Global and NSCLC_Only DDI Fisher test families."""
    for coh in ("Global", "NSCLC_Only"):
        idxs = [i for i, r in enumerate(rows) if r["section"] == "ddi_fisher" and r["cohort"] == coh and r.get("_raw_p") is not None]
        if not idxs:
            continue
        pvals = [rows[i]["_raw_p"] for i in idxs]
        _, qvals, _, _ = multipletests(pvals, method="fdr_bh")
        for idx, q in zip(idxs, qvals):
            rows[idx]["bh_fdr_q"] = f"{float(q):.4e}"
    for r in rows:
        r.pop("_raw_p", None)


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
    s_clean = str(s or "").strip()
    if len(s_clean) < 8:
        return None
    try:
        return datetime.strptime(s_clean[:8], "%Y%m%d")
    except Exception:
        return None


class UnionFind:
    def __init__(self, items):
        self.parent = {x: x for x in sorted(items)}

    def find(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            lo, hi = (ra, rb) if ra < rb else (rb, ra)
            self.parent[hi] = lo


def _canonical_drug_sort_key(dr: dict) -> tuple:
    st = str(dr.get("drugstartdate") or "").strip()[:8] or "99999999"
    en = str(dr.get("drugenddate") or "").strip()[:8] or "99999999"
    ch = str(dr.get("drugcharacterization") or "9").strip()
    gn = " ".join(sorted(str(g).strip().lower() for g in (dr.get("openfda", {}) or {}).get("generic_name", [])))
    mp = str(dr.get("medicinalproduct") or "").strip().lower()
    ind = str(dr.get("drugindication") or "").strip().lower()
    return (st, en, ch, gn, mp, ind)


def _prefer_nonempty_min(a: str, b: str, empty_sentinel: str = "") -> str:
    a_empty = (not a) or (a == empty_sentinel)
    b_empty = (not b) or (b == empty_sentinel)
    if a_empty and b_empty:
        return empty_sentinel
    if a_empty:
        return b
    if b_empty:
        return a
    return min(a, b)


def canonicalize_faers_record(rec: dict, drug_name: str) -> dict:
    """Parse a single OpenFDA report into a canonical, inner-order-invariant summary dict."""
    ver = int(rec.get("safetyreportversion") or 0)
    death = str(rec.get("seriousnessdeath") or "0") == "1"
    hosp = str(rec.get("seriousnesshospitalization") or "0") == "1"
    lt = str(rec.get("seriousnesslifethreatening") or "0") == "1"
    country = (rec.get("occurcountry") or "UNSPECIFIED").strip().upper() or "UNSPECIFIED"
    pat = rec.get("patient", {}) or {}
    pts = sorted({(rx.get("reactionmeddrapt") or "").strip().upper() for rx in (pat.get("reaction") or []) if rx.get("reactionmeddrapt")})

    dup_obj = rec.get("reportduplicate")
    dup_nums = set()
    if isinstance(dup_obj, dict):
        dn = str(dup_obj.get("duplicatenumb") or "").strip().upper()
        if dn:
            dup_nums.add(dn)
    elif isinstance(dup_obj, list):
        for item in dup_obj:
            if isinstance(item, dict):
                dn = str(item.get("duplicatenumb") or "").strip().upper()
                if dn:
                    dup_nums.add(dn)
    comp_num = str(rec.get("companynumb") or "").strip().upper()
    linkage_ids = sorted(dup_nums | ({comp_num} if comp_num else set()))

    rec_date = str(rec.get("receiptdate") or "").strip()
    rec_dt = parse_yyyymmdd(rec_date)

    # Sort patient.drug[] deterministically by (start_date, end_date, drugcharacterization, generic_name, ...)
    # so reversing patient.drug[] ALWAYS produces the exact same start_str, dur_days, and attribution!
    drug_list = sorted(pat.get("drug") or [], key=_canonical_drug_sort_key)

    dur_days = None
    start_str = ""
    exact_drug_suspect = False
    report_inds = set()
    drug_entry_inds = set()
    for dr in drug_list:
        ind = str(dr.get("drugindication") or "").strip().lower()
        if ind:
            report_inds.add(ind)
        gn = " ".join(sorted(str(g).strip().lower() for g in (dr.get("openfda", {}) or {}).get("generic_name", [])))
        mp = str(dr.get("medicinalproduct") or "").strip().lower()
        if drug_name in gn or drug_name in mp:
            if ind:
                drug_entry_inds.add(ind)
            if str(dr.get("drugcharacterization") or "").strip() == "1":
                exact_drug_suspect = True
            raw_st = str(dr.get("drugstartdate") or "").strip()[:8]
            if raw_st and (not start_str or raw_st < start_str):
                start_str = raw_st
            if dur_days is None:
                st = parse_yyyymmdd(dr.get("drugstartdate"))
                en = parse_yyyymmdd(dr.get("drugenddate")) or rec_dt
                if st and en and 0 <= (en - st).days <= 3650:
                    dur_days = (en - st).days

    nsclc_keys = ("non-small cell lung", "lung adenocarcinoma", "squamous cell carcinoma of lung")
    rep_blob = " | ".join(sorted(report_inds))
    ent_blob = " | ".join(sorted(drug_entry_inds))
    return {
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
        "sex": str(pat.get("patientsex") or "").strip(),
        "age": str(pat.get("patientonsetage") or "").strip(),
        "age_unit": str(pat.get("patientonsetageunit") or "").strip(),
        "duplicatenums": sorted(dup_nums),
        "companynumb": comp_num,
        "linkage_ids": linkage_ids,
        "pts": pts,
    }


def merge_same_version_records(cur: dict, cand: dict) -> dict:
    """Commutative, associative, strictly order-invariant merge for tied (same safetyreportid, same version) records."""
    days_vals = [d for d in (cur["days"], cand["days"]) if d is not None]
    merged_days = min(days_vals) if days_vals else None
    starts = [s for s in (cur["start_date"], cand["start_date"]) if s]
    merged_start = min(starts) if starts else ""
    receipts = [r for r in (cur["receipt_ym"], cand["receipt_ym"]) if r]
    merged_receipt = max(receipts) if receipts else ""
    # Keep (age, age_unit) paired atomically so equal-version records never mix age from one record with age_unit from another
    age_pairs = sorted({(r["age_unit"], r["age"]) for r in (cur, cand) if r["age"]})
    merged_age_unit, merged_age = age_pairs[0] if age_pairs else ("", "")
    return {
        "ver": cur["ver"],
        "death": cur["death"] or cand["death"],
        "hosp": cur["hosp"] or cand["hosp"],
        "lt": cur["lt"] or cand["lt"],
        "days": merged_days,
        "start_date": merged_start,
        "receipt_ym": merged_receipt,
        "exact_suspect": cur["exact_suspect"] or cand["exact_suspect"],
        "is_nsclc_report": cur["is_nsclc_report"] or cand["is_nsclc_report"],
        "is_nsclc_entry": cur["is_nsclc_entry"] or cand["is_nsclc_entry"],
        "country": _prefer_nonempty_min(cur["country"], cand["country"], "UNSPECIFIED"),
        "sex": _prefer_nonempty_min(cur["sex"], cand["sex"], ""),
        "age": merged_age,
        "age_unit": merged_age_unit,
        "duplicatenums": sorted(set(cur["duplicatenums"]) | set(cand["duplicatenums"])),
        "companynumb": _prefer_nonempty_min(cur["companynumb"], cand["companynumb"], ""),
        "linkage_ids": sorted(set(cur["linkage_ids"]) | set(cand["linkage_ids"])),
        "pts": sorted(set(cur["pts"]) | set(cand["pts"])),
    }


def deduplicate_raw_records(raw_records: list[dict], drug_name: str) -> dict[str, dict]:
    """Strictly order-invariant safetyreportid version deduplication with deterministic equal-version merging."""
    seen: dict[str, dict] = {}
    for rec in raw_records:
        rid = rec.get("safetyreportid")
        if not rid:
            continue
        rid = str(rid).strip()
        parsed = canonicalize_faers_record(rec, drug_name)
        if rid not in seen or parsed["ver"] > seen[rid]["ver"]:
            seen[rid] = parsed
        elif parsed["ver"] == seen[rid]["ver"]:
            seen[rid] = merge_same_version_records(seen[rid], parsed)
    return {k: seen[k] for k in sorted(seen.keys())}


def union_find_collapse(records: dict[str, dict], focal_pts: set[str]) -> tuple[int, int, list[list[str]]]:
    """Heuristic cross-manufacturer duplicate clustering via unified duplicatenumb/companynumb ID_LINK + demographic/date/age_unit fingerprints."""
    rids = sorted(records.keys())
    uf = UnionFind(rids)
    key_to_rids = defaultdict(list)

    for rid in rids:
        rec = records[rid]
        # Unified shared linkage namespace across reportduplicate.duplicatenumb AND companynumb
        for tok in rec["linkage_ids"]:
            if tok:
                key_to_rids[("ID_LINK", tok)].append(rid)
        # Strict demographic + age_unit + focal PT + date/start fingerprint
        ctry = rec["country"]
        sex = rec["sex"]
        age = rec["age"]
        age_unit = rec["age_unit"]
        f_pts = tuple(sorted(pt for pt in rec["pts"] if pt in focal_pts))
        if ctry != "UNSPECIFIED" and sex and age and f_pts:
            if rec["start_date"]:
                key_to_rids[("PAT_START", ctry, sex, age, age_unit, rec["start_date"], f_pts)].append(rid)
            if len(rec["pts"]) >= 3 and rec["receipt_ym"]:
                key_to_rids[("PAT_FULLPTS", ctry, sex, age, age_unit, rec["receipt_ym"][:4], tuple(rec["pts"]))].append(rid)

    for bucket in key_to_rids.values():
        if len(bucket) > 1:
            sb = sorted(bucket)
            base = sb[0]
            for other in sb[1:]:
                uf.union(base, other)

    clusters = defaultdict(list)
    for rid in rids:
        clusters[uf.find(rid)].append(rid)
    multi = sorted([sorted(v) for v in clusters.values() if len(v) > 1])
    return len(rids), len(clusters), multi


def fetch_paginated_events(search_q: str, max_pages: int = 5, fetcher=fetch_json) -> tuple[list[dict], int]:
    """Fetch up to max_pages*100 records with strict page-N empty, short non-final page, and total-drop truncation guards."""
    raw_records: list[dict] = []
    expected_total = 0
    target_n = 0

    for page in range(max_pages):
        skip = page * 100
        if page > 0 and skip >= target_n:
            break
        url = f"{API_EVENT}?search={urllib.parse.quote(search_q)}&limit=100&skip={skip}"
        d = fetcher(url)
        page_total = _extract_valid_total(d, url)
        res = d.get("results")

        if page == 0:
            expected_total = page_total
            if expected_total == 0:
                return [], 0
            target_n = min(expected_total, max_pages * 100)
        else:
            if page_total == 0:
                raise RuntimeError(
                    f"OpenFDA pagination total dropped to 0 on page {page + 1} (skip={skip}, expected_total={expected_total}) for {url}"
                )

        if not isinstance(res, list) or len(res) == 0:
            raise RuntimeError(
                f"OpenFDA pagination truncation: empty results on page {page + 1} (skip={skip} < target_n={target_n}, total={page_total}) for {url}"
            )

        remaining_target = target_n - skip
        expected_page_len = min(100, remaining_target)
        if skip + len(res) < target_n and len(res) < 100:
            raise RuntimeError(
                f"OpenFDA short non-final page on page {page + 1}: got {len(res)} < {expected_page_len} "
                f"(skip={skip}, target_n={target_n}, total={page_total}) for {url}"
            )

        raw_records.extend(res)
        if skip + len(res) >= target_n:
            break

    return raw_records, expected_total


def audit_case_level_uf(drug_name: str, drug_q: str, ae_name: str, extra_q: str | None = None, label_override: str | None = None, max_pages: int = 5):
    """Global FAERS (capped at first max_pages*100 records) order-invariant deduplication & heuristic Union-Find clustering."""
    ae_q = ae_expr(AE_CLUSTERS[ae_name])
    q = f"({drug_q} AND patient.drug.drugcharacterization:1) AND ({ae_q})"
    if extra_q:
        q = f"({q}) AND ({extra_q})"

    raw_records, total_reported = fetch_paginated_events(q, max_pages=max_pages)
    seen = deduplicate_raw_records(raw_records, drug_name)

    n_uniq, n_uf_clusters, multi_clusters = union_find_collapse(seen, set(AE_CLUSTERS[ae_name]))
    uf = UnionFind(list(seen.keys()))
    for cl in multi_clusters:
        for other in cl[1:]:
            uf.union(cl[0], other)
    cl_map = defaultdict(list)
    for rid in sorted(seen.keys()):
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
    capped = total_reported > max_pages * 100
    summary = {
        "label": lbl,
        "scope": f"Global FAERS ({'capped at first ' + str(max_pages * 100) + ' records' if capped else 'complete capture'})",
        "drug": drug_name,
        "ae": ae_name,
        "api_total": total_reported,
        "sampled_unique_safetyreportids": n_uniq,
        "heuristic_uf_clusters": n_uf_clusters,
        "uf_merged_duplicate_reports": n_uniq - n_uf_clusters,
        "uf_multi_report_clusters_n": len(multi_clusters),
        "exact_drug_suspect_clusters": n_exact_susp,
        "nsclc_report_level_clusters": n_nsclc_rep,
        "nsclc_drug_entry_level_clusters": n_nsclc_ent,
        "all_cause_death_clusters": n_death,
        "all_cause_death_pct": round(100.0 * n_death / n_uf_clusters, 1) if n_uf_clusters else 0.0,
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
        f"death={n_death:3d}({summary['all_cause_death_pct']:4.1f}%) hosp={n_hosp:3d}({summary['hosp_pct']:4.1f}%) "
        f"medDur={med_d}d (n={len(days_list)}/{n_uf_clusters})"
    )
    return summary


def run_self_tests() -> None:
    """Automated inline unit tests verifying strict order invariance, cross-ID linkage, age-unit separation, and page-N truncation guards."""
    # 1. Order invariance under top-level reversal, inner patient.drug[] reversal, and equal-version conflict tie-breaking
    drugs_pair = [
        {
            "drugcharacterization": "1",
            "medicinalproduct": "ALUNBRIG",
            "openfda": {"generic_name": ["BRIGATINIB"]},
            "drugindication": "Non-small cell lung cancer",
            "drugstartdate": "20240110",
            "drugenddate": "20240117",
        },
        {
            "drugcharacterization": "2",
            "medicinalproduct": "BRIGATINIB",
            "openfda": {"generic_name": ["BRIGATINIB"]},
            "drugindication": "Lung adenocarcinoma",
            "drugstartdate": "20240201",
            "drugenddate": "20240501",
        },
    ]
    base_records = [
        # Identical safetyreportid & version=2 with conflicting seriousness/reactions/country/dates
        {
            "safetyreportid": "1001",
            "safetyreportversion": "2",
            "seriousnessdeath": "0",
            "seriousnesshospitalization": "1",
            "occurcountry": "US",
            "receiptdate": "20240201",
            "companynumb": "MFR-ALPHA-001",
            "patient": {
                "patientsex": "1",
                "patientonsetage": "55",
                "patientonsetageunit": "801",
                "reaction": [{"reactionmeddrapt": "PNEUMONITIS"}],
                "drug": list(drugs_pair),
            },
        },
        {
            "safetyreportid": "1001",
            "safetyreportversion": "2",
            "seriousnessdeath": "1",
            "seriousnesshospitalization": "0",
            "occurcountry": "JP",
            "receiptdate": "20240301",
            "reportduplicate": {"duplicatenumb": "DUP-SHARED-99"},
            "patient": {
                "patientsex": "1",
                "patientonsetage": "55",
                "patientonsetageunit": "801",
                "reaction": [{"reactionmeddrapt": "INTERSTITIAL LUNG DISEASE"}],
                "drug": list(reversed(drugs_pair)),
            },
        },
        # Cross-namespace linkage: record 1002 duplicatenumb matches record 1001 companynumb ("MFR-ALPHA-001")!
        {
            "safetyreportid": "1002",
            "safetyreportversion": "1",
            "seriousnessdeath": "0",
            "occurcountry": "US",
            "receiptdate": "20240205",
            "reportduplicate": [{"duplicatenumb": "MFR-ALPHA-001"}],
            "patient": {
                "patientsex": "1",
                "patientonsetage": "55",
                "patientonsetageunit": "801",
                "reaction": [{"reactionmeddrapt": "PNEUMONITIS"}],
                "drug": list(drugs_pair),
            },
        },
        # Age-unit separation test: same country/sex/age/start_date/PT, but age_unit 801 (Years) vs 802 (Months) -> MUST NOT merge!
        {
            "safetyreportid": "2001",
            "safetyreportversion": "1",
            "occurcountry": "DE",
            "receiptdate": "20240310",
            "patient": {
                "patientsex": "2",
                "patientonsetage": "10",
                "patientonsetageunit": "801",
                "reaction": [{"reactionmeddrapt": "PNEUMONITIS"}],
                "drug": [drugs_pair[0]],
            },
        },
        {
            "safetyreportid": "2002",
            "safetyreportversion": "1",
            "occurcountry": "DE",
            "receiptdate": "20240310",
            "patient": {
                "patientsex": "2",
                "patientonsetage": "10",
                "patientonsetageunit": "802",
                "reaction": [{"reactionmeddrapt": "PNEUMONITIS"}],
                "drug": [drugs_pair[0]],
            },
        },
    ]

    # Build a variant with BOTH top-level list reversed AND every inner patient.drug[] & reaction[] reversed
    rev_records = []
    for r in reversed(base_records):
        rc = json.loads(json.dumps(r))
        rc["patient"]["drug"] = list(reversed(rc["patient"]["drug"]))
        rc["patient"]["reaction"] = list(reversed(rc["patient"]["reaction"]))
        rev_records.append(rc)

    d_fwd = deduplicate_raw_records(base_records, "brigatinib")
    d_rev = deduplicate_raw_records(rev_records, "brigatinib")
    assert d_fwd == d_rev, f"Order-invariance FAILED:\nFWD={d_fwd}\nREV={d_rev}"
    assert d_fwd["1001"]["death"] is True and d_fwd["1001"]["hosp"] is True, "Equal-version OR merge failed"
    assert d_fwd["1001"]["days"] == 7, f"Expected deterministic earliest course duration 7d, got {d_fwd['1001']['days']}"

    uf_fwd = union_find_collapse(d_fwd, set(AE_CLUSTERS["ILD_Pneumonitis"]))
    uf_rev = union_find_collapse(d_rev, set(AE_CLUSTERS["ILD_Pneumonitis"]))
    assert uf_fwd == uf_rev, f"Union-Find order invariance FAILED: {uf_fwd} vs {uf_rev}"
    # 4 unique IDs (1001, 1002, 2001, 2002) -> 1001 & 1002 collapse via shared ID_LINK; 2001 & 2002 stay distinct (age_unit 801 vs 802) -> 3 clusters!
    assert uf_fwd == (4, 3, [["1001", "1002"]]), f"Unexpected UF collapse result: {uf_fwd}"

    # 2. Strict pagination & global-total truncation guard mock tests
    def mock_page2_empty(url: str):
        if "skip=0" in url:
            return {"meta": {"results": {"total": 220}}, "results": [{"safetyreportid": str(i)} for i in range(100)]}
        return {"meta": {"results": {"total": 220}}, "results": []}

    raised = False
    try:
        fetch_paginated_events("test_q", max_pages=5, fetcher=mock_page2_empty)
    except RuntimeError:
        raised = True
    assert raised, "Page-2 empty results (total=220) MUST raise RuntimeError!"

    def mock_short_nonfinal(url: str):
        if "skip=0" in url:
            return {"meta": {"results": {"total": 220}}, "results": [{"safetyreportid": str(i)} for i in range(50)]}
        return {"meta": {"results": {"total": 220}}, "results": [{"safetyreportid": str(i)} for i in range(100, 200)]}

    raised_short = False
    try:
        fetch_paginated_events("test_q", max_pages=5, fetcher=mock_short_nonfinal)
    except RuntimeError:
        raised_short = True
    assert raised_short, "Short non-final page (50 < 100 when total=220) MUST raise RuntimeError!"

    def mock_total_drop(url: str):
        if "skip=0" in url:
            return {"meta": {"results": {"total": 220}}, "results": [{"safetyreportid": str(i)} for i in range(100)]}
        return {"meta": {"results": {"total": 0}}, "results": []}

    raised_drop = False
    try:
        fetch_paginated_events("test_q", max_pages=5, fetcher=mock_total_drop)
    except RuntimeError:
        raised_drop = True
    assert raised_drop, "Page-2 total drop to 0 (after page-1 total=220) MUST raise RuntimeError!"

    raised_global = False
    try:
        fetch_global_total(fetcher=lambda _u: {"meta": {"results": {"total": 21054159}}, "results": []})
    except RuntimeError:
        raised_global = True
    assert raised_global, "Global-total empty results MUST raise RuntimeError!"

    # 3. Verify phenobarbital & primidone are NOT in STRONG_CYP3A_INDUCER_Q and exact_fisher_log10_p handles underflow
    assert "phenobarbital" not in STRONG_CYP3A_INDUCER_Q.lower()
    assert "primidone" not in STRONG_CYP3A_INDUCER_Q.lower()
    lp_ext = exact_fisher_log10_p(410, 1863, 144, 126797, 0.0)
    assert lp_ext < -400, f"Expected exact log10_p < -400 for lorlatinib hyperlipidemia, got {lp_ext}"
    assert format_fisher_p(0.0) == "<1e-300"

    print("PASS: All FAERS inline unit tests passed (order invariance, drug[] reversal, tie-break, ID_LINK, age_unit, page-N & global-total truncation guards, log10_p)!")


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
    # Always execute deterministic inline unit tests first
    run_self_tests()
    if "--unit-tests-only" in sys.argv:
        return

    cases_and_labels_only = "--cases-and-labels-only" in sys.argv
    if not cases_and_labels_only:
        # 0. Verify 0 SCLC / nonspecific Lung neoplasm / NB / ALCL leakage inside NSCLC_IND live!
        verify_nsclc_zero_leakage()

        rows = []
        # 1. Global + Strictly NSCLC-Stratified disproportionality across 6 drugs x 13 AE clusters
        rows += run_cohort("Global_FAERS", None)
        rows += run_cohort("NSCLC_Only", NSCLC_IND)

        # 2. Strictly Disjoint Real-World Fisher DDIs (Global AND Strictly NSCLC_Only) + BH-FDR q-values
        print("\n=== Strictly Disjoint Exact Two-Sided Fisher Real-World DDI Audit ===")
        for clabel, stratum in [("Global", None), ("NSCLC_Only", NSCLC_IND)]:
            st_and = f" AND ({stratum})" if stratum else ""
            lorla_b = f'({DRUGS[0][1]} AND patient.drug.drugcharacterization:1){st_and}'
            alec_b  = f'({DRUGS[1][1]} AND patient.drug.drugcharacterization:1){st_and}'
            brig_b  = f'({DRUGS[2][1]} AND patient.drug.drugcharacterization:1){st_and}'
            ceri_b  = f'({DRUGS[3][1]} AND patient.drug.drugcharacterization:1){st_and}'
            criz_b  = f'({DRUGS[4][1]} AND patient.drug.drugcharacterization:1){st_and}'
            all_b   = f'(({ALL_ALK_Q}) AND patient.drug.drugcharacterization:1){st_and}'

            # Family 1: Strong CYP3A4 Inducers (FDA strict list) + Lorlatinib & All ALK TKIs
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

        apply_ddi_bh_fdr(rows)

        out_csv = BASE_DIR / "faers_alk_results.csv"
        with open(out_csv, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"\nSaved {out_csv} ({len(rows)} rows)")

    # 3. Global FAERS Heuristic Union-Find Deduplicated Case-Level & Focal DDI Forensic Audits (capped at 500 records/stratum)
    print("\n=== Global FAERS Heuristic Union-Find Case-Level & Focal DDI Forensic Audits ===")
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
