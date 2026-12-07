#!/usr/bin/env python3
"""Pillar 3: Strictly Melanoma-Stratified OpenFDA FAERS Pharmacovigilance Audit
of skin and other report-level endpoints, with MEK co-report and FDA label audits.

Portable, standalone script (zero hardcoded user paths). Uses strict `.exact` MedDRA
Preferred Term matching and strict OpenFDA NOT_FOUND->0 vs real-error RuntimeError semantics.
Outputs:
  - faers_raf_results.csv
  - faers_raf_ddi_audit.csv
  - faers_raf_label_audit.csv
  - faers_raf_audit.json
"""

from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import math
import os
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
from decimal import Decimal, localcontext
from pathlib import Path
from typing import Any

import certifi
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parent
CACHE_DIR = Path(os.environ.get("BIO_API_CACHE_DIR", str(ROOT / ".cache"))) / "openfda"
USER_AGENT = "jmbailey-bio-open-science/1.0"
SSL_CTX = ssl.create_default_context(cafile=certifi.where())

MELANOMA_STRATUM_QUERY = (
    '(patient.drug.drugindication:"MELANOMA" '
    'OR patient.drug.drugindication:"MALIGNANT MELANOMA" '
    'OR patient.drug.drugindication:"METASTATIC MALIGNANT MELANOMA")'
)

ALL_DRUGS = [
    ("VEMURAFENIB", "Type_I1/2_BRAF"),
    ("DABRAFENIB", "Type_I1/2_BRAF"),
    ("ENCORAFENIB", "Type_I1/2_BRAF"),
    ("TRAMETINIB", "MEK_Inhibitor"),
    ("COBIMETINIB", "MEK_Inhibitor"),
    ("BINIMETINIB", "MEK_Inhibitor"),
    ("TOVORAFENIB", "Type_II_PanRAF"),
]

MELANOMA_DRUGS = [d for d in ALL_DRUGS if d[0] != "TOVORAFENIB"]

# Strictly verified Title-Case MedDRA Preferred Terms (queried via reactionmeddrapt.exact)
ENDPOINTS: dict[str, list[str]] = {
    "Cutaneous_SCC_Keratoacanthoma": [
        "Squamous cell carcinoma of skin",
        "Keratoacanthoma",
        "Squamous cell carcinoma",
        "Skin papilloma",
        "Actinic keratosis",
    ],
    "cSCC_KA_Malignant_Strict": [
        "Squamous cell carcinoma of skin",
        "Keratoacanthoma",
        "Squamous cell carcinoma",
    ],
    "Pyrexia_Febrile_Syndrome": [
        "Pyrexia",
        "Chills",
    ],
    "Photosensitivity_Severe_Cutaneous": [
        "Photosensitivity reaction",
        "Sunburn",
        "Stevens-Johnson syndrome",
        "Toxic epidermal necrolysis",
    ],
    "Cardiomyopathy_LVEF_QT_Prolongation": [
        "Ejection fraction decreased",
        "Cardiomyopathy",
        "Cardiac failure",
        "Electrocardiogram QT prolonged",
    ],
    "Ocular_Retinopathy_Uveitis": [
        "Uveitis",
        "Chorioretinopathy",
        "Retinal detachment",
        "Retinal vein occlusion",
    ],
    "Hepatotoxicity_Transaminitis": [
        "Alanine aminotransferase increased",
        "Aspartate aminotransferase increased",
        "Hepatotoxicity",
        "Drug-induced liver injury",
    ],
}


def fetch_openfda_json(url: str, retries: int = 4, timeout: int = 30, min_sleep_s: float = 0.26) -> dict[str, Any]:
    """Fetch OpenFDA JSON with strict NOT_FOUND->0 vs real-error exception semantics."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cfile = CACHE_DIR / f"openfda_{hashlib.sha256(url.encode('utf-8')).hexdigest()[:24]}.json"
    if cfile.exists():
        return json.loads(cfile.read_text(encoding="utf-8"))

    last_err: Exception | None = None
    for attempt in range(retries + 1):
        time.sleep(min(2.0 ** attempt, 12.0) if attempt > 0 else min_sleep_s)
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, context=SSL_CTX, timeout=timeout) as resp:
                payload = json.loads(resp.read().decode("utf-8"))
                if not isinstance(payload, dict):
                    raise RuntimeError(f"Non-object JSON from OpenFDA: {url}")
                if "error" in payload:
                    raise RuntimeError(f"OpenFDA API error: {payload['error']}")
                if "count=" not in url and "meta" not in payload:
                    raise RuntimeError(f"OpenFDA payload missing meta block: {url}")
                cfile.write_text(json.dumps(payload), encoding="utf-8")
                return payload
        except urllib.error.HTTPError as exc:
            raw = exc.read().decode("utf-8", errors="replace") if exc.fp else ""
            if exc.code == 404:
                try:
                    parsed = json.loads(raw)
                    err = parsed.get("error", {}) if isinstance(parsed, dict) else {}
                    code = str(err.get("code", "")).upper()
                    msg = str(err.get("message", ""))
                    if code == "NOT_FOUND" and "no matches found" in msg.lower():
                        empty = {"meta": {"results": {"total": 0}}, "results": [], "_openfda_not_found": True}
                        cfile.write_text(json.dumps(empty), encoding="utf-8")
                        return empty
                    raise RuntimeError(f"OpenFDA HTTP 404 ({code}): {msg}") from exc
                except RuntimeError:
                    raise
                except Exception as pexc:
                    raise RuntimeError(f"OpenFDA HTTP 404 unparseable body: {raw[:200]}") from pexc
            if exc.code in {429, 500, 502, 503, 504} and attempt < retries:
                last_err = exc
                continue
            raise RuntimeError(f"OpenFDA HTTP {exc.code}: {raw[:200]}") from exc
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            if attempt < retries:
                last_err = exc
                continue
            raise RuntimeError(f"OpenFDA network failure after {retries + 1} tries: {exc}") from exc
    raise RuntimeError(f"OpenFDA exhausted retries for {url}: {last_err}")


def faers_total(search_expr: str) -> int:
    url = "https://api.fda.gov/drug/event.json?search=" + urllib.parse.quote(search_expr, safe=":+[]\"()") + "&limit=1"
    data = fetch_openfda_json(url)
    return int(data["meta"]["results"]["total"])


def drug_q(generic_name: str) -> str:
    return f'patient.drug.openfda.generic_name.exact:"{generic_name}"'


def endpoint_q(terms: list[str]) -> str:
    parts = [f'patient.reaction.reactionmeddrapt.exact:"{t}"' for t in terms]
    return "(" + " OR ".join(parts) + ")"


def fisher_probability(a: int, b: int, c: int, d: int) -> Decimal:
    """Two-sided probability under fixed margins, including representable tiny tails."""
    p = fisher_exact([[a, b], [c, d]], alternative="two-sided").pvalue
    if p > 1e-280:
        return Decimal(str(p))
    # Orient the smaller sample on the draws axis. Integer weights determine
    # which equally or less probable tables belong to Fisher's two tails.
    n, k, draws = a + b + c + d, a + c, a + b
    lo, hi = max(0, draws - n + k), min(k, draws)
    mode = min(hi, ((draws + 1) * (k + 1)) // (n + 2))

    def weight(x):
        return math.comb(k, x) * math.comb(n - k, draws - x)

    observed = weight(a)
    left, right = lo - 1, mode
    while right - left > 1:
        mid = (left + right) // 2
        if weight(mid) <= observed:
            left = mid
        else:
            right = mid
    upper, lower = hi + 1, mode
    while upper - lower > 1:
        mid = (upper + lower) // 2
        if weight(mid) <= observed:
            upper = mid
        else:
            lower = mid

    with localcontext() as ctx:
        ctx.prec = 55
        denominator = Decimal(math.comb(n, draws))
        answer = Decimal(0)
        for x, step, end in [(left, -1, lo), (upper, 1, hi)]:
            if x < lo or x > hi:
                continue
            term = Decimal(weight(x)) / denominator
            subtotal = term
            while x != end:
                if step < 0:
                    term *= Decimal(x * (n-k-draws+x)) / ((k-x+1) * (draws-x+1))
                else:
                    term *= Decimal((k-x) * (draws-x)) / ((x+1) * (n-k-draws+x+1))
                x += step
                updated = subtotal + term
                if updated == subtotal:
                    break
                subtotal = updated
            answer += subtotal
        return answer


def disproportionality_stats(a: int, b: int, c: int, d: int) -> dict[str, Any]:
    """Compute exact 2x2 ROR (Woolf 95% CI, Haldane 0.5 correction if zero cell),
    PRR, Bayesian IC/IC025 (Bate/Norén shrinkage), and exact two-sided Fisher p."""
    assert a >= 0 and b >= 0 and c >= 0 and d >= 0, f"Negative 2x2 cell: {(a, b, c, d)}"
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    haldane = False
    if 0.0 in (aa, bb, cc, dd):
        haldane = True
        aa += 0.5
        bb += 0.5
        cc += 0.5
        dd += 0.5
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    z = 1.959963984540054
    ci_lo = math.exp(math.log(ror) - z * se)
    ci_hi = math.exp(math.log(ror) + z * se)
    prr = (aa / (aa + bb)) / (cc / (cc + dd))

    # Bayesian Information Component (WHO-UMC shrinkage estimator)
    n_tot = float(a + b + c + d)
    n_drug = float(a + b)
    n_ev = float(a + c)
    exp_a = (n_drug * n_ev) / n_tot if n_tot > 0 else 0.0
    ic = math.log2((a + 0.5) / (exp_a + 0.5))
    ic025 = ic - 3.3 * ((a + 0.5) ** -0.5) - 2.0 * ((a + 0.5) ** -1.5)

    pval = fisher_probability(a, b, c, d)
    return {
        "ROR": ror,
        "CI95_lo": ci_lo,
        "CI95_hi": ci_hi,
        "PRR": prr,
        "IC": ic,
        "IC025": ic025,
        "Fisher_p": pval,
        "haldane_applied": haldane,
    }


def apply_bh_fdr(rows: list[dict[str, Any]], p_col: str = "Fisher_p", q_col: str = "BH_q") -> None:
    m = len(rows)
    if m == 0:
        return
    indexed = sorted(enumerate(rows), key=lambda x: x[1][p_col])
    q_vals = [0.0] * m
    running = Decimal(1)
    for rank_rev in range(m - 1, -1, -1):
        idx, row = indexed[rank_rev]
        rank = rank_rev + 1
        raw_q = row[p_col] * m / rank
        running = min(running, raw_q, 1.0)
        q_vals[idx] = running
    for i, q in enumerate(q_vals):
        rows[i][q_col] = q


def audit_fda_labels() -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for gen in ["VEMURAFENIB", "DABRAFENIB", "ENCORAFENIB", "TOVORAFENIB", "TRAMETINIB", "COBIMETINIB", "BINIMETINIB"]:
        url = (
            "https://api.fda.gov/drug/label.json?search="
            + urllib.parse.quote(f'openfda.generic_name.exact:"{gen}"', safe=":+[]\"()")
            + "&limit=5"
        )
        data = fetch_openfda_json(url)
        results = data.get("results", [])
        # Among the returned records, use the longest warnings text; this does not establish primary NDA status.
        best = max(results, key=lambda r: len(" ".join(r.get("warnings_and_cautions", []) or r.get("warnings", [])))) if results else {}
        brand = ", ".join(best.get("openfda", {}).get("brand_name", [])) or gen
        eff = best.get("effective_time", "")
        bw = " ".join(best.get("boxed_warning", []))
        wp = " ".join(best.get("warnings_and_cautions", []) or best.get("warnings", []))
        wpl = wp.lower()
        rows.append({
            "generic_name": gen,
            "brand_name": brand,
            "effective_date": eff,
            "has_boxed_warning": bool(bw.strip()),
            "warn_new_primary_malignancy": ("new primary" in wpl),
            "warn_cutaneous_scc": ("squamous cell carcinoma" in wpl),
            "warn_keratoacanthoma": ("keratoacanthoma" in wpl),
            "warn_cardiomyopathy_lvef": ("cardiomyopathy" in wpl or "left ventricular" in wpl),
            "warn_ocular_retinopathy": ("retinopathy" in wpl or "retinal" in wpl or "uveitis" in wpl),
            "warn_pyrexia": ("pyrexia" in wpl or "febrile" in wpl),
            "warn_photosensitivity": ("photosensitivity" in wpl),
            "warn_hepatotoxicity": ("hepatotoxicity" in wpl or "liver" in wpl),
            "warnings_char_len": len(wp),
        })
    return rows


def main() -> None:
    print("Auditing Global & Strictly Melanoma-Stratified OpenFDA FAERS...")
    # Query total FAERS database count & Melanoma stratum total
    global_total = faers_total("_exists_:safetyreportid")
    mel_total = faers_total(MELANOMA_STRATUM_QUERY)
    print(f"FAERS Global Total = {global_total:,} | Melanoma Stratum Total = {mel_total:,}")

    # Query endpoint totals in Global and Melanoma strata
    ep_global_totals: dict[str, int] = {}
    ep_mel_totals: dict[str, int] = {}
    for ep_name, terms in ENDPOINTS.items():
        eq = endpoint_q(terms)
        ep_global_totals[ep_name] = faers_total(eq)
        ep_mel_totals[ep_name] = faers_total(f"{MELANOMA_STRATUM_QUERY} AND {eq}")
        print(f"  Endpoint {ep_name:36s}: global={ep_global_totals[ep_name]:7,} | melanoma={ep_mel_totals[ep_name]:6,}")

    # Drug totals in Global and Melanoma strata
    drug_global_totals: dict[str, int] = {}
    drug_mel_totals: dict[str, int] = {}
    for dr, _ in ALL_DRUGS:
        dq = drug_q(dr)
        drug_global_totals[dr] = faers_total(dq)
        drug_mel_totals[dr] = faers_total(f"{dq} AND {MELANOMA_STRATUM_QUERY}")
        print(f"  Drug {dr:14s}: global={drug_global_totals[dr]:6,} | melanoma={drug_mel_totals[dr]:6,}")

    # Build main results table:
    # 1) Melanoma-background-referenced (6 melanoma drugs x 7 endpoints = 42 rows)
    # 2) Global FAERS reference (all 7 drugs including TOVORAFENIB x 7 endpoints = 49 rows)
    mel_rows: list[dict[str, Any]] = []
    glob_rows: list[dict[str, Any]] = []

    for dr, dcls in MELANOMA_DRUGS:
        dq = drug_q(dr)
        n_dr = drug_mel_totals[dr]
        for ep_name, terms in ENDPOINTS.items():
            eq = endpoint_q(terms)
            a = faers_total(f"{dq} AND {MELANOMA_STRATUM_QUERY} AND {eq}")
            b = n_dr - a
            c = ep_mel_totals[ep_name] - a
            d = mel_total - n_dr - c
            stats = disproportionality_stats(a, b, c, d)
            mel_rows.append({
                "stratum": "Melanoma_Background_Referenced",
                "drug": dr,
                "drug_class": dcls,
                "endpoint": ep_name,
                "a_drug_event": a,
                "b_drug_no_event": b,
                "c_bg_event": c,
                "d_bg_no_event": d,
                "drug_total_reports": n_dr,
                "event_rate_pct": 100.0 * a / n_dr if n_dr > 0 else 0.0,
                **stats,
            })
    apply_bh_fdr(mel_rows)

    for dr, dcls in ALL_DRUGS:
        dq = drug_q(dr)
        n_dr = drug_global_totals[dr]
        for ep_name, terms in ENDPOINTS.items():
            eq = endpoint_q(terms)
            a = faers_total(f"{dq} AND {eq}")
            b = n_dr - a
            c = ep_global_totals[ep_name] - a
            d = global_total - n_dr - c
            stats = disproportionality_stats(a, b, c, d)
            glob_rows.append({
                "stratum": "Global_FAERS_Background",
                "drug": dr,
                "drug_class": dcls,
                "endpoint": ep_name,
                "a_drug_event": a,
                "b_drug_no_event": b,
                "c_bg_event": c,
                "d_bg_no_event": d,
                "drug_total_reports": n_dr,
                "event_rate_pct": 100.0 * a / n_dr if n_dr > 0 else 0.0,
                **stats,
            })
    apply_bh_fdr(glob_rows)

    all_faers_rows = mel_rows + glob_rows

    # Strictly Disjoint Melanoma-Stratified Active-Comparator DDI Audit:
    # BRAF + MEK Doublet vs. Disjoint BRAF Monotherapy (no MEK co-report)
    print("\nRunning Strictly Disjoint Melanoma BRAF-Monotherapy vs. BRAF+MEK Doublet Audit...")
    any_mek_q = f"({drug_q('TRAMETINIB')} OR {drug_q('COBIMETINIB')} OR {drug_q('BINIMETINIB')})"
    any_braf_q = f"({drug_q('VEMURAFENIB')} OR {drug_q('DABRAFENIB')} OR {drug_q('ENCORAFENIB')})"

    ddi_pairs = [
        (
            "Vemurafenib+Cobimetinib_vs_Vemurafenib_Mono",
            f"({drug_q('VEMURAFENIB')} AND {drug_q('COBIMETINIB')})",
            f"({drug_q('VEMURAFENIB')} AND NOT {any_mek_q})",
            "Vemurafenib + Cobimetinib",
            "Vemurafenib Mono (no MEK)",
        ),
        (
            "Dabrafenib+Trametinib_vs_Dabrafenib_Mono",
            f"({drug_q('DABRAFENIB')} AND {drug_q('TRAMETINIB')})",
            f"({drug_q('DABRAFENIB')} AND NOT {any_mek_q})",
            "Dabrafenib + Trametinib",
            "Dabrafenib Mono (no MEK)",
        ),
        (
            "Encorafenib+Binimetinib_vs_Encorafenib_Mono",
            f"({drug_q('ENCORAFENIB')} AND {drug_q('BINIMETINIB')})",
            f"({drug_q('ENCORAFENIB')} AND NOT {any_mek_q})",
            "Encorafenib + Binimetinib",
            "Encorafenib Mono (no MEK)",
        ),
        (
            "Any_BRAF+MEK_Doublet_vs_Any_BRAF_Mono",
            f"({any_braf_q} AND {any_mek_q})",
            f"({any_braf_q} AND NOT {any_mek_q})",
            "Any Type I1/2 BRAF + MEK Doublet",
            "Any Type I1/2 BRAF Mono (no MEK)",
        ),
    ]

    ddi_endpoints = [
        "Cutaneous_SCC_Keratoacanthoma",
        "cSCC_KA_Malignant_Strict",
        "Pyrexia_Febrile_Syndrome",
        "Cardiomyopathy_LVEF_QT_Prolongation",
        "Ocular_Retinopathy_Uveitis",
        "Photosensitivity_Severe_Cutaneous",
    ]

    ddi_rows: list[dict[str, Any]] = []
    for comp_id, q_doublet, q_mono, lbl_d, lbl_m in ddi_pairs:
        n_doublet = faers_total(f"{q_doublet} AND {MELANOMA_STRATUM_QUERY}")
        n_mono = faers_total(f"{q_mono} AND {MELANOMA_STRATUM_QUERY}")
        # Verify disjointness: intersection must be strictly 0
        n_overlap = faers_total(f"{q_doublet} AND {q_mono} AND {MELANOMA_STRATUM_QUERY}")
        assert n_overlap == 0, f"Cohort overlap detected for {comp_id}: {n_overlap}"
        for ep_name in ddi_endpoints:
            eq = endpoint_q(ENDPOINTS[ep_name])
            a_d = faers_total(f"{q_doublet} AND {MELANOMA_STRATUM_QUERY} AND {eq}")
            b_d = n_doublet - a_d
            c_m = faers_total(f"{q_mono} AND {MELANOMA_STRATUM_QUERY} AND {eq}")
            d_m = n_mono - c_m
            stats = disproportionality_stats(a_d, b_d, c_m, d_m)
            # Also compute Mono-vs-Doublet inverted OR for easy reading when suppressed
            rate_d = 100.0 * a_d / n_doublet if n_doublet > 0 else 0.0
            rate_m = 100.0 * c_m / n_mono if n_mono > 0 else 0.0
            ddi_rows.append({
                "comparison_id": comp_id,
                "doublet_label": lbl_d,
                "mono_label": lbl_m,
                "endpoint": ep_name,
                "doublet_events": a_d,
                "doublet_total": n_doublet,
                "doublet_rate_pct": rate_d,
                "mono_events": c_m,
                "mono_total": n_mono,
                "mono_rate_pct": rate_m,
                "cohort_overlap_check": n_overlap,
                "OR_doublet_vs_mono": stats["ROR"],
                "CI95_lo": stats["CI95_lo"],
                "CI95_hi": stats["CI95_hi"],
                "Fisher_p": stats["Fisher_p"],
                "haldane_applied": stats["haldane_applied"],
            })
    apply_bh_fdr(ddi_rows)

    # Audit FDA labels
    print("\nAuditing live OpenFDA Drug Labels...")
    label_rows = audit_fda_labels()

    # Write CSV outputs
    def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            for row in rows:
                w.writerow({key: (format(value, ".5e" if key in {"Fisher_p", "BH_q"} else ".5f")
                                    if isinstance(value, (float, Decimal)) else value) for key, value in row.items()})

    write_csv(ROOT / "faers_raf_results.csv", all_faers_rows)
    write_csv(ROOT / "faers_raf_ddi_audit.csv", ddi_rows)
    write_csv(ROOT / "faers_raf_label_audit.csv", label_rows)

    audit = {
        "audit_date_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "global_faers_total": global_total,
        "melanoma_stratum_total": mel_total,
        "melanoma_query": MELANOMA_STRATUM_QUERY,
        "endpoints_exact_meddra": ENDPOINTS,
        "drug_global_totals": drug_global_totals,
        "drug_melanoma_totals": drug_mel_totals,
        "tovorafenib_transparency_note": (
            f"Tovorafenib (FDA-approved April 2024 for pediatric BRAF-altered low-grade glioma) "
            f"has {drug_global_totals['TOVORAFENIB']} global FAERS reports and only {drug_mel_totals['TOVORAFENIB']} "
            f"Melanoma reports; therefore Tovorafenib is analyzed in the Global FAERS stratum rather than Melanoma-stratified cohorts."
        ),
    }
    (ROOT / "faers_raf_audit.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")

    # Print executive summaries
    print("\n=== MELANOMA-BACKGROUND-REFERENCED FAERS HIGHLIGHTS ===")
    for r in mel_rows:
        if r["endpoint"] in ("Cutaneous_SCC_Keratoacanthoma", "cSCC_KA_Malignant_Strict", "Pyrexia_Febrile_Syndrome", "Ocular_Retinopathy_Uveitis", "Cardiomyopathy_LVEF_QT_Prolongation"):
            print(
                f"{r['drug']:12s} | {r['endpoint']:35s} | a={r['a_drug_event']:4d}/{r['drug_total_reports']:5d} ({r['event_rate_pct']:5.2f}%) | "
                f"ROR={r['ROR']:7.3f} ({r['CI95_lo']:.3f}-{r['CI95_hi']:.3f}) | IC025={r['IC025']:+6.2f} | q={r['BH_q']:.2e}"
            )

    print("\n=== TOVORAFENIB GLOBAL FAERS HIGHLIGHTS ===")
    for r in glob_rows:
        if r["drug"] == "TOVORAFENIB":
            print(f"TOVORAFENIB | {r['endpoint']:35s} | a={r['a_drug_event']:3d}/{r['drug_total_reports']} ({r['event_rate_pct']:.2f}%) | ROR={r['ROR']:.3f} ({r['CI95_lo']:.3f}-{r['CI95_hi']:.3f}) | p={r['Fisher_p']:.2e}")

    print("\n=== DISJOINT MELANOMA BRAF+MEK DOUBLET vs. BRAF MONOTHERAPY AUDIT ===")
    for r in ddi_rows:
        print(
            f"{r['comparison_id']:44s} | {r['endpoint']:35s} | "
            f"Dbl={r['doublet_events']:4d}/{r['doublet_total']:4d} ({r['doublet_rate_pct']:5.2f}%) vs Mono={r['mono_events']:4d}/{r['mono_total']:4d} ({r['mono_rate_pct']:5.2f}%) | "
            f"OR={r['OR_doublet_vs_mono']:.3f} ({r['CI95_lo']:.3f}-{r['CI95_hi']:.3f}) | q={r['BH_q']:.2e}"
        )


if __name__ == "__main__":
    main()
