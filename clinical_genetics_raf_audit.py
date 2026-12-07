#!/usr/bin/env python3
"""Pillar 4: Deduplicated ClinicalTrials.gov v2 RAF-Dimer / RAF-MEK Clamp Pipeline Audit
and Open Targets Platform GraphQL v4 Human Genetics & Germline Constraint Audit
(RAF1, SFN [14-3-3sigma], YWHAB, YWHAZ, BRAF).

Portable, standalone script (zero hardcoded user paths). Outputs:
  - raf_clinical_trials.csv
  - raf_clinical_trials_dedup_summary.json
  - raf_genetics_rasopathy.csv
  - raf_opentargets_summary.json
"""

from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import os
import re
import ssl
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from pathlib import Path
from typing import Any
from xml.etree import ElementTree

import certifi

ROOT = Path(__file__).resolve().parent
CACHE_DIR = Path(os.environ.get("BIO_API_CACHE_DIR", str(ROOT / ".cache"))) / "clinical_genetics"
USER_AGENT = "jmbailey-bio-open-science/1.0"
SSL_CTX = ssl.create_default_context(cafile=certifi.where())

CTGOV_AGENTS: list[tuple[str, str, list[str]]] = [
    ("tovorafenib", "Type II Pan-RAF Dimer Inhibitor", ["tovorafenib", "DAY101", "TAK-580", "MLN2480"]),
    ("naporafenib", "Type II Pan-RAF Dimer Inhibitor", ["naporafenib", "LXH254"]),
    ("belvarafenib", "Type II Pan-RAF Dimer Inhibitor", ["belvarafenib", "HM95573", "GDC-5573"]),
    ("exarafenib", "Type II Pan-RAF Dimer Inhibitor", ["exarafenib", "KIN-2787"]),
    ("avutometinib", "Allosteric RAF/MEK Clamp", ["avutometinib", "VS-6766", "RO5126766", "CH5126766"]),
    ("rineterkib", "ERK1/2 Inhibitor (Pan-RAF Combo Comparator)", ["rineterkib", "LTT462"]),
    ("lifirafenib", "RAF Dimer / EGFR Inhibitor", ["lifirafenib", "BGB-283"]),
]

OT_GENES: list[tuple[str, str, str]] = [
    ("RAF1", "ENSG00000132155", "C-RAF proto-oncogene kinase (pS259 14-3-3 client)"),
    ("SFN", "ENSG00000175793", "14-3-3sigma (stratifin; epithelial Cys38 covalent glue target)"),
    ("YWHAB", "ENSG00000166913", "14-3-3beta (ubiquitous paralog; lacks Cys38 -> Asn)"),
    ("YWHAZ", "ENSG00000164924", "14-3-3zeta (ubiquitous paralog; lacks Cys38 -> Asn)"),
    ("BRAF", "ENSG00000157764", "B-RAF kinase (Type I1/2 inhibitor target; heterodimer partner)"),
]

ACTIVE_STATUSES = {"RECRUITING", "ACTIVE_NOT_RECRUITING", "ENROLLING_BY_INVITATION", "NOT_YET_RECRUITING"}


def fetch_json_cached(url: str, body: dict[str, Any] | None = None, min_sleep_s: float = 0.25) -> dict[str, Any]:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    key_raw = url + (json.dumps(body, sort_keys=True) if body is not None else "")
    cfile = CACHE_DIR / f"api_{hashlib.sha256(key_raw.encode('utf-8')).hexdigest()[:24]}.json"
    if cfile.exists():
        return json.loads(cfile.read_text(encoding="utf-8"))

    for attempt in range(4):
        time.sleep(min(2.0 ** attempt, 10.0) if attempt > 0 else min_sleep_s)
        headers = {"User-Agent": USER_AGENT, "Accept": "application/json"}
        data_bytes = None
        if body is not None:
            headers["Content-Type"] = "application/json"
            data_bytes = json.dumps(body).encode("utf-8")
        req = urllib.request.Request(url, data=data_bytes, headers=headers)
        try:
            with urllib.request.urlopen(req, context=SSL_CTX, timeout=30) as resp:
                payload = json.loads(resp.read().decode("utf-8"))
                cfile.write_text(json.dumps(payload), encoding="utf-8")
                return payload
        except Exception:
            if attempt == 3:
                raise
    raise RuntimeError(f"Failed fetching {url}")


def query_ctgov_agent(synonyms: list[str]) -> list[dict[str, Any]]:
    studies: list[dict[str, Any]] = []
    page_token: str | None = None
    expr = " OR ".join(f'"{s}"' for s in synonyms)
    while True:
        params = {
            "query.intr": expr,
            "pageSize": "100",
            "format": "json",
        }
        if page_token:
            params["pageToken"] = page_token
        url = "https://clinicaltrials.gov/api/v2/studies?" + urllib.parse.urlencode(params)
        data = fetch_json_cached(url)
        studies.extend(data.get("studies", []))
        page_token = data.get("nextPageToken")
        if not page_token:
            break
    return studies


def query_opentargets_gene(ensembl_id: str) -> dict[str, Any]:
    gql = """
    query TargetAudit($ensemblId: String!) {
      target(ensemblId: $ensemblId) {
        id
        approvedSymbol
        approvedName
        biotype
        geneticConstraint {
          constraintType
          exp
          obs
          score
          oe
          oeLower
          oeUpper
          upperBin
          upperBin6
        }
        tractability {
          label
          modality
          value
        }
        associatedDiseases(page: {index: 0, size: 10}) {
          count
          rows {
            score
            disease {
              id
              name
            }
          }
        }
      }
    }
    """
    payload = fetch_json_cached(
        "https://api.platform.opentargets.org/api/v4/graphql",
        body={"query": gql, "variables": {"ensemblId": ensembl_id}},
    )
    if "errors" in payload:
        raise RuntimeError(f"Open Targets GraphQL error: {payload['errors']}")
    return payload["data"]["target"]


def verify_clinvar_panel() -> list[dict[str, str]]:
    """Check each frozen variant assertion against its versioned NCBI archive."""
    from pdb_1433_craf_sasa import RASOPATHY_ALLELES

    accessions = [row["clinvar_vcv"] for row in RASOPATHY_ALLELES]
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    def archives(query):
        url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + query
        xml_file = CACHE_DIR / ("clinvar_" + hashlib.sha256(url.encode()).hexdigest()[:24] + ".xml")
        if xml_file.exists():
            data = xml_file.read_bytes()
        else:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            for attempt in range(4):
                time.sleep(0.4 if attempt == 0 else 2**attempt)
                try:
                    with urllib.request.urlopen(req, context=SSL_CTX, timeout=60) as response:
                        data = response.read()
                    break
                except (TimeoutError, OSError):
                    if attempt == 3:
                        raise
        group = {v.get("Accession") + "." + v.get("Version"): v
                 for v in ElementTree.fromstring(data).findall(".//VariationArchive")}
        if not group:
            raise ValueError("No ClinVar variation archives in the NCBI response")
        xml_file.write_bytes(data)
        return group

    ids = ",".join(str(int(v.split(".")[0][3:])) for v in accessions)
    records = archives("db=clinvar&rettype=vcv&is_variationid=true&id=" + ids)
    for acc in accessions:
        if acc not in records:
            records.update(archives("db=clinvar&rettype=vcv&id=" + acc))
    pmids = sorted({row["pmid"] for row in RASOPATHY_ALLELES})
    summary_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode(
        {"db": "pubmed", "retmode": "json", "id": ",".join(pmids)}
    )
    papers = fetch_json_cached(summary_url)["result"]
    checked = []
    for row in RASOPATHY_ALLELES:
        variant = records[row["clinvar_vcv"]]
        name = variant.get("VariationName", "")
        gc = variant.find("./ClassifiedRecord/Classifications/GermlineClassification")
        classification = gc.findtext("Description") + " (" + gc.findtext("ReviewStatus") + ")"
        conditions = {x.text for x in variant.findall(".//RCVList/RCVAccession/ClassifiedConditionList/ClassifiedCondition")}
        citations = {x.text for x in variant.findall('.//Citation/ID[@Source="PubMed"]')}
        if not (name.startswith("NM_002880.4(RAF1):") and name.endswith("(" + row["allele"] + ")")
                and row["classification"] == classification and row["syndrome"] in conditions
                and row["pmid"] in citations and papers[row["pmid"]].get("title")):
            raise ValueError(f"Record or publication mismatch for {row['clinvar_vcv']}")
        checked.append({"accession": row["clinvar_vcv"], "name": name, "classification": classification,
                        "record_condition": row["syndrome"], "record_linked_pmid": row["pmid"],
                        "paper_title": papers[row["pmid"]]["title"]})
    return checked


def main() -> None:
    print("Auditing ClinicalTrials.gov API v2 across 7 RAF-dimer / RAF-MEK clamp agents...")
    nct_records: dict[str, dict[str, Any]] = {}
    nct_matched_agents: dict[str, list[str]] = defaultdict(list)
    per_agent_ncts: dict[str, set[str]] = defaultdict(set)
    raw_hits = 0
    excluded_hits = []

    for agent_name, mech_class, synonyms in CTGOV_AGENTS:
        studies = query_ctgov_agent(synonyms)
        print(f"  {agent_name:14s} ({', '.join(synonyms)}): {len(studies):3d} studies returned")
        raw_hits += len(studies)
        for st in studies:
            ps = st.get("protocolSection", {})
            ident = ps.get("identificationModule", {})
            nct = ident.get("nctId", "")
            if not re.fullmatch(r"NCT[0-9]{8}", nct):
                raise ValueError(f"Missing or invalid registry identifier {nct!r}")
            interventions = ps.get("armsInterventionsModule", {}).get("interventions", [])
            names = [name for iv in interventions for name in [iv.get("name", ""), *iv.get("otherNames", [])]]
            clean = lambda term: re.sub(r"[^a-z0-9]", "", term.casefold())
            if not any(clean(alias) in clean(name) for alias in synonyms for name in names):
                excluded_hits.append({"agent": agent_name, "nct_id": nct})
                continue
            per_agent_ncts[agent_name].add(nct)
            if agent_name not in nct_matched_agents[nct]:
                nct_matched_agents[nct].append(agent_name)
            if nct in nct_records:
                continue

            status_mod = ps.get("statusModule", {})
            design_mod = ps.get("designModule", {})
            elig_mod = ps.get("eligibilityModule", {})
            cond_mod = ps.get("conditionsModule", {})
            sponsor_mod = ps.get("sponsorCollaboratorsModule", {})
            arms_mod = ps.get("armsInterventionsModule", {})

            study_type = design_mod.get("studyType", "UNKNOWN")
            phases = design_mod.get("phases", [])
            phase_str = "/".join(phases) if phases else "NA"
            is_phase3 = any("PHASE3" in p for p in phases)
            status = status_mod.get("overallStatus", "UNKNOWN")
            enroll_info = design_mod.get("enrollmentInfo", {})
            enroll_n = int(enroll_info.get("count", 0)) if str(enroll_info.get("count", "")).isdigit() else 0
            enroll_type = enroll_info.get("type", "UNKNOWN")
            healthy_vol = bool(elig_mod.get("healthyVolunteers", False))
            conditions = "; ".join(cond_mod.get("conditions", [])[:4])
            interventions = "; ".join(iv.get("name", "") for iv in arms_mod.get("interventions", [])[:6])
            lead_sponsor = sponsor_mod.get("leadSponsor", {}).get("name", "")
            start_date = status_mod.get("startDateStruct", {}).get("date", "")

            nct_records[nct] = {
                "nct_id": nct,
                "matched_agents": "",
                "n_matched_agents": 0,
                "primary_mechanism_class": mech_class,
                "brief_title": ident.get("briefTitle", ""),
                "overall_status": status,
                "is_active_or_recruiting": status in ACTIVE_STATUSES,
                "study_type": study_type,
                "phases": phase_str,
                "is_phase3": is_phase3,
                "enrollment_count": enroll_n,
                "enrollment_type": enroll_type,
                "healthy_volunteers": healthy_vol,
                "conditions": conditions,
                "interventions": interventions,
                "lead_sponsor": lead_sponsor,
                "start_date": start_date,
            }

    # Finalize matched_agents field
    trial_rows: list[dict[str, Any]] = []
    for nct in sorted(nct_records.keys()):
        rec = nct_records[nct]
        agents_list = sorted(nct_matched_agents[nct])
        rec["matched_agents"] = "; ".join(agents_list)
        rec["n_matched_agents"] = len(agents_list)
        trial_rows.append(rec)

    # Per-agent summary & deduplicated portfolio summary
    per_agent_summary: list[dict[str, Any]] = []
    for agent_name, mech_class, _ in CTGOV_AGENTS:
        ncts = sorted(per_agent_ncts[agent_name])
        recs = [nct_records[n] for n in ncts]
        per_agent_summary.append({
            "agent": agent_name,
            "mechanism_class": mech_class,
            "unique_ncts": len(recs),
            "active_recruiting_n": sum(1 for r in recs if r["is_active_or_recruiting"]),
            "phase3_n": sum(1 for r in recs if r["is_phase3"]),
            "interventional_n": sum(1 for r in recs if r["study_type"] == "INTERVENTIONAL"),
            "observational_or_expanded_n": sum(1 for r in recs if r["study_type"] != "INTERVENTIONAL"),
            "healthy_volunteer_n": sum(1 for r in recs if r["healthy_volunteers"]),
            "actual_enrollment_sum": sum(r["enrollment_count"] for r in recs if r["enrollment_type"] == "ACTUAL"),
            "estimated_enrollment_sum": sum(r["enrollment_count"] for r in recs if r["enrollment_type"] == "ESTIMATED"),
            "total_enrollment_sum": sum(r["enrollment_count"] for r in recs),
            "shared_with_other_audited_agents_n": sum(1 for r in recs if r["n_matched_agents"] > 1),
        })

    overlapping_ncts = [
        {"nct_id": r["nct_id"], "agents": r["matched_agents"], "phases": r["phases"], "status": r["overall_status"], "title": r["brief_title"]}
        for r in trial_rows if r["n_matched_agents"] > 1
    ]

    dedup_summary = {
        "audit_date_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "raw_query_hits": raw_hits,
        "unique_nct_count": len(trial_rows),
        "excluded_nonmatching_hits": excluded_hits,
        "eligible_agent_study_hits": raw_hits - len(excluded_hits),
        "duplicate_hits_removed": raw_hits - len(excluded_hits) - len(trial_rows),
        "overlapping_multi_agent_ncts_count": len(overlapping_ncts),
        "overlapping_multi_agent_ncts": overlapping_ncts,
        "interventional_count": sum(1 for r in trial_rows if r["study_type"] == "INTERVENTIONAL"),
        "observational_or_expanded_count": sum(1 for r in trial_rows if r["study_type"] != "INTERVENTIONAL"),
        "active_or_recruiting_count": sum(1 for r in trial_rows if r["is_active_or_recruiting"]),
        "phase3_count": sum(1 for r in trial_rows if r["is_phase3"]),
        "healthy_volunteer_studies_count": sum(1 for r in trial_rows if r["healthy_volunteers"]),
        "actual_enrollment_sum": sum(r["enrollment_count"] for r in trial_rows if r["enrollment_type"] == "ACTUAL"),
        "estimated_enrollment_sum": sum(r["enrollment_count"] for r in trial_rows if r["enrollment_type"] == "ESTIMATED"),
        "total_enrollment_sum": sum(r["enrollment_count"] for r in trial_rows),
        "per_agent_summary": per_agent_summary,
    }

    # Open Targets v4 Human Genetics & Germline Constraint Audit
    print("\nAuditing Open Targets Platform GraphQL v4 for RAF1, SFN, YWHAB, YWHAZ, BRAF...")
    ot_summary: dict[str, Any] = {
        "audit_date_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "epistemological_note": (
            "gnomAD germline constraint metrics (pLI, LOEUF, missense Z) quantify evolutionary selection against "
            "germline loss-of-function or missense variation in human populations; they DO NOT directly establish "
            "clinical therapeutic index or somatic small-molecule safety margins."
        ),
        "targets": {},
        "clinvar_panel": verify_clinvar_panel(),
    }
    constraint_rows: list[dict[str, Any]] = []

    for sym, ensg, role in OT_GENES:
        t = query_opentargets_gene(ensg)
        if t.get("id") != ensg or t.get("approvedSymbol") != sym:
            raise ValueError(f"Target identity mismatch for {sym}")
        c_by_type = {c["constraintType"]: c for c in t.get("geneticConstraint", [])}
        lof = c_by_type.get("lof", {})
        mis = c_by_type.get("mis", {})
        syn = c_by_type.get("syn", {})
        sm_tract = sorted([tr["label"] for tr in t.get("tractability", []) if tr["modality"] == "SM" and tr["value"]])
        pr_tract = sorted([tr["label"] for tr in t.get("tractability", []) if tr["modality"] == "PR" and tr["value"]])
        top_dis = [
            {"id": row["disease"]["id"], "name": row["disease"]["name"], "score": round(float(row["score"]), 4)}
            for row in t.get("associatedDiseases", {}).get("rows", [])[:8]
        ]

        rec = {
            "gene_symbol": sym,
            "ensembl_id": ensg,
            "approved_name": t.get("approvedName", ""),
            "biological_role": role,
            "pLI": round(float(lof["score"]), 4) if lof.get("score") is not None else None,
            "LOEUF": round(float(lof["oeUpper"]), 4) if lof.get("oeUpper") is not None else None,
            "lof_oe": round(float(lof["oe"]), 4) if lof.get("oe") is not None else None,
            "lof_obs": lof.get("obs"),
            "lof_exp": round(float(lof["exp"]), 2) if lof.get("exp") is not None else None,
            "mis_z": round(float(mis["score"]), 3) if mis.get("score") is not None else None,
            "mis_oe": round(float(mis["oe"]), 4) if mis.get("oe") is not None else None,
            "syn_z": round(float(syn["score"]), 3) if syn.get("score") is not None else None,
            "n_associated_diseases": t.get("associatedDiseases", {}).get("count", 0),
            "top_disease_1": f"{top_dis[0]['name']} ({top_dis[0]['score']:.3f})" if top_dis else "",
            "top_disease_2": f"{top_dis[1]['name']} ({top_dis[1]['score']:.3f})" if len(top_dis) > 1 else "",
            "sm_tractability": "; ".join(sm_tract),
            "pr_tractability": "; ".join(pr_tract),
        }
        constraint_rows.append(rec)
        ot_summary["targets"][sym] = {**rec, "top_associated_diseases": top_dis}

    # Write outputs
    def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
        if not rows:
            return
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    write_csv(ROOT / "raf_clinical_trials.csv", trial_rows)
    (ROOT / "raf_clinical_trials_dedup_summary.json").write_text(json.dumps(dedup_summary, indent=2), encoding="utf-8")
    write_csv(ROOT / "raf_genetics_rasopathy.csv", constraint_rows)
    (ROOT / "raf_opentargets_summary.json").write_text(json.dumps(ot_summary, indent=2), encoding="utf-8")

    print("\n=== DEDUPLICATED CLINICALTRIALS.GOV V2 SUMMARY ===")
    print(f"Raw hits={raw_hits} | Unique NCTs={len(trial_rows)} | Overlapping NCTs={len(overlapping_ncts)} | "
          f"Interventional={dedup_summary['interventional_count']} | Active/Recruiting={dedup_summary['active_or_recruiting_count']} | "
          f"Phase 3={dedup_summary['phase3_count']} | HealthyVol={dedup_summary['healthy_volunteer_studies_count']} | "
          f"ActualEnroll={dedup_summary['actual_enrollment_sum']:,} | EstEnroll={dedup_summary['estimated_enrollment_sum']:,}")
    for pa in per_agent_summary:
        print(f"  {pa['agent']:14s} | NCTs={pa['unique_ncts']:3d} | Act={pa['active_recruiting_n']:2d} | Ph3={pa['phase3_n']:2d} | HV={pa['healthy_volunteer_n']:2d} | Shared={pa['shared_with_other_audited_agents_n']:2d} | Enroll={pa['total_enrollment_sum']:5,}")

    print("\n=== OPEN TARGETS v4 GERMLINE CONSTRAINT SUMMARY ===")
    for r in constraint_rows:
        print(f"  {r['gene_symbol']:6s} ({r['ensembl_id']}) | pLI={r['pLI']} | LOEUF={r['LOEUF']} | lof_oe={r['lof_oe']} | mis_z={r['mis_z']} | dis={r['n_associated_diseases']} | top={r['top_disease_1']}")


if __name__ == "__main__":
    main()
