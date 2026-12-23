#!/usr/bin/env python3
"""
Forensic & Literature Verification CLI for the FAERS Discovery Swarm.
Subcommands:
  label-search   : Search cached FDA drug label (or fetch if missing) for terms/synonyms
  lit-check      : Query PubMed (NCBI E-utilities), Europe PMC, and OpenAlex for novelty
  case-forensics : Pull up to 100 real FAERS case reports + yearly trend and run causality forensics
"""

import argparse
import json
import os
import re
import statistics
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
LABELS_DIR = DATA_DIR / "labels"
CASES_DIR = DATA_DIR / "cases"
LABELS_DIR.mkdir(parents=True, exist_ok=True)
CASES_DIR.mkdir(parents=True, exist_ok=True)

API_KEY = os.environ.get("FDA_API_KEY", "").strip()
if not API_KEY:
    env_path = Path.home() / ".env"
    if env_path.exists():
        for line in env_path.read_text().splitlines():
            if line.startswith("FDA_API_KEY="):
                API_KEY = line.split("=", 1)[1].strip().strip('"').strip("'")

def http_get_json(url: str, timeout: int = 20) -> dict | None:
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "FAERS-Discovery-Swarm/1.0 (mailto:research@example.org)"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            if e.code == 429:
                time.sleep(2.0 * (attempt + 1))
                continue
            return {"_http_error": e.code, "_url": url}
        except Exception as e:
            if attempt == 2:
                return {"_error": str(e)}
            time.sleep(1.0)
    return None

def fda_get(endpoint: str, params: dict) -> dict | None:
    if API_KEY:
        params["api_key"] = API_KEY
    parts = []
    for k, v in params.items():
        if k == "search":
            encoded = urllib.parse.quote(str(v), safe=':+[]"().*')
            parts.append(f"{k}={encoded}")
        else:
            parts.append(f"{k}={urllib.parse.quote(str(v), safe='.')}")
    url = f"https://api.fda.gov/{endpoint}?" + "&".join(parts)
    time.sleep(0.3)
    return http_get_json(url)

def ensure_label(drug: str) -> dict | None:
    label_file = LABELS_DIR / f"{drug.lower()}.json"
    if label_file.exists():
        return json.loads(label_file.read_text())
    # Fallback loose search on generic_name or brand_name
    for q in [
        f'openfda.generic_name:"{drug}"',
        f'openfda.substance_name:"{drug}"',
        f'openfda.brand_name:"{drug}"',
    ]:
        lbl = fda_get("drug/label.json", {"search": q, "limit": 1})
        if lbl and lbl.get("results"):
            r = lbl["results"][0]
            keep_fields = [
                "boxed_warning", "indications_and_usage", "warnings_and_cautions",
                "warnings", "adverse_reactions", "drug_interactions",
                "clinical_pharmacology", "use_in_specific_populations",
                "contraindications", "effective_time",
            ]
            slim = {k: r.get(k) for k in keep_fields if k in r}
            slim["openfda"] = {
                "brand_name": r.get("openfda", {}).get("brand_name", []),
                "generic_name": r.get("openfda", {}).get("generic_name", []),
            }
            label_file.write_text(json.dumps(slim, indent=2))
            return slim
    return None

def cmd_label_search(args):
    lbl = ensure_label(args.drug)
    if not lbl:
        print(json.dumps({"drug": args.drug, "error": "FDA label not found"}, indent=2))
        return
    terms = [t.strip() for t in args.terms.split(",") if t.strip()]
    hits = {}
    for term in terms:
        pat = re.compile(re.escape(term), re.IGNORECASE)
        term_hits = []
        for section, val in lbl.items():
            if section in ("openfda", "effective_time"):
                continue
            text = " ".join(val) if isinstance(val, list) else str(val)
            for m in pat.finditer(text):
                start = max(0, m.start() - 120)
                end = min(len(text), m.end() + 120)
                snippet = text[start:end].replace("\n", " ")
                term_hits.append({"section": section, "snippet": snippet})
                if len(term_hits) >= 5:
                    break
        hits[term] = {"match_count": len(term_hits), "samples": term_hits}
    print(json.dumps({
        "drug": args.drug,
        "label_effective_time": lbl.get("effective_time"),
        "label_brands": lbl.get("openfda", {}).get("brand_name", []),
        "label_generics": lbl.get("openfda", {}).get("generic_name", []),
        "hits": hits,
    }, indent=2))

def cmd_lit_check(args):
    drug = args.drug.strip()
    term = args.term.strip()
    syns = [s.strip() for s in (args.synonyms or "").split(",") if s.strip()]
    all_terms = [term] + syns

    # 1. PubMed exact & broad
    term_or = " OR ".join(f'"{t}"[Title/Abstract]' for t in all_terms)
    pm_query_exact = f'"{drug}"[Title/Abstract] AND "{term}"[Title/Abstract]'
    pm_query_broad = f'"{drug}"[All Fields] AND ({term_or})'

    def pubmed_search(q: str):
        u = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode({
            "db": "pubmed", "term": q, "retmode": "json", "retmax": 5
        })
        time.sleep(0.35)
        res = http_get_json(u) or {}
        es = res.get("esearchresult", {})
        cnt = int(es.get("count", 0)) if str(es.get("count", "0")).isdigit() else -1
        ids = es.get("idlist", [])
        papers = []
        if ids:
            su = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode({
                "db": "pubmed", "id": ",".join(ids), "retmode": "json"
            })
            time.sleep(0.35)
            sres = http_get_json(su) or {}
            for pid in ids:
                doc = sres.get("result", {}).get(pid, {})
                papers.append({
                    "pmid": pid,
                    "title": doc.get("title", ""),
                    "pubdate": doc.get("pubdate", ""),
                    "source": doc.get("source", ""),
                })
        return {"count": cnt, "top_papers": papers}

    pm_exact = pubmed_search(pm_query_exact)
    pm_broad = pubmed_search(pm_query_broad)

    # 2. Europe PMC
    epmc_or = " OR ".join(f'"{t}"' for t in all_terms)
    epmc_q = f'"{drug}" AND ({epmc_or})'
    epmc_url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({
        "query": epmc_q, "format": "json", "pageSize": 5, "resultType": "lite"
    })
    time.sleep(0.25)
    epmc_res = http_get_json(epmc_url) or {}
    epmc_hits = epmc_res.get("hitCount", -1)
    epmc_papers = [
        {"pmid": p.get("pmid"), "title": p.get("title"), "pubYear": p.get("pubYear"), "journal": p.get("journalTitle")}
        for p in epmc_res.get("resultList", {}).get("result", [])[:5]
    ]

    # 3. OpenAlex
    oa_q = f'{drug} {term}'
    oa_url = "https://api.openalex.org/works?" + urllib.parse.urlencode({
        "search": oa_q, "per-page": 5, "select": "id,title,publication_year,doi,cited_by_count"
    })
    time.sleep(0.25)
    oa_res = http_get_json(oa_url) or {}
    oa_count = oa_res.get("meta", {}).get("count", -1)
    oa_papers = [
        {"title": w.get("title"), "year": w.get("publication_year"), "doi": w.get("doi"), "cited_by": w.get("cited_by_count")}
        for w in oa_res.get("results", [])[:5]
    ]

    print(json.dumps({
        "drug": drug,
        "term": term,
        "synonyms": syns,
        "pubmed_exact_tiab": pm_exact,
        "pubmed_broad": pm_broad,
        "europe_pmc": {"count": epmc_hits, "top_papers": epmc_papers},
        "openalex_search": {"count": oa_count, "top_papers": oa_papers},
    }, indent=2))

def cmd_case_forensics(args):
    drug = args.drug.upper().strip()
    term = args.term.strip()
    limit = min(args.limit, 100)
    safe_slug = re.sub(r"[^a-z0-9]+", "_", f"{drug}_{term}".lower()).strip("_")
    cache_file = CASES_DIR / f"{safe_slug}.json"

    if cache_file.exists() and not args.refresh:
        print(cache_file.read_text())
        return

    # Query openFDA for individual case reports
    q = f'patient.drug.openfda.generic_name.exact:"{drug}"+AND+patient.reaction.reactionmeddrapt.exact:"{term}"'
    resp = fda_get("drug/event.json", {"search": q, "limit": limit, "sort": "receivedate:desc"})
    if not resp or not resp.get("results"):
        q = f'patient.drug.medicinalproduct:"{drug}"+AND+patient.reaction.reactionmeddrapt.exact:"{term}"'
        resp = fda_get("drug/event.json", {"search": q, "limit": limit, "sort": "receivedate:desc"})
    if not resp or not resp.get("results"):
        print(json.dumps({"error": "No cases found", "drug": drug, "term": term}, indent=2))
        return

    total_matching = resp["meta"]["results"]["total"]
    cases = resp["results"]

    # Also get yearly trend via receivedate count
    yr_resp = fda_get("drug/event.json", {"search": q, "count": "receivedate"})
    yearly = Counter()
    if yr_resp and yr_resp.get("results"):
        for item in yr_resp["results"]:
            yr = str(item["time"])[:4]
            yearly[yr] += item["count"]

    role_counts = Counter()
    sole_suspect_count = 0
    co_suspect_drugs = Counter()
    concomitant_drugs = Counter()
    indications = Counter()
    serious_counts = Counter()
    reporter_qual = Counter()
    sex_counts = Counter()
    ages_years = []
    action_drug = Counter()
    reaction_outcomes = Counter()
    countries = Counter()
    sample_ids = []
    other_reactions = Counter()

    QUAL_MAP = {"1": "Physician", "2": "Pharmacist", "3": "Other_HCP", "4": "Lawyer", "5": "Consumer"}
    ROLE_MAP = {"1": "Primary_Suspect", "2": "Concomitant", "3": "Interacting"}
    ACTION_MAP = {"1": "Drug_withdrawn", "2": "Dose_reduced", "3": "Dose_increased", "4": "Dose_not_changed", "5": "Unknown", "6": "Not_applicable"}
    OUTCOME_MAP = {"1": "Recovered", "2": "Recovering", "3": "Not_recovered", "4": "Recovered_with_sequelae", "5": "Fatal", "6": "Unknown"}
    SEX_MAP = {"0": "Unknown", "1": "Male", "2": "Female"}

    for c in cases:
        sid = c.get("safetyreportid")
        if sid and len(sample_ids) < 15:
            sample_ids.append(sid)
        if c.get("serious") == "1":
            serious_counts["serious_total"] += 1
        for sf in ["seriousnessdeath", "seriousnesshospitalization", "seriousnesslifethreatening", "seriousnessdisabling", "seriousnessother"]:
            if c.get(sf) == "1":
                serious_counts[sf] += 1

        qual = c.get("primarysource", {}).get("qualification", "Unknown")
        reporter_qual[QUAL_MAP.get(str(qual), str(qual))] += 1
        countries[c.get("occurcountry", "Unknown")] += 1

        pat = c.get("patient", {})
        sex_counts[SEX_MAP.get(str(pat.get("patientsex", "0")), "Unknown")] += 1
        age = pat.get("patientonsetage")
        age_unit = str(pat.get("patientonsetageunit", ""))
        if age is not None:
            try:
                av = float(age)
                if age_unit == "801":  # Year
                    ages_years.append(av)
                elif age_unit == "802":  # Month
                    ages_years.append(av / 12.0)
                elif age_unit == "800":  # Decade
                    ages_years.append(av * 10.0)
            except ValueError:
                pass

        # Reactions in this case
        for r in pat.get("reaction", []):
            pt = r.get("reactionmeddrapt", "")
            if pt.lower() == term.lower():
                reaction_outcomes[OUTCOME_MAP.get(str(r.get("reactionoutcome", "6")), "Unknown")] += 1
            elif pt:
                other_reactions[pt] += 1

        # Drugs in this case
        target_is_ps = False
        other_suspects = []
        for dr in pat.get("drug", []):
            generics = [g.upper() for g in dr.get("openfda", {}).get("generic_name", [])]
            medprod = (dr.get("medicinalproduct") or "").upper()
            char = str(dr.get("drugcharacterization", ""))
            is_target = (drug in generics) or (drug in medprod)
            if is_target:
                role_counts[ROLE_MAP.get(char, char)] += 1
                if char == "1":
                    target_is_ps = True
                if dr.get("drugindication"):
                    indications[dr["drugindication"].upper()] += 1
                if dr.get("actiondrug"):
                    action_drug[ACTION_MAP.get(str(dr["actiondrug"]), str(dr["actiondrug"]))] += 1
            else:
                dname = generics[0] if generics else medprod
                if dname:
                    if char == "1":
                        other_suspects.append(dname)
                        co_suspect_drugs[dname] += 1
                    else:
                        concomitant_drugs[dname] += 1
        if target_is_ps and not other_suspects:
            sole_suspect_count += 1

    age_summary = {}
    if ages_years:
        age_summary = {
            "n_with_age": len(ages_years),
            "median": round(statistics.median(ages_years), 1),
            "min": round(min(ages_years), 1),
            "max": round(max(ages_years), 1),
        }

    report = {
        "drug": drug,
        "term": term,
        "total_faers_cases": total_matching,
        "sampled_cases": len(cases),
        "yearly_trend": dict(sorted(yearly.items())),
        "target_drug_role_in_sample": dict(role_counts),
        "sole_primary_suspect_cases": sole_suspect_count,
        "sole_primary_suspect_pct": round(100.0 * sole_suspect_count / len(cases), 1),
        "seriousness": dict(serious_counts),
        "reporter_qualification": dict(reporter_qual),
        "countries_top5": dict(countries.most_common(5)),
        "sex_distribution": dict(sex_counts),
        "age_years": age_summary,
        "action_taken_with_drug": dict(action_drug),
        "reaction_outcome": dict(reaction_outcomes),
        "top_indications": dict(indications.most_common(8)),
        "top_co_suspect_drugs": dict(co_suspect_drugs.most_common(10)),
        "top_concomitant_drugs": dict(concomitant_drugs.most_common(10)),
        "top_co_reported_reactions": dict(other_reactions.most_common(12)),
        "sample_safetyreportids": sample_ids,
    }
    cache_file.write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))

def main():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)

    p_lbl = sub.add_parser("label-search")
    p_lbl.add_argument("--drug", required=True)
    p_lbl.add_argument("--terms", required=True, help="Comma-separated terms/synonyms")

    p_lit = sub.add_parser("lit-check")
    p_lit.add_argument("--drug", required=True)
    p_lit.add_argument("--term", required=True)
    p_lit.add_argument("--synonyms", default="", help="Comma-separated synonyms")

    p_cf = sub.add_parser("case-forensics")
    p_cf.add_argument("--drug", required=True)
    p_cf.add_argument("--term", required=True)
    p_cf.add_argument("--limit", type=int, default=100)
    p_cf.add_argument("--refresh", action="store_true")

    args = p.parse_args()
    if args.cmd == "label-search":
        cmd_label_search(args)
    elif args.cmd == "lit-check":
        cmd_lit_check(args)
    elif args.cmd == "case-forensics":
        cmd_case_forensics(args)

if __name__ == "__main__":
    main()
