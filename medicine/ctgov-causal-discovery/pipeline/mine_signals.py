#!/usr/bin/env python3
"""
High-rigor stratified Cochran-Mantel-Haenszel (CMH) causal discovery engine
over all harvested ClinicalTrials.gov randomized placebo-controlled Phase 2/3/4 RCTs.

Computes exact stratified drug-vs-placebo odds ratios across independent RCTs for:
  1. Individual Drug -> Serious Adverse Event (SAE) (both protective OR<1 & harmful OR>1)
  2. Individual Drug -> Other Adverse Event (OAE) (both protective OR<1 & harmful OR>1)
  3. Individual Drug -> Organ System (SAE)
  4. Pharmacological Class -> Serious Adverse Event (SAE) & Organ System (SAE)

Includes strict arm-matching, crossover/extension exclusion, blinded-RCT tracking,
and overall-SAE balance diagnostics to catch exposure-time / reporting artifacts.
"""
import glob
import json
import math
import re
import sqlite3
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.stats import norm

DATA_DIR = Path("/Users/adaboost/.gemini/antigravity/scratch/ctgov-discovery/data")
OUT_DIR = Path("/Users/adaboost/.gemini/antigravity/scratch/ctgov-discovery/results")
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Salt / formulation / dosage suffixes to strip for canonical drug naming
STRIP_WORDS = {
    "hydrochloride", "hcl", "sodium", "potassium", "calcium", "magnesium",
    "mesylate", "mesilate", "fumarate", "maleate", "tartrate", "sulfate", "sulphate",
    "acetate", "besylate", "besilate", "succinate", "disodium", "dihydrate",
    "monohydrate", "trihydrate", "phosphate", "citrate", "bromide", "chloride",
    "nitrate", "benzoate", "lactate", "gluconate", "propionate", "valerate",
    "furoate", "dipropionate", "acetonide", "tromethamine", "olamine", "tosylate",
    "esylate", "oxalate", "malate", "pamoate", "estolate", "stearate", "palmitate",
    "decanoate", "enanthate", "cypionate", "undecanoate", "hemihydrate",
    "tablets", "tablet", "capsules", "capsule", "injection", "injectable",
    "solution", "suspension", "cream", "ointment", "gel", "patch", "spray",
    "inhalation", "powder", "oral", "intravenous", "subcutaneous", "iv", "sc",
    "im", "er", "xr", "sr", "cr", "dr", "ir", "mr", "xl", "la", "od", "qd", "bid",
    "tid", "q2w", "q4w", "qw", "extended-release", "extended", "release",
    "delayed-release", "immediate-release", "sustained-release", "modified-release",
    "film-coated", "coated", "lyophilized", "reconstituted", "infusion",
    "ophthalmic", "topical", "nasal", "vaginal", "rectal", "transdermal",
    "monotherapy", "therapy", "treatment", "drug", "active", "study",
}

CROSSOVER_PATTERNS = re.compile(
    r"\b(switch|crossover|cross-over|open[- ]label|extension|followed by|"
    r"placebo\s*(?:to|/|->|→|-)\s*[a-z]|to\s+placebo|washout|run[- ]in|"
    r"re-randomized|rerandomized|maintenance\s+switch|ole\b|lte\b)\b",
    re.I,
)

PLACEBO_PATTERNS = re.compile(
    r"\b(placebo|vehicle|sham|matching\s+placebo|normal\s+saline|saline\s+control|0\.9%\s*saline)\b",
    re.I,
)

DOSE_RE = re.compile(r"\b\d+(?:\.\d+)?\s*(?:mg|mcg|ug|µg|g|ml|iu|u|%|mg/kg|mg/m2|mcg/kg)\b", re.I)

# Major pharmacological drug classes for cross-molecule replication analysis
DRUG_CLASSES = {
    "GLP1_RA": {
        "semaglutide", "liraglutide", "dulaglutide", "exenatide", "lixisenatide",
        "albiglutide", "tirzepatide", "efpeglenatide", "orforglipron", "danuglipron",
    },
    "SGLT2i": {
        "empagliflozin", "dapagliflozin", "canagliflozin", "ertugliflozin",
        "sotagliflozin", "bexagliflozin", "ipragliflozin", "luseogliflozin",
    },
    "DPP4i": {
        "sitagliptin", "linagliptin", "saxagliptin", "alogliptin", "vildagliptin",
        "omarigliptin", "teneligliptin",
    },
    "JAKi": {
        "tofacitinib", "baricitinib", "upadacitinib", "abrocitinib", "filgotinib",
        "ruxolitinib", "fedratinib", "peficitinib", "deucravacitinib", "ritlecitinib",
        "delgocitinib", "brepocitinib",
    },
    "ANTI_TNF": {
        "adalimumab", "etanercept", "infliximab", "golimumab", "certolizumab",
        "certolizumab pegol",
    },
    "ANTI_IL17": {
        "secukinumab", "ixekizumab", "brodalumab", "bimekizumab", "netakimab",
    },
    "ANTI_IL23": {
        "guselkumab", "risankizumab", "tildrakizumab", "mirikizumab", "brazikumab",
        "ustekinumab",
    },
    "ANTI_IL4_IL13": {
        "dupilumab", "tralokinumab", "lebrikizumab", "cendakimab",
    },
    "ANTI_IL5": {
        "mepolizumab", "benralizumab", "reslizumab", "depemokimab",
    },
    "ANTI_IL6": {
        "tocilizumab", "sarilumab", "satralizumab", "siltuximab", "olokizumab",
        "sirukumab", "clazakizumab",
    },
    "ANTI_CGRP": {
        "erenumab", "fremanezumab", "galcanezumab", "eptinezumab",
        "rimegepant", "ubrogepant", "atogepant", "zavegepant", "telcagepant",
    },
    "PCSK9i": {
        "evolocumab", "alirocumab", "inclisiran", "bococizumab",
    },
    "S1P_MOD": {
        "fingolimod", "siponimod", "ozanimod", "ponesimod", "etrasimod", "amiselimod",
    },
    "BTKi": {
        "ibrutinib", "acalabrutinib", "zanubrutinib", "pirtobrutinib", "evobrutinib",
        "fenebrutinib", "tolebrutinib", "remibrutinib", "rilzabrutinib",
    },
    "PARPi": {
        "olaparib", "niraparib", "rucaparib", "talazoparib", "veliparib",
    },
    "PD1_PDL1": {
        "pembrolizumab", "nivolumab", "atezolizumab", "durvalumab", "avelumab",
        "cemiplimab", "dostarlimab", "tislelizumab", "sintilimab", "toripalimab",
        "camrelizumab",
    },
    "PDE4i": {
        "apremilast", "roflumilast", "crisaborole",
    },
    "DOAC": {
        "apixaban", "rivaroxaban", "dabigatran", "edoxaban", "betrixaban",
    },
    "ANTI_CD20": {
        "rituximab", "ocrelizumab", "ofatumumab", "ublituximab", "obinutuzumab",
    },
    "ATYPICAL_ANTIPSYCHOTIC": {
        "aripiprazole", "olanzapine", "quetiapine", "risperidone", "paliperidone",
        "ziprasidone", "lurasidone", "cariprazine", "brexpiprazole", "lumateperone",
        "asenapine", "iloperidone", "pimavanserin",
    },
    "SSRI_SNRI": {
        "sertraline", "fluoxetine", "paroxetine", "citalopram", "escitalopram",
        "fluvoxamine", "venlafaxine", "desvenlafaxine", "duloxetine", "levomilnacipran",
        "milnacipran", "vilazodone", "vortioxetine",
    },
    "ENDOTHELIN_RA": {
        "bosentan", "ambrisentan", "macitentan", "aprocitentan", "sparsentan",
    },
    "OREXIN_RA": {
        "suvorexant", "lemborexant", "daridorexant", "seltorexant",
    },
    "CALCIUM_CHANNEL_BLOCKER": {
        "amlodipine", "nifedipine", "diltiazem", "verapamil", "felodipine",
    },
    "STATIN": {
        "atorvastatin", "rosuvastatin", "simvastatin", "pravastatin", "pitavastatin",
        "fluvastatin", "lovastatin",
    },
    "ARB": {
        "losartan", "valsartan", "irbesartan", "candesartan", "telmisartan",
        "olmesartan", "azilsartan",
    },
    "MRA": {
        "spironolactone", "eplerenone", "finerenone", "esaxerenone",
    },
    "ANTI_AMYLOID": {
        "lecanemab", "donanemab", "aducanumab", "solanezumab", "gantenerumab",
        "crenezumab", "bapineuzumab",
    },
    "TYK2_OR_IL12_23": {
        "ustekinumab", "deucravacitinib", "briakinumab",
    },
    "COMPLEMENT_INH": {
        "eculizumab", "ravulizumab", "pegcetacoplan", "iptacopan", "danicopan",
        "avacopan", "zilucoplan", "crovalimab",
    },
    "FCRN_INH": {
        "efgartigimod", "rozanolixizumab", "nipocalimab", "batoclimab",
    },
    "ANTI_INTEGRIN": {
        "vedolizumab", "natalizumab", "etrolizumab", "abrilumab",
    },
}

DRUG_TO_CLASS = {}
for cls, members in DRUG_CLASSES.items():
    for m in members:
        DRUG_TO_CLASS[m] = cls


def normalize_drug_name(raw: str) -> str:
    s = raw.lower().strip()
    # Remove parentheticals like (LY2189265) or (MK-0431)
    s = re.sub(r"\([^)]*\)", " ", s)
    s = DOSE_RE.sub(" ", s)
    s = re.sub(r"[^a-z0-9\-\s]", " ", s)
    tokens = [t for t in s.split() if t and t not in STRIP_WORDS]
    # Drop pure numbers
    tokens = [t for t in tokens if not re.fullmatch(r"\d+(?:\.\d+)?", t)]
    if not tokens:
        return ""
    name = " ".join(tokens).strip(" -")
    # Common brand/synonym canonicalization
    synonyms = {
        "certolizumab pegol": "certolizumab",
        "peginterferon alfa-2a": "peginterferon alfa-2a",
        "insulin glargine": "insulin glargine",
        "semaglutide sc": "semaglutide",
        "oral semaglutide": "semaglutide",
        "ozempic": "semaglutide",
        "wegovy": "semaglutide",
        "rybelsus": "semaglutide",
        "humira": "adalimumab",
        "enbrel": "etanercept",
        "remicade": "infliximab",
        "dupixent": "dupilumab",
        "cosentyx": "secukinumab",
        "taltz": "ixekizumab",
        "skyrizi": "risankizumab",
        "tremfya": "guselkumab",
        "stelara": "ustekinumab",
        "rinvoq": "upadacitinib",
        "xeljanz": "tofacitinib",
        "olumiant": "baricitinib",
        "jardiance": "empagliflozin",
        "farxiga": "dapagliflozin",
        "invokana": "canagliflozin",
        "eliquis": "apixaban",
        "xarelto": "rivaroxaban",
        "pradaxa": "dabigatran",
        "keytruda": "pembrolizumab",
        "opdivo": "nivolumab",
        "tecentriq": "atezolizumab",
        "imfinzi": "durvalumab",
        "repatha": "evolocumab",
        "praluent": "alirocumab",
        "aimovig": "erenumab",
        "ajovy": "fremanezumab",
        "emgality": "galcanezumab",
        "otezla": "apremilast",
        "entyvio": "vedolizumab",
        "ocrevus": "ocrelizumab",
        "zeposia": "ozanimod",
        "gilenya": "fingolimod",
        "mayzent": "siponimod",
        "lynparza": "olaparib",
        "zejula": "niraparib",
        "kerendia": "finerenone",
        "mounjaro": "tirzepatide",
        "zepbound": "tirzepatide",
        "victoza": "liraglutide",
        "saxenda": "liraglutide",
        "trulicity": "dulaglutide",
    }
    if name in synonyms:
        return synonyms[name]
    # If first token is a known INN drug name (e.g., "upadacitinib 15" -> "upadacitinib")
    if tokens[0] in DRUG_TO_CLASS:
        return tokens[0]
    return name


def extract_trial_drugs(study: dict) -> list[str]:
    """Return canonical list of active DRUG/BIOLOGICAL interventions in this trial."""
    proto = study.get("protocolSection", {})
    arms_mod = proto.get("armsInterventionsModule", {})
    interventions = arms_mod.get("interventions", [])
    drugs = []
    for iv in interventions:
        itype = (iv.get("type") or "").upper()
        if itype not in ("DRUG", "BIOLOGICAL", "COMBINATION_PRODUCT"):
            continue
        raw_name = iv.get("name") or ""
        if PLACEBO_PATTERNS.search(raw_name):
            continue
        norm_name = normalize_drug_name(raw_name)
        if norm_name and len(norm_name) >= 3 and norm_name not in ("placebo", "vehicle", "saline", "sham", "control", "standard of care", "soc", "usual care"):
            if norm_name not in drugs:
                drugs.append(norm_name)
    return drugs


def classify_event_groups(study: dict, trial_drugs: list[str]):
    """
    Match AE eventGroups to:
      - placebo_ids: list of eventGroup IDs that are pure placebo (or placebo + identical background)
      - drug_to_gids: dict[drug_name -> list of eventGroup IDs] for single-drug active arms
    Strict rules to prevent contamination:
      - Drop any crossover/extension/switch/open-label group
      - A placebo group must match PLACEBO_PATTERNS in title and NOT mention an active trial drug
        (unless it's a background drug also mentioned in active arm; handled conservatively by
         requiring placebo title not to contain the active drug we're attributing).
    """
    ae = study.get("resultsSection", {}).get("adverseEventsModule", {})
    groups = ae.get("eventGroups", [])
    if len(groups) < 2:
        return [], {}

    placebo_ids = []
    non_placebo = []

    for g in groups:
        gid = g.get("id")
        title = (g.get("title") or "").strip()
        desc = (g.get("description") or "").strip()
        if not gid:
            continue
        # Exclude crossover / switch / extension groups
        if CROSSOVER_PATTERNS.search(title):
            continue
        # Check if placebo
        if PLACEBO_PATTERNS.search(title):
            # Make sure it doesn't ALSO contain "plus <study_drug>" where it's an active combo
            # Heuristic: if title has placebo and no trial_drug appears in title, it's definitely placebo.
            # If a trial_drug appears in title (e.g. "Placebo + Metformin"), that's background therapy;
            # we mark those background drugs so we don't attribute the active arm to the background drug.
            placebo_ids.append((gid, title))
        else:
            non_placebo.append((gid, title, desc))

    if not placebo_ids or not non_placebo:
        return [], {}

    # Identify background drugs mentioned in placebo titles (e.g. "Placebo + Methotrexate")
    bg_drugs = set()
    for _, ptitle in placebo_ids:
        pt_low = ptitle.lower()
        for d in trial_drugs:
            if d in pt_low:
                bg_drugs.add(d)

    candidate_drugs = [d for d in trial_drugs if d not in bg_drugs]
    if not candidate_drugs:
        return [], {}

    drug_to_gids = defaultdict(list)
    for gid, title, desc in non_placebo:
        t_low = title.lower()
        # Find which candidate_drugs appear in the arm title
        matched = [d for d in candidate_drugs if re.search(r"\b" + re.escape(d) + r"\b", t_low)]
        if len(matched) == 1:
            drug_to_gids[matched[0]].append(gid)
        elif len(matched) == 0 and len(candidate_drugs) == 1:
            # Trial has only 1 non-background drug (e.g. arms titled "10 mg", "20 mg", "Placebo")
            # Double check title doesn't look like an active comparator or total
            if not re.search(r"\b(total|all\s+subjects|overall|comparator|active\s+control)\b", t_low):
                drug_to_gids[candidate_drugs[0]].append(gid)

    return [gid for gid, _ in placebo_ids], dict(drug_to_gids)


def cmh_stats(tables):
    """
    Compute Cochran-Mantel-Haenszel pooled OR, Z-score, two-sided p-value,
    and direction consistency across strata.
    tables: list of (a, n1, c, n0) per trial
      a = drug events, n1 = drug at risk
      c = placebo events, n0 = placebo at risk
    """
    num_or = 0.0
    den_or = 0.0
    sum_diff = 0.0
    sum_var = 0.0
    tot_a = tot_n1 = tot_c = tot_n0 = 0
    n_prot = 0
    n_harm = 0
    n_informative = 0

    for a, n1, c, n0 in tables:
        if n1 <= 0 or n0 <= 0:
            continue
        b = n1 - a
        d = n0 - c
        if b < 0 or d < 0:
            continue
        N = n1 + n0
        if N <= 1:
            continue
        tot_a += a
        tot_n1 += n1
        tot_c += c
        tot_n0 += n0
        if a + c == 0 or b + d == 0:
            continue
        n_informative += 1
        num_or += (a * d) / N
        den_or += (b * c) / N
        E = n1 * (a + c) / N
        V = (n1 * n0 * (a + c) * (b + d)) / (N * N * (N - 1))
        sum_diff += (a - E)
        sum_var += V
        r1 = a / n1
        r0 = c / n0
        if r1 < r0:
            n_prot += 1
        elif r1 > r0:
            n_harm += 1

    if sum_var <= 0 or n_informative == 0:
        return None

    # Continuity-corrected Z (0.5) for robustness with rare counts
    abs_diff = max(0.0, abs(sum_diff) - 0.5)
    z = math.copysign(abs_diff / math.sqrt(sum_var), sum_diff)
    p = 2.0 * norm.sf(abs(z))
    if den_or > 0 and num_or > 0:
        or_cmh = num_or / den_or
    elif num_or == 0:
        or_cmh = 0.0
    else:
        or_cmh = float("inf")

    return {
        "k": n_informative,
        "or_cmh": or_cmh,
        "z": z,
        "p": p,
        "tot_a": tot_a,
        "tot_n1": tot_n1,
        "tot_c": tot_c,
        "tot_n0": tot_n0,
        "n_prot": n_prot,
        "n_harm": n_harm,
    }


def main():
    files = sorted(glob.glob(str(DATA_DIR / "page_*.json")))
    print(f"Loading {len(files)} page files from {DATA_DIR}...", flush=True)

    seen_nct = set()
    n_studies = 0
    n_matched_studies = 0
    n_blinded_matched = 0

    # Store per-trial metadata
    trial_meta = {}
    # drug -> term -> list of (nct, a, n1, c, n0)
    sae_drug_term = defaultdict(lambda: defaultdict(list))
    oae_drug_term = defaultdict(lambda: defaultdict(list))
    # drug -> organSystem -> list of (nct, a_sum, n1, c_sum, n0) [capped at n1, n0]
    sae_drug_soc = defaultdict(lambda: defaultdict(list))
    # drug -> nct -> (tot_sae_a, n1, tot_sae_c, n0, tot_oae_a, oae_n1, tot_oae_c, oae_n0)
    drug_trial_overall = defaultdict(dict)

    for fp in files:
        with open(fp) as f:
            data = json.load(f)
        for study in data.get("studies", []):
            proto = study.get("protocolSection", {})
            nct = proto.get("identificationModule", {}).get("nctId")
            if not nct or nct in seen_nct:
                continue
            seen_nct.add(nct)
            n_studies += 1

            ae = study.get("resultsSection", {}).get("adverseEventsModule")
            if not ae:
                continue

            trial_drugs = extract_trial_drugs(study)
            if not trial_drugs:
                continue

            placebo_ids, drug_to_gids = classify_event_groups(study, trial_drugs)
            if not placebo_ids or not drug_to_gids:
                continue

            n_matched_studies += 1
            masking = (
                proto.get("designModule", {})
                .get("designInfo", {})
                .get("maskingInfo", {})
                .get("masking", "UNKNOWN")
            )
            is_blinded = masking in ("DOUBLE", "TRIPLE", "QUADRUPLE", "SINGLE")
            if is_blinded:
                n_blinded_matched += 1

            conditions = proto.get("conditionsModule", {}).get("conditions", [])
            title = proto.get("identificationModule", {}).get("briefTitle", "")
            phases = proto.get("designModule", {}).get("phases", [])
            enroll = proto.get("designModule", {}).get("enrollmentInfo", {}).get("count", 0)
            sponsor = proto.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {}).get("name", "")
            time_frame = ae.get("timeFrame", "")

            trial_meta[nct] = {
                "title": title,
                "conditions": conditions,
                "phases": phases,
                "enrollment": enroll,
                "masking": masking,
                "sponsor": sponsor,
                "time_frame": time_frame,
            }

            # Map eventGroup id -> overall serious/other counts
            eg_map = {g["id"]: g for g in ae.get("eventGroups", []) if "id" in g}
            p_set = set(placebo_ids)

            p_sae_aff = sum(eg_map[g].get("seriousNumAffected", 0) or 0 for g in p_set if g in eg_map)
            p_sae_risk = sum(eg_map[g].get("seriousNumAtRisk", 0) or 0 for g in p_set if g in eg_map)
            p_oae_aff = sum(eg_map[g].get("otherNumAffected", 0) or 0 for g in p_set if g in eg_map)
            p_oae_risk = sum(eg_map[g].get("otherNumAtRisk", 0) or 0 for g in p_set if g in eg_map)

            if p_sae_risk < 30 and p_oae_risk < 30:
                continue

            # Pre-index seriousEvents and otherEvents
            serious_events = ae.get("seriousEvents", [])
            other_events = ae.get("otherEvents", [])

            for drug, d_gids in drug_to_gids.items():
                d_set = set(d_gids)
                d_sae_risk = sum(eg_map[g].get("seriousNumAtRisk", 0) or 0 for g in d_set if g in eg_map)
                d_sae_aff = sum(eg_map[g].get("seriousNumAffected", 0) or 0 for g in d_set if g in eg_map)
                d_oae_risk = sum(eg_map[g].get("otherNumAtRisk", 0) or 0 for g in d_set if g in eg_map)
                d_oae_aff = sum(eg_map[g].get("otherNumAffected", 0) or 0 for g in d_set if g in eg_map)

                if d_sae_risk < 30 and d_oae_risk < 30:
                    continue

                drug_trial_overall[drug][nct] = (
                    d_sae_aff, d_sae_risk, p_sae_aff, p_sae_risk,
                    d_oae_aff, d_oae_risk, p_oae_aff, p_oae_risk,
                )

                # Serious events
                if d_sae_risk >= 30 and p_sae_risk >= 30:
                    soc_counts = defaultdict(lambda: [0, 0])
                    for ev in serious_events:
                        term = (ev.get("term") or "").strip().lower()
                        soc = (ev.get("organSystem") or "").strip().lower()
                        if not term:
                            continue
                        a = c = n1 = n0 = 0
                        for st in ev.get("stats", []):
                            gid = st.get("groupId")
                            if gid in d_set:
                                a += st.get("numAffected") or 0
                                n1 += st.get("numAtRisk") or 0
                            elif gid in p_set:
                                c += st.get("numAffected") or 0
                                n0 += st.get("numAtRisk") or 0
                        # Fallback to group-level risk if stats omitted numAtRisk
                        if n1 == 0:
                            n1 = d_sae_risk
                        if n0 == 0:
                            n0 = p_sae_risk
                        if a + c > 0 and n1 >= 30 and n0 >= 30 and a <= n1 and c <= n0:
                            sae_drug_term[drug][term].append((nct, a, n1, c, n0))
                            if soc:
                                soc_counts[soc][0] += a
                                soc_counts[soc][1] += c
                    for soc, (sa, sc) in soc_counts.items():
                        # Cap at risk (multiple terms in same SOC can occur in same patient;
                        # this is an upper-bound event-level screen, verified at term-level later)
                        sa_c = min(sa, d_sae_risk)
                        sc_c = min(sc, p_sae_risk)
                        if sa_c + sc_c > 0:
                            sae_drug_soc[drug][soc].append((nct, sa_c, d_sae_risk, sc_c, p_sae_risk))

                # Other events
                if d_oae_risk >= 30 and p_oae_risk >= 30:
                    for ev in other_events:
                        term = (ev.get("term") or "").strip().lower()
                        if not term:
                            continue
                        a = c = n1 = n0 = 0
                        for st in ev.get("stats", []):
                            gid = st.get("groupId")
                            if gid in d_set:
                                a += st.get("numAffected") or 0
                                n1 += st.get("numAtRisk") or 0
                            elif gid in p_set:
                                c += st.get("numAffected") or 0
                                n0 += st.get("numAtRisk") or 0
                        if n1 == 0:
                            n1 = d_oae_risk
                        if n0 == 0:
                            n0 = p_oae_risk
                        if a + c > 0 and n1 >= 30 and n0 >= 30 and a <= n1 and c <= n0:
                            oae_drug_term[drug][term].append((nct, a, n1, c, n0))

    print(
        f"Parsed {n_studies} unique trials -> {n_matched_studies} matched Drug-vs-Placebo RCTs "
        f"({n_blinded_matched} blinded), {len(drug_trial_overall)} distinct drugs.",
        flush=True,
    )

    # Helper to compute overall SAE OR across the contributing trials of a hit
    def overall_sae_balance(drug_nct_pairs):
        tables = []
        for drug, nct in drug_nct_pairs:
            ov = drug_trial_overall.get(drug, {}).get(nct)
            if ov and ov[1] >= 30 and ov[3] >= 30:
                tables.append((ov[0], ov[1], ov[2], ov[3]))
        res = cmh_stats(tables)
        return round(res["or_cmh"], 3) if res else None

    def condition_overlap(term: str, ncts: list[str]) -> bool:
        t_words = {w for w in re.findall(r"[a-z]{4,}", term) if w not in ("acute", "chronic", "severe", "disorder", "disease", "syndrome", "failure", "infection", "injury", "event", "increased", "decreased")}
        if not t_words:
            return False
        cond_text = " ".join(" ".join(trial_meta[n]["conditions"]) for n in ncts if n in trial_meta).lower()
        return any(w in cond_text for w in t_words)

    def run_scan(mapping, label: str, min_k: int = 3, min_events: int = 10, is_class: bool = False):
        results = []
        for entity, term_dict in mapping.items():
            for term, rows in term_dict.items():
                # rows: list of (nct, a, n1, c, n0) or (drug, nct, a, n1, c, n0)
                if len(rows) < min_k:
                    continue
                if is_class:
                    tables = [(r[2], r[3], r[4], r[5]) for r in rows]
                    ncts = [r[1] for r in rows]
                    drug_ncts = [(r[0], r[1]) for r in rows]
                    distinct_drugs = sorted({r[0] for r in rows})
                    if len(distinct_drugs) < 2:
                        continue
                else:
                    tables = [(r[1], r[2], r[3], r[4]) for r in rows]
                    ncts = [r[0] for r in rows]
                    drug_ncts = [(entity, r[0]) for r in rows]
                    distinct_drugs = [entity]

                st = cmh_stats(tables)
                if not st or st["k"] < min_k:
                    continue
                if st["tot_a"] + st["tot_c"] < min_events:
                    continue

                # Check blinded fraction
                blinded_k = sum(1 for n in ncts if trial_meta.get(n, {}).get("masking") in ("DOUBLE", "TRIPLE", "QUADRUPLE"))
                ov_or = overall_sae_balance(drug_ncts)
                cond_ov = condition_overlap(term, ncts)
                top_conds = []
                cond_counts = defaultdict(int)
                for n in ncts:
                    for cnd in trial_meta.get(n, {}).get("conditions", []):
                        cond_counts[cnd] += 1
                top_conds = [c for c, _ in sorted(cond_counts.items(), key=lambda x: -x[1])[:5]]

                results.append({
                    "scan": label,
                    "entity": entity,
                    "distinct_drugs": distinct_drugs,
                    "term": term,
                    "k": st["k"],
                    "blinded_k": blinded_k,
                    "or_cmh": round(st["or_cmh"], 4) if math.isfinite(st["or_cmh"]) else 999.0,
                    "z": round(st["z"], 3),
                    "p": st["p"],
                    "tot_a": st["tot_a"],
                    "tot_n1": st["tot_n1"],
                    "tot_c": st["tot_c"],
                    "tot_n0": st["tot_n0"],
                    "n_prot": st["n_prot"],
                    "n_harm": st["n_harm"],
                    "overall_sae_or": ov_or,
                    "cond_overlap": cond_ov,
                    "top_conditions": top_conds,
                    "ncts": ncts[:15],
                })

        # Benjamini-Hochberg FDR
        results.sort(key=lambda x: x["p"])
        m = len(results)
        if m > 0:
            fdr_vals = [1.0] * m
            running_min = 1.0
            for i in range(m - 1, -1, -1):
                q = results[i]["p"] * m / (i + 1)
                running_min = min(running_min, q)
                fdr_vals[i] = running_min
            for i, r in enumerate(results):
                r["fdr"] = fdr_vals[i]
        return results

    # Build Class-level SAE mapping
    sae_class_term = defaultdict(lambda: defaultdict(list))
    sae_class_soc = defaultdict(lambda: defaultdict(list))
    oae_class_term = defaultdict(lambda: defaultdict(list))

    for drug, term_dict in sae_drug_term.items():
        cls = DRUG_TO_CLASS.get(drug)
        if cls:
            for term, rows in term_dict.items():
                for r in rows:
                    sae_class_term[cls][term].append((drug, *r))
    for drug, soc_dict in sae_drug_soc.items():
        cls = DRUG_TO_CLASS.get(drug)
        if cls:
            for soc, rows in soc_dict.items():
                for r in rows:
                    sae_class_soc[cls][soc].append((drug, *r))
    for drug, term_dict in oae_drug_term.items():
        cls = DRUG_TO_CLASS.get(drug)
        if cls:
            for term, rows in term_dict.items():
                for r in rows:
                    oae_class_term[cls][term].append((drug, *r))

    print("Running stratified CMH scans...", flush=True)
    scans = {
        "drug_sae": run_scan(sae_drug_term, "drug_sae", min_k=3, min_events=10, is_class=False),
        "drug_sae_soc": run_scan(sae_drug_soc, "drug_sae_soc", min_k=3, min_events=15, is_class=False),
        "drug_oae": run_scan(oae_drug_term, "drug_oae", min_k=3, min_events=20, is_class=False),
        "class_sae": run_scan(sae_class_term, "class_sae", min_k=4, min_events=12, is_class=True),
        "class_sae_soc": run_scan(sae_class_soc, "class_sae_soc", min_k=4, min_events=20, is_class=True),
        "class_oae": run_scan(oae_class_term, "class_oae", min_k=4, min_events=30, is_class=True),
    }

    for name, res in scans.items():
        prot = [r for r in res if r["or_cmh"] < 0.75 and r["fdr"] < 0.05 and not r["cond_overlap"]]
        harm = [r for r in res if r["or_cmh"] > 1.5 and r["fdr"] < 0.05 and not r["cond_overlap"]]
        print(f"  {name:15s}: {len(res):6d} tested | {len(prot):4d} protective (FDR<0.05, off-target) | {len(harm):4d} harmful (FDR<0.05, off-target)", flush=True)
        with open(OUT_DIR / f"{name}_all.json", "w") as f:
            json.dump(res[:500], f, indent=2)
        with open(OUT_DIR / f"{name}_protective.json", "w") as f:
            json.dump([r for r in res if r["or_cmh"] < 0.8 and r["p"] < 0.005 and not r["cond_overlap"]][:200], f, indent=2)

    # Save trial metadata for deep verification
    with open(OUT_DIR / "trial_meta.json", "w") as f:
        json.dump(trial_meta, f)

    # Print top 25 OFF-TARGET PROTECTIVE SAE signals (Class-level and Drug-level)
    print("\n=== TOP 25 CLASS-LEVEL OFF-TARGET PROTECTIVE SAE SIGNALS ===")
    cls_prot = [r for r in scans["class_sae"] if r["or_cmh"] < 0.75 and not r["cond_overlap"] and r["blinded_k"] >= 3]
    for r in cls_prot[:25]:
        print(
            f"{r['entity']:16s} | {r['term'][:30]:30s} | OR={r['or_cmh']:.3f} | p={r['p']:.2e} | FDR={r['fdr']:.2e} | "
            f"k={r['k']:2d} ({r['n_prot']}P/{r['n_harm']}H) | {r['tot_a']}/{r['tot_n1']} vs {r['tot_c']}/{r['tot_n0']} | "
            f"ovSAE_OR={r['overall_sae_or']} | drugs={len(r['distinct_drugs'])} | {r['top_conditions'][:2]}"
        )

    print("\n=== TOP 25 DRUG-LEVEL OFF-TARGET PROTECTIVE SAE SIGNALS ===")
    drg_prot = [r for r in scans["drug_sae"] if r["or_cmh"] < 0.70 and not r["cond_overlap"] and r["blinded_k"] >= 3]
    for r in drg_prot[:25]:
        print(
            f"{r['entity'][:18]:18s} | {r['term'][:30]:30s} | OR={r['or_cmh']:.3f} | p={r['p']:.2e} | FDR={r['fdr']:.2e} | "
            f"k={r['k']:2d} ({r['n_prot']}P/{r['n_harm']}H) | {r['tot_a']}/{r['tot_n1']} vs {r['tot_c']}/{r['tot_n0']} | "
            f"ovSAE_OR={r['overall_sae_or']} | {r['top_conditions'][:2]}"
        )

    print("\n=== TOP 20 CLASS-LEVEL OFF-TARGET PROTECTIVE OAE SIGNALS ===")
    cls_oae = [r for r in scans["class_oae"] if r["or_cmh"] < 0.75 and not r["cond_overlap"] and r["blinded_k"] >= 3]
    for r in cls_oae[:20]:
        print(
            f"{r['entity']:16s} | {r['term'][:30]:30s} | OR={r['or_cmh']:.3f} | p={r['p']:.2e} | FDR={r['fdr']:.2e} | "
            f"k={r['k']:2d} ({r['n_prot']}P/{r['n_harm']}H) | {r['tot_a']}/{r['tot_n1']} vs {r['tot_c']}/{r['tot_n0']} | "
            f"ovSAE_OR={r['overall_sae_or']} | drugs={len(r['distinct_drugs'])} | {r['top_conditions'][:2]}"
        )

if __name__ == "__main__":
    main()
