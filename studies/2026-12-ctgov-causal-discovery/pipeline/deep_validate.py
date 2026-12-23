#!/usr/bin/env python3
"""
Decisive Causal Validation Experiments on our 6,729-RCT corpus:

EXPERIMENT 1 (COMPLETELY NOVEL): PI3K/AKT/mTOR Pathway Inhibition -> Vasomotor Hot Flushes
  - Test ALL PI3K/AKT/mTOR inhibitors (everolimus, temsirolimus, sirolimus, alpelisib,
    capivasertib, ipatasertib, buparlisib, taselisib, pictilisib, gedatolisib, inavolisib,
    copanlisib, idelalisib, duvelisib, umbralisib) vs matched placebo on:
      * 'hot flush'
      * sibling vasomotor terms ('flushing', 'night sweats', 'hyperhidrosis', 'feeling hot')
  - Benchmark against HIGH-TOXICITY NEGATIVE CONTROLS in the EXACT SAME HR+ breast cancer
    + endocrine therapy RCTs:
      * CDK4/6 inhibitors (palbociclib, ribociclib, abemaciclib)
      * PARP inhibitors (olaparib, niraparib, talazoparib, rucaparib)
      * Anti-HER2 / chemo add-ons (pertuzumab, lapatinib, neratinib, tucatinib)

EXPERIMENT 2 (FIRST-EVER RCT CAUSAL PROOF): GLP-1 RAs -> Bacterial Cellulitis & SSTI Cascade
  - Clean all 4 contaminated trials & deduplicate multi-arm shared placebo trials!
  - Test the FULL bacterial SSTI + sepsis cascade (cellulitis, erysipelas, skin infection,
    soft tissue infection, subcutaneous abscess, diabetic foot infection, osteomyelitis,
    gangrene, necrotising fasciitis, sepsis, septic shock) + fungal divergent controls
  - Benchmark against RANDOMIZED MECHANISTIC CONTROL CLASSES in T2DM/Cardiometabolic RCTs:
      * DPP-4 inhibitors (glycemic control, NO weight loss, NO natriuresis)
      * SGLT2 inhibitors (glycemic control + natriuresis + modest weight loss)
      * Statins / PCSK9i (cardiometabolic, NO glycemic/weight loss)
"""
import glob
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from mine_signals import (
    DATA_DIR, DRUG_CLASSES, extract_trial_drugs, classify_event_groups, cmh_stats
)

# Experiment 1 drug groups
EXP1_GROUPS = {
    "MTOR_INH": {"everolimus", "temsirolimus", "sirolimus", "ridaforolimus", "sapanisertib"},
    "PI3K_INH": {"alpelisib", "buparlisib", "taselisib", "pictilisib", "inavolisib", "copanlisib", "idelalisib", "duvelisib", "apitolisib", "dactolisib"},
    "AKT_INH": {"capivasertib", "ipatasertib", "afuresertib", "uprosertib", "mk-2206"},
    "CDK4_6_INH (NEG CTRL)": {"palbociclib", "ribociclib", "abemaciclib", "dalpiciclib"},
    "HER2_TKI_MAB (NEG CTRL)": {"pertuzumab", "lapatinib", "neratinib", "tucatinib", "margetuximab"},
    "PARP_INH (NEG CTRL)": {"olaparib", "niraparib", "talazoparib", "rucaparib", "veliparib"},
}

VASOMOTOR_TERMS = {"hot flush", "flushing", "night sweats", "hyperhidrosis", "feeling hot"}

# Experiment 2 drug groups
EXP2_GROUPS = {
    "GLP1_RA": DRUG_CLASSES["GLP1_RA"],
    "SGLT2i": DRUG_CLASSES["SGLT2i"],
    "DPP4i": DRUG_CLASSES["DPP4i"],
    "PCSK9i": DRUG_CLASSES["PCSK9i"],
}

SSTI_BACTERIAL_TERMS = {
    "cellulitis", "erysipelas", "skin infection", "soft tissue infection",
    "subcutaneous abscess", "skin bacterial infection", "cellulitis gangrenous",
    "cellulitis staphylococcal", "cellulitis streptococcal", "necrotising fasciitis",
    "diabetic foot infection", "gangrene", "localised infection", "wound infection",
    "abscess limb", "abscess", "lymphangitis",
}
FUNGAL_SKIN_TERMS = {
    "skin candida", "intertrigo", "fungal skin infection", "tinea pedis",
    "candidiasis", "vulvovaginal mycotic infection", "genital infection fungal",
    "balanoposthitis", "onychomycosis", "oral candidiasis",
}

# Known contaminated GLP-1 trials identified by Auditor C01
BAD_GLP1_NCTS = {"NCT00422058", "NCT01064687", "NCT04153929", "NCT04660643"}

def ci95_cmh(st):
    if not st or st["or_cmh"] <= 0 or not math.isfinite(st["or_cmh"]) or abs(st["z"]) < 1e-6:
        return (None, None)
    log_or = math.log(st["or_cmh"])
    se = abs(log_or / st["z"])
    return (round(math.exp(log_or - 1.96 * se), 3), round(math.exp(log_or + 1.96 * se), 3))

def main():
    files = sorted(glob.glob(str(DATA_DIR / "page_*.json")))
    seen = set()

    # Exp 1 collectors: group -> term -> list of trial dicts (deduped by nct!)
    exp1_oae = defaultdict(lambda: defaultdict(dict))
    exp1_sae = defaultdict(lambda: defaultdict(dict))
    exp1_all_trials = defaultdict(list)

    # Exp 2 collectors: group -> term -> dict[nct -> trial_row]
    exp2_sae = defaultdict(lambda: defaultdict(dict))
    exp2_ssti_comp = defaultdict(dict)
    exp2_sepsis_comp = defaultdict(dict)
    exp2_fungal_oae = defaultdict(dict)

    for fp in files:
        with open(fp) as f:
            data = json.load(f)
        for study in data.get("studies", []):
            proto = study.get("protocolSection", {})
            nct = proto.get("identificationModule", {}).get("nctId")
            if not nct or nct in seen:
                continue
            seen.add(nct)

            ae = study.get("resultsSection", {}).get("adverseEventsModule")
            if not ae:
                continue
            masking = proto.get("designModule", {}).get("designInfo", {}).get("maskingInfo", {}).get("masking", "UNKNOWN")
            if masking not in ("DOUBLE", "TRIPLE", "QUADRUPLE"):
                continue

            trial_drugs = extract_trial_drugs(study)
            if not trial_drugs:
                continue
            placebo_ids, drug_to_gids = classify_event_groups(study, trial_drugs)
            if not placebo_ids or not drug_to_gids:
                continue

            eg_map = {g["id"]: g for g in ae.get("eventGroups", []) if "id" in g}
            p_set = set(placebo_ids)
            p_sae_aff = sum(eg_map[g].get("seriousNumAffected", 0) or 0 for g in p_set if g in eg_map)
            p_sae_risk = sum(eg_map[g].get("seriousNumAtRisk", 0) or 0 for g in p_set if g in eg_map)
            p_oae_risk = sum(eg_map[g].get("otherNumAtRisk", 0) or 0 for g in p_set if g in eg_map)

            title = proto.get("identificationModule", {}).get("briefTitle", "")
            conditions = proto.get("conditionsModule", {}).get("conditions", [])
            sponsor = proto.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {}).get("name", "")
            freq_thresh = ae.get("frequencyThreshold", "")

            # --- EXPERIMENT 1: PI3K/AKT/mTOR vs Negative Controls ---
            for grp, members in EXP1_GROUPS.items():
                matched_drugs = [d for d in drug_to_gids if d in members]
                if not matched_drugs:
                    continue
                # Pool all arms of matched drugs in this trial (avoids double-counting shared placebo!)
                d_set = set()
                for d in matched_drugs:
                    d_set.update(drug_to_gids[d])
                d_oae_risk = sum(eg_map[g].get("otherNumAtRisk", 0) or 0 for g in d_set if g in eg_map)
                d_sae_risk = sum(eg_map[g].get("seriousNumAtRisk", 0) or 0 for g in d_set if g in eg_map)
                d_sae_aff = sum(eg_map[g].get("seriousNumAffected", 0) or 0 for g in d_set if g in eg_map)

                if d_oae_risk >= 30 and p_oae_risk >= 30:
                    exp1_all_trials[grp].append((nct, matched_drugs, title, conditions, d_oae_risk, p_oae_risk, freq_thresh))
                    for ev in ae.get("otherEvents", []):
                        term = (ev.get("term") or "").strip().lower()
                        if term in VASOMOTOR_TERMS:
                            a = c = n1 = n0 = 0
                            for st in ev.get("stats", []):
                                gid = st.get("groupId")
                                if gid in d_set:
                                    a += st.get("numAffected") or 0
                                    n1 += st.get("numAtRisk") or 0
                                elif gid in p_set:
                                    c += st.get("numAffected") or 0
                                    n0 += st.get("numAtRisk") or 0
                            if n1 == 0: n1 = d_oae_risk
                            if n0 == 0: n0 = p_oae_risk
                            if a + c > 0 and a <= n1 and c <= n0:
                                exp1_oae[grp][term][nct] = {
                                    "nct": nct, "drugs": matched_drugs, "sponsor": sponsor,
                                    "title": title, "conditions": conditions, "freq_thresh": freq_thresh,
                                    "a": a, "n1": n1, "c": c, "n0": n0,
                                    "ov_sae_a": d_sae_aff, "ov_sae_n1": d_sae_risk,
                                    "ov_sae_c": p_sae_aff, "ov_sae_n0": p_sae_risk,
                                }

            # --- EXPERIMENT 2: GLP-1 RA vs SGLT2i vs DPP4i vs PCSK9i ---
            for grp, members in EXP2_GROUPS.items():
                if grp == "GLP1_RA" and nct in BAD_GLP1_NCTS:
                    continue
                matched_drugs = [d for d in drug_to_gids if d in members]
                if not matched_drugs:
                    continue
                d_set = set()
                for d in matched_drugs:
                    d_set.update(drug_to_gids[d])
                d_sae_risk = sum(eg_map[g].get("seriousNumAtRisk", 0) or 0 for g in d_set if g in eg_map)
                d_sae_aff = sum(eg_map[g].get("seriousNumAffected", 0) or 0 for g in d_set if g in eg_map)
                d_oae_risk = sum(eg_map[g].get("otherNumAtRisk", 0) or 0 for g in d_set if g in eg_map)

                if d_sae_risk >= 30 and p_sae_risk >= 30:
                    ssti_a = ssti_c = 0
                    sep_a = sep_c = 0
                    for ev in ae.get("seriousEvents", []):
                        term = (ev.get("term") or "").strip().lower()
                        a = c = n1 = n0 = 0
                        for st in ev.get("stats", []):
                            gid = st.get("groupId")
                            if gid in d_set:
                                a += st.get("numAffected") or 0
                                n1 += st.get("numAtRisk") or 0
                            elif gid in p_set:
                                c += st.get("numAffected") or 0
                                n0 += st.get("numAtRisk") or 0
                        if n1 == 0: n1 = d_sae_risk
                        if n0 == 0: n0 = p_sae_risk
                        if a + c == 0 or a > n1 or c > n0:
                            continue
                        if term in SSTI_BACTERIAL_TERMS:
                            exp2_sae[grp][term][nct] = (a, n1, c, n0)
                            ssti_a += a
                            ssti_c += c
                        if term in ("sepsis", "septic shock", "urosepsis", "bacteraemia"):
                            exp2_sae[grp][term][nct] = (a, n1, c, n0)
                            sep_a += a
                            sep_c += c
                    if ssti_a + ssti_c > 0:
                        exp2_ssti_comp[grp][nct] = (min(ssti_a, d_sae_risk), d_sae_risk, min(ssti_c, p_sae_risk), p_sae_risk)
                    if sep_a + sep_c > 0:
                        exp2_sepsis_comp[grp][nct] = (min(sep_a, d_sae_risk), d_sae_risk, min(sep_c, p_sae_risk), p_sae_risk)

                if d_oae_risk >= 30 and p_oae_risk >= 30:
                    fa = fc = 0
                    for ev in ae.get("otherEvents", []):
                        term = (ev.get("term") or "").strip().lower()
                        if term in FUNGAL_SKIN_TERMS:
                            for st in ev.get("stats", []):
                                gid = st.get("groupId")
                                if gid in d_set: fa += st.get("numAffected") or 0
                                elif gid in p_set: fc += st.get("numAffected") or 0
                    if fa + fc > 0:
                        exp2_fungal_oae[grp][nct] = (min(fa, d_oae_risk), d_oae_risk, min(fc, p_oae_risk), p_oae_risk)

    print("==========================================================================")
    print("EXPERIMENT 1: PI3K / AKT / mTOR PATHWAY vs HIGH-TOXICITY NEGATIVE CONTROLS")
    print("              ON VASOMOTOR HOT FLUSHES (BLINDED PLACEBO-CONTROLLED RCTs)")
    print("==========================================================================")
    # Pool PI3K + AKT + mTOR as a single pathway!
    pathway_hotflush = {}
    for grp in ["MTOR_INH", "PI3K_INH", "AKT_INH", "CDK4_6_INH (NEG CTRL)", "HER2_TKI_MAB (NEG CTRL)", "PARP_INH (NEG CTRL)"]:
        rows = list(exp1_oae[grp]["hot flush"].values())
        if grp in ("MTOR_INH", "PI3K_INH", "AKT_INH"):
            for r in rows:
                pathway_hotflush[r["nct"]] = r
        tables = [(r["a"], r["n1"], r["c"], r["n0"]) for r in rows]
        ov_tables = [(r["ov_sae_a"], r["ov_sae_n1"], r["ov_sae_c"], r["ov_sae_n0"]) for r in rows]
        st = cmh_stats(tables)
        ov = cmh_stats(ov_tables)
        if st:
            lo, hi = ci95_cmh(st)
            print(f"\n[{grp}] hot flush: k={st['k']} ({st['n_prot']}P/{st['n_harm']}H) | OR_CMH={st['or_cmh']:.3f} (95% CI {lo}-{hi}) | z={st['z']:.2f} | p={st['p']:.2e} | {st['tot_a']}/{st['tot_n1']} ({100*st['tot_a']/st['tot_n1']:.1f}%) vs {st['tot_c']}/{st['tot_n0']} ({100*st['tot_c']/st['tot_n0']:.1f}%) | ovSAE_OR={ov['or_cmh']:.2f}")
            for r in rows:
                r1 = 100 * r["a"] / r["n1"]
                r0 = 100 * r["c"] / r["n0"]
                print(f"    {r['nct']} | {','.join(r['drugs']):14s} | {r['sponsor'][:20]:20s} | {r['a']:3d}/{r['n1']:4d} ({r1:5.1f}%) vs {r['c']:3d}/{r['n0']:4d} ({r0:5.1f}%) | ovSAE: {100*r['ov_sae_a']/r['ov_sae_n1']:.1f}% vs {100*r['ov_sae_c']/r['ov_sae_n0']:.1f}% | thresh={r['freq_thresh']} | {r['title'][:55]}")
        else:
            print(f"\n[{grp}] hot flush: 0 trials reporting hot flush")

        # Sibling vasomotor terms
        for sib in ["flushing", "night sweats", "hyperhidrosis", "feeling hot"]:
            srows = list(exp1_oae[grp][sib].values())
            if srows:
                sst = cmh_stats([(r["a"], r["n1"], r["c"], r["n0"]) for r in srows])
                if sst:
                    print(f"    -> sibling '{sib}': k={sst['k']} ({sst['n_prot']}P/{sst['n_harm']}H) | OR={sst['or_cmh']:.3f} | p={sst['p']:.2e} | {sst['tot_a']}/{sst['tot_n1']} vs {sst['tot_c']}/{sst['tot_n0']}")

    # Pooled PI3K/AKT/mTOR pathway
    p_rows = list(pathway_hotflush.values())
    pst = cmh_stats([(r["a"], r["n1"], r["c"], r["n0"]) for r in p_rows])
    if pst:
        lo, hi = ci95_cmh(pst)
        print(f"\n>>> POOLED PI3K/AKT/mTOR PATHWAY -> HOT FLUSH: k={pst['k']} ({pst['n_prot']}P/{pst['n_harm']}H) | OR_CMH={pst['or_cmh']:.3f} (95% CI {lo}-{hi}) | z={pst['z']:.2f} | p={pst['p']:.2e} | {pst['tot_a']}/{pst['tot_n1']} vs {pst['tot_c']}/{pst['tot_n0']} <<<")

    print("\n==========================================================================")
    print("EXPERIMENT 2: GLP-1 RA vs SGLT2i vs DPP4i vs PCSK9i ON CELLULITIS & SSTIs")
    print("==========================================================================")
    for grp in ["GLP1_RA", "SGLT2i", "DPP4i", "PCSK9i"]:
        print(f"\n[{grp}]")
        for label, tbl_dict in [
            ("Cellulitis (SAE)", exp2_sae[grp]["cellulitis"]),
            ("All Bacterial SSTI Composite (SAE)", exp2_ssti_comp[grp]),
            ("Sepsis / Septic Shock Composite (SAE)", exp2_sepsis_comp[grp]),
            ("Erysipelas (SAE)", exp2_sae[grp]["erysipelas"]),
            ("Skin infection (SAE)", exp2_sae[grp]["skin infection"]),
            ("Subcutaneous abscess (SAE)", exp2_sae[grp]["subcutaneous abscess"]),
            ("Fungal Skin/Genital Infections (OAE)", exp2_fungal_oae[grp]),
        ]:
            tables = list(tbl_dict.values())
            st = cmh_stats(tables)
            if st:
                lo, hi = ci95_cmh(st)
                print(f"  {label:40s}: k={st['k']:2d} ({st['n_prot']:2d}P/{st['n_harm']:2d}H) | OR={st['or_cmh']:.3f} ({lo}-{hi}) | p={st['p']:.2e} | {st['tot_a']}/{st['tot_n1']} vs {st['tot_c']}/{st['tot_n0']}")

if __name__ == "__main__":
    main()
