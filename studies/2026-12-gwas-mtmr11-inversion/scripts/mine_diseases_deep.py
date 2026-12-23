import re
import json
import pandas as pd
import numpy as np
from collections import defaultdict
from scipy.stats import hypergeom, binomtest

PATH = "/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/gwas/gwas-catalog-download-associations-alt-full.tsv"

cols = [
    "PUBMEDID", "DATE", "DISEASE/TRAIT", "CHR_ID", "CHR_POS",
    "REPORTED GENE(S)", "MAPPED_GENE", "UPSTREAM_GENE_DISTANCE", "DOWNSTREAM_GENE_DISTANCE",
    "STRONGEST SNP-RISK ALLELE", "SNPS", "CONTEXT", "INTERGENIC",
    "RISK ALLELE FREQUENCY", "P-VALUE", "PVALUE_MLOG",
    "OR or BETA", "95% CI (TEXT)", "MAPPED_TRAIT", "STUDY ACCESSION"
]

df = pd.read_csv(PATH, sep="\t", usecols=cols, low_memory=False)
df["PVALUE_MLOG"] = pd.to_numeric(df["PVALUE_MLOG"], errors="coerce")
df["CHR_POS_NUM"] = pd.to_numeric(df["CHR_POS"], errors="coerce")
df["OR_BETA_NUM"] = pd.to_numeric(df["OR or BETA"], errors="coerce")

# Filter p <= 1e-12, non-MHC (chr6:24-36Mb), standard chromosomes, single MAPPED_TRAIT
valid_chrs = {str(i) for i in range(1, 23)} | {"X", "Y"}
is_mhc = (df["CHR_ID"] == "6") & (df["CHR_POS_NUM"] >= 24_000_000) & (df["CHR_POS_NUM"] <= 36_000_000)
df12 = df[
    (df["PVALUE_MLOG"] >= 12.0) &
    (~is_mhc) &
    (df["CHR_ID"].isin(valid_chrs)) &
    (df["CHR_POS_NUM"].notna()) &
    (df["MAPPED_TRAIT"].notna()) &
    (~df["MAPPED_TRAIT"].str.contains(",", na=False))
].copy()
df12["LOCUS_1MB"] = df12["CHR_ID"] + ":" + (df12["CHR_POS_NUM"] // 1_000_000).astype(int).astype(str) + "Mb"

# Parse allele & direction
alleles, dirs = [], []
for s, ci, val in zip(df12["STRONGEST SNP-RISK ALLELE"], df12["95% CI (TEXT)"], df12["OR_BETA_NUM"]):
    s_str = str(s)
    if "-" not in s_str:
        alleles.append(None); dirs.append(0); continue
    al = s_str.rsplit("-", 1)[1].strip().upper()
    if al not in {"A", "C", "G", "T"}:
        alleles.append(None); dirs.append(0); continue
    ci_l = str(ci).lower() if pd.notna(ci) else ""
    if "decrease" in ci_l:
        alleles.append(al); dirs.append(-1)
    elif "increase" in ci_l:
        alleles.append(al); dirs.append(1)
    else:
        if pd.notna(val) and 0 < val < 1.0:
            alleles.append(al); dirs.append(-1)
        else:
            alleles.append(al); dirs.append(1)
df12["ALLELE"] = alleles
df12["DIR"] = dirs

# Strict DISEASE-ONLY filter (exclude measurements, ratios, counts, amounts, volumes, intervals, biomarkers, etc.)
EXCLUDE_MEAS = re.compile(
    r"\b(measurement|amount|count|level|ratio|percentage|volume|density|thickness|width|length|height|weight|index|circumference|pressure|interval|rate|score|attribute|characteristic|attainment|duration|chronotype|morningness|use|medication|intake|consumption|color|colour|morphology|curl|tanning|freckling|sunburn|size|area|surface|capacity|strength|age at|number of|abnormality of)\b",
    re.I
)

DISEASE_DOMAINS = {
    "NEURO_PSYCH": r"\b(schizophrenia|bipolar|depression|depressive|autism|adhd|alzheimer|parkinson|dementia|epilepsy|migraine|multiple sclerosis|insomnia|amyotrophic lateral|anxiety|anorexia|obsessive|tourette|stroke|intracerebral hemorrhage|restless legs|narcolepsy|neuropathy)\b",
    "CANCER": r"\b(carcinoma|cancer|melanoma|leukemia|lymphoma|myeloma|neoplasm|sarcoma|adenocarcinoma|glioma|meningioma|mesothelioma|blastoma|neuroblastoma|chronic lymphocytic)\b",
    "AUTOIMMUNE": r"\b(rheumatoid|lupus|crohn|ulcerative colitis|inflammatory bowel|celiac|psoriasis|psoriatic|type 1 diabetes|vitiligo|asthma|eczema|atopic dermatitis|ankylosing spondylitis|sjogren|graves|hashimoto|autoimmune|myasthenia|systemic sclerosis|primary biliary|primary sclerosing|alopecia areata|juvenile idiopathic|allergic rhinitis|hay fever)\b",
    "CARDIOVASCULAR": r"\b(coronary|myocardial infarction|atrial fibrillation|heart failure|hypertension|atherosclerosis|aneurysm|cardiomyopathy|venous thromboembolism|deep vein thrombosis|pulmonary embolism|aortic stenosis|peripheral arterial|ischemic heart|angina|varicose vein|arrhythmia)\b",
    "METABOLIC": r"\b(type 2 diabetes|obesity|metabolic syndrome|hypothyroidism|hyperthyroidism|gout|hypercholesterolemia|hyperlipidemia|dyslipidemia)\b",
    "MUSCULOSKELETAL": r"\b(osteoporosis|osteoarthritis|fracture|scoliosis|dupuytren|carpal tunnel|rotator cuff|intervertebral disc|spinal stenosis|paget|sarcopenia|bunion|hallux valgus|trigger finger|frozen shoulder|hernia)\b",
    "OPHTHALMOLOGY": r"\b(glaucoma|cataract|macular degeneration|myopia|keratoconus|diabetic retinopathy|retinal detachment|strabismus|astigmatism)\b",
    "RENAL_URO": r"\b(chronic kidney disease|nephropathy|urolithiasis|kidney stone|nephrolithiasis|benign prostatic hyperplasia|urinary incontinence|erectile dysfunction|polycystic kidney|iga nephropathy)\b",
    "GI_HEPATIC": r"\b(cirrhosis|steatotic liver|fatty liver|nafld|gallstone|cholelithiasis|cholecystitis|pancreatitis|peptic ulcer|gastroesophageal reflux|barrett|diverticular|appendicitis|irritable bowel|hemorrhoid|esophagitis)\b",
    "DERMATOLOGY": r"\b(androgenetic alopecia|acne|rosacea|keloid|hidradenitis|seborrheic keratosis|actinic keratosis|urticaria)\b",
    "RESPIRATORY": r"\b(copd|chronic obstructive pulmonary|idiopathic pulmonary fibrosis|emphysema|bronchiectasis|pneumonia|sleep apnea|nasal polyp|sinusitis)\b",
    "REPRODUCTIVE": r"\b(endometriosis|uterine.*leiomyoma|uterine fibroid|polycystic ovary|preeclampsia|pre-eclampsia|gestational diabetes|miscarriage|infertility|ovarian cyst)\b",
    "INFECTIOUS": r"\b(covid-19|tuberculosis|sepsis|herpes|shingles|tonsillitis|otitis|helicobacter|hepatitis|hiv|malaria|pneumonia|urinary tract infection)\b",
    "AUDITORY": r"\b(hearing loss|tinnitus|otosclerosis|presbycusis|deafness)\b",
    "DENTAL": r"\b(periodontitis|dental caries|oral ulcer|cleft lip|cleft palate)\b",
}

def classify_disease(t):
    if EXCLUDE_MEAS.search(t):
        return None
    tl = t.lower()
    matched = [d for d, pat in DISEASE_DOMAINS.items() if re.search(pat, tl)]
    if len(matched) == 1:
        return matched[0]
    return None

unique_traits = df12["MAPPED_TRAIT"].unique()
t2d = {t: classify_disease(t) for t in unique_traits}
df_dis = df12[df12["MAPPED_TRAIT"].map(t2d).notna()].copy()
df_dis["DOMAIN"] = df_dis["MAPPED_TRAIT"].map(t2d)

print(f"Pure disease rows (non-MHC, p <= 1e-12): {len(df_dis):,}, unique diseases: {df_dis['MAPPED_TRAIT'].nunique()}")

trait_loci = defaultdict(set)
trait_snp_best = {}
trait_pmids = defaultdict(set)
for row in df_dis.itertuples(index=False):
    t = row.MAPPED_TRAIT
    trait_loci[t].add(row.LOCUS_1MB)
    trait_pmids[t].add(row.PUBMEDID)
    k = (t, row.SNPS)
    if k not in trait_snp_best or row.PVALUE_MLOG > trait_snp_best[k][0]:
        trait_snp_best[k] = (row.PVALUE_MLOG, row.ALLELE, row.DIR, row.LOCUS_1MB, row.MAPPED_GENE, row.PUBMEDID, row._13)

active = [t for t, locs in trait_loci.items() if len(locs) >= 3]
print(f"Diseases with >=3 non-MHC 1Mb loci at p <= 1e-12: {len(active)}")

loc2t = defaultdict(list)
for t in active:
    for loc in trait_loci[t]:
        loc2t[loc].append(t)

pair_loci = defaultdict(set)
for loc, ts in loc2t.items():
    for i in range(len(ts)):
        t1, d1 = ts[i], t2d[ts[i]]
        for j in range(i+1, len(ts)):
            t2, d2 = ts[j], t2d[ts[j]]
            if d1 == d2:
                continue
            pdom = tuple(sorted([d1, d2]))
            # Exclude obvious clinical domain pairs
            if pdom in {("CARDIOVASCULAR", "METABOLIC"), ("AUTOIMMUNE", "RESPIRATORY")}:
                continue
            key = (t1, t2) if t1 < t2 else (t2, t1)
            pair_loci[key].add(loc)

snp2t = defaultdict(list)
for (t, snp) in trait_snp_best:
    if len(trait_loci[t]) >= 3:
        snp2t[snp].append(t)

pair_snps = defaultdict(list)
for snp, ts in snp2t.items():
    if len(ts) < 2: continue
    for i in range(len(ts)):
        for j in range(i+1, len(ts)):
            t1, t2 = (ts[i], ts[j]) if ts[i] < ts[j] else (ts[j], ts[i])
            if (t1, t2) in pair_loci:
                pair_snps[(t1, t2)].append(snp)

res = []
for (t1, t2), locs in pair_loci.items():
    k = len(locs)
    if k < 3: continue
    # Skip trivially related disease names (e.g. diabetic retinopathy & diabetic neuropathy, hashimoto & hypothyroidism)
    s1, s2 = t1.lower(), t2.lower()
    if ("diabetic" in s1 and "diabetic" in s2) or ("diabetes" in s1 and "diabetic" in s2) or ("diabetic" in s1 and "diabetes" in s2):
        continue
    if ("thyroid" in s1 and "thyroid" in s2) or ("hashimoto" in s1 and "thyroid" in s2) or ("graves" in s1 and "thyroid" in s2):
        continue
    if ("melanoma" in s1 and "keratosis" in s2) or ("melanoma" in s2 and "keratosis" in s1):
        continue
    if ("carcinoma" in s1 and "keratosis" in s2) or ("carcinoma" in s2 and "keratosis" in s1):
        continue
    if ("nasal polyp" in s1 and "asthma" in s2) or ("nasal polyp" in s2 and "asthma" in s1):
        continue
    if ("steatotic" in s1 and "diabetes" in s2) or ("steatotic" in s2 and "diabetes" in s1):
        continue
    if ("obesity" in s1 and "osteoarthritis" in s2) or ("obesity" in s2 and "osteoarthritis" in s1):
        continue

    n1, n2 = len(trait_loci[t1]), len(trait_loci[t2])
    pval = hypergeom.sf(k - 1, 2800, n1, n2)
    if pval > 1e-4:
        continue

    best_per_loc = {}
    for snp in pair_snps.get((t1, t2), []):
        m1, al1, dr1, loc, g1, pm1, raf1 = trait_snp_best[(t1, snp)]
        m2, al2, dr2, _, g2, pm2, raf2 = trait_snp_best[(t2, snp)]
        if al1 is None or al2 is None or dr1 == 0 or dr2 == 0:
            continue
        sc = min(m1, m2)
        if loc not in best_per_loc or sc > best_per_loc[loc][0]:
            palin = {al1, al2} in [{"A", "T"}, {"C", "G"}]
            if al1 == al2:
                rel = 1 if (dr1 == dr2) else -1
            else:
                rel = -1 if (dr1 == dr2) else 1
            best_per_loc[loc] = (sc, snp, al1, dr1, al2, dr2, rel, palin, g1, m1, m2, pm1, pm2)

    n_dir = len(best_per_loc)
    n_c = sum(1 for v in best_per_loc.values() if v[6] == 1)
    n_a = sum(1 for v in best_per_loc.values() if v[6] == -1)
    n_npc = sum(1 for v in best_per_loc.values() if v[6] == 1 and not v[7])
    n_npa = sum(1 for v in best_per_loc.values() if v[6] == -1 and not v[7])
    bp = binomtest(max(n_c, n_a), n_dir, 0.5).pvalue if n_dir >= 2 else 1.0

    # Also get representative genes for ALL shared 1Mb loci
    loc_genes = {}
    for loc in sorted(locs):
        g1s = set(df_dis[(df_dis["MAPPED_TRAIT"] == t1) & (df_dis["LOCUS_1MB"] == loc)]["MAPPED_GENE"].dropna().astype(str))
        g2s = set(df_dis[(df_dis["MAPPED_TRAIT"] == t2) & (df_dis["LOCUS_1MB"] == loc)]["MAPPED_GENE"].dropna().astype(str))
        common_g = g1s & g2s
        loc_genes[loc] = list(common_g)[:2] if common_g else (list(g1s)[:1] + list(g2s)[:1])

    res.append({
        "t1": t1, "d1": t2d[t1], "n1": n1,
        "t2": t2, "d2": t2d[t2], "n2": n2,
        "shared_loci": k, "hypergeom_p": pval,
        "n_dir": n_dir, "n_c": n_c, "n_a": n_a,
        "n_npc": n_npc, "n_npa": n_npa, "binom_p": bp,
        "shared_pmids": len(trait_pmids[t1] & trait_pmids[t2]),
        "loc_genes": loc_genes,
        "dir_details": [
            {"loc": loc, "snp": v[1], "al1": v[2], "d1": v[3], "al2": v[4], "d2": v[5],
             "rel": "CONC" if v[6]==1 else "ANTAG", "palin": v[7], "gene": v[8], "m1": round(v[9],1), "m2": round(v[10],1)}
            for loc, v in sorted(best_per_loc.items(), key=lambda x: -x[1][0])
        ]
    })

res.sort(key=lambda x: x["hypergeom_p"])
print(f"\nFound {len(res)} pure cross-system DISEASE-DISEASE pairs (>=3 shared 1Mb loci, p < 1e-4).")
print("\n--- TOP 40 PURE CROSS-SYSTEM DISEASE-DISEASE PAIRS ---")
for r in res[:40]:
    print(f"[{r['d1']} <-> {r['d2']}] {r['t1']} ({r['n1']}) <-> {r['t2']} ({r['n2']}) | k={r['shared_loci']}, p={r['hypergeom_p']:.2e} | dir={r['n_c']}C/{r['n_a']}A (np:{r['n_npc']}C/{r['n_npa']}A) | spmid={r['shared_pmids']}")

print("\n--- PURE DISEASE-DISEASE ANTAGONISTIC PAIRS (n_a >= 2 & n_a > n_c) ---")
ant = [r for r in res if r["n_a"] >= 2 and r["n_a"] > r["n_c"]]
ant.sort(key=lambda x: (-x["n_npa"], x["hypergeom_p"]))
for r in ant[:25]:
    print(f"[{r['d1']} <-> {r['d2']}] {r['t1']} ({r['n1']}) <-> {r['t2']} ({r['n2']}) | k={r['shared_loci']}, p={r['hypergeom_p']:.2e} | ANTAG={r['n_a']}/{r['n_dir']} (np:{r['n_npa']}A/{r['n_npc']}C)")
    for d in r["dir_details"][:6]:
        print(f"    {d['loc']} {d['snp']} ({d['gene']}) {d['al1']}:{d['d1']} vs {d['al2']}:{d['d2']} -> {d['rel']} (palin={d['palin']}) mlogp=({d['m1']},{d['m2']})")

# Inspect interesting non-canonical hubs from Engine 2
print("\n" + "="*80)
print("DETAILED INSPECTION OF UNDER-RECOGNIZED MULTI-DOMAIN HUBS")
print("="*80)
for target_snp in ["rs11205303", "rs72681869", "rs11187838", "rs76895963", "rs4409785"]:
    sub = df12[df12["SNPS"] == target_snp].sort_values("PVALUE_MLOG", ascending=False)
    print(f"\nSNP: {target_snp} | Gene: {sub['MAPPED_GENE'].iloc[0] if len(sub) else 'NA'} | Locus: {sub['LOCUS_1MB'].iloc[0] if len(sub) else 'NA'} | Total p<=1e-12 rows: {len(sub)}")
    seen = set()
    for row in sub.itertuples(index=False):
        if row.MAPPED_TRAIT in seen: continue
        seen.add(row.MAPPED_TRAIT)
        if len(seen) <= 25:
            print(f"   p=1e-{row.PVALUE_MLOG:5.1f} | {row.ALLELE}:{'+' if row.DIR>0 else '-'} | {row.MAPPED_TRAIT} (PMID:{row.PUBMEDID})")

with open("/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/gwas/disease_pairs_deep.json", "w") as f:
    json.dump({"top_pairs": res[:60], "antag_pairs": ant[:30]}, f, indent=2)
