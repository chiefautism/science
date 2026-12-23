import re
import json
import math
import pandas as pd
import numpy as np
from collections import defaultdict, Counter
from scipy.stats import hypergeom, binomtest

PATH = "/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/gwas/gwas-catalog-download-associations-alt-full.tsv"

cols = [
    "PUBMEDID", "DATE", "DISEASE/TRAIT", "CHR_ID", "CHR_POS",
    "REPORTED GENE(S)", "MAPPED_GENE", "UPSTREAM_GENE_DISTANCE", "DOWNSTREAM_GENE_DISTANCE",
    "STRONGEST SNP-RISK ALLELE", "SNPS", "CONTEXT", "INTERGENIC",
    "RISK ALLELE FREQUENCY", "P-VALUE", "PVALUE_MLOG",
    "OR or BETA", "95% CI (TEXT)", "MAPPED_TRAIT", "STUDY ACCESSION"
]

print("Loading GWAS Catalog...")
df = pd.read_csv(PATH, sep="\t", usecols=cols, low_memory=False)
df["PVALUE_MLOG"] = pd.to_numeric(df["PVALUE_MLOG"], errors="coerce")
df["CHR_POS_NUM"] = pd.to_numeric(df["CHR_POS"], errors="coerce")
df["OR_BETA_NUM"] = pd.to_numeric(df["OR or BETA"], errors="coerce")
df["UP_DIST"] = pd.to_numeric(df["UPSTREAM_GENE_DISTANCE"], errors="coerce")
df["DOWN_DIST"] = pd.to_numeric(df["DOWNSTREAM_GENE_DISTANCE"], errors="coerce")

# Filter p <= 1e-12
df12 = df[df["PVALUE_MLOG"] >= 12.0].copy()
print(f"Associations at p <= 1e-12: {len(df12):,}")

# Exclude MHC/HLA extended region (chr6:24Mb-36Mb)
is_mhc = (df12["CHR_ID"] == "6") & (df12["CHR_POS_NUM"] >= 24_000_000) & (df12["CHR_POS_NUM"] <= 36_000_000)
df12 = df12[~is_mhc].copy()
print(f"Non-MHC associations at p <= 1e-12: {len(df12):,}")

# Keep valid standard chromosomes
valid_chrs = {str(i) for i in range(1, 23)} | {"X", "Y"}
df12 = df12[df12["CHR_ID"].isin(valid_chrs) & df12["CHR_POS_NUM"].notna()].copy()
df12["LOCUS_1MB"] = df12["CHR_ID"] + ":" + (df12["CHR_POS_NUM"] // 1_000_000).astype(int).astype(str) + "Mb"

# Exclude multi-trait interaction strings (containing comma) for clean single-trait analysis
df12_clean = df12[df12["MAPPED_TRAIT"].notna() & ~df12["MAPPED_TRAIT"].str.contains(",", na=False)].copy()
print(f"Clean single-trait non-MHC associations at p <= 1e-12: {len(df12_clean):,}")

# Parse allele and direction
# Format of STRONGEST SNP-RISK ALLELE: "rs12345-A"
def parse_allele_dir(row):
    s = str(row["STRONGEST SNP-RISK ALLELE"])
    if "-" not in s:
        return None, None
    allele = s.rsplit("-", 1)[1].strip().upper()
    if allele not in {"A", "C", "G", "T"}:
        return None, None
    ci = str(row["95% CI (TEXT)"]) if pd.notna(row["95% CI (TEXT)"]) else ""
    ci_l = ci.lower()
    if "decrease" in ci_l:
        return allele, -1
    elif "increase" in ci_l:
        return allele, +1
    else:
        # Likely OR (binary trait). Check if OR_BETA_NUM >= 1.0
        val = row["OR_BETA_NUM"]
        if pd.notna(val):
            if val >= 1.0:
                return allele, +1
            elif val > 0:
                return allele, -1
        # Even if OR is NR, GWAS Catalog lists risk allele
        return allele, +1

alleles = []
dirs = []
for s, ci, val in zip(df12_clean["STRONGEST SNP-RISK ALLELE"], df12_clean["95% CI (TEXT)"], df12_clean["OR_BETA_NUM"]):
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

df12_clean["ALLELE"] = alleles
df12_clean["DIR"] = dirs

# Domain classifier for MAPPED_TRAIT (strict, mutually exclusive organ-system/disease domains)
DOMAIN_PATTERNS = {
    "NEURO_PSYCH": r"\b(schizophrenia|bipolar|depression|depressive|autism|adhd|alzheimer|parkinson|dementia|epilepsy|migraine|multiple sclerosis|insomnia|sleep|neuroticism|intelligence|cognitive|educational|brain|cortical|hippocamp|amygdala|glioma|stroke|amyotrophic|anxiety|suicide|alcohol|smoking|chronotype|morningness|headache|ataxia|neuropathy|psychiatric|mental|mood|psychosis|obsessive|tourette|eating disorder|anorexia)\b",
    "CANCER": r"\b(carcinoma|cancer|melanoma|leukemia|lymphoma|myeloma|neoplasm|sarcoma|tumor|tumour|adenocarcinoma|blastoma|meningioma|mesothelioma|squamous cell|basal cell)\b",
    "AUTOIMMUNE_IMMUNE": r"\b(rheumatoid|lupus|crohn|ulcerative colitis|inflammatory bowel|celiac|psoriasis|psoriatic|type 1 diabetes|vitiligo|asthma|allergy|allergic|eczema|atopic dermatitis|ankylosing spondylitis|sjogren|graves|hashimoto|autoimmune|myasthenia|scleroderma|systemic sclerosis|primary biliary|primary sclerosing|ige |eosinophil|asthma|hay fever|rhinitis|urticaria|alopecia areata|juvenile idiopathic)\b",
    "CARDIOVASCULAR": r"\b(coronary|myocardial infarction|atrial fibrillation|heart failure|hypertension|blood pressure|atherosclerosis|aneurysm|arrhythmia|electrocardiogram|qt interval|pr interval|qrs|heart rate|venous thromboembolism|deep vein thrombosis|pulmonary embolism|aortic|mitral|cardiomyopathy|peripheral arterial|ischemic heart|angina|pulse pressure|arterial stiffness)\b",
    "METABOLIC_ENDOCRINE": r"\b(type 2 diabetes|glucose|insulin|hba1c|glycated hemoglobin|obesity|body mass index|waist|cholesterol|triglyceride|lipoprotein|lipid|fatty acid|metabolic syndrome|thyroid|hypothyroidism|hyperthyroidism|gout|urate|uric acid|adiponectin|leptin|bmi|body fat|visceral adipose)\b",
    "MUSCULOSKELETAL": r"\b(bone|osteoporosis|osteoarthritis|fracture|heel|skeletal|height|sarcopenia|grip strength|muscle|tendon|disc degeneration|scoliosis|dupuytren|carpal tunnel|rotator cuff|joint|meniscus|paget|ankylosing)\b",
    "OPHTHALMOLOGY": r"\b(glaucoma|cataract|macular degeneration|myopia|refractive|intraocular pressure|retinal|corneal|optic disc|optic nerve|astigmatism|strabismus|keratoconus|diabetic retinopathy|eye color|iris)\b",
    "RENAL_UROLOGICAL": r"\b(kidney|renal|glomerular filtration|creatinine|cystatin|nephropathy|urolithiasis|kidney stone|urinary|bladder|prostate|benign prostatic|albuminuria|proteinuria|hematuria)\b",
    "GI_HEPATIC": r"\b(liver|hepatic|cirrhosis|steatosis|nafld|fatty liver|gallstone|cholelithiasis|cholecystitis|pancreatitis|gastric|peptic ulcer|gastroesophageal reflux|barrett|esophag|diverticular|appendicitis|bilirubin|alanine aminotransferase|aspartate aminotransferase|gamma-glutamyl|alkaline phosphatase|celiac|ibd)\b",
    "DERMATOLOGY_PIGMENT": r"\b(hair color|skin pigmentation|tanning|freckling|sunburn|balding|androgenetic alopecia|acne|rosacea|keloid|hidradenitis|wrinkle|facial aging|hair morphology|hair curl|eyebrow)\b",
    "RESPIRATORY": r"\b(pulmonary|lung function|fev1|fvc|copd|chronic obstructive|idiopathic pulmonary fibrosis|emphysema|bronchiectasis|pneumonia|bronchitis|sleep apnea|snoring|respiratory)\b",
    "REPRODUCTIVE": r"\b(menarche|menopause|endometriosis|uterine fibroid|leiomyoma|polycystic ovary|pcos|pre-eclampsia|preeclampsia|gestational|birth weight|fertility|testosterone|estradiol|shbg|ovarian|miscarriage|age at first birth|number of children)\b",
    "HEMATOLOGY": r"\b(erythrocyte|platelet|hemoglobin|hematocrit|leukocyte|neutrophil|lymphocyte|monocyte|basophil|reticulocyte|mean corpuscular|red cell|white blood cell|anemia|coagulation|fibrinogen|von willebrand|factor viii|hemophilia)\b",
    "INFECTIOUS": r"\b(covid|sars-cov|hiv|hepatitis|tuberculosis|malaria|sepsis|herpes|shingles|tonsillitis|otitis|helicobacter|epstein-barr|cytomegalovirus|influenza|infection|bacterial|viral)\b",
    "DENTAL_ORAL": r"\b(dental|tooth|caries|periodontitis|gingivitis|oral ulcer|cleft lip|cleft palate)\b",
    "AUDITORY": r"\b(hearing|deafness|tinnitus|presbycusis|otosclerosis)\b",
}

def classify_trait(t):
    tl = t.lower()
    # Skip generic molecular measurements (blood protein, metabolite, gene expression, etc.) for clinical domain mapping
    if re.search(r"\b(protein amount|protein measurement|metabolite|phosphatidylcholine|diglyceride|sphingomyelin|ceramide|amino acid|peptide|mrna|methylation|cytokine|biomarker)\b", tl):
        return "MOLECULAR"
    matched = []
    for dom, pat in DOMAIN_PATTERNS.items():
        if re.search(pat, tl):
            matched.append(dom)
    if len(matched) == 1:
        return matched[0]
    elif len(matched) > 1:
        # Prioritize disease over organ measurement if ambiguous, else MULTI
        return "MULTI:" + "+".join(sorted(matched))
    return "OTHER"

unique_traits = df12_clean["MAPPED_TRAIT"].unique()
trait_to_domain = {t: classify_trait(t) for t in unique_traits}
df12_clean["DOMAIN"] = df12_clean["MAPPED_TRAIT"].map(trait_to_domain)

print("\nDomain counts (rows at p <= 1e-12):")
dom_counts = df12_clean["DOMAIN"].value_counts()
for k, v in dom_counts.head(20).items():
    print(f"  {k:25s}: {v:,}")

# ==============================================================================
# ENGINE 1: Cross-System Multi-Locus Pleiotropy & Antagonistic Pleiotropy
# ==============================================================================
print("\n" + "="*80)
print("ENGINE 1: CROSS-SYSTEM MULTI-LOCUS PLEIOTROPY (NON-MHC, p <= 1e-12)")
print("="*80)

# Exclude molecular/other/multi/hematology-routine for cleaner clinical/organ-system discovery
CLINICAL_DOMAINS = {
    "NEURO_PSYCH", "CANCER", "AUTOIMMUNE_IMMUNE", "CARDIOVASCULAR",
    "METABOLIC_ENDOCRINE", "MUSCULOSKELETAL", "OPHTHALMOLOGY",
    "RENAL_UROLOGICAL", "GI_HEPATIC", "DERMATOLOGY_PIGMENT",
    "RESPIRATORY", "REPRODUCTIVE", "INFECTIOUS", "DENTAL_ORAL", "AUDITORY"
}

df_clin = df12_clean[df12_clean["DOMAIN"].isin(CLINICAL_DOMAINS)].copy()
print(f"Clinical domain rows (non-MHC, p <= 1e-12): {len(df_clin):,}, unique traits: {df_clin['MAPPED_TRAIT'].nunique():,}")

# Build per-trait locus sets and per-(trait, snp) best association
trait_loci = defaultdict(set)
trait_snp_best = {}  # (trait, snp) -> (mlogp, allele, dir, locus, gene, pubmed, raf)
trait_studies = defaultdict(set)

for row in df_clin.itertuples(index=False):
    t = row.MAPPED_TRAIT
    loc = row.LOCUS_1MB
    snp = row.SNPS
    mlogp = row.PVALUE_MLOG
    al = row.ALLELE
    d = row.DIR
    gene = row.MAPPED_GENE
    pmid = row.PUBMEDID
    raf = row._13  # RISK ALLELE FREQUENCY
    trait_loci[t].add(loc)
    trait_studies[t].add(pmid)
    key = (t, snp)
    if key not in trait_snp_best or mlogp > trait_snp_best[key][0]:
        trait_snp_best[key] = (mlogp, al, d, loc, gene, pmid, raf)

# Filter to traits with at least 5 independent 1Mb loci at p <= 1e-12
active_traits = [t for t, locs in trait_loci.items() if len(locs) >= 5]
print(f"Clinical traits with >=5 independent 1Mb loci at p <= 1e-12: {len(active_traits)}")

# Map locus -> traits
locus_to_traits = defaultdict(list)
for t in active_traits:
    for loc in trait_loci[t]:
        locus_to_traits[loc].append(t)

# Count pair overlaps
pair_loci = defaultdict(set)
for loc, ts in locus_to_traits.items():
    for i in range(len(ts)):
        t1 = ts[i]
        d1 = trait_to_domain[t1]
        for j in range(i+1, len(ts)):
            t2 = ts[j]
            d2 = trait_to_domain[t2]
            if d1 == d2:
                continue
            # Exclude obvious domain pairs:
            pair_dom = tuple(sorted([d1, d2]))
            if pair_dom in {
                ("CARDIOVASCULAR", "METABOLIC_ENDOCRINE"),
                ("AUTOIMMUNE_IMMUNE", "RESPIRATORY"),  # asthma/allergy
                ("CANCER", "DERMATOLOGY_PIGMENT"),     # skin pigment/melanoma
            }:
                continue
            key = (t1, t2) if t1 < t2 else (t2, t1)
            pair_loci[key].add(loc)

# Build snp -> traits index for directional test
snp_to_traits = defaultdict(list)
for (t, snp) in trait_snp_best:
    if t in trait_loci and len(trait_loci[t]) >= 5:
        snp_to_traits[snp].append(t)

# Precompute shared SNPs per trait pair
pair_shared_snps = defaultdict(list)
for snp, ts in snp_to_traits.items():
    if len(ts) < 2:
        continue
    for i in range(len(ts)):
        for j in range(i+1, len(ts)):
            t1, t2 = (ts[i], ts[j]) if ts[i] < ts[j] else (ts[j], ts[i])
            if (t1, t2) in pair_loci:
                pair_shared_snps[(t1, t2)].append(snp)

TOTAL_GENOME_BINS = 2800  # ~2.8 Gb non-MHC autosomal + X bins of 1Mb

results_e1 = []
for (t1, t2), shared_locs in pair_loci.items():
    k = len(shared_locs)
    if k < 4:
        continue
    n1 = len(trait_loci[t1])
    n2 = len(trait_loci[t2])
    # Hypergeometric p-value: P(X >= k)
    pval = hypergeom.sf(k - 1, TOTAL_GENOME_BINS, n1, n2)
    if pval > 1e-6:
        continue

    # Check directional concordance/antagonism on independent 1Mb loci with exact shared SNP
    shared_snps = pair_shared_snps.get((t1, t2), [])
    # Group shared SNPs by 1Mb locus, take the one with highest min(mlogp1, mlogp2)
    best_per_loc = {}
    for snp in shared_snps:
        m1, al1, d1, loc, g1, pm1, raf1 = trait_snp_best[(t1, snp)]
        m2, al2, d2, _, g2, pm2, raf2 = trait_snp_best[(t2, snp)]
        if al1 is None or al2 is None or d1 == 0 or d2 == 0:
            continue
        score = min(m1, m2)
        if loc not in best_per_loc or score > best_per_loc[loc][0]:
            # Determine relation:
            # If same allele: same dir => concordant (+1), opposite dir => antagonistic (-1)
            # If different allele (at biallelic SNP): same dir => antagonistic (-1), opposite dir => concordant (+1)
            # Flag palindromic A/T or C/G if al1 != al2
            is_palin = {al1, al2} in [{"A", "T"}, {"C", "G"}]
            if al1 == al2:
                rel = 1 if (d1 == d2) else -1
            else:
                rel = -1 if (d1 == d2) else 1
            best_per_loc[loc] = (score, snp, al1, d1, al2, d2, rel, is_palin, g1, m1, m2)

    n_dir = len(best_per_loc)
    n_conc = sum(1 for v in best_per_loc.values() if v[6] == 1)
    n_antag = sum(1 for v in best_per_loc.values() if v[6] == -1)
    n_nonpalin_conc = sum(1 for v in best_per_loc.values() if v[6] == 1 and not v[7])
    n_nonpalin_antag = sum(1 for v in best_per_loc.values() if v[6] == -1 and not v[7])
    binom_p = binomtest(max(n_conc, n_antag), n_dir, 0.5).pvalue if n_dir >= 3 else 1.0

    # Check study overlap (independent PMIDs)
    shared_pmids = len(trait_studies[t1] & trait_studies[t2])

    results_e1.append({
        "t1": t1, "d1": trait_to_domain[t1], "n1": n1,
        "t2": t2, "d2": trait_to_domain[t2], "n2": n2,
        "shared_loci": k,
        "hypergeom_p": pval,
        "n_dir_loci": n_dir,
        "n_conc": n_conc,
        "n_antag": n_antag,
        "n_nonpalin_conc": n_nonpalin_conc,
        "n_nonpalin_antag": n_nonpalin_antag,
        "binom_p": binom_p,
        "shared_pmids": shared_pmids,
        "sample_loci": sorted(list(shared_locs))[:10],
        "dir_details": [
            {"loc": loc, "snp": v[1], "al1": v[2], "d1": v[3], "al2": v[4], "d2": v[5],
             "rel": "CONC" if v[6]==1 else "ANTAG", "palin": v[7], "gene": v[8], "m1": round(v[9],1), "m2": round(v[10],1)}
            for loc, v in sorted(best_per_loc.items(), key=lambda x: -x[1][0])[:10]
        ]
    })

results_e1.sort(key=lambda x: x["hypergeom_p"])
print(f"\nFound {len(results_e1)} cross-system trait pairs with >=4 shared 1Mb loci and hypergeom p < 1e-6.")

print("\n--- TOP 25 CROSS-SYSTEM PAIRS BY HYPERGEOMETRIC P-VALUE ---")
for r in results_e1[:25]:
    print(f"[{r['d1']} <-> {r['d2']}] {r['t1']} ({r['n1']}) <-> {r['t2']} ({r['n2']}) | shared={r['shared_loci']}, p={r['hypergeom_p']:.2e} | dir={r['n_conc']}C/{r['n_antag']}A (nonpalin:{r['n_nonpalin_conc']}C/{r['n_nonpalin_antag']}A, binom_p={r['binom_p']:.3g}) | shared_pmids={r['shared_pmids']}")

print("\n--- TOP 25 ANTAGONISTIC CROSS-SYSTEM PAIRS (n_antag >= 3 & n_antag > n_conc) ---")
antag_list = [r for r in results_e1 if r["n_antag"] >= 3 and r["n_antag"] > r["n_conc"]]
antag_list.sort(key=lambda x: (x["binom_p"], x["hypergeom_p"]))
for r in antag_list[:25]:
    print(f"[{r['d1']} <-> {r['d2']}] {r['t1']} ({r['n1']}) <-> {r['t2']} ({r['n2']}) | shared={r['shared_loci']}, p={r['hypergeom_p']:.2e} | ANTAG={r['n_antag']}/{r['n_dir_loci']} (nonpalin:{r['n_nonpalin_antag']}A/{r['n_nonpalin_conc']}C, binom_p={r['binom_p']:.3g}) | shared_pmids={r['shared_pmids']}")

# ==============================================================================
# ENGINE 2: Hidden Non-MHC Pleiotropic Hubs (Genes & SNPs across >= 5 clinical domains)
# ==============================================================================
print("\n" + "="*80)
print("ENGINE 2: NON-MHC PLEIOTROPIC HUBS ACROSS CLINICAL DOMAINS (p <= 1e-12)")
print("="*80)

snp_domains = defaultdict(lambda: defaultdict(list))
for row in df_clin.itertuples(index=False):
    snp_domains[row.SNPS][row.DOMAIN].append((row.MAPPED_TRAIT, row.PVALUE_MLOG, row.MAPPED_GENE, row.LOCUS_1MB, row.ALLELE, row.DIR))

hub_snps = []
for snp, dmap in snp_domains.items():
    if len(dmap) >= 5:
        genes = set()
        locs = set()
        max_p = 0
        dom_summary = {}
        for d, lst in dmap.items():
            best = max(lst, key=lambda x: x[1])
            genes.add(str(best[2]))
            locs.add(best[3])
            max_p = max(max_p, best[1])
            dom_summary[d] = f"{best[0]} (p=1e-{best[1]:.1f}, {best[4]}:{'+' if best[5]>0 else '-'})"
        hub_snps.append({
            "snp": snp, "n_domains": len(dmap), "max_mlogp": max_p,
            "gene": ",".join(sorted(genes))[:60], "locus": ",".join(sorted(locs)),
            "domains": dom_summary
        })

hub_snps.sort(key=lambda x: (-x["n_domains"], -x["max_mlogp"]))
print(f"Found {len(hub_snps)} non-MHC SNPs spanning >=5 distinct clinical domains at p <= 1e-12.")
for h in hub_snps[:30]:
    print(f"  {h['snp']:14s} | {h['locus']:10s} | {h['gene']:25s} | {h['n_domains']} doms | max_mlogp={h['max_mlogp']:.1f} | {list(h['domains'].keys())}")

# ==============================================================================
# ENGINE 3: Deep-Intergenic (>100kb Gene Desert) & ChrX Cross-Domain Anomalies
# ==============================================================================
print("\n" + "="*80)
print("ENGINE 3A: CHROMOSOME X CROSS-DOMAIN PLEIOTROPY (p <= 1e-12)")
print("="*80)

df_x = df_clin[df_clin["CHR_ID"] == "X"]
x_loc_doms = defaultdict(lambda: defaultdict(list))
for row in df_x.itertuples(index=False):
    x_loc_doms[row.LOCUS_1MB][row.DOMAIN].append((row.MAPPED_TRAIT, row.PVALUE_MLOG, row.SNPS, row.MAPPED_GENE))

x_hubs = []
for loc, dmap in x_loc_doms.items():
    if len(dmap) >= 3:
        doms = {d: max(lst, key=lambda x: x[1]) for d, lst in dmap.items()}
        x_hubs.append((len(dmap), max(v[1] for v in doms.values()), loc, doms))
x_hubs.sort(reverse=True)
for nd, mp, loc, doms in x_hubs[:15]:
    print(f"  {loc:10s} | {nd} domains | max_mlogp={mp:.1f}")
    for d, v in doms.items():
        print(f"      {d:20s}: {v[0]} (p=1e-{v[1]:.1f}, {v[2]}, {v[3]})")

print("\n" + "="*80)
print("ENGINE 3B: DEEP GENE-DESERT (>150kb from any gene) CROSS-DOMAIN HUBS (p <= 1e-12)")
print("="*80)

df_desert = df_clin[(df_clin["INTERGENIC"] == 1) & (df_clin["UP_DIST"] >= 150_000) & (df_clin["DOWN_DIST"] >= 150_000)]
desert_locs = defaultdict(lambda: defaultdict(list))
for row in df_desert.itertuples(index=False):
    desert_locs[row.LOCUS_1MB][row.DOMAIN].append((row.MAPPED_TRAIT, row.PVALUE_MLOG, row.SNPS, row.MAPPED_GENE, row.UP_DIST, row.DOWN_DIST))

desert_hubs = []
for loc, dmap in desert_locs.items():
    if len(dmap) >= 3:
        doms = {d: max(lst, key=lambda x: x[1]) for d, lst in dmap.items()}
        desert_hubs.append((len(dmap), max(v[1] for v in doms.values()), loc, doms))
desert_hubs.sort(reverse=True)
print(f"Found {len(desert_hubs)} gene-desert (>=150kb) 1Mb bins spanning >=3 clinical domains at p <= 1e-12.")
for nd, mp, loc, doms in desert_hubs[:15]:
    print(f"  {loc:10s} | {nd} domains | max_mlogp={mp:.1f}")
    for d, v in doms.items():
        print(f"      {d:20s}: {v[0]} (p=1e-{v[1]:.1f}, {v[2]}, {v[3]}, up={int(v[4]/1000)}kb, dn={int(v[5]/1000)}kb)")

# Save raw summary for inspection
with open("/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/gwas/mine_raw_results.json", "w") as f:
    json.dump({
        "top_e1": results_e1[:50],
        "top_antag": antag_list[:50],
        "top_hubs": hub_snps[:50],
    }, f, indent=2)
print("\nSaved mine_raw_results.json successfully.")
